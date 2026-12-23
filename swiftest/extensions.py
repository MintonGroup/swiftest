"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Extension points for integrators that live outside this package.

An integrator built on SyMBA in a fork or a separate package (its Fortran side compiled into the Swiftest library) makes
itself known to the Python side with :func:`register_integrator`, instead of editing :mod:`swiftest.simulation`,
:mod:`swiftest.constants` and :mod:`swiftest.arrow_data`. Registering an integrator makes its name accepted wherever an
integrator name is, includes it in the checks that apply to SyMBA, routes its parameter-file keys and keyword arguments
to its own setter and getter, and carries its extra per-body columns through the Arrow initial conditions. For example::

    from swiftest.extensions import register_integrator

    register_integrator(
        "mysymba",
        "symba-mine",
        param_prefix="MINE",
        param_keys={"MINE_DENSITY": "mine_density"},
        setter=set_mine,
        pl_state_columns=("mass_ps",),
    )

after which ``Simulation(integrator="mysymba", mine_density=3000.0)`` calls ``set_mine(sim, verbose=..., density=3000.0)``.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from typing import Any

from . import _log
from .constants import INTEGRATOR_FORTRAN_NAMES, INTEGRATOR_NAMES, SYMBA_FAMILY

__all__ = [
    "IntegratorExtension",
    "acts_as_symba",
    "extension_kwargs",
    "fortran_integrator_name",
    "get_extension",
    "integrator_names",
    "normalize_integrator_name",
    "param_key_map",
    "pl_state_columns",
    "python_integrator_name",
    "register_integrator",
    "registered_integrators",
    "symba_family",
    "unregister_integrator",
]

#: The families an integrator can be registered in. ``"symba"`` treats it as SyMBA wherever the code checks for SyMBA.
FAMILIES = ("symba", None)


@dataclass(frozen=True)
class IntegratorExtension:
    """An integrator registered with :func:`register_integrator`. See there for the meaning of each field."""

    name: str
    fortran_name: str
    family: str | None = "symba"
    param_prefix: str | None = None
    param_keys: Mapping[str, str] = field(default_factory=dict)
    setter: Callable[..., dict[str, Any]] | None = None
    getter: Callable[..., dict[str, Any]] | None = None
    extra_kwargs: tuple[str, ...] = ()
    pl_state_columns: tuple[str, ...] = ()
    output_streams: tuple[str, ...] = ()

    @property
    def kwarg_prefix(self) -> str | None:
        """The prefix of the keyword arguments routed to this integrator's setter, as in ``"lipad_"``."""
        return None if self.param_prefix is None else f"{self.param_prefix.lower()}_"

    @property
    def kwargs(self) -> tuple[str, ...]:
        """Every keyword argument this integrator adds to :meth:`swiftest.Simulation.set_parameter`."""
        return tuple(self.param_keys.values()) + tuple(a for a in self.extra_kwargs if a not in self.param_keys.values())

    def set(self, sim: Any, kwargs: Mapping[str, Any], verbose: bool) -> dict[str, Any]:
        """
        Pass this integrator's keyword arguments, among ``kwargs``, to its setter. Returns the parameters that were set.
        """
        prefix = self.kwarg_prefix or ""
        own = {k.removeprefix(prefix): v for k, v in kwargs.items() if k in self.kwargs}
        if not own:
            return {}
        if self.setter is not None:
            return dict(self.setter(sim, verbose=verbose, **own) or {})
        # Without a setter, each value goes into the parameter dictionary as it is
        arg_to_key = {arg.removeprefix(prefix): key for key, arg in self.param_keys.items()}
        param_dict = {}
        for arg, val in own.items():
            if val is not None:
                sim.param[arg_to_key[arg]] = val
                param_dict[arg_to_key[arg]] = val
        return param_dict

    def get(self, sim: Any, arg_list: Iterable[str] | None, verbose: bool) -> dict[str, Any]:
        """
        Return this integrator's parameters from its getter, or those of its ``param_keys`` that are set if it has none.
        ``arg_list`` names keyword arguments with or without the prefix; ``None`` means all of them.
        """
        prefix = self.kwarg_prefix or ""
        args = None if arg_list is None else [a.removeprefix(prefix) for a in arg_list]
        if self.getter is not None:
            return dict(self.getter(sim, args, verbose=verbose) or {})
        param_dict = {}
        for key, arg in self.param_keys.items():
            if key in sim.param and (args is None or arg.removeprefix(prefix) in args):
                param_dict[key] = sim.param[key]
                _log.info(f"{arg:<{sim._getter_column_width}} {sim.param[key]}", verbose)
        return param_dict


_REGISTRY: dict[str, IntegratorExtension] = {}


def _normalize(name: str) -> str:
    return name.lower().replace("_", "-")


def register_integrator(
    name: str,
    fortran_name: str,
    *,
    family: str | None = "symba",
    param_prefix: str | None = None,
    param_keys: Mapping[str, str] | None = None,
    setter: Callable[..., dict[str, Any]] | None = None,
    getter: Callable[..., dict[str, Any]] | None = None,
    extra_kwargs: Iterable[str] = (),
    pl_state_columns: Iterable[str] = (),
    output_streams: Iterable[str] = (),
) -> IntegratorExtension:
    """
    Register an integrator that is not built into Swiftest, so that :class:`swiftest.Simulation` accepts it.

    Registering an integrator under a name already registered replaces the earlier entry, so a module that registers
    itself can be reloaded. The names of the built-in integrators cannot be registered.

    Parameters
    ----------
    name : str
        The integrator's name in the Python API (``Simulation(integrator=name)``), and the name passed to the Fortran
        driver. Lower case, with ``-`` rather than ``_``.
    fortran_name : str
        The name the Fortran side writes into ``metadata.json`` (the ``INT_*`` constant of ``globals_module.f90.in``).
        Matched without regard to case; a simulation read back with this name gets the integrator ``name``, and so does
        a ``Simulation(integrator=fortran_name)``.
    family : {"symba", None}, default "symba"
        With ``"symba"`` the integrator is treated as SyMBA wherever the Python side checks for it: it belongs to the
        SyMBA family (bodies below ``GMTINY`` are semi-interacting, Fraggle is allowed, ``ENERGY`` is always on and
        rotation is always tracked), and ``mtiny``/``gmtiny`` are accepted without a warning. With ``None`` it is
        treated as none of the built-in integrators.
    param_prefix : str, optional
        Upper-case prefix of the integrator's parameter-file keys, as in ``"LIPAD"``. Keyword arguments that start with
        its lower-case form and an underscore (``lipad_``) and are named in ``param_keys`` or ``extra_kwargs`` are passed,
        without the prefix, to ``setter``. Required if ``param_keys`` or ``extra_kwargs`` are given.
    param_keys : mapping of str to str, optional
        Parameter-file key -> keyword argument, as in ``{"LIPAD_GMEMBRYO": "lipad_gmembryo"}``. The keys are read from
        and written to ``param.in`` with the others, and each keyword argument must start with the prefix. Values read
        from a parameter file reach the setter as strings, so the setter should convert them.
    setter : callable, optional
        Called as ``setter(sim, verbose=verbose, **kwargs)`` by :meth:`swiftest.Simulation.set_parameter` (and so by the
        ``Simulation`` constructor and by ``read_param``) whenever any of the integrator's keyword arguments are given,
        with those arguments, prefix removed. It sets ``sim.param`` and returns a dictionary of the parameters it set.
        It is called whichever integrator the simulation uses, after the integrator has been set. Without a setter,
        each value goes into ``sim.param`` under its key as it is.
    getter : callable, optional
        Called as ``getter(sim, arg_list, verbose=verbose)`` by :meth:`swiftest.Simulation.get_parameter` when the
        simulation uses this integrator, with the requested arguments, prefix removed (``None`` for all). It returns a
        dictionary of parameter-file keys and values. Without a getter, the ``param_keys`` that are set are returned.
    extra_kwargs : iterable of str, optional
        Further keyword arguments, each starting with the prefix, passed to the setter like those of ``param_keys``
        but not tied to a parameter-file key (``lipad_mass_embryo``, say, which the setter turns into a ``G*mass``).
        Requires a setter.
    pl_state_columns : iterable of str, optional
        Extra per-body float columns of ``pl_states.arrows``. Each one present as a data variable of the initial
        conditions is written after the standard columns (missing values as 0.0), and each one present in a file is
        read back into the dataset as a ``(name, time)`` variable (NaN for bodies that are not massive bodies).
    output_streams : iterable of str, optional
        File names of the Arrow streams the integrator's add-on writes in the output directory, as in
        ``"lipad_state.arrows"`` (the Fortran hooks ``swiftest_addon%output_streams`` and ``dump_output``). Read them with
        :meth:`swiftest.SwiftestArrowStore.addon_stream`.

    Returns
    -------
    IntegratorExtension
        The registered entry
    """
    norm = _normalize(name)
    if norm != name:
        raise ValueError(f'Register the integrator as "{norm}": names are lower case and use "-", not "_"')
    if name in INTEGRATOR_NAMES:
        raise ValueError(f'"{name}" is a built-in integrator')
    if family not in FAMILIES:
        raise ValueError(f"family must be one of {FAMILIES}, not {family!r}")
    fortran_key = fortran_name.strip().lower()
    others = {n: e for n, e in _REGISTRY.items() if n != name}
    if fortran_key in INTEGRATOR_FORTRAN_NAMES or any(e.fortran_name.lower() == fortran_key for e in others.values()):
        raise ValueError(f'The Fortran name "{fortran_name}" is already in use')

    param_keys = dict(param_keys or {})
    extra_kwargs = tuple(extra_kwargs)
    pl_state_columns = tuple(dict.fromkeys(pl_state_columns))
    output_streams = tuple(dict.fromkeys(output_streams))
    bad = [f for f in output_streams if not f.endswith(".arrows") or "/" in f or "\\" in f]
    if bad:
        raise ValueError(f"Output streams are file names ending in .arrows: {', '.join(bad)}")
    if param_prefix is not None:
        if not param_prefix.isidentifier() or param_prefix != param_prefix.upper():
            raise ValueError(f"param_prefix must be an upper-case identifier, not {param_prefix!r}")
        if any(e.param_prefix == param_prefix for e in others.values()):
            raise ValueError(f'The parameter prefix "{param_prefix}" is already in use')
        prefix = f"{param_prefix.lower()}_"
        bad = [a for a in [*param_keys.values(), *extra_kwargs] if not a.startswith(prefix)]
        if bad:
            raise ValueError(f'Keyword arguments must start with "{prefix}": {", ".join(bad)}')
    elif param_keys or extra_kwargs:
        raise ValueError("param_keys and extra_kwargs need a param_prefix")
    bad = [k for k in param_keys if k != k.upper()]
    if bad:
        raise ValueError(f"Parameter-file keys must be upper case: {', '.join(bad)}")
    if extra_kwargs and setter is None:
        raise ValueError("extra_kwargs need a setter")

    ext = IntegratorExtension(
        name=name,
        fortran_name=fortran_name,
        family=family,
        param_prefix=param_prefix,
        param_keys=param_keys,
        setter=setter,
        getter=getter,
        extra_kwargs=extra_kwargs,
        pl_state_columns=pl_state_columns,
        output_streams=output_streams,
    )
    _REGISTRY[name] = ext
    return ext


def unregister_integrator(name: str) -> None:
    """Remove an integrator registered with :func:`register_integrator`. Unknown names are ignored."""
    _REGISTRY.pop(_normalize(name), None)


def registered_integrators() -> tuple[IntegratorExtension, ...]:
    """Return the registered integrators, in the order they were registered."""
    return tuple(_REGISTRY.values())


def get_extension(name: str | None) -> IntegratorExtension | None:
    """Return the registered integrator ``name``, or None if it is built in or unknown."""
    return None if name is None else _REGISTRY.get(_normalize(name))


def integrator_names() -> tuple[str, ...]:
    """Return every integrator name the Python API accepts: the built-in ones, then the registered ones."""
    return INTEGRATOR_NAMES + tuple(_REGISTRY)


def symba_family() -> frozenset[str]:
    """Return the integrators built on SyMBA: :data:`~swiftest.constants.SYMBA_FAMILY` and the registered ones."""
    return SYMBA_FAMILY | {n for n, e in _REGISTRY.items() if e.family == "symba"}


def acts_as_symba(name: str | None) -> bool:
    """Return True for SyMBA itself and for integrators registered in its family (not the Ringmoons variants)."""
    if name == "symba":
        return True
    ext = get_extension(name)
    return ext is not None and ext.family == "symba"


def python_integrator_name(fortran_name: str) -> str | None:
    """
    Return the Python name of the integrator that the Fortran side calls ``fortran_name`` (case is ignored), or None.
    """
    key = fortran_name.strip().lower()
    if key in INTEGRATOR_FORTRAN_NAMES:
        return INTEGRATOR_FORTRAN_NAMES[key]
    for ext in _REGISTRY.values():
        if ext.fortran_name.lower() == key:
            return ext.name
    return None


def fortran_integrator_name(name: str) -> str | None:
    """
    Return the name the Fortran side writes into ``metadata.json`` for the integrator ``name``, in the lower case of
    :data:`~swiftest.constants.INTEGRATOR_FORTRAN_NAMES`, or None.
    """
    ext = get_extension(name)
    if ext is not None:
        return ext.fortran_name.lower()
    if name == "tu":
        name = "tu4"
    for fortran, python in INTEGRATOR_FORTRAN_NAMES.items():
        if python == name:
            return fortran
    return None


def normalize_integrator_name(value: str) -> str:
    """
    Return ``value`` as an integrator name of the Python API: lower case, ``-`` for ``_``, and the Fortran name of a
    registered integrator replaced by its Python name. The result is not checked against the valid names.
    """
    norm = _normalize(value)
    if norm == "tu":
        return "tu4"
    if norm in INTEGRATOR_NAMES or norm in _REGISTRY:
        return norm
    for ext in _REGISTRY.values():
        if ext.fortran_name.strip().lower() == value.strip().lower():
            return ext.name
    return norm


def param_key_map() -> dict[str, str]:
    """Return the parameter-file keys of every registered integrator, mapped to their keyword arguments."""
    return {key: arg for ext in _REGISTRY.values() for key, arg in ext.param_keys.items()}


def extension_kwargs() -> list[str]:
    """Return every keyword argument the registered integrators add to :meth:`swiftest.Simulation.set_parameter`."""
    return [arg for ext in _REGISTRY.values() for arg in ext.kwargs]


def output_streams() -> tuple[str, ...]:
    """Return the add-on output streams of every registered integrator, without repeats."""
    return tuple(dict.fromkeys(f for ext in _REGISTRY.values() for f in ext.output_streams))


def pl_state_columns() -> tuple[str, ...]:
    """Return the extra per-body columns of ``pl_states.arrows`` of every registered integrator, without repeats."""
    return tuple(dict.fromkeys(col for ext in _REGISTRY.values() for col in ext.pl_state_columns))
