"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Extensions: add-ons that ride on a compatible integrator, enabled by name.

An extension (such as Ringmoons) is switched on in the solver by one parameter-file key (``RINGMOONS = T``), so that
several can be stacked on one run. On the Python side each is a subclass of :class:`Extension` registered under its
name::

    from swiftest.extensions import Extension


    @Extension.register("mine")
    class MineExtension(Extension):
        switch_param = "MINE"
        integrators = ("symba",)
        param_prefix = "MINE"

        parameters = (
            setting("rmax", "float", "Outer edge of the domain", units="DU"),
            setting("nbins", "int", "Number of radial bins"),
        )
        pl_state_columns = {"radius_member": "DU", "nmember": None}

after which ``Simulation(integrator="symba", extensions=["mine"])`` or ``sim.add_extension("mine")`` enables it, and
``sim.mine.set_parameter(rmax=4 * u.R_jup, nbins=100)`` sets its parameters (``MINE_RMAX`` and ``MINE_NBINS``). The
settings are declared like the core's parameters, as entries of the parameter schema, and their units and those of the
body columns go into the one set of unit tables of :mod:`swiftest.units`, so that an extension takes astropy Quantities,
follows a change of unit system and writes its units into the output exactly as the core does. The name becomes an attribute of the simulation, so it may not be
the name of anything :class:`swiftest.Simulation` already has; :meth:`Extension.register` refuses such a name, and a
name another extension holds.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Mapping
from typing import Any

from . import _params, units
from ._params import TYPES, Parameter
from .constants import INTEGRATOR_FORTRAN_NAMES

__all__ = [
    "Extension",
    "extension_block_of",
    "extension_param_blocks",
    "extension_switches",
    "fortran_integrator_name",
    "normalize_integrator_name",
    "output_streams",
    "pl_state_columns",
    "python_integrator_name",
    "setting",
]


def _normalize(name: str) -> str:
    return name.lower().replace("_", "-")


def python_integrator_name(fortran_name: str) -> str | None:
    """
    Return the Python name of the integrator that the Fortran side calls ``fortran_name`` (case is ignored), or None.
    """
    return INTEGRATOR_FORTRAN_NAMES.get(fortran_name.strip().lower())


def fortran_integrator_name(name: str) -> str | None:
    """
    Return the name the Fortran side writes into ``metadata.json`` for the integrator ``name``, in the lower case of
    :data:`~swiftest.constants.INTEGRATOR_FORTRAN_NAMES`, or None.
    """
    if name == "tu":
        name = "tu4"
    for fortran, python in INTEGRATOR_FORTRAN_NAMES.items():
        if python == name:
            return fortran
    return None


def normalize_integrator_name(value: str) -> str:
    """
    Return ``value`` as an integrator name of the Python API: lower case, ``-`` for ``_``, and ``tu`` as ``tu4``. The
    result is not checked against the valid names.
    """
    norm = _normalize(value)
    return "tu4" if norm == "tu" else norm


def output_streams() -> tuple[str, ...]:
    """Return the add-on output streams of every registered extension, without repeats."""
    return tuple(dict.fromkeys(f for ext in Extension._registry.values() for f in ext.output_streams))


def setting(
    argument: str,
    type: str,
    description: str,
    *,
    units: str | None = None,
    default: Any = None,
    choices: tuple[str, ...] = (),
    key: str | None = None,
) -> Parameter:
    """
    One setting of an extension, declared as an entry of the parameter schema (:class:`swiftest._params.Parameter`),
    for its ``parameters``.

    Parameters
    ----------
    argument : str
        Its name as an argument of the extension's ``set_parameter``.
    type : str
        One of the schema's types: ``"int"``, ``"float"``, ``"bool"``, ``"str"`` or ``"choice"``.
    description : str
        What it sets.
    units : str, optional
        Its units, as an expression in MU, DU and TU (``"MU / DU**3"``); None for a dimensionless setting.
    default : Any, optional
        The solver's default, for the documentation.
    choices : tuple of str, optional
        The values of a ``"choice"``, in upper case.
    key : str, optional
        Its parameter-file key. Left out, it is the extension's prefix and the argument in upper case
        (``MINE_NBINS``).
    """
    return Parameter(
        key=key or "",
        argument=argument,
        type=type,
        path="",
        description=description,
        default=default,
        choices=tuple(choices),
        units=units,
    )


def _column_names(columns: tuple[str, ...] | Mapping[str, str | None]) -> tuple[str, ...]:
    return tuple(columns)


def pl_state_columns() -> tuple[str, ...]:
    """Return the extra per-body columns of ``pl_states.arrows`` of every registered extension, without repeats."""
    return tuple(dict.fromkeys(col for ext in Extension._registry.values() for col in _column_names(ext.pl_state_columns)))


def _simulation_attributes() -> set[str]:
    """The names of the public attributes of :class:`swiftest.Simulation` (its methods and properties), which extensions
    may not take.
    """
    from .simulation import Simulation

    return {n for n in dir(Simulation) if not n.startswith("_")}


def _truthy(value: Any) -> bool:
    """True for a parameter value that switches something on: True, or YES, Y, T, TRUE, .TRUE. in any case."""
    if isinstance(value, str):
        return value.strip().upper() in ("YES", "Y", "T", "TRUE", ".TRUE.")
    return bool(value)


class Extension:
    """
    An add-on to a simulation, enabled by name with :meth:`swiftest.Simulation.add_extension` or the ``extensions``
    argument of :class:`swiftest.Simulation`, and reached as an attribute of the simulation named for it
    (``sim.ringmoons``). Subclasses register themselves with :meth:`register`.

    The registered name sets the parameter-file keys: extension ``mine`` is switched on in the solver by ``MINE = T``,
    and its settings are the keys ``MINE_*`` (``switch_param`` and ``param_prefix``, set by :meth:`register`). In
    ``param.yaml`` they are written as an entry of the ``extensions`` block with its settings under it, without the
    prefix, as in the ``extensions`` argument of :class:`swiftest.Simulation`.

    Class attributes a subclass sets:

    - ``integrators``: the integrators it can ride on.
    - ``parameters``: its settings, made with :func:`setting`, for an extension whose keys are not in
      ``parameters.yaml``. A built-in extension's settings are the entries of ``parameters.yaml`` under ``extensions`` named
      for it, which :meth:`register` adds. The base class's :meth:`set_parameter`,
      :meth:`get_parameter` and :meth:`load_parameters` work from them, converting types and astropy Quantities; a
      subclass that needs more (checks, aliases) overrides them and calls :meth:`convert_settings`.
    - ``pl_state_columns``: extra per-body columns it adds to ``pl_states.arrows`` (and to the initial conditions), as a
      mapping of each column to its units (None for a dimensionless one). A tuple of names declares them all
      dimensionless.
    - ``output_streams``: Arrow streams of its own it writes next to the core ones.

    :meth:`register` adds the units of the settings and the columns to the unit tables of :mod:`swiftest.units`.
    """

    _registry: dict[str, type[Extension]] = {}
    name: str = ""
    switch_param: str = ""
    integrators: tuple[str, ...] = ("symba",)
    param_prefix: str | None = None
    parameters: tuple[Parameter, ...] = ()
    pl_state_columns: tuple[str, ...] | Mapping[str, str | None] = ()
    output_streams: tuple[str, ...] = ()

    def __init__(self, sim: Any) -> None:
        self._sim = sim

    def __repr__(self) -> str:
        return f"<{type(self).__name__} {self.name!r} on {self._sim.integrator!r}>"

    # -- registry ------------------------------------------------------------------------------------------------------

    @classmethod
    def register(cls, name: str) -> Callable[[type[Extension]], type[Extension]]:
        """Class decorator that registers an extension under ``name``."""
        key = name.strip().lower()
        if not key.isidentifier():
            raise ValueError(f"An extension name must be a Python identifier, not {name!r}")
        reserved = _simulation_attributes()
        if key in reserved:
            raise ValueError(f"{name!r} is already an attribute of Simulation, so it cannot name an extension")

        def decorator(subcls: type[Extension]) -> type[Extension]:
            held = Extension._registry.get(key)
            if held is not None and held.__qualname__ != subcls.__qualname__:
                raise ValueError(f"The extension name {name!r} is already registered by {held.__qualname__}")
            subcls.name = key
            subcls.switch_param = key.upper()
            subcls.param_prefix = key.upper()
            subcls.parameters = _schema_parameters(key) + _complete_parameters(subcls.parameters, key)
            keys = [p.key for p in subcls.parameters]
            if len(set(keys)) != len(keys):
                raise ValueError(f"The {key} extension declares settings that parameters.yaml already has: "
                                 f"{sorted({k for k in keys if keys.count(k) > 1})}")
            columns = subcls.pl_state_columns
            column_units = dict(columns) if isinstance(columns, Mapping) else dict.fromkeys(columns)
            units.register_units(
                parameters={p.key: p.units for p in subcls.parameters if p.units is not None},
                data={c: u for c, u in column_units.items() if u is not None},
                dimensionless=[c for c, u in column_units.items() if u is None],
                owner=f"The {key} extension",
            )
            Extension._registry[key] = subcls
            return subcls

        return decorator

    @classmethod
    def unregister(cls, name: str) -> None:
        """Remove the extension registered under ``name`` (for tests, and for code that replaces one)."""
        Extension._registry.pop(name.strip().lower(), None)

    @classmethod
    def available(cls) -> list[str]:
        """The names of the registered extensions."""
        return list(Extension._registry)

    @classmethod
    def maker(cls, name: str, sim: Any) -> Extension:
        """A new extension of the registered ``name``, bound to ``sim``."""
        key = name.strip().lower()
        if key not in Extension._registry:
            raise KeyError(f"Unknown extension {name!r}. Available extensions: {cls.available()}")
        return Extension._registry[key](sim)

    # -- life cycle ----------------------------------------------------------------------------------------------------

    @property
    def sim(self) -> Any:
        """The simulation the extension is enabled on."""
        return self._sim

    def check_integrator(self, integrator: str) -> None:
        """Raise ValueError if the extension cannot ride on ``integrator``."""
        if integrator not in self.integrators:
            raise ValueError(f"The {self.name} extension needs one of the integrators {list(self.integrators)}, not {integrator!r}")

    def enable(self) -> None:
        """Switch the add-on on in the parameters. Called by :meth:`swiftest.Simulation.add_extension`."""
        self.check_integrator(self._sim.integrator)
        self._sim.param[self.switch_param] = True

    def remove(self, keep_parameters: bool = False) -> None:
        """
        Switch the add-on off. Unless ``keep_parameters``, its own parameter-file keys are taken out as well. Called by
        :meth:`swiftest.Simulation.remove_extension`.
        """
        self._sim.param.pop(self.switch_param, None)
        if not keep_parameters:
            for key in self.own_keys():
                self._sim.param.pop(key, None)

    def own_keys(self) -> list[str]:
        """The parameter-file keys of the extension that are set, besides its switch."""
        declared = {p.key for p in self.parameters}
        prefix = f"{self.param_prefix}_" if self.param_prefix else None
        return [key for key in self._sim.param if key in declared or (prefix is not None and key.startswith(prefix))]

    def load_parameters(self) -> None:
        """
        Give the extension's parameters, as read from a parameter file (as strings), the types of their settings.
        Called when the simulation reads its parameter file.
        """
        for p in self.parameters:
            value = self._sim.param.get(p.key)
            if value is not None:
                self._sim.param[p.key] = _coerce(p, value)

    def prepare(self) -> None:
        """Called before the simulation is saved, for anything the extension has left to build. Does nothing here."""
        return

    # -- parameters ----------------------------------------------------------------------------------------------------

    @classmethod
    def settings(cls) -> dict[str, Parameter]:
        """The extension's settings, by their names as arguments of :meth:`set_parameter`."""
        return {p.argument: p for p in cls.parameters if p.argument is not None}

    def convert_settings(self, given: Mapping[str, Any]) -> dict[str, Any]:
        """
        The parameter-file entries of the settings ``given`` (by argument name; None values are skipped), with each
        value of its schema type and each astropy Quantity converted to the simulation's units. Nothing is stored.

        Raises
        ------
        TypeError
            If a setting is unknown.
        ValueError
            If a Quantity has the wrong units, or a value is not one of a choice's values.
        """
        known = self.settings()
        unknown = [name for name in given if name not in known]
        if unknown:
            raise TypeError(f"Unknown {self.name} setting(s): {', '.join(unknown)}. Known: {', '.join(known)}")
        system = self._sim._unit_system()
        out: dict[str, Any] = {}
        for name, value in given.items():
            if value is None:
                continue
            p = known[name]
            if units.is_quantity(value):
                value = units.from_quantity(value, p.units or "1", system, name)
            out[p.key] = _coerce(p, value)
        return out

    def set_parameter(self, *, verbose: bool | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Set the extension's settings, given by their names (``sim.mine.set_parameter(nbins=100)``). Values may be
        astropy Quantities; plain numbers are in the simulation's units. Returns the parameter-file entries set.
        """
        out = self.convert_settings(kwargs)
        self._sim.param.update(out)
        self._print_settings(out, verbose)
        return out

    def get_parameter(self, *names: str, verbose: bool | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        The settings named (by their names in :meth:`set_parameter`), or all that are set, keyed by parameter-file key
        (``{"MINE_NBINS": 100}``).
        """
        known = self.settings()
        unknown = [n for n in names if n not in known]
        if unknown:
            raise ValueError(f"Unknown {self.name} setting(s): {', '.join(unknown)}. Known: {', '.join(known)}")
        keys = [known[n].key for n in names or known]
        out = {key: self._sim.param[key] for key in keys if key in self._sim.param}
        self._print_settings(out, verbose)
        return out

    def _print_settings(self, entries: Mapping[str, Any], verbose: bool | None) -> None:
        if self._sim.verbose if verbose is None else verbose:
            for key, value in entries.items():
                print(f"{key:<32} {value}")


# Words that YAML 1.1 (PyYAML) reads as booleans, also as keys, so a setting may not be named one of them
_YAML_BOOLEAN_WORDS = frozenset({"y", "n", "yes", "no", "on", "off", "true", "false"})


def _schema_parameters(name: str) -> tuple[Parameter, ...]:
    """
    The settings of extension ``name`` that the parameter schema (``parameters.yaml``) holds: those under
    ``extensions`` and its name, each with its argument, the last name of its path (``RINGMOONS_R_OUTER`` is
    ``r_outer``).
    """
    return tuple(
        dataclasses.replace(p, argument=p.path.rsplit(".", 1)[-1])
        for p in _params.schema().parameters
        if p.path.startswith(f"extensions.{name}.")
    )


def _complete_parameters(parameters: tuple[Parameter, ...], name: str) -> tuple[Parameter, ...]:
    """The settings of extension ``name`` with their keys (prefix and argument) and path in ``param.yaml`` filled in."""
    prefix = name.upper()
    out = []
    for p in parameters:
        if p.argument is None or not p.argument.isidentifier():
            raise ValueError(f"A setting of the {name} extension needs an argument name that is an identifier, not {p.argument!r}")
        if p.argument.lower() in _YAML_BOOLEAN_WORDS:
            raise ValueError(f"The {name} setting {p.argument!r} would be read as a boolean when it is a key of param.yaml")
        if p.type not in TYPES:
            raise ValueError(f"The {name} setting {p.argument} has unknown type {p.type!r}")
        if p.type == "choice" and not p.choices:
            raise ValueError(f"The {name} setting {p.argument} is a choice without choices")
        key = p.key or f"{prefix}_{p.argument.upper()}"
        if not key.startswith(f"{prefix}_"):
            raise ValueError(f"The key {key} of the {name} setting {p.argument} must start with {prefix}_")
        out.append(dataclasses.replace(p, key=key, path=f"extensions.{name}.{p.argument.lower()}"))
    arguments = [p.argument for p in out]
    if len(set(arguments)) != len(arguments):
        raise ValueError(f"The {name} extension declares a setting twice")
    return tuple(out)


def _coerce(p: Parameter, value: Any) -> Any:
    """``value`` as the schema type of setting ``p``; a choice is upper case and must be one of its values."""
    if p.type == "int":
        return int(float(value)) if isinstance(value, str) else int(value)
    if p.type in ("float", "quad"):
        return float(value)
    if p.type == "bool":
        return _truthy(value)
    if p.type == "choice":
        text = str(value).strip().upper()
        if text not in p.choices:
            raise ValueError(f"{p.argument} must be one of {', '.join(p.choices)}, not {value!r}")
        return text
    if p.type == "str":
        return str(value)
    return value


def extension_param_blocks() -> dict[str, str]:
    """
    The YAML block of each parameter-file key that belongs to an extension, as a function of the key: its switch, or a
    key with its ``param_prefix``. Returns a mapping of prefixes (ending in ``_``) and switch keys to extension names.
    """
    out = {}
    for name, ext in Extension._registry.items():
        if ext.switch_param:
            out[ext.switch_param] = name
        if ext.param_prefix:
            out[f"{ext.param_prefix}_"] = name
    return out


def extension_block_of(key: str) -> str | None:
    """The name of the extension whose YAML block holds the parameter-file key, or None."""
    for prefix, name in extension_param_blocks().items():
        if key == prefix or (prefix.endswith("_") and key.startswith(prefix)):
            return name
    return None


def extension_switches() -> dict[str, str]:
    """The switch keys of the registered extensions, mapped to the extension names."""
    return {ext.switch_param: name for name, ext in Extension._registry.items() if ext.switch_param}
