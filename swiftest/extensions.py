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

        def set_parameter(self, **kwargs): ...
        def get_parameter(self, *names, **kwargs): ...

after which ``Simulation(integrator="symba", extensions=["mine"])`` or ``sim.add_extension("mine")`` enables it, and
``sim.mine.set_parameter(...)`` sets its parameters. The name becomes an attribute of the simulation, so it may not be
the name of anything :class:`swiftest.Simulation` already has; :meth:`Extension.register` refuses such a name, and a
name another extension holds.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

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


def pl_state_columns() -> tuple[str, ...]:
    """Return the extra per-body columns of ``pl_states.arrows`` of every registered extension, without repeats."""
    return tuple(dict.fromkeys(col for ext in Extension._registry.values() for col in ext.pl_state_columns))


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
    - ``pl_state_columns``: extra per-body columns it adds to ``pl_states.arrows`` (and to the initial conditions).
    - ``output_streams``: Arrow streams of its own it writes next to the core ones.
    """

    _registry: dict[str, type[Extension]] = {}
    name: str = ""
    switch_param: str = ""
    integrators: tuple[str, ...] = ("symba",)
    param_prefix: str | None = None
    pl_state_columns: tuple[str, ...] = ()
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
        if not self.param_prefix:
            return []
        prefix = f"{self.param_prefix}_"
        return [key for key in self._sim.param if key.startswith(prefix)]

    def load_parameters(self) -> None:
        """
        Give the extension's parameters, as read from a parameter file (as strings), their types. Called when the
        simulation reads its parameter file. Does nothing here.
        """
        return

    def prepare(self) -> None:
        """Called before the simulation is saved, for anything the extension has left to build. Does nothing here."""
        return

    # -- parameters ----------------------------------------------------------------------------------------------------

    def set_parameter(self, **kwargs: Any) -> dict[str, Any]:
        """Set the extension's parameters. Returns the parameter-file entries that were set."""
        raise NotImplementedError

    def get_parameter(self, *names: str, **kwargs: Any) -> dict[str, Any]:
        """Return the extension's parameter-file entries (all of them, or those of the arguments in ``names``)."""
        raise NotImplementedError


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
