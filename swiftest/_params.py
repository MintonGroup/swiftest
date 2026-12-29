"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The parameter schema: the one table of the run parameters, read from ``parameters.yaml``.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from functools import cache
from importlib.resources import files
from typing import Any

__all__ = [
    "Argument",
    "Parameter",
    "Schema",
    "schema",
]

TYPES = ("int", "float", "quad", "bool", "str", "choice", "int_list", "float_pair")


@dataclass(frozen=True)
class Parameter:
    """One parameter file key."""

    key: str
    argument: str | None
    type: str
    path: str
    description: str
    default: Any = None
    choices: tuple[str, ...] = ()
    units: str | None = None
    integrators: tuple[str, ...] = ()
    internal: bool = False
    run_state: bool = False
    retired: bool = False
    swifter: bool = False

    @property
    def section(self) -> str:
        """The top-level section of ``param.yaml`` that holds the key, or "" for a setting at the top of the file."""
        return self.path.split(".", 1)[0] if "." in self.path else ""

    @property
    def user_settable(self) -> bool:
        """Whether users set this key through its argument."""
        return self.argument is not None and not (self.internal or self.run_state or self.retired)


@dataclass(frozen=True)
class Argument:
    """An argument of ``Simulation()`` and ``set_parameter()`` that is not a parameter file key."""

    argument: str
    description: str
    sets: str | None = None
    units: str | None = None


# The switches of the effects of radiation, which RADIATION_ENABLED (physics.radiation.enabled) turns off together
RADIATION_SWITCHES = ("RADIATION", "YARKOVSKY", "YORP", "BYORP", "FACET_RADIATION")


def radiation_effect(param: Mapping[str, Any], key: str, default: Any = False) -> Any:
    """The parameter ``key`` of an effect of radiation, or False when the master switch turns radiation off."""
    return False if param.get("RADIATION_ENABLED") is False else param.get(key, default)


@dataclass(frozen=True)
class Schema:
    """The parameter schema."""

    version: int
    sections: dict[str, str]
    parameters: tuple[Parameter, ...]
    arguments: tuple[Argument, ...]
    by_key: dict[str, Parameter] = field(repr=False)
    by_argument: dict[str, Parameter] = field(repr=False)
    by_path: dict[str, Parameter] = field(repr=False)
    groups: frozenset[str] = field(repr=False)

    def misplaced(self, path: str) -> str:
        """What is wrong with a path of ``param.yaml`` that is not a setting, with the right path if the name tells it."""
        old = self.by_key.get(path.rsplit(".", 1)[-1].upper())
        if old is None:
            return f"unknown setting {path}"
        return (
            f"unknown setting {path}: it is now {old.path}. Run `swiftest-migrate --param` on the file to convert one written "
            "by an earlier development version"
        )

    def keys_of_type(self, *types: str) -> list[str]:
        """The keys of the given types, in schema order."""
        return [p.key for p in self.parameters if p.type in types]

    def defaults(self) -> dict[str, Any]:
        """The defaults of the keys that have one, as a new dictionary (lists are copied)."""
        return {
            p.key: (list(p.default) if isinstance(p.default, list) else p.default) for p in self.parameters if p.default is not None
        }

    def param_defaults(self) -> dict[str, Any]:
        """
        The defaults as a parameter dictionary holds them: a ``float_pair`` or ``int_list`` as the space-separated
        string of the parameter file.
        """
        out = {}
        for key, value in self.defaults().items():
            if self.by_key[key].type in ("float_pair", "int_list"):
                value = " ".join(str(v) for v in value)
            out[key] = value
        return out

    def key_to_argument(self) -> dict[str, str]:
        """Parameter file key to argument name, for the keys users set."""
        return {p.key: p.argument for p in self.parameters if p.argument is not None}

    def units(self) -> dict[str, str]:
        """Parameter file key to its units, for the dimensional keys."""
        return {p.key: p.units for p in self.parameters if p.units is not None}


def _parameter(entry: dict[str, Any]) -> Parameter:
    entry = dict(entry)
    for name in ("choices", "integrators"):
        if name in entry:
            entry[name] = tuple(entry[name])
    return Parameter(**entry)


def _check(parameters: tuple[Parameter, ...], arguments: tuple[Argument, ...], sections: dict[str, str]) -> None:
    keys = [p.key for p in parameters]
    if len(set(keys)) != len(keys):
        raise ValueError(f"parameters.yaml repeats keys: {sorted({k for k in keys if keys.count(k) > 1})}")
    names = [p.argument for p in parameters if p.argument is not None] + [a.argument for a in arguments]
    if len(set(names)) != len(names):
        raise ValueError(f"parameters.yaml repeats arguments: {sorted({n for n in names if names.count(n) > 1})}")
    paths = [p.path for p in parameters]
    if len(set(paths)) != len(paths):
        raise ValueError(f"parameters.yaml repeats paths: {sorted({x for x in paths if paths.count(x) > 1})}")
    for p in parameters:
        if p.type not in TYPES:
            raise ValueError(f"parameters.yaml: {p.key} has unknown type {p.type!r}")
        if p.section and p.section not in sections:
            raise ValueError(f"parameters.yaml: {p.key} has unknown section {p.section!r}")
        if p.type == "choice" and not p.choices:
            raise ValueError(f"parameters.yaml: {p.key} is a choice without choices")
        if p.type == "choice" and p.default is not None and p.default not in p.choices:
            raise ValueError(f"parameters.yaml: the default of {p.key} is not one of its choices")
    for a in arguments:
        if a.sets is not None and a.sets not in keys:
            raise ValueError(f"parameters.yaml: argument {a.argument} sets unknown key {a.sets}")


@cache
def schema() -> Schema:
    """The parameter schema, read once from ``parameters.yaml``."""
    import yaml

    raw = yaml.safe_load(files("swiftest").joinpath("parameters.yaml").read_text(encoding="utf-8"))
    sections = dict(raw["sections"])
    parameters = tuple(_parameter(entry) for entry in raw["parameters"])
    arguments = tuple(Argument(**entry) for entry in raw.get("arguments", ()))
    _check(parameters, arguments, sections)
    return Schema(
        version=int(raw["schema_version"]),
        sections=sections,
        parameters=parameters,
        arguments=arguments,
        by_key={p.key: p for p in parameters},
        by_argument={p.argument: p for p in parameters if p.argument is not None},
        by_path={p.path: p for p in parameters},
        groups=frozenset(".".join(names[:n]) for names in (p.path.split(".") for p in parameters) for n in range(1, len(names))),
    )


def _format_default(p: Parameter) -> str:
    if p.default is None:
        return ""
    if isinstance(p.default, bool):
        return "true" if p.default else "false"
    if isinstance(p.default, list):
        return "[" + ", ".join(str(v) for v in p.default) + "]"
    if p.default == "":
        return '""'
    return str(p.default)


def reference_rst() -> str:
    """The parameter reference as reStructuredText: one table per section, as the documentation shows it."""
    s = schema()
    lines: list[str] = []
    for section, title in {"": "Settings at the top of the file, outside any section", **s.sections}.items():
        members = [p for p in s.parameters if p.section == section]
        if not members:
            continue
        heading = f"{section.replace('_', ' ').capitalize()} (``{section}``)" if section else "Top level"
        lines += [heading, "-" * len(heading), "", title + ".", ""]
        lines += [".. list-table::", "   :header-rows: 1", "   :widths: 24 18 18 10 10 30", ""]
        lines += ["   * - Setting", "     - Argument", "     - Classic key", "     - Default", "     - Units", "     - Description"]
        for p in members:
            description = p.description
            if p.choices:
                description += ". One of " + ", ".join(f"``{c}``" for c in p.choices)
            if p.integrators:
                description += ". Used by " + ", ".join(p.integrators)
            lines += [
                f"   * - ``{p.path.removeprefix(section + '.')}``",
                f"     - ``{p.argument}``" if p.argument else "     -",
                f"     - ``{p.key}``",
                f"     - ``{_format_default(p)}``" if p.default is not None else "     -",
                f"     - ``{p.units}``" if p.units else "     -",
                f"     - {description}",
            ]
        lines.append("")
    lines += ["Other arguments", "---------------", ""]
    lines += ["Arguments of ``Simulation()`` and ``set_parameter()`` that are not parameter file keys.", ""]
    lines += [".. list-table::", "   :header-rows: 1", "   :widths: 20 20 60", ""]
    lines += ["   * - Argument", "     - Sets", "     - Description"]
    for a in s.arguments:
        lines += [f"   * - ``{a.argument}``", f"     - ``{a.sets}``" if a.sets else "     -", f"     - {a.description}"]
    lines.append("")
    return "\n".join(lines)
