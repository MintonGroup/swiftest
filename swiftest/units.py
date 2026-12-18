"""
Unit systems and the units of every unit-bearing quantity.

A simulation's unit system is three conversion factors to SI: ``MU2KG``, ``DU2M`` and ``TU2S`` (these are what the
Fortran engine reads). Unit names are parsed with :mod:`astropy.units`, so any astropy mass, distance or time unit can
define them. Every quantity that carries units declares them as an expression in the simulation's mass, distance and
time units, ``MU``, ``DU`` and ``TU``, such as ``"DU**3 / TU**2"`` for a G-mass. Angles are stored in degrees and are
dimensionless here.
"""

from __future__ import annotations

import ast
import difflib
import functools
from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from . import constants

if TYPE_CHECKING:
    import astropy.units as u

__all__ = [
    "DATA_UNITS",
    "DIMENSIONLESS_DATA",
    "PARAM_UNITS",
    "UnitSystem",
    "convert_dataset",
    "name_for_factor",
    "parse_unit",
]

# astropy is imported only when it is needed (a unit outside the table below, a Quantity, or a conversion), so that
# importing swiftest stays light and does not load astropy's C extensions (see constants.py).


def _astropy_units():
    import astropy.units

    return astropy.units


def _si(kind: str):
    au = _astropy_units()
    return {"mass": au.kg, "distance": au.m, "time": au.s}[kind]


# Swiftest's traditional spellings (case-insensitive): display name and factor to SI, from swiftest.constants, which match
# astropy's values
_STANDARD = {
    "mass": {
        "MSUN": ("MSun", constants.MSun),
        "MEARTH": ("MEarth", constants.MEarth),
        "KG": ("kg", 1.0),
        "G": ("g", 1e-3),
        "GM": ("g", 1e-3),
    },
    "distance": {
        "AU": ("AU", constants.AU2M),
        "REARTH": ("REarth", constants.REarth),
        "KM": ("km", 1000.0),
        "M": ("m", 1.0),
        "CM": ("cm", 1e-2),
    },
    "time": {
        **dict.fromkeys(["Y", "YR", "YEAR", "YEARS"], ("y", constants.YR2S)),
        **dict.fromkeys(["D", "DAY", "DAYS", "JD"], ("d", constants.JD2S)),
        **dict.fromkeys(["S", "SEC", "SECOND", "SECONDS"], ("s", 1.0)),
    },
}


def parse_unit(kind: str, value: str | u.UnitBase | u.Quantity) -> tuple[str, float]:
    """
    Return the display name and SI conversion factor of a mass, distance or time unit.

    Parameters
    ----------
    kind : {"mass", "distance", "time"}
        Which unit.
    value : str, astropy unit or astropy Quantity
        The unit: one of Swiftest's traditional names (``"MSun"``, ``"MEarth"``, ``"AU"``, ``"REarth"``, ``"km"``,
        ``"YR"``, ``"JD"``...), case-insensitive; any other name astropy understands (``"Mjup"``, ``"pc"``,
        ``"Myr"``...); an astropy unit such as ``u.km``; or a Quantity such as ``1000 * u.km``, which defines a unit of
        that size.

    Returns
    -------
    tuple of (str, float)
        The display name and the factor that converts the unit to SI.

    Raises
    ------
    ValueError
        If the unit is not recognized, or is not a unit of ``kind``.
    """
    table = _STANDARD[kind]
    if isinstance(value, str) and value.strip().upper() in table:
        name, factor = table[value.strip().upper()]
        return name, float(factor)
    au = _astropy_units()
    if isinstance(value, (au.Quantity, au.UnitBase)):
        unit, name = value, value.to_string()
    else:
        text = str(value).strip()
        try:
            unit = au.Unit(text)
        except ValueError:
            close = difflib.get_close_matches(text.upper(), list(table), n=1)
            hint = f" Did you mean {table[close[0]][0]!r}?" if close else ""
            raise ValueError(
                f"{value!r} is not a recognized {kind} unit.{hint} Use an astropy unit name (such as "
                f"{', '.join(repr(n) for n in _examples(kind))}), or give the conversion factor to SI instead."
            ) from None
        name = text
    try:
        factor = (unit if isinstance(unit, au.Quantity) else 1.0 * unit).to_value(_si(kind))
    except au.UnitConversionError:
        raise ValueError(f"{value!r} is not a {kind} unit") from None
    if not np.isfinite(factor) or factor <= 0:
        raise ValueError(f"{value!r} is not a positive {kind} unit")
    return name, float(factor)


def name_for_factor(kind: str, factor: float) -> str | None:
    """
    Return the display name of the standard unit whose SI factor is exactly ``factor``, or None.

    Used to name a unit known only by its conversion factor, as when a simulation is read from its parameter file.
    """
    for name, value in _STANDARD[kind].values():
        if float(value) == float(factor):
            return name
    return None


def _examples(kind: str) -> list[str]:
    return {"mass": ["Msun", "Mearth", "kg"], "distance": ["au", "km", "m"], "time": ["yr", "day", "s"]}[kind]


@dataclass(frozen=True)
class UnitSystem:
    """Conversion factors from a simulation's mass, distance and time units to kg, m and s."""

    MU2KG: Any
    DU2M: Any
    TU2S: Any

    def factor_to(self, expression: str, other: UnitSystem) -> float:
        """Multiply a value with units ``expression`` in this system by this to express it in ``other``."""
        m, length, t = _exponents(expression)
        return float(
            (float(self.MU2KG) / float(other.MU2KG)) ** m
            * (float(self.DU2M) / float(other.DU2M)) ** length
            * (float(self.TU2S) / float(other.TU2S)) ** t
        )


@functools.cache
def _exponents(expression: str) -> tuple[float, float, float]:
    """
    Exponents of (MU, DU, TU) in a unit expression such as ``"DU**3 / TU**2"`` or ``"MU / TU**(5/2)"``.

    Only products, quotients and numeric powers of ``MU``, ``DU`` and ``TU`` (and the number 1) are allowed.
    """
    base = {"MU": (1.0, 0.0, 0.0), "DU": (0.0, 1.0, 0.0), "TU": (0.0, 0.0, 1.0)}

    def number(node: ast.AST) -> float:
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            return number(node.left) / number(node.right)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -number(node.operand)
        raise ValueError(f"Unsupported exponent in unit expression {expression!r}")

    def walk(node: ast.AST) -> tuple[float, float, float]:
        if isinstance(node, ast.Name) and node.id in base:
            return base[node.id]
        if isinstance(node, ast.Constant) and node.value == 1:
            return (0.0, 0.0, 0.0)
        if isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.Pow):
                p = number(node.right)
                return tuple(p * e for e in walk(node.left))  # type: ignore[return-value]
            left, right = walk(node.left), walk(node.right)
            if isinstance(node.op, ast.Mult):
                return tuple(x + y for x, y in zip(left, right, strict=True))  # type: ignore[return-value]
            if isinstance(node.op, ast.Div):
                return tuple(x - y for x, y in zip(left, right, strict=True))  # type: ignore[return-value]
        raise ValueError(f"Unsupported unit expression {expression!r}")

    return walk(ast.parse(expression, mode="eval").body)


# Units of the body variables of a Simulation dataset
DATA_UNITS: Mapping[str, str] = {
    "time": "TU",
    "a": "DU",
    "q": "DU",
    "rh": "DU",
    "vh": "DU / TU",
    "rb": "DU",
    "vb": "DU / TU",
    "Gmass": "DU**3 / TU**2",
    "mass": "MU",
    "radius": "DU",
    "density": "MU / DU**3",
    "rhill": "DU",
    "rot": "1 / TU",
    "j2rp2": "DU**2",
    "j4rp4": "DU**4",
    "gamma": "MU / TU**(5/2)",
    "tidal_time_lag": "TU",
    "luminosity": "MU * DU**2 / TU**3",
}

# Body variables without units: angles (degrees), ratios, counts, identifiers and normalized coefficients
DIMENSIONLESS_DATA: frozenset[str] = frozenset(
    {
        "e",
        "inc",
        "capom",
        "omega",
        "capm",
        "varpi",
        "lam",
        "f",
        "cape",
        "capf",
        "rotphase",
        "Ip",
        "c_lm",
        "albedo",
        "emissivity",
        "rot_k",
        "k2",
        "Q",
        "id",
        "name",
        "particle_type",
        "status",
        "origin_type",
        "ntp",
        "npl",
        "nplm",
        "space",
    }
)

# Units of the unit-bearing entries of the parameter dictionary
PARAM_UNITS: Mapping[str, str] = {
    "T0": "TU",
    "TSTART": "TU",
    "TSTOP": "TU",
    "DT": "TU",
    "CHK_RMIN": "DU",
    "CHK_RMAX": "DU",
    "CHK_EJECT": "DU",
    "CHK_QMIN": "DU",
    "GMTINY": "DU**3 / TU**2",
    "MIN_GMFRAG": "DU**3 / TU**2",
    "NFRAG_REF_GMASS": "DU**3 / TU**2",
}


def convert_dataset(ds, old: UnitSystem, new: UnitSystem):
    """
    Return a copy of a Simulation dataset with every quantity converted from the unit system ``old`` to ``new``.

    Parameters
    ----------
    ds : xarray.Dataset
        A Simulation ``data`` or ``init_cond`` dataset.
    old, new : UnitSystem
        The unit systems to convert from and to.

    Returns
    -------
    xarray.Dataset
        The converted copy. ``ds`` is not changed.

    Raises
    ------
    ValueError
        If a variable's units are unknown (it is in neither :data:`DATA_UNITS` nor :data:`DIMENSIONLESS_DATA`), so
        nothing is converted rather than leaving that variable in the old units.
    """
    names = list(ds.data_vars) + list(ds.coords)
    unknown = sorted(n for n in names if n not in DATA_UNITS and n not in DIMENSIONLESS_DATA)
    if unknown:
        raise ValueError(f"Cannot convert units: the units of {', '.join(unknown)} are not known to Swiftest")
    out = ds.copy()
    for name in names:
        expression = DATA_UNITS.get(name)
        if expression is None:
            continue
        factor = old.factor_to(expression, new)
        if factor == 1.0:
            continue
        converted = (ds[name] * factor).astype(ds[name].dtype)
        if name in ds.coords:
            out = out.assign_coords({name: converted})
        else:
            out[name] = converted
    return out
