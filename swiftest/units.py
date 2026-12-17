"""
Unit systems and the units of every unit-bearing quantity, built on :mod:`astropy.units`.

A simulation's unit system is three conversion factors to SI: ``MU2KG``, ``DU2M`` and ``TU2S`` (these are what the
Fortran engine reads). On the Python side each is an astropy unit named ``MU``, ``DU`` and ``TU``, and every quantity
that carries units declares them as an expression in those three, such as ``"DU**3 / TU**2"`` for a G-mass. Converting
between two unit systems is then astropy's own conversion. Angles are stored in degrees and are dimensionless here.
"""

from __future__ import annotations

import difflib
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import astropy.units as u
import numpy as np

__all__ = [
    "DATA_UNITS",
    "DIMENSIONLESS_DATA",
    "PARAM_UNITS",
    "UnitSystem",
    "convert_dataset",
    "name_for_factor",
    "parse_unit",
]

_SI = {"mass": u.kg, "distance": u.m, "time": u.s}

# Spellings accepted before astropy was used, mapped to astropy names, and the display names they have always had
_ALIASES = {
    "MSUN": ("Msun", "MSun"),
    "MEARTH": ("Mearth", "MEarth"),
    "KG": ("kg", "kg"),
    "G": ("g", "g"),
    "GM": ("g", "g"),
    "AU": ("au", "AU"),
    "REARTH": ("Rearth", "REarth"),
    "KM": ("km", "km"),
    "M": ("m", "m"),
    "CM": ("cm", "cm"),
    "Y": ("yr", "y"),
    "YR": ("yr", "y"),
    "YEAR": ("yr", "y"),
    "YEARS": ("yr", "y"),
    "D": ("day", "d"),
    "DAY": ("day", "d"),
    "DAYS": ("day", "d"),
    "JD": ("day", "d"),
    "S": ("s", "s"),
    "SEC": ("s", "s"),
    "SECOND": ("s", "s"),
    "SECONDS": ("s", "s"),
}


def parse_unit(kind: str, value: str | u.UnitBase | u.Quantity) -> tuple[str, np.longdouble]:
    """
    Return the display name and SI conversion factor of a mass, distance or time unit.

    Parameters
    ----------
    kind : {"mass", "distance", "time"}
        Which unit.
    value : str, astropy unit or astropy Quantity
        The unit: a name astropy understands (``"Msun"``, ``"au"``, ``"day"``, ``"Mjup"``, ``"Myr"``...) or one of
        Swiftest's traditional spellings (``"MEarth"``, ``"YR"``, ``"JD"``...), case-insensitive for the latter; an
        astropy unit such as ``u.km``; or a Quantity such as ``1000 * u.km``, which defines a unit of that size.

    Returns
    -------
    tuple of (str, numpy.longdouble)
        The display name and the factor that converts the unit to SI.

    Raises
    ------
    ValueError
        If the unit is not recognized, or is not a unit of ``kind``.
    """
    si = _SI[kind]
    if isinstance(value, (u.Quantity, u.UnitBase)):
        unit, name = value, value.to_string()
    else:
        text = str(value).strip()
        astropy_name, name = _ALIASES.get(text.upper(), (text, text))
        try:
            unit = u.Unit(astropy_name)
        except ValueError:
            close = difflib.get_close_matches(text.upper(), list(_ALIASES), n=1)
            hint = f" Did you mean {_ALIASES[close[0]][1]!r}?" if close else ""
            raise ValueError(
                f"{value!r} is not a recognized {kind} unit.{hint} Use an astropy unit name (such as "
                f"{', '.join(repr(n) for n in _examples(kind))}), or give the conversion factor to SI instead."
            ) from None
    try:
        factor = (unit if isinstance(unit, u.Quantity) else 1.0 * unit).to_value(si)
    except u.UnitConversionError:
        raise ValueError(f"{value!r} is not a {kind} unit") from None
    if not np.isfinite(factor) or factor <= 0:
        raise ValueError(f"{value!r} is not a positive {kind} unit")
    return name, np.longdouble(factor)


def name_for_factor(kind: str, factor: float) -> str | None:
    """
    Return the display name of the standard unit whose SI factor is exactly ``factor``, or None.

    Used to name a unit known only by its conversion factor, as when a simulation is read from its parameter file.
    """
    for astropy_name, display in dict(_ALIASES.values()).items():
        unit = u.Unit(astropy_name)
        if unit.physical_type == _SI[kind].physical_type and np.longdouble((1.0 * unit).to_value(_SI[kind])) == np.longdouble(
            factor
        ):
            return display
    return None


def _examples(kind: str) -> list[str]:
    return {"mass": ["Msun", "Mearth", "kg"], "distance": ["au", "km", "m"], "time": ["yr", "day", "s"]}[kind]


@dataclass(frozen=True)
class UnitSystem:
    """Conversion factors from a simulation's mass, distance and time units to kg, m and s."""

    MU2KG: Any
    DU2M: Any
    TU2S: Any

    def base_units(self) -> list[u.UnitBase]:
        """The astropy units ``MU``, ``DU`` and ``TU`` of this system."""
        return [
            u.def_unit("MU", float(self.MU2KG) * u.kg),
            u.def_unit("DU", float(self.DU2M) * u.m),
            u.def_unit("TU", float(self.TU2S) * u.s),
        ]

    def unit(self, expression: str) -> u.UnitBase:
        """The astropy unit of ``expression`` (in ``MU``, ``DU`` and ``TU``) in this system."""
        with u.add_enabled_units(self.base_units()):
            return u.Unit(expression).decompose(bases=[u.kg, u.m, u.s])

    def factor_to(self, expression: str, other: UnitSystem) -> float:
        """Multiply a value with units ``expression`` in this system by this to express it in ``other``."""
        return float(self.unit(expression).to(other.unit(expression)))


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
    "rhill": "DU",
    "rot": "1 / TU",
    "j2rp2": "DU**2",
    "j4rp4": "DU**4",
    "gamma": "MU / TU**(5/2)",
    "tidal_time_lag": "TU",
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
