"""
Unit systems and the units of every unit-bearing quantity.

A simulation's unit system is three conversion factors to SI: ``MU2KG``, ``DU2M`` and ``TU2S`` (these are what the
Fortran engine reads). Unit names are parsed with :mod:`astropy.units`, so any astropy mass, distance or time unit can
define them. Every quantity that carries units declares them as an expression in the simulation's mass, distance and
time units, ``MU``, ``DU`` and ``TU``, such as ``"DU**3 / TU**2"`` for a G-mass. Angles are stored in degrees and are
dimensionless here.

The units of every quantity are kept in one set of tables, which the whole package converts through: the run parameters
(:data:`PARAM_UNITS`), the variables of the datasets (:data:`DATA_UNITS` and :data:`DIMENSIONLESS_DATA`), and the
arguments of :meth:`~swiftest.Simulation.add_body` (:data:`BODY_ARGUMENT_UNITS`). The core's entries come from the
parameter schema and the tables below; an extension adds its own with :func:`register_units` (which
:meth:`swiftest.extensions.Extension.register` calls for it), so that its settings and body columns take astropy
Quantities, are converted when the unit system changes, and carry their units in the output, as the core's do.
"""

from __future__ import annotations

import ast
import difflib
import functools
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from . import _params, constants

if TYPE_CHECKING:
    import astropy.units as u

__all__ = [
    "BODY_ARGUMENT_UNITS",
    "DATA_UNITS",
    "DIMENSIONLESS_DATA",
    "PARAM_UNITS",
    "UnitSystem",
    "convert_dataset",
    "from_quantity",
    "name_for_factor",
    "parse_unit",
    "register_units",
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


# A simulation with no physical units, as Swift and Swifter runs are: their masses are G*M, in G = 1 units of whatever
# distance and time the run used. It is stored with unit factors that make G = 1 (kg/G, m, s), so the solver needs no
# special case, and marked by those factors.
SCALE_FREE_NAME = "scaled"
SCALE_FREE = UnitSystem(MU2KG=1.0 / float(constants.GC), DU2M=1.0, TU2S=1.0)


def is_scale_free(MU2KG: Any, DU2M: Any, TU2S: Any) -> bool:
    """True for the unit factors of a scale-free simulation (:data:`SCALE_FREE`)."""
    if MU2KG is None or DU2M is None or TU2S is None:
        return False
    return float(DU2M) == 1.0 and float(TU2S) == 1.0 and abs(float(MU2KG) * float(constants.GC) - 1.0) < 1e-12


def suggest_units(gm_cb: float) -> str | None:
    """
    The name of a common unit system in which a central body's G*M is near the Sun's (MSun-AU-y, MSun-AU-d, SI, CGS),
    or None. Only a suggestion to put to the user: a G*M near the Sun's says nothing for certain about the units.
    """
    candidates = [
        ("MSun-AU-y", float(constants.AU2M), float(constants.YR2S)),
        ("MSun-AU-d", float(constants.AU2M), float(constants.JD2S)),
        ("SI", 1.0, 1.0),
        ("CGS", 1.0e-2, 1.0),
    ]
    if gm_cb > 0.0:
        for label, du2m, tu2s in candidates:
            gm_sun = float(constants.GMSun) * tu2s**2 / du2m**3
            if abs(gm_cb - gm_sun) / gm_sun < 0.25:
                return label
    return None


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


# Units of the body variables of a Simulation dataset. Extensions add theirs with register_units.
DATA_UNITS: dict[str, str] = {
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
    "tau_a": "TU",
    "rhill": "DU",
    "rot": "1 / TU",
    "j2rp2": "DU**2",
    "j4rp4": "DU**4",
    "gamma": "MU / TU**(5/2)",
    "heat_capacity": "DU**2 / TU**2",
    "tidal_time_lag": "TU",
    "byorp_accel": "DU / TU**2",
    "luminosity": "MU * DU**2 / TU**3",
    "gr_pseudo_vh": "DU / TU",
    # Where and when a body was made or discarded
    "origin_rh": "DU",
    "origin_vh": "DU / TU",
    "origin_time": "TU",
    "discard_rh": "DU",
    "discard_vh": "DU / TU",
    "discard_time": "TU",
    # Conservation diagnostics of the output
    **dict.fromkeys(
        [
            "KE_orbit",
            "KE_rot",
            "PE",
            "PE_external_perturbers",
            "dE_numerical",
            "dE_modeled",
            "BE",
            "TE",
            "E_collisions",
            "E_untracked",
            "E_spin_precession",
        ],
        "MU * DU**2 / TU**2",
    ),
    **dict.fromkeys(["L_orbit", "L_rot", "L_escape", "L_spin_precession"], "MU * DU**2 / TU"),
    **dict.fromkeys(["GMescape", "GMbodies", "GM_spin_precession"], "DU**3 / TU**2"),
}

# Body variables without units: angles (degrees), ratios, counts, identifiers and normalized coefficients. Extensions
# add theirs with register_units.
DIMENSIONLESS_DATA: set[str] = set(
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
        "attitude",
        "quaternion",
        "c_lm",
        "albedo",
        "emissivity",
        "rot_k",
        "k2",
        "Q",
        "id",
        "parent_id",
        "origin_collision_id",
        "discard_collision_id",
        "discard_body_id",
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

# Units of the body arguments of add_body and modify_body that an astropy Quantity can be given for. Angles are in
# degrees, and so is the angle in a rotation rate. Extensions add their body columns with register_units.
BODY_ARGUMENT_UNITS: dict[str, str] = {
    **{name: expression for name, expression in DATA_UNITS.items() if name not in ("time", "q", "rb", "vb")},
    **dict.fromkeys(["inc", "capom", "omega", "capm", "f", "rotphase", "obliquity", "precession_angle"], "deg"),
    "rot": "deg / TU",
    "rotation_period": "TU",
    "surface_flux": "MU / TU**3",
    "semi_axes": "DU",
}


def is_quantity(value: Any) -> bool:
    """True for an astropy Quantity, or a list or tuple of them, without importing astropy."""
    if isinstance(value, (list, tuple)):
        return any(is_quantity(item) for item in value)
    return type(value).__module__.startswith("astropy") and hasattr(value, "unit") and hasattr(value, "to_value")


def from_quantity(value: Any, expression: str, system: UnitSystem, name: str = "value") -> Any:
    """
    The number(s) of ``value`` in a simulation's units, when it is an astropy Quantity; anything else unchanged.

    Parameters
    ----------
    value : Any
        A Quantity (or a list of them), or a plain value, which is returned as it is.
    expression : str
        The units of the quantity in the simulation, as in :data:`DATA_UNITS` (``"DU / TU"``); ``deg`` marks an angle.
        Where it is a G*mass (``"DU**3 / TU**2"``), a mass may be given instead and is multiplied by G.
    system : UnitSystem
        The simulation's units.
    name : str
        What the value is, for the error message.

    Raises
    ------
    ValueError
        If the Quantity's units are not those of the quantity (a distance given in seconds).
    """
    if not is_quantity(value):
        return value
    au = _astropy_units()
    quantity = au.Quantity(value)
    m, length, t = _exponents(expression.replace("deg", "1"))
    target = au.kg**m * au.m**length * au.s**t
    if "deg" in expression:
        target = target * au.deg
    # Thermal inertia and heat capacity are stored without their kelvin (the force needs only temperature differences),
    # but are usually quoted in J m^-2 K^-1 s^-1/2 and J kg^-1 K^-1
    if name in ("gamma", "heat_capacity") and quantity.unit.is_equivalent(target / au.K):
        quantity = quantity * au.K
    # A mass stands for its G*mass wherever a G*mass is asked for (gmtiny, Gmass): the two cannot be mistaken
    if (m, length, t) == (0.0, 3.0, -2.0) and quantity.unit.is_equivalent(au.kg):
        quantity = quantity * (constants.GC * au.m**3 / au.kg / au.s**2)
    try:
        si = quantity.to_value(target)
    except au.UnitConversionError as exc:
        kind = target.physical_type
        expected = f"{kind} ({target})" if str(kind) != "unknown" else str(target)
        raise ValueError(f"{name} is given in {quantity.unit}, which is not a unit of {expected}") from exc
    return si / (float(system.MU2KG) ** m * float(system.DU2M) ** length * float(system.TU2S) ** t)


def annotate(ds, system: UnitSystem, names: tuple[str, str, str]):
    """
    Record a simulation's unit system on a dataset, in place: its factors and names in ``ds.attrs``, and the units of
    each variable with units in its ``units`` attribute (``"AU / y"``). :meth:`~swiftest.data.SwiftestDatasetAccessor.to_units`
    reads them.
    """
    ds.attrs.update(
        {"MU2KG": float(system.MU2KG), "DU2M": float(system.DU2M), "TU2S": float(system.TU2S)}
        | {"MU_name": names[0], "DU_name": names[1], "TU_name": names[2]}
    )
    for name in list(ds.data_vars) + list(ds.coords):
        expression = DATA_UNITS.get(name)
        if expression is not None:
            ds.variables[name].attrs["units"] = expression.replace("MU", names[0]).replace("DU", names[1]).replace("TU", names[2])
    return ds


def system_of(ds) -> UnitSystem:
    """The unit system :func:`annotate` recorded on a dataset; ValueError if there is none."""
    try:
        return UnitSystem(MU2KG=ds.attrs["MU2KG"], DU2M=ds.attrs["DU2M"], TU2S=ds.attrs["TU2S"])
    except KeyError:
        raise ValueError(
            "This dataset does not record its units (MU2KG, DU2M and TU2S in its attrs), as the datasets a Simulation hands out do"
        ) from None


# Units of the unit-bearing entries of the parameter dictionary: the dimensional parameters of the parameter schema
# (swiftest/parameters.yaml), and those of the extensions, which they add with register_units
PARAM_UNITS: dict[str, str] = _params.schema().units()


def _check_expression(expression: str, name: str) -> None:
    """Raise ValueError if ``expression`` is not a unit expression in MU, DU, TU (and deg) that this module can read."""
    try:
        _exponents(expression.replace("deg", "1"))
    except (SyntaxError, ValueError) as exc:
        raise ValueError(f"The units {expression!r} of {name} are not an expression in MU, DU and TU") from exc


def _add_entries(table: dict[str, str], entries: Mapping[str, str], what: str, owner: str) -> None:
    for name, expression in entries.items():
        _check_expression(expression, name)
        held = table.get(name)
        if held is not None and held != expression:
            raise ValueError(f"{owner} declares the {what} {name} in {expression!r}, but it is already in {held!r}")
    table.update(entries)


def register_units(
    *,
    parameters: Mapping[str, str] | None = None,
    data: Mapping[str, str] | None = None,
    dimensionless: Iterable[str] = (),
    owner: str = "An extension",
) -> None:
    """
    Add quantities to the unit tables, so that they are converted like the core's: astropy Quantities given for them
    are converted to the simulation's units, they are converted when the unit system changes, and dataset variables
    carry their units in the output and are converted by :func:`convert_dataset`.

    :meth:`swiftest.extensions.Extension.register` calls this for an extension's settings and body columns. Registering
    a quantity again with the same units does nothing.

    Parameters
    ----------
    parameters : Mapping[str, str], optional
        Parameter-file keys and their units (``{"RINGMOONS_R_OUTER": "DU"}``).
    data : Mapping[str, str], optional
        Dataset variables, which are also arguments of add_body and modify_body, and their units
        (``{"radius_ps": "DU"}``).
    dimensionless : Iterable[str], optional
        Dataset variables without units.
    owner : str, optional
        Who declares them, for the error message.

    Raises
    ------
    ValueError
        If a units expression cannot be read, a quantity is already registered with other units, or a variable is
        declared both with units and without.
    """
    parameters = dict(parameters or {})
    data = dict(data or {})
    dimensionless = set(dimensionless)
    both = sorted((set(data) | set(DATA_UNITS)) & dimensionless) + sorted(set(data) & DIMENSIONLESS_DATA)
    if both:
        raise ValueError(f"{owner} declares {', '.join(both)} both with units and without")
    _add_entries(PARAM_UNITS, parameters, "parameter", owner)
    _add_entries(DATA_UNITS, data, "variable", owner)
    BODY_ARGUMENT_UNITS.update(data)
    DIMENSIONLESS_DATA.update(dimensionless)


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
