"""Versioned Solar System physical parameters with offline lookup.

Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import date
from functools import cache
from importlib.resources import files
from math import sqrt
from types import MappingProxyType

import numpy as np

from .constants import AU2M, GC, JD2S, YR2S

# Earth's J2000 mean obliquity (IAU 2006: 84381.406 arcsec) and mean orbital eccentricity, rounded. They fix the modern
# orbit that the observed luni-solar precession rate refers to.
_EARTH_OBLIQUITY_J2000_DEG = 23.4393
_EARTH_ECCENTRICITY_J2000 = 0.01671


J2000_JD = 2451545.0
"""Julian date (TDB) of the J2000.0 epoch, 2000 January 1 12:00 TDB."""


def epoch_jd_tdb(epoch: str) -> float:
    """
    The TDB Julian date of an ephemeris epoch: an ISO date (``YYYY-MM-DD``, at 00:00) or date and time
    (``YYYY-MM-DDTHH:MM:SS.ffffff``), in TDB.
    """
    if len(epoch) == 10:
        return date.fromisoformat(epoch).toordinal() + 1721424.5
    from astropy.time import Time

    return float(Time(epoch, scale="tdb").jd)


@dataclass(frozen=True)
class PhysicalProperties:
    """A catalog entry in SI units, with citations keyed by property.

    ``j2`` and ``j4`` are unnormalized and use ``gravity_radius``. The
    dimensionless ``polar_moment`` uses ``moment_radius`` when provided
    and otherwise uses ``equatorial_radius``. Missing measurements are ``None``.
    """

    id: str
    name: str
    catalog_version: int
    sources: Mapping[str, Mapping[str, str]]
    gm: float | None = None
    gm_sigma: float | None = None
    mean_radius: float | None = None
    equatorial_radius: float | None = None
    gravity_radius: float | None = None
    j2: float | None = None
    j4: float | None = None
    polar_moment: float | None = None
    moment_radius: float | None = None
    dynamical_ellipticity: float | None = None
    prime_meridian: tuple[float, ...] = ()
    pole_ra: tuple[float, ...] = ()
    pole_dec: tuple[float, ...] = ()
    nutation_angles: tuple[tuple[float, ...], ...] = ()
    nutation_ra: tuple[float, ...] = ()
    nutation_dec: tuple[float, ...] = ()
    nutation_pm: tuple[float, ...] = ()
    rotation_period: float | None = None
    designation: str | None = None
    primary_id: str | None = None
    gm_is_system: bool = False
    satellite_orbits: tuple[tuple[int, float, float], ...] = ()
    precession_rate_j2000: float | None = None

    @property
    def mass(self) -> float | None:
        """Gravitational mass in kg."""
        return self.gm / float(GC) if self.gm is not None else None

    def rotation_vector(self, epoch: str) -> np.ndarray:
        """Mean spin in deg/s in the J2000 ecliptic frame at an epoch (an ISO date, or date and time, in TDB)."""
        period = self.rotation_period
        if period is None or not self.pole_ra or not self.pole_dec:
            return np.zeros(3)
        centuries = (epoch_jd_tdb(epoch) - J2000_JD) / 36525.0
        ra = np.polynomial.polynomial.polyval(centuries, self.pole_ra)
        dec = np.polynomial.polynomial.polyval(centuries, self.pole_dec)
        if self.nutation_angles:
            angles = np.radians(np.polynomial.polynomial.polyval(centuries, np.asarray(self.nutation_angles).T))
            if self.nutation_ra:
                ra += np.dot(self.nutation_ra, np.sin(angles[: len(self.nutation_ra)]))
            if self.nutation_dec:
                dec += np.dot(self.nutation_dec, np.cos(angles[: len(self.nutation_dec)]))
        ra, dec = np.radians([ra, dec])
        eps = np.radians(23.439291111)
        x, y, z = np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)
        sense = np.sign(self.prime_meridian[1]) if len(self.prime_meridian) > 1 else 1.0
        return sense * (360 / period) * np.array([x, y * np.cos(eps) + z * np.sin(eps), z * np.cos(eps) - y * np.sin(eps)])

    def _primary_mass_fraction(self) -> float:
        if self.primary_id is None:
            return 1.0
        primary_gm = _catalog()[self.primary_id].gm
        if self.gm is None or primary_gm is None:
            raise ValueError(f"Missing primary or system GM for {self.name}")
        return primary_gm / self.gm

    def zonal_moments(self) -> tuple[float | None, float | None]:
        """Return J2 R² and J4 R⁴ in SI, referenced to this entry's GM."""
        if self.gravity_radius is None:
            return None, None
        # The zonal moment GM J_l R^l belongs to the primary's figure.
        scale = self._primary_mass_fraction()
        j2r2 = None if self.j2 is None else scale * self.j2 * self.gravity_radius**2
        j4r4 = None if self.j4 is None else scale * self.j4 * self.gravity_radius**4
        return j2r2, j4r4

    def spherical_harmonics(self, radius: float | None = None) -> np.ndarray | None:
        """Return equivalent 4π-normalized SHTOOLS zonals at radius in metres."""
        j2r2, j4r4 = self.zonal_moments()
        if j2r2 is None and j4r4 is None:
            return None
        radius = self.mean_radius if radius is None else radius
        if radius is None or not np.isfinite(radius) or radius <= 0:
            raise ValueError("Spherical harmonics require a positive finite reference radius")
        clm = np.zeros((2, 5, 5))
        clm[0, 0, 0] = 1.0
        if j2r2 is not None:
            clm[0, 2, 0] = -j2r2 / (sqrt(5) * radius**2)
        if j4r4 is not None:
            clm[0, 4, 0] = -j4r4 / (3 * radius**4)
        return clm

    def principal_moments(self) -> np.ndarray:
        """Return axisymmetric moments in Swiftest's mass and mean-radius units.

        A uniform sphere provides the integration default when the polar
        moment is unavailable.
        """
        if self.primary_id is not None:
            primary = _catalog()[self.primary_id]
            return primary.principal_moments() * self._primary_mass_fraction()
        reference_radius = self.moment_radius or self.equatorial_radius
        if self.polar_moment is None or self.mean_radius is None or reference_radius is None:
            return np.full(3, 0.4)
        polar = self.polar_moment * (reference_radius / self.mean_radius) ** 2
        shape = self.dynamical_ellipticity
        if shape is None:
            shape = (self.j2 or 0.0) * (self.gravity_radius or reference_radius) ** 2 / (reference_radius**2 * self.polar_moment)
        return polar * np.array([1 - shape, 1 - shape, 1.0])

    def spin_precession_moments(self, rh: np.ndarray, vh: np.ndarray, central_gm: float | None, spin: np.ndarray) -> np.ndarray:
        """Moments for the secular spin equation with unresolved satellites.

        The physical polar moment is retained. The equatorial moments encode the
        effective dynamical ellipticity in the existing integrator input format.
        """
        ip = self.principal_moments()
        if not self.satellite_orbits and self.precession_rate_j2000 is None:
            return ip

        normal = np.cross(rh, vh)
        h = np.linalg.norm(normal)
        rate = np.deg2rad(np.linalg.norm(spin))
        gm = self.gm
        if h == 0 or rate == 0 or central_gm is None or gm is None:
            return ip
        cos_tilt = np.clip(np.dot(normal, np.deg2rad(spin)) / (h * rate), -1.0, 1.0)
        tilt = np.arccos(cos_tilt)
        semimajor_inverse = 2 / np.linalg.norm(rh) - np.dot(vh, vh) / (central_gm + gm)
        if semimajor_inverse <= 0:
            return ip

        if self.precession_rate_j2000 is not None:
            # Use the observed luni-solar rate at a fixed modern Earth orbit.
            gm_sun = _catalog()["10"].gm
            if gm_sun is None or self.rotation_period is None:
                return ip
            obliquity = np.deg2rad(_EARTH_OBLIQUITY_J2000_DEG)
            semiminor = AU2M * sqrt(1 - _EARTH_ECCENTRICITY_J2000**2)
            ellipticity = (
                np.deg2rad(self.precession_rate_j2000 / 3600)
                / YR2S
                * 2
                * (2 * np.pi / self.rotation_period)
                * semiminor**3
                / (3 * gm_sun * np.cos(obliquity))
            )
        else:
            # Average solar torque on the satellite orbits and include their
            # angular momentum in the precessing system (Ćuk et al. 2024, Eq. 17).
            if self.primary_id is None:
                return ip
            primary = _catalog()[self.primary_id]
            mean_radius = primary.mean_radius
            if mean_radius is None:
                return ip
            inertia = primary.principal_moments() * self._primary_mass_fraction()
            polar = inertia[2]
            quadrupole = polar - inertia[:2].mean()
            angular_momentum = polar
            semiminor = h / sqrt((central_gm + gm) * semimajor_inverse)
            laplace_radius5 = 2 * quadrupole * gm / central_gm * mean_radius**2 * semiminor**3

            for moon_id, axis, inclination in self.satellite_orbits:
                moon = _catalog()[str(moon_id)]
                if moon.gm is None:
                    continue
                mass_ratio = moon.gm / gm
                orbit_moment = mass_ratio * (1 - mass_ratio) * (axis / mean_radius) ** 2
                if inclination:
                    # Triton's pole circulates around Neptune's nearly
                    # equatorial Laplace pole. Average the inclined ring.
                    c = np.cos(np.deg2rad(inclination))
                    torque_factor = (3 * c**2 - 1) / 2
                    momentum_factor = c
                elif laplace_radius5:
                    # Circular equilibrium Laplace plane. The equivalent
                    # ratios below remain finite at 0, 90, and 180 degrees.
                    k = laplace_radius5 / axis**5
                    d = np.hypot(k + np.cos(2 * tilt), np.sin(2 * tilt))
                    torque_factor = k / d if d else 0.0
                    plane_tilt = 0.5 * np.arctan2(k * np.sin(2 * tilt), 1 + k * np.cos(2 * tilt))
                    if tilt > np.pi / 2:
                        plane_tilt += np.pi
                    momentum_factor = np.sin(plane_tilt) / np.sin(tilt) if abs(np.sin(tilt)) > 1e-8 else torque_factor
                else:
                    # The doubly synchronous Pluto–Charon binary has a
                    # common pole. Its orbital angular momentum dominates.
                    torque_factor = momentum_factor = 1.0
                quadrupole += 0.5 * orbit_moment * torque_factor
                angular_momentum += orbit_moment * sqrt(gm / axis**3) / rate * momentum_factor
            ellipticity = quadrupole / angular_momentum

        return ip[2] * np.array([1 - ellipticity, 1 - ellipticity, 1.0])


@cache
def _catalog() -> Mapping[str, PhysicalProperties]:
    """The catalogue by identifier and lower-case name. Read-only, since the one cached copy is shared."""
    data = json.loads(files("swiftest").joinpath("solar_system_properties.json").read_text(encoding="utf-8"))
    result = {}
    for number, row in data["bodies"].items():
        row = dict(row)
        if "primary_id" in row:
            primary = data["bodies"][row["primary_id"]]
            row = {**primary, **row, "sources": {**primary["sources"], **row["sources"]}}
            # A primary's formal GM uncertainty does not describe the system.
            row.pop("gm_sigma", None)
            row["sources"].pop("gm_sigma", None)
            row["gm_is_system"] = True
        prime_meridian = row.get("prime_meridian")
        if "rotation_period" not in row and prime_meridian and len(prime_meridian) > 1 and prime_meridian[1]:
            row["rotation_period"] = 360 * JD2S / abs(prime_meridian[1])
            row["sources"] = {**row["sources"], "rotation_period": row["sources"]["prime_meridian"]}
        for key, value in row.items():
            if isinstance(value, list):
                row[key] = tuple(tuple(x) if isinstance(x, list) else x for x in value)
        row["sources"] = MappingProxyType({k: MappingProxyType(data["sources"][v]) for k, v in row["sources"].items()})
        entry = PhysicalProperties(id=number, catalog_version=data["version"], **row)
        result[number] = entry
        # A name shared by two bodies, such as Jupiter's moon Europa and the asteroid (52) Europa, belongs to the one
        # listed first; the asteroid is found by its number, as "(52)" or "52 Europa".
        result.setdefault(entry.name.casefold(), entry)
        if entry.gm_is_system:
            result[entry.name.casefold().replace(" system barycenter", " barycenter")] = entry
        if entry.designation is not None:
            result[f"({entry.designation})"] = entry
            result[f"{entry.designation} {entry.name.casefold()}"] = entry
            result[f"small body {entry.name.casefold()}"] = entry
    return MappingProxyType(result)


def get_physical_properties(body: str | int, *, small_body: bool = False) -> PhysicalProperties | None:
    """
    Look up a physical body by name, Horizons/NAIF identifier, or parenthesized asteroid number.

    Parameters
    ----------
    body : str or int
        The name, identifier, ``"(number)"`` or ``"number name"`` of the body.
    small_body : bool, default False
        Look a name up among the numbered small bodies, as Horizons does for ``id_type="smallbody"``. A name shared with
        a planet or moon, such as Europa, otherwise means the planet or moon. A number means the numbered small body.
    """
    key = str(body).strip().casefold()
    if small_body:
        return _catalog().get(f"({key})" if key.isdigit() else f"small body {key}")
    return _catalog().get(key)


@dataclass(frozen=True)
class CatalogueState:
    """A body's state from the catalogue, relative to the solar system barycenter in the J2000 ecliptic frame, in SI."""

    epoch: str
    """ISO date of the state, at 00:00 TDB"""
    rb: np.ndarray
    """Position in m"""
    vb: np.ndarray
    """Velocity in m/s"""


@cache
def _states() -> Mapping[str, CatalogueState]:
    data = json.loads(files("swiftest").joinpath("solar_system_properties.json").read_text(encoding="utf-8"))
    table = data.get("states")
    if not table:
        return MappingProxyType({})
    result = {}
    for number, row in table["bodies"].items():
        rb = np.array(row["rb"], dtype=np.float64)
        vb = np.array(row["vb"], dtype=np.float64)
        rb.flags.writeable = False  # the one cached copy is shared
        vb.flags.writeable = False
        result[number] = CatalogueState(epoch=table["epoch"], rb=rb, vb=vb)
    return MappingProxyType(result)


def get_catalogue_state(body: str | int, epoch: str) -> CatalogueState | None:
    """
    The catalogue's barycentric state of a body at ``epoch``, or None when the catalogue has no state for that body at
    that epoch. The catalogue holds states at one epoch, MBCL.
    """
    entry = get_physical_properties(body)
    if entry is None:
        return None
    state = _states().get(entry.id)
    return state if state is not None and state.epoch == epoch else None
