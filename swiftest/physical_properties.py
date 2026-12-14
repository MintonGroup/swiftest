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

from .constants import GC, JD2S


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

    @property
    def mass(self) -> float | None:
        """Gravitational mass in kg."""
        return self.gm / float(GC) if self.gm is not None else None

    def rotation_vector(self, epoch: str) -> np.ndarray:
        """Mean spin in deg/s in the J2000 ecliptic frame for an ISO date."""
        period = self.rotation_period
        if period is None or not self.pole_ra or not self.pole_dec:
            return np.zeros(3)
        centuries = ((date.fromisoformat(epoch) - date(2000, 1, 1)).days - 0.5) / 36525.0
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

    def zonal_moments(self) -> tuple[float | None, float | None]:
        """Return J2 R² and J4 R⁴ in SI, referenced to this entry's GM."""
        if self.gravity_radius is None:
            return None, None
        scale = 1.0
        if self.primary_id is not None:
            # The zonal moment GM J_l R^l belongs to the primary's figure.
            scale = get_physical_properties(self.primary_id).gm / self.gm
        return tuple(None if j is None else scale * j * self.gravity_radius**degree for j, degree in ((self.j2, 2), (self.j4, 4)))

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
        if self.polar_moment is None:
            return np.full(3, 0.4)
        reference_radius = self.moment_radius or self.equatorial_radius
        polar = self.polar_moment * (reference_radius / self.mean_radius) ** 2
        shape = self.dynamical_ellipticity
        if shape is None:
            shape = (self.j2 or 0.0) * (self.gravity_radius or reference_radius) ** 2 / (reference_radius**2 * self.polar_moment)
        if self.primary_id is not None:
            polar *= get_physical_properties(self.primary_id).gm / self.gm
        return polar * np.array([1 - shape, 1 - shape, 1.0])


@cache
def _catalog() -> dict[str, PhysicalProperties]:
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
        result[entry.name.casefold()] = entry
        if entry.gm_is_system:
            result[entry.name.casefold().replace(" system barycenter", " barycenter")] = entry
        if entry.designation is not None:
            result[f"({entry.designation})"] = entry
            result[f"{entry.designation} {entry.name.casefold()}"] = entry
    return result


def get_physical_properties(body: str | int) -> PhysicalProperties | None:
    """Look up a physical body by name, Horizons/NAIF identifier, or parenthesized asteroid number."""
    return _catalog().get(str(body).strip().casefold())
