"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from pathlib import Path

import numpy as np


def wrap_angle(angle):
    """
    Converts angles to be between 0 and 360 degrees.

    Parameters
    ----------
    angle : float or array-like of float
        Angle or angles in degrees. An array passed in is not changed.

    Returns
    -------
    angle : float or array of float
        The angles in [0, 360), of the same type and shape as the input.
    """
    # The second mod maps a tiny negative angle, which rounds to exactly 360 in the first, to 0
    return np.mod(np.mod(angle, 360.0), 360.0)


_SPIN_ELEMENT_NAMES = ("obliquity", "precession_angle", "rotation_period")


def _unit_vector(vector):
    """Normalize vectors along the last axis and return NaN for undefined directions."""
    length = np.linalg.norm(vector, axis=-1, keepdims=True)
    return np.divide(vector, length, out=np.full(vector.shape, np.nan), where=np.isfinite(length) & (length > 0))


def _angular_momentum_direction(inc, capom):
    """Return the orbit normal from inclination and ascending node in degrees."""
    inc, capom = np.deg2rad(inc), np.deg2rad(capom)
    return np.stack((np.sin(inc) * np.sin(capom), -np.sin(inc) * np.cos(capom), np.cos(inc)), axis=-1)


def _orbital_basis(angular_momentum):
    """Return the orbit normal and two in-plane directions starting at the ascending node."""
    normal = _unit_vector(angular_momentum)
    node = np.cross([0.0, 0.0, 1.0], normal)
    coplanar = np.linalg.norm(node, axis=-1) <= 32 * np.finfo(float).eps
    # When the orbit is coplanar, project the reference +x axis into the plane.
    reference_x = np.array([1.0, 0.0, 0.0]) - normal[..., :1] * normal
    along_node = _unit_vector(np.where(coplanar[..., None], reference_x, node))
    return normal, along_node, np.cross(normal, along_node)


def _spin_elements(angular_momentum, rot):
    """Get obliquity and precession angle in degrees, and period in simulation time units."""
    normal, along_node, transverse = _orbital_basis(angular_momentum)
    spin = _unit_vector(rot)
    sine = np.linalg.norm(np.cross(normal, spin), axis=-1)
    cosine = np.sum(normal * spin, axis=-1)
    obliquity = np.rad2deg(np.arctan2(sine, cosine))
    angle = np.rad2deg(np.arctan2(np.sum(transverse * spin, axis=-1), np.sum(along_node * spin, axis=-1))) % 360
    # Modulo may round a negative angle very close to zero to 360 degrees.
    angle = np.where(angle == 360, 0.0, angle)
    angle = np.where(sine > 32 * np.finfo(float).eps, angle, np.nan)
    speed = np.linalg.norm(rot, axis=-1)
    period = np.divide(360.0, speed, out=np.full(speed.shape, np.nan), where=np.isfinite(speed) & (speed > 0))
    return obliquity, angle, period


def _rotation_from_spin_elements(angular_momentum, obliquity, precession_angle, rotation_period):
    """Construct a rotation vector in degrees per simulation time unit."""
    normal, along_node, transverse = _orbital_basis(angular_momentum)
    tilt = np.deg2rad(obliquity)[..., None]
    phase = np.deg2rad(precession_angle % 360)[..., None]
    in_plane = np.cos(phase) * along_node + np.sin(phase) * transverse
    return (360.0 / rotation_period[..., None]) * (np.cos(tilt) * normal + np.sin(tilt) * in_plane)


def yorp_torque_coefficients(rates, *, radius, density, polar_moment, distance, luminosity, eccentricity=0.0):
    r"""
    Convert YORP angular accelerations tabulated for one body and orbit into the coefficients of a YORP table.

    Swiftest's YORP tables (:meth:`swiftest.Simulation.set_yorp_tables`) hold dimensionless torque coefficients
    :math:`C`, with the torque :math:`\tau = C F R^3 / c`, :math:`F = L / (4 \pi a^2 \sqrt{1 - e^2})` the flux of the
    light source averaged over the orbit, :math:`R` the body's radius and :math:`c` the speed of light. Published tables
    often give the angular accelerations :math:`\dot\omega = \tau / (k M R^2)` of a reference body instead (a radius,
    a bulk density and a polar moment-of-inertia coefficient :math:`k`) on a reference orbit about a reference star.
    This returns :math:`C = \dot\omega\, k M R^2 c / (F R^3)` for the reference conditions given; there are no
    defaults, so every reference value is stated explicitly.

    Parameters
    ----------
    rates : float or array-like of float
        Angular accelerations of the reference body, in rad/s² (both columns of a table can be passed at once).
    radius : float
        Radius of the reference body, in m.
    density : float
        Bulk density of the reference body, in kg/m³.
    polar_moment : float
        Polar moment of inertia of the reference body in units of its mass times its radius squared.
    distance : float
        Semimajor axis of the reference orbit about the light source, in m.
    luminosity : float
        Luminosity of the reference light source, in W.
    eccentricity : float, default 0
        Eccentricity of the reference orbit, if the tabulated rates are averages over it. Tables that scale with the
        semimajor axis alone (as :math:`(a_0 / a)^2`) correspond to the eccentricity of the orbit they are applied to.

    Returns
    -------
    float or ndarray
        The torque coefficients, of the shape of ``rates``.
    """
    from .constants import einsteinC

    for label, value in (("radius", radius), ("density", density), ("polar_moment", polar_moment),
                         ("distance", distance), ("luminosity", luminosity)):  # fmt: skip
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{label} must be finite and positive")
    if not 0 <= eccentricity < 1:
        raise ValueError("eccentricity must be in [0, 1)")
    mass = 4.0 / 3.0 * np.pi * density * radius**3
    flux = luminosity / (4.0 * np.pi * distance**2 * np.sqrt(1.0 - eccentricity**2))
    return np.asarray(rates, dtype=np.float64) * polar_moment * mass * radius**2 * einsteinC / (flux * radius**3)
