"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Helpers that run a single collision through SyMBA with the Fraggle collision model and measure what the fragment
generator produced, from the collision record. Used by ``test_fraggle_generate.py``.
"""

import contextlib
import io
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import swiftest

# Swiftest's constants are long doubles, which are 80-bit on x86-64 and not accepted by numpy.linalg or pytest.approx
GU = float(swiftest.GMSun * swiftest.YR2S**2 / swiftest.AU2M**3)  # G in AU^3 / (MSun y^2)
DENSITY = float(3000.0 * swiftest.AU2M**3 / swiftest.MSun)  # 3000 kg/m^3 in MSun / AU^3
MAX_ROT = float(np.degrees(7.108e-4) * swiftest.YR2S)  # Holsapple (2007) spin limit in deg/y


def radius_of(Gmass, density=DENSITY):
    return np.cbrt(3.0 * (Gmass / GU) / (4.0 * np.pi * density))


def approach(Gmass, radius, b, v_over_vesc, distance_factor=3.0):
    """
    Heliocentric position and velocity vectors (AU, AU/y) of a target on a circular orbit at 1 AU and a projectile that
    reaches it with impact parameter b at v_over_vesc times the mutual escape speed. The projectile starts
    distance_factor times the sum of the radii away, on the two-body orbit that leads to that contact.
    """
    Gmtot = sum(Gmass)
    rcontact = sum(radius)
    vcontact = v_over_vesc * np.sqrt(2.0 * Gmtot / rcontact)
    rstart = distance_factor * rcontact
    vstart = np.sqrt(vcontact**2 - 2.0 * Gmtot * (1.0 / rcontact - 1.0 / rstart))
    offset = b * rcontact * vcontact / vstart  # Conserves the specific angular momentum of the relative orbit
    r_targ = np.array([1.0, 0.0, 0.0])
    v_targ = np.array([0.0, np.sqrt(GU), 0.0])
    r_proj = r_targ + np.array([np.sqrt(rstart**2 - offset**2), offset, 0.0])
    v_proj = v_targ + np.array([-vstart, 0.0, 0.0])
    return np.array([r_targ, r_proj]), np.array([v_targ, v_proj])


@dataclass
class Stage:
    """The bodies before or after a collision, in the units of the run (MSun, AU, y, deg)."""

    Gmass: np.ndarray
    radius: np.ndarray
    rh: np.ndarray
    vh: np.ndarray
    rot: np.ndarray
    Ip: np.ndarray

    @classmethod
    def from_record(cls, rec):
        def vec(arr):
            return np.array([[float(p.x), float(p.y), float(p.z)] for p in arr])

        return cls(
            np.asarray(rec.Gmass, float),
            np.asarray(rec.radius, float),
            vec(rec.rh),
            vec(rec.vh),
            vec(rec.rot),
            vec(rec.Ip),
        )

    @property
    def mass(self):
        return self.Gmass / GU

    @property
    def mtot(self):
        return self.mass.sum()

    @property
    def rcom(self):
        return (self.mass[:, None] * self.rh).sum(0) / self.mtot

    @property
    def vcom(self):
        return (self.mass[:, None] * self.vh).sum(0) / self.mtot

    @property
    def L_orbit(self):
        """Orbital angular momentum about the center of mass of the bodies."""
        return (self.mass[:, None] * np.cross(self.rh - self.rcom, self.vh - self.vcom)).sum(0)

    @property
    def L_spin(self):
        return (self.mass[:, None] * self.radius[:, None] ** 2 * self.Ip[:, 2:3] * np.radians(self.rot)).sum(0)

    @property
    def energy(self):
        """Kinetic, spin, mutual potential and self-binding energy in the center of mass frame."""
        v = self.vh - self.vcom
        ke = 0.5 * (self.mass * (v**2).sum(1)).sum()
        ke_spin = 0.5 * (self.mass * self.radius**2 * self.Ip[:, 2] * (np.radians(self.rot) ** 2).sum(1)).sum()
        dr = self.rh[:, None, :] - self.rh[None, :, :]
        d = np.sqrt((dr**2).sum(-1))
        iu = np.triu_indices(len(self.mass), 1)
        pe = -(self.Gmass[:, None] * self.mass[None, :])[iu] / d[iu]
        be = -0.6 * self.Gmass * self.mass / self.radius
        return ke + ke_spin + pe.sum() + be.sum()

    def min_separation(self):
        """Smallest distance between two bodies, in units of the sum of their radii."""
        n = len(self.mass)
        if n < 2:
            return np.inf
        dr = self.rh[:, None, :] - self.rh[None, :, :]
        d = np.sqrt((dr**2).sum(-1)) / (self.radius[:, None] + self.radius[None, :])
        return d[np.triu_indices(n, 1)].min()


@dataclass
class Outcome:
    regime: str
    before: Stage
    after: Stage
    Qloss: float
    delta_energy: float
    log: str

    @property
    def L_scale(self):
        """Scale of the angular momentum of the pair, mu (R1 + R2) Vimp: about its center of mass."""
        m = self.before.mass
        return m[0] * m[1] / m.sum() * self.before.radius.sum() * np.linalg.norm(self.before.vh[1] - self.before.vh[0])

    @property
    def dL(self):
        """Change in the angular momentum about the pair's center of mass, in units of L_scale."""
        dL = self.after.L_orbit + self.after.L_spin - self.before.L_orbit - self.before.L_spin
        return np.linalg.norm(dL) / self.L_scale

    @property
    def converged(self):
        return "failed to converge" not in self.log


def run_collision(
    simdir,
    Gmass,
    b,
    v_over_vesc,
    fragment_reduction=10.0,
    min_frag_ratio=0.01,
    rot=None,
    seed=None,
    collision_model="fraggle",
    restitution=None,
    bounce_mass_ratio=None,
    fragment_reference_gmass=None,
    fragment_max=None,
):
    """
    Collide two rocky bodies through SyMBA (with Fraggle by default), and return the first collision. min_frag_ratio sets
    the minimum fragment mass in units of the smaller body.
    """
    Gmass = np.asarray(Gmass, float)
    radius = radius_of(Gmass)
    rh, vh = approach(Gmass, radius, b, v_over_vesc)
    rot = np.zeros((2, 3)) if rot is None else np.asarray(rot, float)
    with contextlib.redirect_stdout(io.StringIO()):
        sim = swiftest.Simulation(simdir=simdir, rotation=True, compute_conservation_values=True, verbose=False)
        sim.add_solar_system_body("Sun")
        sim.add_body(name=["Target", "Projectile"], Gmass=Gmass, radius=radius, rh=rh, vh=vh, rot=rot)
        params = {
            "collision_model": collision_model,
            "encounter_save": "closest",
            "gmtiny": 0.5 * Gmass.min(),
            "fragment_min_gmass": min_frag_ratio * Gmass.min(),
            "fragment_reduction": fragment_reduction,
        }
        if seed is not None:
            params["seed"] = seed
        if restitution is not None:
            params["coefficient_of_restitution"] = restitution
        if bounce_mass_ratio is not None:
            params["bounce_mass_ratio"] = bounce_mass_ratio
        if fragment_reference_gmass is not None:
            params["fragment_reference_gmass"] = fragment_reference_gmass
        if fragment_max is not None:
            params["fragment_max"] = fragment_max
        sim.set_parameter(**params)
        # Long enough for the projectile to cover three radii at the contact speed
        tcontact = 3.0 * radius.sum() / (v_over_vesc * np.sqrt(2.0 * Gmass.sum() / radius.sum()))
        sim.run(dt=tcontact / 8, tstop=2 * tcontact, istep_out=1, dump_cadence=0)
        ct = sim.collision_tree
    if len(ct) == 0:
        raise RuntimeError("no collision happened")
    ev = ct[0]
    log = (Path(simdir) / "collisions.log").read_text()
    return Outcome(
        str(ev.regime),
        Stage.from_record(ev.before),
        Stage.from_record(ev.after),
        float(ev.Qloss),
        float(ev.TE_after - ev.TE_before),
        log,
    )
