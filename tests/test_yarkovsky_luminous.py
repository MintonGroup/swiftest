"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The Yarkovsky force comes from the bodies that have a luminosity, and acts on test particles that have a radius and a
density as it does on massive bodies.
"""

from pathlib import Path

import numpy as np
import pytest

import swiftest

DENSITY_SI = 1300.0  # kg/m^3
RADIUS_SI = 100.0  # m
GAMMA_SI = 40.0  # thermal inertia, SI
DARK = {"albedo": 0.0, "emissivity": 1.0, "gamma": 1.0, "rot_k": 0.25}  # a central body built by hand, without a luminosity


def _thermal(sim: swiftest.Simulation) -> dict:
    """The size, spin and thermal properties of a 100 m asteroid, in the simulation's units."""
    return {
        "radius": RADIUS_SI / sim.DU2M,
        "rot": np.array([0.0, 0.0, 1.0]) * 360.0 / (6.0 * 3600.0) * sim.TU2S,  # 6 h prograde spin, deg/TU
        "albedo": 0.07,
        "emissivity": 0.9,
        "gamma": GAMMA_SI * (sim.TU2S**2.5) / sim.MU2KG,
        "rot_k": 0.25,
    }


def _asteroid_shift(simdir: Path, integrator: str, as_tp: bool) -> np.ndarray:
    """
    The asteroid's heliocentric position after a year with the Yarkovsky force, minus its position without it: as a
    massive body of its physical mass, or as a test particle with the same radius and density.
    """
    rh = []
    for yarkovsky in (False, True):
        sim = swiftest.Simulation(
            simdir=simdir / f"{integrator}_{as_tp}_{yarkovsky}",
            integrator=integrator,
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=1.0,
            dt=1e-3,
            istep_out=1000,
            dump_cadence=0,
            yarkovsky=yarkovsky,
            general_relativity=False,
            clean=True,
            verbose=False,
        )
        sim.add_solar_system_body("Sun")
        props = _thermal(sim)
        orbit = {"a": 2.5, "e": 0.1, "inc": 0.0, "capom": 0.0, "omega": 0.0, "capm": 0.0}
        if as_tp:
            sim.add_body(name="Asteroid", density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, **orbit, **props)
        else:
            mass = 4.0 / 3.0 * np.pi * DENSITY_SI * RADIUS_SI**3
            sim.add_body(name="Asteroid", mass=mass / sim.MU2KG, Ip=[0.4, 0.4, 0.4], **orbit, **props)
        sim.run()
        frame = sim.frames["tp" if as_tp else "pl"]
        r = frame["rh"][-1]
        rh.append(np.array([float(r.x[0]), float(r.y[0]), float(r.z[0])]))
    return rh[1] - rh[0]


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs", "symba", "tu4", "ias15"])
def test_test_particle_yarkovsky_matches_massive_body(tmp_path: Path, integrator: str) -> None:
    """A test particle with a radius and density drifts as a massive body of the same size and density does."""
    pl = _asteroid_shift(tmp_path, integrator, as_tp=False)
    tp = _asteroid_shift(tmp_path, integrator, as_tp=True)
    assert np.linalg.norm(pl) > 1e-12
    assert np.linalg.norm(tp - pl) < 1e-6 * np.linalg.norm(pl)


def _lamp_shift(simdir: Path, lum: float) -> np.ndarray:
    """
    The displacement of an asteroid by the Yarkovsky force when the only light comes from a luminous massive body (a
    lamp) that orbits a dark central body. The asteroid orbits close to the central body, far from the lamp.
    """
    rh = []
    for yarkovsky in (False, True):
        sim = swiftest.Simulation(
            simdir=simdir / f"lamp_{lum}_{yarkovsky}",
            integrator="whm",
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=0.2,
            dt=1e-4,
            istep_out=2000,
            dump_cadence=0,
            yarkovsky=yarkovsky,
            general_relativity=False,
            clean=True,
            verbose=False,
        )
        sim.add_body(name="Dark", mass=1e-3, radius=5e-4, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], **DARK)
        sim.add_body(
            name="Lamp",
            mass=1.0,
            radius=0.005,
            a=5.0,
            e=0.0,
            inc=0.0,
            capom=0.0,
            omega=0.0,
            capm=0.0,
            luminosity=lum * swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2),
            rot=[0.0, 0.0, 1.0],
            Ip=[0.4, 0.4, 0.4],
            albedo=0.0,
            emissivity=1.0,
            gamma=1.0,
            rot_k=0.25,
        )
        sim.add_body(
            name="Asteroid",
            density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG,
            a=0.02,
            e=0.0,
            inc=0.0,
            capom=0.0,
            omega=0.0,
            capm=0.0,
            **_thermal(sim),
        )
        sim.run()
        r = sim.frames["tp"]["rh"][-1]
        rh.append(np.array([float(r.x[0]), float(r.y[0]), float(r.z[0])]))
    return rh[1] - rh[0]


def test_luminous_massive_body_drives_yarkovsky(tmp_path: Path) -> None:
    """A luminous massive body lights the Yarkovsky force; the shift grows with its luminosity."""
    dim = np.linalg.norm(_lamp_shift(tmp_path, 1.0))
    bright = np.linalg.norm(_lamp_shift(tmp_path, 2.0))
    assert dim > 1e-14
    assert 1.5 < bright / dim < 3.0


def test_yarkovsky_needs_a_light_source(tmp_path: Path) -> None:
    sim = swiftest.Simulation(
        simdir=tmp_path, DU="AU", TU="y", MU="Msun", tstop=1.0, dt=0.01, yarkovsky=True, clean=True, verbose=False
    )
    sim.add_body(name="Star", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], **DARK)
    sim.add_body(name="Asteroid", a=2.5, density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, **_thermal(sim))
    with pytest.raises(RuntimeError, match="Yarkovsky force needs a light source"):
        sim.run()
