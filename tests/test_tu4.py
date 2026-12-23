#!/usr/bin/env python3
"""
Copyright 2026 - The Minton Group at Purdue University
This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of the T+U integrator ("tu4"), the fourth-order symplectic integrator that splits the Hamiltonian into kinetic and
potential energy.
"""

from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest
from swiftest.core import driver

import swiftest

A_TP = 2.0  # AU
GM_SUN = swiftest.constants.GMSun * 86400.0**2 / swiftest.constants.AU2M**3  # AU^3 / d^2
PERIOD_TP = 2 * np.pi * np.sqrt(A_TP**3 / GM_SUN)  # d
AU = swiftest.constants.AU2M
MSUN = swiftest.constants.MSun
MARS_M = 6.4171e23 / MSUN
R_MARS = 3389.5e3 / AU
OBLIQUITY = np.deg2rad(25.19)
MARS_SPIN = np.array([0.0, np.sin(OBLIQUITY), np.cos(OBLIQUITY)]) * 360.0 / 1.025957  # deg / d


def _kepler_error(simdir: Path, nstep: int) -> float:
    """
    The distance of a test particle on an eccentric orbit about the Sun from where it started, after two orbits at nstep
    steps per orbit, relative to its distance from the Sun. Without general relativity, so that the orbit closes.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator="tu4", MU="Msun", DU="AU", TU="d", tstop=2 * PERIOD_TP,
                              dt=PERIOD_TP / nstep, tstep_out=2 * PERIOD_TP, general_relativity=False,
                              verbose=False)  # fmt: skip
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Tp", a=A_TP, e=0.3, inc=10.0, capom=20.0, omega=30.0, capm=40.0)
    sim.run()
    rh = sim.to_xarray("data").rh.sel(name="Tp").values
    return np.linalg.norm(rh[-1] - rh[0]) / np.linalg.norm(rh[0])


def test_tu4_is_fourth_order(tmp_path):
    """On a Kepler orbit, the error after two orbits falls by 2^4 each time the step is halved."""
    errors = np.array([_kepler_error(tmp_path / f"n{nstep}", nstep) for nstep in (200, 400, 800)])
    ratios = errors[:-1] / errors[1:]
    assert np.all((ratios > 15.0) & (ratios < 17.0)), f"errors {errors}"


def _mars(simdir: Path, integrator: str, dt: float, tstop: float = 20.0, tstep_out: float | None = None,
          child_dt: float | None = None) -> swiftest.Simulation:  # fmt: skip
    """
    Mars, with its J2 and spin, Phobos, Deimos and a test particle, perturbed by the Sun and Jupiter, with general
    relativity. The output, and the dump of the restart files, is at the end unless tstep_out is given. The step of the
    perturbers' simulation, between whose ends their positions are interpolated, is chosen from dt unless child_dt is
    given.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop, dt=dt,
                              tstep_out=tstop if tstep_out is None else tstep_out, rotation=True, general_relativity=True, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=MARS_SPIN,
                 Ip=[0.366] * 3, j2rp2=1.9555e-3 * R_MARS**2)  # fmt: skip
    sim.add_body(name="Phobos", mass=1.0659e16 / MSUN, radius=11.1e3 / AU, a=9376e3 / AU, e=0.0151, inc=1.08, capom=10,
                 omega=20, capm=30)  # fmt: skip
    sim.add_body(name="Deimos", mass=1.4762e15 / MSUN, radius=6.2e3 / AU, a=23463e3 / AU, e=0.0003, inc=1.79, capom=40,
                 omega=50, capm=60)  # fmt: skip
    sim.add_body(name="Tp", a=15000e3 / AU, e=0.01, inc=30.0, capom=70, omega=80, capm=90)
    mu = np.array([GM_SUN * (1.0 + MARS_M)])
    host_rh, host_vh = swiftest.core.el2xv(mu, np.array([1.5237]), np.array([0.0934]), np.array([1.85]),
                                           np.array([49.6]), np.array([286.5]), np.array([19.4]))  # fmt: skip
    step_multiplier = None if child_dt is None else round(child_dt / dt)
    child = sim.add_external_perturbers(host_rh=np.ravel(host_rh)[:3], host_vh=np.ravel(host_vh)[:3],
                                        step_multiplier=step_multiplier, verbose=False)  # fmt: skip
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    child.add_body(name="Jupiter", mass=9.5479e-4, radius=7e7 / AU, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                   capm=20)  # fmt: skip
    sim.run()
    return sim


def test_tu4_converges_to_whm_with_j2_spin_and_perturbers(tmp_path):
    """
    With a non-spherical, spinning central body, external perturbers and general relativity, T+U converges at fourth
    order to the orbits of WHM at a short step, and the central body's spin, turned by the moons' and the perturbers'
    torques, follows WHM's.
    """
    # PEFRL reaches ~1e-6 accuracy at dt=0.001, comparable to WHM's splitting error at dt=0.0005, so use dt=0.0001.
    ref = _mars(tmp_path / "whm", "whm", 0.0001).to_xarray("data").isel(time=-1)
    errors = {}
    for dt in (0.002, 0.001):
        ds = _mars(tmp_path / f"tu4_{dt}", "tu4", dt).to_xarray("data").isel(time=-1)
        for name in ("Phobos", "Deimos", "Tp"):
            r, r_ref = ds.rh.sel(name=name).values, ref.rh.sel(name=name).values
            errors.setdefault(name, []).append(np.linalg.norm(r - r_ref) / np.linalg.norm(r_ref))
        spin_error = np.linalg.norm(ds.rot.sel(name="Mars").values - ref.rot.sel(name="Mars").values)
    # The spin changes by about 3e-5 deg/d over the run, out of 350 deg/d
    assert spin_error < 3e-11
    for name, (e_coarse, e_fine) in errors.items():
        assert e_coarse / e_fine > 14.0, f"{name}: {errors[name]}"
        assert e_fine < 1e-4, f"{name}: {errors[name]}"


def test_tu4_spin_under_perturbers_is_fourth_order(tmp_path):
    """
    The perturbers' torque on Mars's figure turns its spin in T+U's kicks, so the spin converges at fourth order, to that
    of IAS15. Both interpolate the perturbers over the same steps of the perturbers' simulation.
    """
    ref = _mars(tmp_path / "ias15", "ias15", 0.5, child_dt=32.0).to_xarray("data").isel(time=-1)
    errors = []
    for dt in (0.004, 0.002):
        ds = _mars(tmp_path / f"tu4_{dt}", "tu4", dt, child_dt=32.0).to_xarray("data").isel(time=-1)
        errors.append(np.linalg.norm(ds.rot.sel(name="Mars").values - ref.rot.sel(name="Mars").values))
    assert errors[0] / errors[1] > 14.0, f"errors {errors}"


def test_tu4_conserves_energy(tmp_path):
    """The energy of the Sun, Jupiter and Saturn is conserved to 1e-12 over 100 years, and the orbits match WHM's."""
    out = {}
    for integrator, dt in (("tu4", 2.0), ("whm", 0.5)):
        tstop = 36500.0  # a whole number of steps of either size
        sim = swiftest.Simulation(simdir=tmp_path / integrator, integrator=integrator, MU="Msun", DU="AU", TU="d",
                                  tstop=tstop, dt=dt, tstep_out=tstop / 10, general_relativity=False,
                                  compute_conservation_values=True, verbose=False)  # fmt: skip
        sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(name="Jupiter", mass=9.5479e-4, radius=4.7e-4, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                     capm=20)  # fmt: skip
        sim.add_body(name="Saturn", mass=2.8588e-4, radius=4e-4, a=9.58, e=0.056, inc=2.5, capom=113, omega=339,
                     capm=317)  # fmt: skip
        sim.run()
        out[integrator] = sim.to_xarray("data")
    te = out["tu4"].TE.values
    assert np.max(np.abs(te / te[0] - 1.0)) < 1e-12
    for name in ("Jupiter", "Saturn"):
        r = out["tu4"].rh.sel(name=name).values[-1]
        r_ref = out["whm"].rh.sel(name=name).values[-1]
        assert np.linalg.norm(r - r_ref) / np.linalg.norm(r_ref) < 1e-6


def test_tu4_restart_is_bit_identical(tmp_path):
    """A T+U run stopped and restarted matches an uninterrupted run bit for bit."""
    full = _mars(tmp_path / "full", "tu4", 0.002, tstop=4.0)
    part = _mars(tmp_path / "part", "tu4", 0.002, tstop=2.0)
    # Restart from the last frame: the run's own parameter file with RESTART on and a later TSTOP
    param_file = Path(part.simdir) / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTOP=4.0, RESTART=True), param_file)
    with chdir(part.simdir):
        driver("tu4", "param.yaml", "QUIET")
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    part_ds = swiftest.Simulation(simdir=part.simdir, read_data=True,
                                  verbose=False).to_xarray("data")  # fmt: skip
    np.testing.assert_array_equal(full_ds.time.values[-1], part_ds.time.values[-1])
    for name in ("Phobos", "Deimos", "Tp"):
        np.testing.assert_array_equal(full_ds.rh.sel(name=name).values[-1], part_ds.rh.sel(name=name).values[-1])
        np.testing.assert_array_equal(full_ds.vh.sel(name=name).values[-1], part_ds.vh.sel(name=name).values[-1])
    np.testing.assert_array_equal(full_ds.rot.sel(name="Mars").values[-1], part_ds.rot.sel(name="Mars").values[-1])


def _mercury_precession(simdir: Path, integrator: str, dt: float, gr: bool) -> float:
    """The advance of Mercury's longitude of perihelion about the Sun alone over ten years, in arcseconds."""
    tstop = 3652.5
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop, dt=dt,
                              tstep_out=tstop, general_relativity=gr, verbose=False)  # fmt: skip
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Mercury", mass=1.66e-7, radius=1.6e-5, a=0.387098, e=0.205630, inc=7.0, capom=48.33,
                 omega=29.12, capm=174.8)  # fmt: skip
    sim.run()
    varpi = sim.to_xarray("data").varpi.sel(name="Mercury").values
    return (varpi[-1] - varpi[0]) * 3600.0


def test_tu4_general_relativity_precesses_mercury(tmp_path):
    """
    General relativity advances Mercury's perihelion by 43 arcseconds a century, as it does in WHM. T+U's own error
    precesses the orbit too at this step, so the effect of general relativity is the difference between runs with and
    without it.
    """
    whm = _mercury_precession(tmp_path / "whm", "whm", 0.5, gr=True)
    tu4 = _mercury_precession(tmp_path / "tu4_gr", "tu4", 0.5, gr=True)
    tu4 -= _mercury_precession(tmp_path / "tu4_nogr", "tu4", 0.5, gr=False)
    assert 10 * whm == pytest.approx(43.0, abs=0.1)
    assert tu4 == pytest.approx(whm, rel=1e-4)
