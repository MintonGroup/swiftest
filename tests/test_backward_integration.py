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

Tests of runs backward in time: a negative step, from T0 down to a TSTOP before it. The WHM, HELIO and TU4 integrators
take time-symmetric steps, so with conservative forces a backward run retraces a forward one.
"""

import shutil
from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest
from swiftest.core import driver, el2xv
from test_external_perturbers import DT, _make_simulation, _reference, _relative_error

import swiftest

AU = swiftest.constants.AU2M
MSUN = swiftest.constants.MSun
MARS_M = 6.4171e23 / MSUN
PHOBOS_M = 1.0659e16 / MSUN
DEIMOS_M = 1.4762e15 / MSUN
R_MARS = 3389.5e3 / AU
GM_MARS = swiftest.constants.GC * 6.4171e23 * 86400**2 / AU**3  # AU^3 / d^2
OBLIQUITY = np.deg2rad(25.19)
MARS_SPIN = np.array([0.0, np.sin(OBLIQUITY), np.cos(OBLIQUITY)]) * 360.0 / 1.025957  # deg / d
PHOBOS_SPIN = np.array([0.1, 0.2, 1.0]) * 360.0 / 0.31891  # deg / d


def _satellites(simdir: Path, integrator: str, tstop: float, dt: float, reverse: bool = False) -> swiftest.Simulation:
    """
    An oblate, spinning Mars with Phobos, Deimos and a test particle, given by position and velocity so that they can be
    reversed. Phobos has a figure and a spin of its own, which Mars's torque precesses. With ``reverse`` every velocity
    and spin is turned around: running that forward retraces the backward run of the original.
    """
    s = -1.0 if reverse else 1.0
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop, dt=dt,
                              tstep_out=0.5, rotation=True, general_relativity=True, compute_conservation_values=True,
                              verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                 j2rp2=1.9555e-3 * R_MARS**2, rot=s * MARS_SPIN, Ip=[0.366, 0.366, 0.366])  # fmt: skip
    for name, mass, radius, a, e, inc, rot, ip in [
        ("Phobos", PHOBOS_M, 11.1e3 / AU, 9376e3 / AU, 0.0151, 1.08, PHOBOS_SPIN, [0.30, 0.34, 0.40]),
        ("Deimos", DEIMOS_M, 6.2e3 / AU, 23463e3 / AU, 0.0003, 1.79, None, None),
        ("Tp", None, None, 15000e3 / AU, 0.01, 5.0, None, None),
    ]:
        mu = np.array([GM_MARS + (swiftest.constants.GC * mass * MSUN * 86400**2 / AU**3 if mass else 0.0)])
        rh, vh = el2xv(mu, np.array([a]), np.array([e]), np.array([inc]), np.array([10.0]), np.array([20.0]),
                       np.array([30.0]))  # fmt: skip
        kw = {} if mass is None else {"mass": mass, "radius": radius}
        if rot is not None:
            kw.update(rot=s * rot, Ip=ip)
        sim.add_body(name=name, rh=np.ravel(rh)[:3], vh=s * np.ravel(vh)[:3], **kw)
    return sim


def _final(sim: swiftest.Simulation, names: list[str]) -> dict[str, np.ndarray]:
    ds = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data").isel(time=-1)
    return {k: ds[k].sel(name=names).values for k in ("rh", "vh", "rot")}


@pytest.mark.parametrize("integrator", ["whm", "helio", "tu4"])
def test_backward_then_forward_returns_to_the_start(tmp_path, integrator):
    """
    A run backward, then forward from its last frame to the start, returns to the initial state to roundoff: the orbits
    and the spins alike, the spin of Mars included, since its kick by the torque of its own field on Phobos is an
    implicit midpoint step, which the reverse step undoes exactly.
    """
    sim = _satellites(tmp_path / "sim", integrator, tstop=-5.0, dt=-0.004)
    init = sim.init_cond.isel(time=0)
    sim.run()
    ds = sim.to_xarray("data")
    assert ds.time.values[0] == 0.0 and ds.time.values[-1] == pytest.approx(-5.0)
    assert np.all(np.diff(ds.time.values) < 0)
    with pytest.warns(UserWarning, match="not after the new tstart"):
        sim.init_cond_from_frame(-1, verbose=False)
    sim.run(tstop=0.0, dt=0.004)
    end = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data").isel(time=-1)
    assert float(end.time) == pytest.approx(0.0, abs=1e-12)
    names = ["Phobos", "Deimos", "Tp"]
    for k in ("rh", "vh"):
        a, b = init[k].sel(name=names).values, end[k].sel(name=names).values
        assert np.max(np.linalg.norm(a - b, axis=1) / np.linalg.norm(a, axis=1)) < 1e-11, k
    for name in ["Mars", "Phobos"]:
        a, b = init.rot.sel(name=name).values, end.rot.sel(name=name).values
        assert np.linalg.norm(a - b) < 1e-11 * np.linalg.norm(a), name


@pytest.mark.parametrize("integrator", ["whm", "helio", "tu4"])
def test_spin_kick_conserves_angular_momentum(tmp_path, integrator):
    """
    The implicit midpoint kick of Mars's spin conserves the total angular momentum to roundoff, once the ledger's account
    of the orbit-averaged precession of Phobos's spin is taken off, and keeps the length of Mars's spin, since the torque
    of its axisymmetric field is perpendicular to its axis.
    """
    sim = _satellites(tmp_path / "sim", integrator, tstop=20.0, dt=0.004)
    sim.run()
    ds = sim.to_xarray("data")
    total = (ds.L_orbit + ds.L_rot - ds.L_spin_precession).values
    assert np.max(np.abs(total - total[0])) < 1e-14 * np.linalg.norm(total[0])
    spin = np.linalg.norm(ds.rot.sel(name="Mars").values, axis=-1)
    assert np.max(np.abs(spin / spin[0] - 1.0)) < 1e-14


@pytest.mark.parametrize("integrator", ["whm", "helio", "tu4"])
def test_backward_run_is_the_forward_run_reversed(tmp_path, integrator):
    """
    A backward run matches a forward run of the same system with every velocity and spin reversed, frame for frame,
    with the velocities and spins of opposite sign. Mars's spin and Phobos's precess under the torques of each other.
    """
    back = _satellites(tmp_path / "back", integrator, tstop=-5.0, dt=-0.004)
    back.run()
    fwd = _satellites(tmp_path / "fwd", integrator, tstop=5.0, dt=0.004, reverse=True)
    fwd.run()
    b = back.to_xarray("data")
    f = fwd.to_xarray("data")
    np.testing.assert_allclose(b.time.values, -f.time.values, atol=1e-12)
    names = ["Phobos", "Deimos", "Tp"]
    scale = np.linalg.norm(b.rh.sel(name=names).values, axis=-1, keepdims=True)
    np.testing.assert_allclose(b.rh.sel(name=names).values, f.rh.sel(name=names).values, rtol=0, atol=1e-12 * scale.max())
    vscale = np.linalg.norm(b.vh.sel(name=names).values, axis=-1).max()
    np.testing.assert_allclose(b.vh.sel(name=names).values, -f.vh.sel(name=names).values, rtol=0, atol=1e-12 * vscale)
    for name in ["Mars", "Phobos"]:
        rot_b, rot_f = b.rot.sel(name=name).values, f.rot.sel(name=name).values
        np.testing.assert_allclose(rot_b, -rot_f, rtol=0, atol=1e-12 * np.linalg.norm(rot_b[0]))
        # The axis does move: the test is not passing on a spin that stays put
        assert np.linalg.norm(rot_b[-1] - rot_b[0]) > 1e-9 * np.linalg.norm(rot_b[0])


@pytest.mark.parametrize("integrator", ["whm", "helio"])
def test_nested_backward_run_matches_full_integration(tmp_path, integrator):
    """
    A nested run backward in time, with its perturber simulation stepping backward too, follows a direct integration of
    the whole system backward to the accuracy of the step.
    """
    sim = _make_simulation(tmp_path / "nested", integrator, tstop=-20.0, dt=-DT)
    sim.run()
    ds = sim.to_xarray("data")
    assert ds.time.values[-1] == pytest.approx(-20.0)
    child = swiftest.Simulation(simdir=Path(sim.simdir) / "external_perturbers", read_data=True, verbose=False)
    assert child.to_xarray("data").time.values[-1] < -20.0 + 1e-9
    err = _relative_error(sim, _reference(sim))
    for name, e in err.items():
        assert e < 5e-7, f"{integrator}: {name} error {e:.3e}"


def _restart_from(src: Path, dst: Path, tstart: float, integrator: str) -> None:
    """Copy a finished run and run it again from its frame at tstart, to the same end."""
    shutil.copytree(src, dst)
    param_file = dst / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTART=float(tstart), RESTART=True), param_file)
    with chdir(dst):
        driver(integrator, "param.yaml", "QUIET")


def test_backward_restart_from_any_frame_is_bit_identical(tmp_path):
    """
    A nested backward run restarts from any of its frames, inside a perturber step or at its end, and matches the
    uninterrupted run bit for bit, its perturber simulation and the perturber states of its frames included.
    """
    full = _make_simulation(tmp_path / "full", "whm", tstop=-1.2, dt=-DT, step_multiplier=30, child_integrator="helio")
    full.set_parameter(tstep_out=0.1, verbose=False)
    full.run()
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    full_c = swiftest.Simulation(simdir=Path(full.simdir) / "external_perturbers", read_data=True,
                                 verbose=False).to_xarray("data")  # fmt: skip
    full_p = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("perturbers")
    times = full_ds.time.values
    assert times[-1] == pytest.approx(-1.2)
    for k in (5, 6):  # -0.5 lies inside a perturber step (-0.48 to -0.6), -0.6 at the end of one
        part = tmp_path / f"from{k}"
        _restart_from(Path(full.simdir), part, times[k], "whm")
        part_ds = swiftest.Simulation(simdir=part, read_data=True, verbose=False).to_xarray("data")
        np.testing.assert_array_equal(full_ds.time.values, part_ds.time.values)
        for name in ["Phobos", "Deimos", "Tp"]:
            np.testing.assert_array_equal(full_ds.rh.sel(name=name).values, part_ds.rh.sel(name=name).values)
            np.testing.assert_array_equal(full_ds.vh.sel(name=name).values, part_ds.vh.sel(name=name).values)
        part_c = swiftest.Simulation(simdir=part / "external_perturbers", read_data=True, verbose=False).to_xarray("data")
        np.testing.assert_array_equal(full_c.time.values, part_c.time.values)
        np.testing.assert_array_equal(full_c.rh.values, part_c.rh.values)
        part_p = swiftest.Simulation(simdir=part, read_data=True, verbose=False).to_xarray("perturbers")
        np.testing.assert_array_equal(full_p.rh.values, part_p.rh.values)


def test_backward_restart_from_last_frame_continues(tmp_path):
    """A backward run stopped and continued (TSTART at T0: from its last frame) matches an uninterrupted one."""
    full = _satellites(tmp_path / "full", "whm", tstop=-4.0, dt=-0.004)
    full.run()
    part = _satellites(tmp_path / "part", "whm", tstop=-2.0, dt=-0.004)
    part.run()
    param_file = Path(part.simdir) / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTOP=-4.0, RESTART=True), param_file)
    with chdir(part.simdir):
        driver("whm", "param.yaml", "QUIET")
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    part_ds = swiftest.Simulation(simdir=part.simdir, read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(full_ds.time.values, part_ds.time.values)
    np.testing.assert_array_equal(full_ds.rh.values, part_ds.rh.values)
    np.testing.assert_array_equal(full_ds.rot.values, part_ds.rot.values)


def test_backward_run_needs_a_negative_step(tmp_path):
    """The step's sign must run from tstart toward tstop; a positive tstep_out sets the output interval either way."""
    sim = swiftest.Simulation(simdir=tmp_path, MU="Msun", DU="AU", TU="d", verbose=False)
    with pytest.raises(ValueError, match="backward run needs a negative dt"):
        sim.set_parameter(tstop=-10.0, dt=0.1, verbose=False)
    with pytest.raises(ValueError, match="nonzero"):
        sim.set_parameter(dt=0.0, verbose=False)
    sim.set_parameter(tstop=-10.0, dt=-0.1, tstep_out=1.0, verbose=False)
    assert sim.param["ISTEP_OUT"] == 10
    sim.set_parameter(tstep_out=-2.0, verbose=False)
    assert sim.param["ISTEP_OUT"] == 20


@pytest.mark.parametrize(
    ("integrator", "kwargs", "message"),
    [
        ("symba", {}, "SyMBA integrator"),
        ("rmvs", {}, "Regularized Mixed Variable Symplectic integrator"),
        ("whm", {"tides": True}, "tides"),
    ],
)
def test_backward_run_rejects_irreversible_setups(tmp_path, integrator, kwargs, message):
    """Integrators with collisions or encounter steps, and dissipative forces, cannot run backward."""
    sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=-1.0, dt=-0.004,
                              rotation=True, verbose=False, **kwargs)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=MARS_SPIN,
                 Ip=[0.366, 0.366, 0.366], k2=0.17, Q=90.0)  # fmt: skip
    sim.add_body(name="Phobos", mass=PHOBOS_M, radius=11.1e3 / AU, a=9376e3 / AU, e=0.0151, inc=1.08, capom=10, omega=20,
                 capm=30, rot=PHOBOS_SPIN, Ip=[0.4, 0.4, 0.4])  # fmt: skip
    with pytest.raises(RuntimeError, match=message):
        sim.run()
