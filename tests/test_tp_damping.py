"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The damping of the test particles' orbits toward circular orbits in the mean plane of their annulus: the drags
-2 (v . rhat) rhat / tau_e and -2 (v . n) n / tau_i damp the eccentricity and the inclination to the annulus's plane as
exp(-t / tau_e) and exp(-t / tau_i), and each annulus's plane is the one its test particles share.
"""

from pathlib import Path

import numpy as np
import pytest

import swiftest

MU = 4 * np.pi**2  # GM of the Sun in AU^3 / y^2


def _sim(
    simdir: Path, integrator: str = "whm", tstop: float = 20.0, tstep_out: float | None = None, **damping
) -> swiftest.Simulation:
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=0.005,
        tstep_out=tstop / 4 if tstep_out is None else tstep_out,
        dump_cadence=1,
        general_relativity=False,
        clean=True,
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    sim.set_parameter(**damping)
    return sim


def _ring(rng: np.random.Generator, pole: np.ndarray, a: float, spread_deg: float, n: int) -> tuple[np.ndarray, ...]:
    """Circular orbits of radius a whose normals lie spread_deg from pole, at random azimuths and orbital phases."""
    pole = pole / np.linalg.norm(pole)
    e1 = np.cross(pole, [1.0, 0.0, 0.0] if abs(pole[0]) < 0.9 else [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(pole, e1)
    rh, vh = [], []
    spread = np.radians(spread_deg)
    for az, phase in zip(rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), strict=True):
        normal = np.cos(spread) * pole + np.sin(spread) * (np.cos(az) * e1 + np.sin(az) * e2)
        u = np.cross(normal, e1)
        u /= np.linalg.norm(u)
        w = np.cross(normal, u)
        rhat = np.cos(phase) * u + np.sin(phase) * w
        rh.append(a * rhat)
        vh.append(np.sqrt(MU / a) * np.cross(normal, rhat))
    return np.array(rh), np.array(vh)


def _normals(ds, names: list[str]) -> np.ndarray:
    """Unit orbit normals of the named test particles in the last frame."""
    last = ds.sel(name=names).isel(time=-1)
    h = np.cross(last["rh"].values, last["vh"].values)
    return h / np.linalg.norm(h, axis=1)[:, None]


def _angle_deg(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    return np.degrees(np.arccos(np.clip(np.sum(u * v, axis=-1), -1.0, 1.0)))


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs", "tu4", "ias15"])
def test_eccentricity_decays_exponentially(tmp_path: Path, integrator: str) -> None:
    tau_e, tstop = 10.0, 20.0
    sim = _sim(tmp_path, integrator, tstop, tp_damping_tau_e=tau_e)
    sim.add_body(name=["eccentric", "circular"], a=[1.0, 1.5], e=[0.1, 0.0], inc=[5.0, 0.0], capom=[30.0, 30.0], omega=[60.0, 60.0])
    sim.run()
    ds = sim.to_xarray()
    e = ds["e"].sel(name="eccentric").isel(time=-1).item()
    assert e == pytest.approx(0.1 * np.exp(-tstop / tau_e), rel=0.05)
    # Only the radial velocity is damped: the inclination and (to order e**2) the semimajor axis stay
    assert ds["inc"].sel(name="eccentric").isel(time=-1).item() == pytest.approx(5.0, abs=1e-6)
    assert ds["a"].sel(name="eccentric").isel(time=-1).item() == pytest.approx(1.0, rel=0.02)
    assert ds["e"].sel(name="circular").isel(time=-1).item() == pytest.approx(0.0, abs=1e-8)


def test_lone_particle_keeps_its_inclination(tmp_path: Path) -> None:
    """A test particle alone in its annulus defines the annulus's plane, so it has no inclination to damp."""
    sim = _sim(tmp_path, tp_damping_tau_i=5.0)
    sim.add_body(name="tilted", a=1.0, e=0.0, inc=10.0, capom=40.0)
    sim.run()
    assert sim.to_xarray()["inc"].sel(name="tilted").isel(time=-1).item() == pytest.approx(10.0, abs=1e-6)


@pytest.mark.parametrize("nbin", [2, 1])
def test_each_annulus_damps_toward_its_own_plane(tmp_path: Path, nbin: int) -> None:
    """Two rings tilted 30 degrees apart settle on their own planes with an annulus each, and on a common one without."""
    rng = np.random.default_rng(2026)
    tilt = np.radians(30.0)
    pole_in = np.array([0.0, 0.0, 1.0])
    pole_out = np.array([np.sin(tilt), 0.0, np.cos(tilt)])
    n, spread, tau_i, tstop = 24, 5.0, 4.0, 16.0
    r_in, v_in = _ring(rng, pole_in, 1.0, spread, n)
    r_out, v_out = _ring(rng, pole_out, 2.0, spread, n)
    names_in = [f"in{i:02d}" for i in range(n)]
    names_out = [f"out{i:02d}" for i in range(n)]
    sim = _sim(
        tmp_path,
        tstop=tstop,
        tp_damping_tau_i=tau_i,
        tp_damping_nbin=nbin,
        tp_damping_rmin=0.5,
        tp_damping_rmax=2.5,
        tp_damping_plane_steps=20,
    )
    sim.add_body(name=names_in + names_out, rh=np.vstack([r_in, r_out]), vh=np.vstack([v_in, v_out]))
    # The planes the rings start on: the mean of a few dozen random normals is not quite the pole they scatter about
    h_in, h_out = np.cross(r_in, v_in).sum(axis=0), np.cross(r_out, v_out).sum(axis=0)
    start_in, start_out = h_in / np.linalg.norm(h_in), h_out / np.linalg.norm(h_out)
    sim.run()
    ds = sim.to_xarray()
    nin, nout = _normals(ds, names_in), _normals(ds, names_out)
    mean_in = nin.sum(axis=0) / np.linalg.norm(nin.sum(axis=0))
    mean_out = nout.sum(axis=0) / np.linalg.norm(nout.sum(axis=0))
    if nbin == 2:
        # Each ring's spread about its own plane shrinks by exp(-tstop / tau_i), and the planes stay where they were
        assert np.max(_angle_deg(nin, mean_in)) < 2 * spread * np.exp(-tstop / tau_i)
        assert np.max(_angle_deg(nout, mean_out)) < 2 * spread * np.exp(-tstop / tau_i)
        assert _angle_deg(mean_in, start_in) < 0.5
        assert _angle_deg(mean_out, start_out) < 0.5
    else:
        # One plane for both rings, between them: each ring is pulled about 15 degrees toward it
        assert _angle_deg(mean_in, mean_out) < 10.0
        assert _angle_deg(mean_out, start_out) > 10.0


def test_particles_outside_the_annuli_are_not_damped(tmp_path: Path) -> None:
    sim = _sim(tmp_path, tp_damping_tau_e=5.0, tp_damping_rmin=0.8, tp_damping_rmax=1.2)
    sim.add_body(name=["inside", "beyond"], a=[1.0, 2.0], e=[0.05, 0.05], capom=[10.0, 10.0], omega=[20.0, 20.0], capm=[180.0, 180.0])
    sim.run()
    e = sim.to_xarray()["e"].isel(time=-1)
    assert e.sel(name="inside").item() < 0.01
    assert e.sel(name="beyond").item() == pytest.approx(0.05, abs=1e-8)


def test_restart_from_a_frame_matches_the_full_run(tmp_path: Path) -> None:
    """The planes are recomputed after every frame, so a restarted run continues bit for bit."""
    rng = np.random.default_rng(7)
    rh, vh = _ring(rng, np.array([0.1, 0.0, 1.0]), 1.0, 4.0, 12)
    damping = {"tp_damping_tau_e": 3.0, "tp_damping_tau_i": 3.0, "tp_damping_plane_steps": 7}
    names = [f"p{i:02d}" for i in range(12)]

    full = _sim(tmp_path / "full", tstop=4.0, tstep_out=0.5, **damping)
    full.add_body(name=names, rh=rh, vh=vh * 1.01)
    full.run()

    part = _sim(tmp_path / "part", tstop=2.0, tstep_out=0.5, **damping)
    part.add_body(name=names, rh=rh, vh=vh * 1.01)
    part.run()
    part = swiftest.Simulation(simdir=tmp_path / "part", read_data=True, verbose=False)
    part.run(tstop=4.0, restart=True)

    ds_full = full.to_xarray().sel(name=names).isel(time=-1)
    ds_part = swiftest.Simulation(simdir=tmp_path / "part", read_data=True, verbose=False).to_xarray()
    ds_part = ds_part.sel(name=names).isel(time=-1)
    np.testing.assert_array_equal(ds_full["rh"].values, ds_part["rh"].values)
    np.testing.assert_array_equal(ds_full["vh"].values, ds_part["vh"].values)


def test_parameters_round_trip_and_are_checked(tmp_path: Path) -> None:
    sim = _sim(tmp_path, tp_damping_tau_e=2.0, tp_damping_tau_i=3.0, tp_damping_nbin=4, tp_damping_rmin=0.5,
               tp_damping_rmax=3.0, tp_damping_plane_steps=50)
    sim.add_body(name="p", a=1.0)
    sim.write_param()
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    for key, value in {"TP_DAMPING_TAU_E": 2.0, "TP_DAMPING_TAU_I": 3.0, "TP_DAMPING_NBIN": 4,
                       "TP_DAMPING_RMIN": 0.5, "TP_DAMPING_RMAX": 3.0, "TP_DAMPING_PLANE_STEPS": 50}.items():
        assert back.param[key] == value, key
    with pytest.raises(ValueError, match="tp_damping_tau_e"):
        sim.set_parameter(tp_damping_tau_e=-1.0)
    with pytest.raises(ValueError, match="tp_damping_plane_steps"):
        sim.set_parameter(tp_damping_plane_steps=0)
    with pytest.raises(ValueError, match="tp_damping_rmax"):
        sim.set_parameter(tp_damping_rmax=0.2)
