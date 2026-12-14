"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Dynamical friction in the SyMBA-LIPAD integrator: heavy bodies in a swarm of light planetesimals lose random velocity
whether they are tracers or sub-embryos, the energy taken from them is booked to the "dynamical_friction" ledger
entry, the z component of angular momentum is conserved, and the results do not depend on the number of threads or on
a restart. The comparison with a direct N-body simulation is gallery example 5.4.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 3.0  # g/cm^3
NB, MB = 16, 1e-8  # heavy bodies and their mass in solar masses
NT, NPS, MS = 400, 4, 1e-9  # light tracers, planetesimals per tracer and planetesimal mass


def _radius(m: float) -> float:
    return (m * MSUN_G / (4 / 3 * np.pi * RHO)) ** (1 / 3) / AU_CM


def _rms_heavy(out: Path) -> tuple[np.ndarray, np.ndarray]:
    """Rms eccentricity and sine of inclination, in each frame, of the heavy bodies that accrete no tracer."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    rh = np.array(states["rh"].to_pylist())
    vh = np.array(states["vh"].to_pylist())
    # Heavy bodies that accrete a tracer during the run are left out of every frame: the merger, not friction, changes
    # their orbit
    ids = np.array(states["id"].to_pylist())
    mass_ps = np.array(states["mass_ps"].to_pylist())
    last = slice(frames["pl_offset"][-1], frames["pl_offset"][-1] + frames["npl"][-1])
    keep = ids[last][np.abs(mass_ps[last] / MB - 1) < 1e-6]
    heavy = np.isin(ids, keep)
    e_rms, i_rms = [], []
    for off, n in zip(frames["pl_offset"], frames["npl"], strict=True):
        sel = slice(off, off + n)
        r, v = rh[sel][heavy[sel]], vh[sel][heavy[sel]]
        h = np.cross(r, v)
        evec = np.cross(v, h) / (4 * np.pi**2) - r / np.linalg.norm(r, axis=1)[:, None]
        e_rms.append(np.sqrt(np.mean(np.sum(evec**2, axis=1))))
        i_rms.append(np.sqrt(np.mean(np.sum(h[:, :2] ** 2, axis=1) / np.sum(h**2, axis=1))))
    return np.array(e_rms), np.array(i_rms)


def _swarm(simdir: Path, gmtiny: float) -> Path:
    """Sixteen bodies of 1e-8 solar masses with rms eccentricity and inclination 5e-3 among 400 tracers, each standing for
    four planetesimals of 1e-9 solar masses at 1e-3, at 0.95-1.05 AU. Dynamical friction is the only statistical
    process. With gmtiny above the heavy mass every body is a tracer; with it between the two masses the heavy bodies
    are sub-embryos.
    """
    rng = np.random.default_rng(44)

    def orbits(n, rms):
        s = rms / np.sqrt(2)
        return {
            "a": rng.uniform(0.95, 1.05, n),
            "e": rng.rayleigh(s, n),
            "inc": np.rad2deg(rng.rayleigh(s, n)),
            "capom": rng.uniform(0, 360, n),
            "omega": rng.uniform(0, 360, n),
            "capm": rng.uniform(0, 360, n),
        }

    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=150.0,
        dt=0.01,
        istep_out=1500,
        dump_cadence=5,
        gmtiny=gmtiny,
        general_relativity=False,
        collision_model="merge",
        seed=[5, 6],
        verbose=False,
    )
    sim.clean()
    sim.set_lipad(
        nstat_ratio=4,
        density_ps=RHO * AU_CM**3 / MSUN_G,
        radius_frag_min=30e5 / AU_CM,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=True,
        fragmentation=False,
        migration=False,
        rmin_disk=0.9,
        rmax_disk=1.1,
        nbin_r=10,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"B{i:02d}" for i in range(NB)],
        **orbits(NB, 5e-3),
        mass=np.full(NB, MB),
        radius=np.full(NB, _radius(MB)),
        mass_ps=np.full(NB, MB),
    )
    sim.add_body(
        name=[f"S{i:03d}" for i in range(NT)],
        **orbits(NT, 1e-3),
        mass=np.full(NT, NPS * MS),
        radius=np.full(NT, _radius(MS)),
        mass_ps=np.full(NT, MS),
    )
    sim.save()
    return sim.simdir


@pytest.fixture
def tracer_swarm(tmp_path: Path) -> Path:
    return _swarm(tmp_path / "tracer", 4 * np.pi**2 * 2 * MB)


@pytest.fixture
def subembryo_swarm(tmp_path: Path) -> Path:
    return _swarm(tmp_path / "subembryo", 4 * np.pi**2 * 0.5 * MB)


@pytest.mark.parametrize("swarm", ["tracer_swarm", "subembryo_swarm"])
def test_friction_cools_the_heavy_bodies(swarm, request, tmp_path):
    """Heavy bodies lose random velocity to the swarm, whether they are binned tracers or sub-embryos, and keep it in a
    run without friction.
    """
    simdir = request.getfixturevalue(swarm)
    nofric = tmp_path / "nofric"
    shutil.copytree(simdir, nofric)
    _patch(nofric / "param.in", {"LIPAD_DYNAMICAL_FRICTION": "F"})
    for d in (simdir, nofric):
        run = _run(d, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr
    e_rms, i_rms = _rms_heavy(simdir / "data.swiftest")
    e_free, i_free = _rms_heavy(nofric / "data.swiftest")
    # With a few heavy bodies, less those that accrete a tracer, how much they cool varies a lot between initial
    # conditions: with eight, a single close encounter between two of them could decide the test (e_rms fell to 0.2-1.0
    # of its start). Sixteen give 0.57-0.74 over three sets of initial conditions. The comparison with the run without
    # friction is the sharper test
    assert e_rms[-1] < 0.9 * e_rms[0]
    assert i_rms[-1] < 0.9 * i_rms[0]
    assert e_rms[-1] < 0.9 * e_free[-1]
    assert i_rms[-1] < 0.9 * i_free[-1]


def test_ledger_and_angular_momentum(tracer_swarm, tmp_path):
    """The dynamical_friction ledger entry holds the energy friction removes, so what is left matches the error of a run
    without friction, and the z component of the angular momentum is conserved.
    """
    nofric = tmp_path / "nofric"
    shutil.copytree(tracer_swarm, nofric)
    _patch(nofric / "param.in", {"LIPAD_DYNAMICAL_FRICTION": "F"})
    for simdir in (tracer_swarm, nofric):
        run = _run(simdir, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr
    assert "dynamical_friction" not in _read(nofric / "data.swiftest" / "ledger.arrows")["name"].to_pylist()

    def changes(out):
        cons = _read(out / "conservation.arrows").to_pydict()
        te = np.array(cons["TE"])
        lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
        return te - te[0], lt - lt[0], te[0], lt[0]

    de, dl, e0, l0 = changes(tracer_swarm / "data.swiftest")
    de_free, dl_free, _, _ = changes(nofric / "data.swiftest")
    e_led, l_led = _ledger(tracer_swarm / "data.swiftest", "dynamical_friction")
    err_e = max(np.max(np.abs(de_free)), 4 * np.spacing(abs(e0)))
    assert e_led[-1] < 0
    assert -de[-1] > 30 * err_e
    assert np.max(np.abs(de - e_led)) < 2 * err_e
    err_l = np.max(np.linalg.norm(dl_free, axis=1))
    assert np.max(np.linalg.norm(dl - l_led, axis=1)) < 2 * err_l + 1e-12 * np.linalg.norm(l0)
    assert np.max(np.abs(l_led[:, 2])) < 1e-12 * abs(l0[2])


def test_threads_and_restart_reproduce_the_run(subembryo_swarm, tmp_path):
    """One thread and four give the same run, and a run restarted from a dump continues exactly as if it had not
    stopped.
    """
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(subembryo_swarm, four)
    shutil.copytree(subembryo_swarm, split)
    assert _run(subembryo_swarm, "param.in", threads=1).returncode == 0
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "75.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "150.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    for name in ("pl_states.arrows", "ledger.arrows"):
        ref = _read(subembryo_swarm / "data.swiftest" / name)
        assert _read(four / "data.swiftest" / name).equals(ref)
        assert _read(split / "data.swiftest" / name).equals(ref)
