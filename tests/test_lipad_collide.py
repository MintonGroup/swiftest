"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Statistical collisions in the SyMBA-LIPAD integrator: collisional damping of a ring of tracers, its "collisional_damping"
ledger entry, conservation of the z component of angular momentum, and results that do not depend on the number of
threads or on a restart. The comparison with a direct simulation of colliding bodies is gallery example 5.2.
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

NBODY = 300
RADIUS = 0.01  # AU: inflated so that every body collides several times in a thousand years
MASS = 1e-13  # solar masses: too small to stir the ring


def _run(simdir: Path, param_file: str, threads: int = 2) -> subprocess.CompletedProcess:
    code = f"from swiftest.core import driver; driver('lipad', '{param_file}', 'QUIET')"
    env = {**os.environ, "OMP_NUM_THREADS": str(threads)}
    return subprocess.run([sys.executable, "-c", code], cwd=simdir, capture_output=True, text=True, timeout=600, env=env)


def _rms(out: Path) -> tuple[np.ndarray, np.ndarray]:
    """Rms eccentricity and sine of inclination of the ring in each frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    rh = np.array(states["rh"].to_pylist())
    vh = np.array(states["vh"].to_pylist())
    e_rms, i_rms = [], []
    for off, n in zip(frames["pl_offset"], frames["npl"], strict=True):
        r, v = rh[off : off + n], vh[off : off + n]
        h = np.cross(r, v)
        evec = np.cross(v, h) / (4 * np.pi**2) - r / np.linalg.norm(r, axis=1)[:, None]
        e_rms.append(np.sqrt(np.mean(np.sum(evec**2, axis=1))))
        i_rms.append(np.sqrt(np.mean(np.sum(h[:, :2] ** 2, axis=1) / np.sum(h**2, axis=1))))
    return np.array(e_rms), np.array(i_rms)


def _ledger(out: Path, name: str) -> tuple[np.ndarray, np.ndarray]:
    ledger = _read(out / "ledger.arrows").to_pydict()
    rows = [i for i, n in enumerate(ledger["name"]) if n == name]
    return np.array([ledger["E"][i] for i in rows]), np.array([ledger["L"][i] for i in rows])


@pytest.fixture
def ring(tmp_path: Path) -> Path:
    """A ring of tracers between 4 and 6 AU with rms eccentricity 0.005 and inclination 0.0025, each standing for one
    planetesimal of radius RADIUS, with collisional damping as the only statistical process.
    """
    rng = np.random.default_rng(12)
    sim = swiftest.Simulation(
        simdir=tmp_path / "sim",
        integrator="lipad",
        tstop=1000.0,
        dt=0.2,
        istep_out=500,
        dump_cadence=5,
        gmtiny=4 * np.pi**2 * 1e-6,
        general_relativity=False,
        seed=[12345, 67890],  # the deviates are keyed on SEED, which is random if not set
        verbose=False,
    )
    sim.clean()
    sim.set_lipad(
        nstat_ratio=1,
        density_ps=MASS / (4 / 3 * np.pi * RADIUS**3),
        radius_frag_min=RADIUS / 10,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        rmin_disk=3.0,
        rmax_disk=8.0,
        nbin_r=20,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"P{i:03d}" for i in range(NBODY)],
        a=rng.uniform(4.0, 6.0, NBODY),
        e=rng.rayleigh(0.005 / np.sqrt(2), NBODY),
        inc=np.rad2deg(rng.rayleigh(0.0025 / np.sqrt(2), NBODY)),
        capom=rng.uniform(0, 360, NBODY),
        omega=rng.uniform(0, 360, NBODY),
        capm=rng.uniform(0, 360, NBODY),
        mass=np.full(NBODY, MASS),
        radius=np.full(NBODY, RADIUS),
        mass_ps=np.full(NBODY, MASS),
    )
    sim.save()
    return sim.simdir


def test_damping_lowers_e_over_i(ring):
    """Inelastic collisions damp the ring, and e_rms/i_rms falls from 2 (Levison, Duncan & Thommes 2012, Fig. 3)."""
    run = _run(ring, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    e_rms, i_rms = _rms(ring / "data.swiftest")
    assert e_rms[-1] < 0.8 * e_rms[0]
    assert i_rms[-1] < i_rms[0]
    assert e_rms[0] / i_rms[0] > 1.8
    assert e_rms[-1] / i_rms[-1] < 0.9 * e_rms[0] / i_rms[0]


def test_ledger_and_angular_momentum(ring, tmp_path):
    """The collisional_damping ledger entry holds the energy the collisions dissipate, so what is left matches the error
    of a run without collisions, and the z component of the angular momentum is conserved.
    """
    nocol = tmp_path / "nocol"
    shutil.copytree(ring, nocol)
    _patch(nocol / "param.in", {"LIPAD_COLLISIONAL_DAMPING": "F"})
    for simdir in (ring, nocol):
        run = _run(simdir, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr
    assert "collisional_damping" not in _read(nocol / "data.swiftest" / "ledger.arrows")["name"].to_pylist()

    def changes(out):
        cons = _read(out / "conservation.arrows").to_pydict()
        te = np.array(cons["TE"])
        lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
        return te - te[0], lt - lt[0], te[0], lt[0]

    de, dl, e0, l0 = changes(ring / "data.swiftest")
    de_free, dl_free, _, _ = changes(nocol / "data.swiftest")
    e_led, l_led = _ledger(ring / "data.swiftest", "collisional_damping")
    # The total energy is written to a few ulp, which exceeds the integration error of a run this short
    err_e = max(np.max(np.abs(de_free)), 4 * np.spacing(abs(e0)))
    assert e_led[-1] < 0
    assert abs(de[-1]) > 30 * err_e
    assert np.max(np.abs(de - e_led)) < 2 * err_e
    # The ledger's angular momentum matches the change in the system's, and its z component is zero to roundoff
    err_l = np.max(np.linalg.norm(dl_free, axis=1))
    assert np.max(np.linalg.norm(dl - l_led, axis=1)) < 2 * err_l + 1e-12 * np.linalg.norm(l0)
    assert np.max(np.abs(l_led[:, 2])) < 1e-12 * abs(l0[2])


def test_threads_and_restart_reproduce_the_run(ring, tmp_path):
    """The deviates are named by body, step and event, so one thread and four give the same run, and a run restarted
    from a dump continues exactly as if it had not stopped.
    """
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(ring, four)
    shutil.copytree(ring, split)
    assert _run(ring, "param.in", threads=1).returncode == 0
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "500.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "1000.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    for name in ("pl_states.arrows", "ledger.arrows"):
        ref = _read(ring / "data.swiftest" / name)
        assert _read(four / "data.swiftest" / name).equals(ref)
        assert _read(split / "data.swiftest" / name).equals(ref)
