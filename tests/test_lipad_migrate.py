"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Planetesimal-driven migration of sub-embryos in the SyMBA-LIPAD integrator (LIPAD routines smem_migr*, migr_*). A
sub-embryo in a cold ring of tracers several times its mass migrates through statistical encounters with the
planetesimals the tracers stand for. The tangential acceleration that drives it is booked to the "subembryo_migration"
ledger entry, which closes the books; the deviates are named by body, step and event, so the run does not depend on
the number of threads; and the migration state is saved with each body, so a restarted run continues exactly.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

M_EMB, M_TR, NTR = 2.0e-9, 1.9e-9, 300  # sub-embryo mass, tracer mass, number of tracers (solar masses)


def _ring(simdir: Path, e_sigma: float = 1e-3, tstop: float = 100.0) -> Path:
    """A sub-embryo of 2e-9 solar masses on a circular orbit at 1 AU in a ring of 300 tracers of 1.9e-9 solar masses at
    0.97-1.03 AU, each standing for 200 planetesimals, with the statistical operators other than migration off. The
    sub-embryo is given a tiny radius so that it accretes no tracer, and the migration rates are evaluated every 5 y.
    """
    rng = np.random.default_rng(2)
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=0.01,
        istep_out=1000,
        dump_cadence=1,
        general_relativity=False,
        collision_model="merge",
        seed=[5, 6],
        rmin=0.05,
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * 0.5 * (M_EMB + M_TR), verbose=False)
    sim.set_lipad(
        mass_embryo=10 * M_EMB,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        migration=True,
        migration_dt=5.0,
        nbin_r=20,
        nbin_s=10,
        rmin_disk=0.9,
        rmax_disk=1.1,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name="E", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=M_EMB, radius=1e-7)
    sim.add_body(
        name=[f"T{i:03d}" for i in range(NTR)],
        a=rng.uniform(0.97, 1.03, NTR),
        e=rng.rayleigh(e_sigma, NTR),
        inc=np.rad2deg(rng.rayleigh(e_sigma / 2, NTR)),
        capom=rng.uniform(0, 360, NTR),
        omega=rng.uniform(0, 360, NTR),
        capm=rng.uniform(0, 360, NTR),
        mass=np.full(NTR, M_TR),
        radius=np.full(NTR, 1e-6),
        mass_ps=np.full(NTR, M_TR / 200),
    )
    sim.save()
    return simdir


@pytest.fixture(scope="module")
def ring(tmp_path_factory) -> Path:
    simdir = _ring(tmp_path_factory.mktemp("migrate") / "ring")
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    return simdir


def _embryo_column(out: Path, col: str) -> np.ndarray:
    """A column of pl_states for the sub-embryo (id 1) in each frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows").to_pydict()
    vals = []
    for off, n in zip(frames["pl_offset"], frames["npl"], strict=True):
        ids = states["id"][off : off + n]
        vals.append(states[col][off + ids.index(1)])
    return np.array(vals)


def test_subembryo_migrates_and_ledger_closes(ring):
    """The sub-embryo is accelerated, and the energy and angular momentum the acceleration gives it are booked to the
    ledger, so that the total energy changes by exactly the ledger's amount.
    """
    out = ring / "data.swiftest"
    accel = _embryo_column(out, "migr_accel")
    assert np.any(accel[1:] != 0.0)
    count = _embryo_column(out, "migr_count")
    assert count[-1] >= 1

    cons = _read(out / "conservation.arrows").to_pydict()
    te = np.array(cons["TE"])
    lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
    # The energy changes only through the migration and the one-way encounter force of the sub-embryo on the tracers,
    # each booked to its own entry; every other operator is off
    e_mig, l_mig = _ledger(out, "subembryo_migration")
    e_enc, l_enc = _ledger(out, "subembryo_encounters")
    assert abs(e_mig[-1]) > 1e-10 * abs(te[0])
    assert np.max(np.abs(te - te[0] - e_mig - e_enc)) < 1e-13 * abs(te[0])
    assert np.max(np.abs(lt[:, 2] - lt[0, 2] - l_mig[:, 2] - l_enc[:, 2])) < 1e-13 * np.linalg.norm(lt[0])


def test_threads_and_restart_reproduce_the_run(ring, tmp_path):
    """The migration deviates are named by body, step and event, so four threads give the same run as two, and the
    migration state (the history of rates and the time of the next evaluation) is saved, so a run restarted from a dump
    continues exactly as if it had not stopped. The run is stopped at the end of a statistical block (3 N-body steps),
    since a restarted run starts a new block.
    """
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(ring, four)
    shutil.copytree(ring, split)
    for d in (four, split):
        shutil.rmtree(d / "data.swiftest")
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "60.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "100.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    for name in ("pl_states.arrows", "ledger.arrows"):
        ref = _read(ring / "data.swiftest" / name)
        assert _read(four / "data.swiftest" / name).equals(ref)
        assert _read(split / "data.swiftest" / name).equals(ref)


def test_hot_disk_does_not_drive_migration(tmp_path):
    """A sub-embryo migrates only among planetesimals colder than five of its Hill eccentricities (Minton & Levison
    2014, as in LIPAD's smem_migr_test). In a ring three times hotter than that, it gets no acceleration.
    """
    e_hill = (M_EMB / 3) ** (1 / 3)
    simdir = _ring(tmp_path / "hot", e_sigma=15 * e_hill / np.sqrt(2), tstop=20.0)
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"
    assert np.all(_embryo_column(out, "migr_accel") == 0.0)
    E, _ = _ledger(out, "subembryo_migration")
    assert np.all(E == 0.0)
