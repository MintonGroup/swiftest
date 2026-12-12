"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Embryo fragmentation in the SyMBA-LIPAD integrator (LIPAD_EMBRYO_FRAGMENTATION, LIPAD's lemfrag; routines
discard_mass_merge5_mtiny_nogen and _mtiny, emfrac_bounce and emfrac_update_nogen and _gen of Levison et al.'s
swift_lipadBC.f). A collision of two sub-embryos, or of a tracer with an embryo, either merges, bounces with an exchange
of mass once the bodies have separated, or disrupts both bodies into tracers. These tests set up head-on collisions of
two bodies of known masses and check each outcome: the masses the exchange leaves, the tracers it generates, the mass
lost by a disruption without generated tracers (booked to the "embryo_fragmentation" ledger entry), the closure of the
energy budget, and that the pending exchange survives a restart and does not depend on the number of threads.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

MTINY = 7e-9  # tracer mass limit (solar masses)
MTR = MTINY * (1 - 4e-15)  # mass of the tracers the collisions make (LIPAD's mtiny * (1 - TINY))
DT = 0.0005


def _radius(mass: float) -> float:
    """Radius (AU) of a body of the given mass (solar masses) and density 3 g/cm^3."""
    return (3 * mass * 1.98892e30 / (4 * np.pi * 3000.0)) ** (1 / 3) / 1.495978707e11


def _pair(simdir: Path, m1: float, m2: float, dv: float, generate: bool, seed: int = 7, istep_out: int = 10,
          tstop: float = 0.05, mass_ps2: float | None = None) -> Path:
    """Body A on a circular orbit at 1 AU, and body B just outside it moving straight at it with speed dv (AU/y)."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=DT,
        istep_out=istep_out,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[seed, 8],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * MTINY, verbose=False)
    sim.set_lipad(
        mass_embryo=1e-7,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        migration=False,
        nbin_r=10,
        nbin_s=10,
        embryo_fragmentation=True,
        emfrag_generate=generate,
    )
    sim.add_solar_system_body("Sun")
    r1, r2 = _radius(m1), _radius(m2)
    vc = np.sqrt(sim.GU)
    sim.add_body(name="A", rh=[1.0, 0.0, 0.0], vh=[0.0, vc, 0.0], mass=m1, radius=r1)
    kw = {"mass_ps": mass_ps2} if mass_ps2 else {}
    sim.add_body(name="B", rh=[1.0 + 3 * (r1 + r2), 0.0, 0.0], vh=[-dv, vc, 0.0], mass=m2, radius=r2, **kw)
    sim.save()
    return sim.simdir


def _masses(out: Path, frame: int) -> np.ndarray:
    """Masses (solar masses) of the bodies in a frame, the Sun left out, largest first."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows").to_pydict()
    off, n = frames["pl_offset"][frame], frames["npl"][frame]
    return np.sort(np.array(states["mass"][off : off + n]))[::-1]


def _ledger_rows(out: Path, name: str, column: str) -> np.ndarray:
    ledger = _read(out / "ledger.arrows").to_pydict()
    return np.array([ledger[column][i] for i, n in enumerate(ledger["name"]) if n == name])


def _energy_closure(out: Path) -> float:
    """Largest departure of the energy from its ledger, relative to the initial energy."""
    cons = _read(out / "conservation.arrows").to_pydict()
    te = np.array(cons["TE"]) - np.array(cons["E_collisions"]) - np.array(cons["E_untracked"])
    booked = sum(_ledger_rows(out, name, "E")
                 for name in ("embryo_fragmentation", "subembryo_accretion", "subembryo_encounters"))
    return float(np.max(np.abs(te - te[0] - booked)) / abs(te[0]))


def _log(simdir: Path) -> str:
    log = simdir / "collisions.log"
    return log.read_text() if log.exists() else ""


@pytest.mark.parametrize("generate", [False, True])
def test_bounce_exchanges_mass(tmp_path, generate):
    """Two sub-embryos of 1.71 and 1.43 tracer masses meet at 1 AU/y: they bounce, and once apart the impactor gives the
    target all but a tracer's mass, so it is left a tracer. Mass is conserved, and the energy budget closes."""
    m1, m2 = 1.2e-8, 1.0e-8
    simdir = _pair(tmp_path / "sim", m1, m2, dv=1.0, generate=generate, seed=1)
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"

    np.testing.assert_allclose(_masses(out, -1), [m1 + m2 - MTR, MTR], rtol=1e-12)
    assert "Exchange of mass" in _log(simdir)
    assert _energy_closure(out) < 1e-10


def test_outcome_can_be_a_merger(tmp_path):
    """The outcome is drawn: with another seed the same collision merges the pair."""
    m1, m2 = 1.2e-8, 1.0e-8
    simdir = _pair(tmp_path / "sim", m1, m2, dv=1.0, generate=False, seed=2)
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    np.testing.assert_allclose(_masses(simdir / "data.swiftest", -1), [m1 + m2], rtol=1e-12)
    assert "embryo fragmentation" not in _log(simdir)


@pytest.mark.parametrize(("generate", "ntracer"), [(False, 2), (True, 3)])
def test_disruption_makes_tracers(tmp_path, generate, ntracer):
    """At 3 AU/y the same pair is disrupted: both bodies become tracers. Without generated tracers the rest of the mass
    is lost and booked to the ledger; with them, the rest becomes tracers too, as many as whole tracer masses are left."""
    m1, m2 = 1.2e-8, 1.0e-8
    simdir = _pair(tmp_path / "sim", m1, m2, dv=3.0, generate=generate)
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"

    np.testing.assert_allclose(_masses(out, -1), [MTR] * ntracer, rtol=1e-12)
    assert "Disruption of A and B" in _log(simdir)
    frames = _read(out / "frames.arrows").to_pydict()
    gm = np.array(_read(out / "pl_states.arrows")["Gmass"].to_pylist())
    gm_frame = [gm[o : o + n].sum() for o, n in zip(frames["pl_offset"], frames["npl"])]
    np.testing.assert_allclose(_ledger_rows(out, "embryo_fragmentation", "GM")[-1], gm_frame[-1] - gm_frame[0],
                               rtol=1e-10)
    # The disrupted pair loses its mutual force for the rest of the step, as in LIPAD, which the ledger does not book
    assert _energy_closure(out) < 3e-10


@pytest.mark.parametrize(("generate", "expected"), [(False, [2e-7 + 6.9e-9 - MTR, MTR]),
                                                    (True, [2e-7 + 6.9e-9 - 2 * MTR, MTR, MTR])])
def test_tracer_erodes_an_embryo(tmp_path, generate, expected):
    """A tracer of single planetesimals hits an embryo at 5 AU/y and bounces off it, taking away mass: a tracer's mass
    of it without generated tracers, and one more tracer with them. Mass is conserved either way."""
    simdir = _pair(tmp_path / "sim", 2e-7, 6.9e-9, dv=5.0, generate=generate, mass_ps2=6.9e-12)
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"

    np.testing.assert_allclose(_masses(out, -1), expected, rtol=1e-12)
    np.testing.assert_allclose(_masses(out, -1).sum(), 2e-7 + 6.9e-9, rtol=1e-14)
    assert _energy_closure(out) < 5e-10


def test_restart_keeps_the_pending_exchange(tmp_path):
    """The bounce happens in the first step and the exchange at the start of the second, so a run stopped after one step
    has the exchange pending in its restart state, and the restarted run matches the continuous one bit for bit."""
    full = _pair(tmp_path / "full", 1.2e-8, 1.0e-8, dv=1.0, generate=True, seed=1, istep_out=1, tstop=10 * DT)
    part = tmp_path / "part"
    shutil.copytree(full, part)
    assert _run(full, "param.in").returncode == 0
    _patch(part / "param.in", {"TSTOP": f"{DT}"})
    assert _run(part, "param.in").returncode == 0
    pending = _read(part / "data.swiftest" / "pl_states.arrows").to_pydict()["emfrag_mass"]
    assert pending[-1] > 0.0 or pending[-2] > 0.0

    _patch(part / "param.restart.in", {"TSTOP": f"{10 * DT}"})
    run = _run(part, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    assert _read(part / "data.swiftest" / "pl_states.arrows").equals(_read(full / "data.swiftest" / "pl_states.arrows"))


def test_threads_reproduce_the_run(tmp_path):
    """The generated tracers are drawn from counter-based random numbers, so the run does not depend on the threads."""
    one = _pair(tmp_path / "one", 2e-7, 6.9e-9, dv=5.0, generate=True, mass_ps2=6.9e-12)
    four = tmp_path / "four"
    shutil.copytree(one, four)
    assert _run(one, "param.in", threads=1).returncode == 0
    assert _run(four, "param.in", threads=4).returncode == 0
    assert _read(four / "data.swiftest" / "pl_states.arrows").equals(_read(one / "data.swiftest" / "pl_states.arrows"))


def test_needs_the_merge_model(tmp_path):
    """Embryo fragmentation is a collision model of its own, so it cannot be combined with Fraggle."""
    simdir = _pair(tmp_path / "sim", 1.2e-8, 1.0e-8, dv=1.0, generate=False)
    _patch(simdir / "param.in", {"COLLISION_MODEL": "FRAGGLE"})
    run = _run(simdir, "param.in")
    assert run.returncode != 0
    assert "LIPAD_EMBRYO_FRAGMENTATION needs COLLISION_MODEL = MERGE" in " ".join((run.stdout + run.stderr).split())
