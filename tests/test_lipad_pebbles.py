"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Pebbles in the SyMBA-LIPAD integrator (LIPAD's short stopping times, LIPAD_SHORT_TSTOP): size bins whose planetesimals
move with the gas exert no dynamical friction, since they return to the gas flow faster than an encounter lasts; and
a run with pebbles, planetesimals and every statistical process closes its energy budget, and does not depend on the
number of threads or on a restart. With LIPAD_BONDI a sub-embryo captures pebbles at the gas-assisted (Bondi) radius,
far beyond its own radius, and is later given the angular momentum the pebbles did not give it.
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
RHO_G0 = 1.4e-9 * 1.6832e6  # Hayashi midplane gas density at 1 AU, in Msun / AU^3
S_PEB = 2e-12  # 30 cm pebbles: Omega t_s ~ 0.1 at 1 AU in the Hayashi nebula
GMTINY_MASS = 2e-9  # tracer / sub-embryo boundary, in solar masses
GAS_KEYS = {
    "LIPAD_GAS_DENSITY0": repr(RHO_G0),
    "LIPAD_DENSITY_PS": repr(RHO * 1.6832e6),
    # Pebbles must be above the smallest fragment size, or they are dust and take no part in the disk field
    "LIPAD_RADIUS_FRAG_MIN": "1e-14",
    "LIPAD_RADIUS_DUST": "1e-15",
}


def _radius(m: float) -> float:
    return (m * MSUN_G / (4 / 3 * np.pi * RHO)) ** (1 / 3) / AU_CM


def _orbits(rng: np.random.Generator, n: int, rms: float) -> dict[str, np.ndarray]:
    s = rms / np.sqrt(2)
    return {
        "a": rng.uniform(0.95, 1.05, n),
        "e": rng.rayleigh(s, n),
        "inc": np.rad2deg(rng.rayleigh(s / 2, n)),
        "capom": rng.uniform(0, 360, n),
        "omega": rng.uniform(0, 360, n),
        "capm": rng.uniform(0, 360, n),
    }


def _new_sim(simdir: Path, tstop: float) -> swiftest.Simulation:
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=0.01,
        istep_out=100,
        dump_cadence=1,
        compute_conservation_values=True,
        gmtiny=4 * np.pi**2 * GMTINY_MASS,
        general_relativity=False,
        collision_model="merge",
        seed=[11, 12],
    )
    sim.clean()
    sim.add_solar_system_body("Sun")
    return sim


def _add_tracers(sim, rng, n, mass, radius_ps, rms, prefix):
    orb = _orbits(rng, n, rms)
    sim.add_body(
        name=[f"{prefix}{k}" for k in range(n)],
        **orb,
        mass=np.full(n, mass),
        radius=np.full(n, _radius(mass)),
        radius_ps=np.full(n, radius_ps),
    )


@pytest.fixture
def pebble_swarm(tmp_path: Path) -> Path:
    """One sub-embryo of 1e-8 solar masses, with eccentricity 0.02, among 300 tracers of 30 cm pebbles (Omega t_s ~ 0.1)
    in the Hayashi nebula at 0.95-1.05 AU. Dynamical friction and gas drag are the only statistical processes.
    """
    rng = np.random.default_rng(5)
    sim = _new_sim(tmp_path / "sim", 20.0)
    sim.add_body(
        name=["S"], a=[1.0], e=[0.02], inc=[0.5], capom=[0.0], omega=[0.0], capm=[0.0], mass=[1e-8], radius=[_radius(1e-8)]
    )
    _add_tracers(sim, rng, 300, 1e-9, S_PEB, 1e-3, "P")
    sim.save()
    _patch(
        sim.simdir / "param.in",
        {
            **GAS_KEYS,
            "LIPAD_COLLISIONAL_DAMPING": "F",
            "LIPAD_FRAGMENTATION": "F",
            "LIPAD_VISCOUS_STIRRING": "F",
            "LIPAD_MIGRATION": "F",
            "LIPAD_GMEMBRYO": repr(float(sim.GU * 1e-6)),
            "LIPAD_RMIN_DISK": "0.5",
            "LIPAD_RMAX_DISK": "2.0",
            # Outputs, and so restarts, at the end of a statistical block (3 N-body steps)
            "ISTEP_OUT": "150",
        },
    )
    return sim.simdir


def _mixed_disk(simdir: Path) -> Path:
    """200 tracers of 30 cm pebbles and 200 tracers of 10 km planetesimals at 0.95-1.05 AU in the Hayashi nebula, with
    collisional damping, fragmentation, viscous stirring and dynamical friction, and LIPAD_SHORT_TSTOP on.
    """
    rng = np.random.default_rng(6)
    sim = _new_sim(simdir, 6.0)
    _add_tracers(sim, rng, 200, 1e-9, S_PEB, 1e-3, "P")
    _add_tracers(sim, rng, 200, 1e-9, 1e4 * 1e2 / AU_CM, 3e-3, "T")
    sim.save()
    _patch(
        sim.simdir / "param.in",
        {
            **GAS_KEYS,
            "LIPAD_SHORT_TSTOP": "T",
            "LIPAD_MIGRATION": "F",
            "LIPAD_GMEMBRYO": repr(float(sim.GU * 1e-6)),
            "LIPAD_RMIN_DISK": "0.5",
            "LIPAD_RMAX_DISK": "2.0",
            # Outputs, and so restarts, at the end of a statistical block (3 N-body steps)
            "ISTEP_OUT": "150",
        },
    )
    return sim.simdir


@pytest.fixture
def mixed_disk(tmp_path: Path) -> Path:
    return _mixed_disk(tmp_path / "sim")


def test_coupled_pebbles_exert_no_friction(pebble_swarm, tmp_path):
    """Without LIPAD_SHORT_TSTOP the pebbles cool the sub-embryo by dynamical friction. With it, their size bin moves with
    the gas, and since an encounter lasts at least 1 / Omega, longer than their stopping time, they exert none (LIPAD's
    DFCUT test).
    """
    coupled = tmp_path / "coupled"
    shutil.copytree(pebble_swarm, coupled)
    _patch(coupled / "param.in", {"LIPAD_SHORT_TSTOP": "T"})
    for simdir in (pebble_swarm, coupled):
        run = _run(simdir, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr
    e_free, _ = _ledger(pebble_swarm / "data.swiftest", "dynamical_friction")
    assert e_free[-1] < 0
    names = _read(coupled / "data.swiftest" / "ledger.arrows")["name"].to_pylist()
    if "dynamical_friction" in names:
        e_coupled, _ = _ledger(coupled / "data.swiftest", "dynamical_friction")
        assert np.all(e_coupled == 0.0)


def _energy_closure(out: Path) -> float:
    """Largest departure of the energy from its ledger, relative to the initial energy."""
    cons = _read(out / "conservation.arrows").to_pydict()
    te = np.array(cons["TE"]) - np.array(cons["E_collisions"]) - np.array(cons["E_untracked"])
    ledger = _read(out / "ledger.arrows").to_pydict()
    names = sorted(set(ledger["name"]))
    booked = sum(np.array([ledger["E"][i] for i, n in enumerate(ledger["name"]) if n == name]) for name in names)
    return float(np.max(np.abs(te - te[0] - booked)) / abs(te[0]))


def test_mixed_disk_budget_threads_and_restart(mixed_disk, tmp_path):
    """With pebbles and planetesimals together and every statistical process on, the energy budget closes, one thread
    and four give the same run, and a run restarted from a dump continues exactly as if it had not stopped.
    """
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(mixed_disk, four)
    shutil.copytree(mixed_disk, split)
    run = _run(mixed_disk, "param.in", threads=1)
    assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "3.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "6.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr

    out = mixed_disk / "data.swiftest"
    assert _energy_closure(out) < 1e-10
    for name in ("pl_states.arrows", "ledger.arrows"):
        ref = _read(out / name)
        assert _read(four / "data.swiftest" / name).equals(ref)
        assert _read(split / "data.swiftest" / name).equals(ref)


def _pebble_strip(simdir: Path) -> Path:
    """A sub-embryo of 1e-8 solar masses on a circular orbit at 1 AU, with 200 tracers of 30 cm pebbles in a strip just
    outside and ahead of it. The sub-embryo outruns the sub-Keplerian pebbles, which drift inward across its orbit. Gas
    drag is the only statistical process.
    """
    rng = np.random.default_rng(7)
    n = 200
    sim = _new_sim(simdir, 3.0)
    sim.add_body(name=["S"], a=[1.0], e=[0.0], inc=[0.0], capom=[0.0], omega=[0.0], capm=[0.0], mass=[1e-8], radius=[_radius(1e-8)])
    sim.add_body(
        name=[f"P{k}" for k in range(n)],
        a=rng.uniform(1.0, 1.006, n),
        e=rng.uniform(0.0, 1e-4, n),
        inc=rng.uniform(0.0, 1e-3, n),
        capom=np.zeros(n),
        omega=np.zeros(n),
        capm=rng.uniform(0.2, 2.0, n),
        mass=np.full(n, 1e-10),
        radius=np.full(n, _radius(1e-10)),
        radius_ps=np.full(n, S_PEB),
    )
    sim.save()
    _patch(
        sim.simdir / "param.in",
        {
            **GAS_KEYS,
            "LIPAD_SHORT_TSTOP": "T",
            "LIPAD_COLLISIONAL_DAMPING": "F",
            "LIPAD_FRAGMENTATION": "F",
            "LIPAD_VISCOUS_STIRRING": "F",
            "LIPAD_DYNAMICAL_FRICTION": "F",
            "LIPAD_MIGRATION": "F",
            "LIPAD_GMEMBRYO": repr(float(sim.GU * 1e-6)),
            "LIPAD_RMIN_DISK": "0.5",
            "LIPAD_RMAX_DISK": "2.0",
            # Outputs, and so restarts, at the end of a statistical block (3 N-body steps)
            "ISTEP_OUT": "150",
        },
    )
    return sim.simdir


@pytest.fixture
def pebble_strip(tmp_path: Path) -> Path:
    return _pebble_strip(tmp_path / "sim")


def test_bondi_capture_and_deferred_angular_momentum(pebble_strip, tmp_path):
    """Drag inside the N-body step lets the sub-embryo capture some pebbles on its own; with LIPAD_BONDI it captures more,
    at the gas-assisted radius. In both runs the sub-embryo is owed the z angular momentum of the coupled pebbles it
    accreted, less than its own since they orbit below the Keplerian speed, and receives part of it at each statistical
    step: the "pebble_angmom" ledger books a loss of L_z, and what is still owed is saved with the body. The energy budget
    closes, and the Bondi run does not depend on the number of threads or on a restart.
    """
    bondi = tmp_path / "bondi"
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(pebble_strip, bondi)
    _patch(bondi / "param.in", {"LIPAD_BONDI": "T"})
    shutil.copytree(bondi, four)
    shutil.copytree(bondi, split)
    for simdir in (pebble_strip, bondi):
        run = _run(simdir, "param.in", threads=1)
        assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "1.5"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "3.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr

    npl = {}
    for simdir in (pebble_strip, bondi):
        out = simdir / "data.swiftest"
        npl[simdir] = _read(out / "frames.arrows")["npl"].to_pylist()[-1]
        assert _energy_closure(out) < 1e-10
        _, L = _ledger(out, "pebble_angmom")
        assert L[-1][2] < 0
        states = _read(out / "pl_states.arrows")
        ids = np.array(states["id"].to_pylist())
        lz = np.array(states["lz_pending"].to_pylist())
        owed = lz[ids == 1]  # the sub-embryo
        assert owed[-1] < 0
    assert npl[bondi] < npl[pebble_strip] < 201

    ref = bondi / "data.swiftest"
    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(four / "data.swiftest" / name).equals(_read(ref / name))
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(_read(ref / "pl_states.arrows"))
    # The restarted gas-drag ledger can differ from the continuous one in its last bit, with LIPAD_BONDI and
    # LIPAD_SHORT_TSTOP off as well, although the states are bitwise equal: an open issue that predates the pebbles
    led_ref = _read(ref / "ledger.arrows").to_pydict()
    led = _read(split / "data.swiftest" / "ledger.arrows").to_pydict()
    assert led["name"] == led_ref["name"] and led["time"] == led_ref["time"]
    np.testing.assert_allclose(led["E"], led_ref["E"], rtol=1e-13, atol=0)
    np.testing.assert_allclose(np.array(led["L"]), np.array(led_ref["L"]), rtol=1e-13, atol=1e-30)


def _ledger_total(out: Path, name: str) -> float:
    """Total energy a ledger entry booked over the run, 0 if it was never registered."""
    E, _ = _ledger(out, name)
    return float(np.sum(np.abs(np.diff(E, prepend=0.0)))) if len(E) else 0.0


def test_small_planetesimals_only_sweep_up(pebble_swarm, tmp_path):
    """Below LIPAD_RADIUS_COLLIDE_MIN (LIPAD's rcmin) pebbles neither damp nor fragment in collisions: they grow by
    sweeping up the impactors they meet, their size bins stir nothing, and they feel no dynamical friction. With the
    pebbles above it, the same swarm damps, stirs and feels friction. Both runs close their energy budget, and the
    sweep-up run does not depend on the number of threads.
    """
    keys = {
        "LIPAD_COLLISIONAL_DAMPING": "T",
        "LIPAD_FRAGMENTATION": "T",
        "LIPAD_VISCOUS_STIRRING": "T",
        "LIPAD_FRAG_TAIL": "F",
        "LIPAD_SHORT_TSTOP": "T",
        "TSTOP": "6.0",
    }
    _patch(pebble_swarm / "param.in", keys)
    # The sub-embryo would accrete pebbles and feel their friction in both runs; only the tracers are compared here
    sweep = tmp_path / "sweep"
    four = tmp_path / "four"
    shutil.copytree(pebble_swarm, sweep)
    # Far above any size the pebbles reach by sweeping up
    _patch(sweep / "param.in", {"LIPAD_RADIUS_COLLIDE_MIN": "1e-6"})
    shutil.copytree(sweep, four)
    for simdir in (pebble_swarm, sweep):
        run = _run(simdir, "param.in", threads=1)
        assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0

    ref = pebble_swarm / "data.swiftest"
    out = sweep / "data.swiftest"
    for simdir in (ref, out):
        assert _energy_closure(simdir) < 1e-10
    assert _ledger_total(ref, "collisional_damping") > 0
    assert _ledger_total(ref, "viscous_stirring") > 0
    assert _ledger_total(out, "collisional_damping") == 0
    assert _ledger_total(out, "viscous_stirring") == 0

    states = _read(out / "pl_states.arrows")
    frames = _read(out / "frames.arrows").to_pydict()
    ids = np.array(states["id"].to_pylist())
    rps = np.array(states["radius_ps"].to_pylist())
    first = {i: r for i, r in zip(ids[: frames["npl"][0]], rps[: frames["npl"][0]], strict=True) if i > 1}
    off, n = frames["pl_offset"][-1], frames["npl"][-1]
    last = {i: r for i, r in zip(ids[off : off + n], rps[off : off + n], strict=True) if i > 1}
    grown = np.array([last[i] / first[i] for i in last])
    assert np.all(grown >= 1.0)  # no fragmentation
    assert np.any(grown > 1.0)  # but growth

    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(four / "data.swiftest" / name).equals(_read(out / name))


def _planetesimals_in_pebbles(simdir: Path) -> Path:
    """100 tracers of 100 km planetesimals and 200 tracers of 3 mm pebbles (Omega t_s ~ 1e-3) at 0.95-1.05 AU in the
    Hayashi nebula, with collisional damping and growth, and LIPAD_SHORT_TSTOP on. The pebbles stream past the
    planetesimals at about the headwind speed, slowly enough to be captured far beyond their radius.
    """
    rng = np.random.default_rng(8)
    sim = _new_sim(simdir, 3.0)
    _add_tracers(sim, rng, 200, 1e-9, S_PEB / 100, 1e-4, "P")
    _add_tracers(sim, rng, 100, 1e-9, 1e5 * 1e2 / AU_CM, 1e-3, "T")
    sim.save()
    _patch(
        sim.simdir / "param.in",
        {
            **GAS_KEYS,
            "LIPAD_RADIUS_FRAG_MIN": "1e-16",
            "LIPAD_RADIUS_DUST": "1e-17",
            "LIPAD_SHORT_TSTOP": "T",
            "LIPAD_VISCOUS_STIRRING": "F",
            "LIPAD_DYNAMICAL_FRICTION": "F",
            "LIPAD_MIGRATION": "F",
            "LIPAD_GMEMBRYO": repr(float(sim.GU * 1e-6)),
            "LIPAD_RMIN_DISK": "0.5",
            "LIPAD_RMAX_DISK": "2.0",
            # Outputs, and so restarts, at the end of a statistical block (3 N-body steps)
            "ISTEP_OUT": "150",
        },
    )
    return sim.simdir


def test_tracers_capture_pebbles_at_the_bondi_radius(tmp_path):
    """With LIPAD_BONDI and LIPAD_BONDI_RADIUS_MIN (LIPAD's lbondit and rbondmin), tracers of planetesimals at least
    that large capture pebbles at the gas-assisted radius, and grow several times faster than by geometric collisions. The energy
    budget closes, and the run does not depend on the number of threads or on a restart.
    """
    geo = _planetesimals_in_pebbles(tmp_path / "geo")
    bondi = tmp_path / "bondi"
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(geo, bondi)
    _patch(bondi / "param.in", {"LIPAD_BONDI": "T", "LIPAD_BONDI_RADIUS_MIN": "1e-9"})
    shutil.copytree(bondi, four)
    shutil.copytree(bondi, split)
    for simdir in (geo, bondi):
        run = _run(simdir, "param.in", threads=1)
        assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "1.5"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "3.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr

    growth = {}
    for simdir in (geo, bondi):
        out = simdir / "data.swiftest"
        assert _energy_closure(out) < 1e-10
        states = _read(out / "pl_states.arrows")
        frames = _read(out / "frames.arrows").to_pydict()
        off, n = frames["pl_offset"][-1], frames["npl"][-1]
        ids = np.array(states["id"].to_pylist())[off : off + n]
        mps = np.array(states["mass_ps"].to_pylist())[off : off + n]
        m0 = np.array(states["mass_ps"].to_pylist())[: frames["npl"][0]].max()
        growth[simdir] = np.mean(mps[ids > 200] / m0) - 1
    # The larger radius weakens the gravitational focusing, so the gain is less than the ratio of the cross sections
    assert growth[bondi] > 3 * growth[geo] > 0

    ref = bondi / "data.swiftest"
    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(four / "data.swiftest" / name).equals(_read(ref / name))
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(_read(ref / "pl_states.arrows"))
    led_ref = _read(ref / "ledger.arrows").to_pydict()
    led = _read(split / "data.swiftest" / "ledger.arrows").to_pydict()
    assert led["name"] == led_ref["name"] and led["time"] == led_ref["time"]
    np.testing.assert_allclose(led["E"], led_ref["E"], rtol=1e-13, atol=0)


def _pebble_layer(simdir: Path, tstop: float = 10.0) -> Path:
    """Tracers of three sizes at 0.95-1.05 AU in the Hayashi nebula, with gas drag as the only process: 100 of 3 mm
    pebbles (Omega t_s ~ 1e-3, moving at their terminal velocity), 100 of 30 cm pebbles (Omega t_s ~ 0.6, with drag in
    substeps of the drift), and 50 of 3 m boulders (with drag in the statistical step). In a laminar disk the 30 cm
    pebbles settle to the midplane within two orbits.
    """
    rng = np.random.default_rng(9)
    sim = _new_sim(simdir, tstop)
    _add_tracers(sim, rng, 100, 1e-9, S_PEB / 100, 4e-3, "A")
    _add_tracers(sim, rng, 100, 1e-9, S_PEB, 4e-3, "B")
    _add_tracers(sim, rng, 50, 1e-9, 10 * S_PEB, 4e-3, "C")
    sim.save()
    _patch(
        sim.simdir / "param.in",
        {
            **GAS_KEYS,
            "LIPAD_RADIUS_FRAG_MIN": "1e-16",
            "LIPAD_RADIUS_DUST": "1e-17",
            "LIPAD_SHORT_TSTOP": "T",
            "LIPAD_COLLISIONAL_DAMPING": "F",
            "LIPAD_FRAGMENTATION": "F",
            "LIPAD_VISCOUS_STIRRING": "F",
            "LIPAD_DYNAMICAL_FRICTION": "F",
            "LIPAD_MIGRATION": "F",
            "LIPAD_RMIN_DISK": "0.5",
            "LIPAD_RMAX_DISK": "2.0",
            # Outputs, and so restarts, at the end of a statistical block (3 N-body steps)
            "ISTEP_OUT": "150",
        },
    )
    return sim.simdir


def _z_rms(out: Path, lo: int, hi: int) -> np.ndarray:
    """Rms height of the tracers with ids lo to hi in each frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    z = np.array(states["rh"].to_pylist())[:, 2]
    ids = np.array(states["id"].to_pylist())
    rms = []
    for o, n in zip(frames["pl_offset"], frames["npl"], strict=True):
        sel = (ids[o : o + n] >= lo) & (ids[o : o + n] <= hi)
        rms.append(np.sqrt(np.mean(z[o : o + n][sel] ** 2)))
    return np.array(rms)


def test_turbulence_holds_up_the_pebble_layer(tmp_path):
    """Turbulent kicks (LIPAD_TURBULENCE) stop pebbles settling. With alpha turbulence the 30 cm pebbles, which collapse
    to the midplane in a laminar disk, hold a layer near H sqrt(alpha / 6 tau); the 6 is LIPAD's, whose
    isotropic kicks give each direction a sixth of D. The 3 mm pebbles diffuse upward instead of settling. Shear
    turbulence, as strong as needed to hold the layers at a midplane solid-to-gas ratio of one, holds a thinner layer,
    but with LIPAD_TURB_CUT it switches off once the layer passes that ratio, and the layer collapses. Every run closes
    its energy budget, and the alpha run, which uses the kicks of all three drag regimes, does not depend on the number
    of threads or on a restart.
    """
    lam = _pebble_layer(tmp_path / "lam")
    runs = {
        "alpha": {"LIPAD_TURBULENCE": "T", "LIPAD_TURB_ALPHA": "1e-3"},
        "shear": {"LIPAD_TURBULENCE": "T", "LIPAD_TURB_SHEAR": "T", "LIPAD_TURB_DENSITY_RATIO": "1.0", "LIPAD_TURB_CUT": "F"},
        "cut": {"LIPAD_TURBULENCE": "T", "LIPAD_TURB_SHEAR": "T", "LIPAD_TURB_DENSITY_RATIO": "1.0", "LIPAD_TURB_CUT": "T"},
    }
    dirs = {"lam": lam}
    for name, keys in runs.items():
        dirs[name] = tmp_path / name
        shutil.copytree(lam, dirs[name])
        _patch(dirs[name] / "param.in", keys)
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(dirs["alpha"], four)
    shutil.copytree(dirs["alpha"], split)
    for simdir in dirs.values():
        run = _run(simdir, "param.in", threads=1)
        assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "4.5"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "10.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr

    out = {name: simdir / "data.swiftest" for name, simdir in dirs.items()}
    for o in out.values():
        assert _energy_closure(o) < 1e-10
    E, _ = _ledger(out["alpha"], "turbulence")
    assert np.all(E[1:] != 0)

    mid = {name: _z_rms(o, 101, 200)[-1] for name, o in out.items()}  # the 30 cm pebbles
    assert mid["lam"] < 1e-8 and mid["cut"] < 1e-8
    H = 0.05 / np.sqrt(2)  # gas scale height at 1 AU
    tau = 0.6  # from the settling rate of the laminar run
    assert 0.5 < mid["alpha"] / (H * np.sqrt(1e-3 / (6 * tau))) < 2
    assert 1e-5 < mid["shear"] < 0.2 * mid["alpha"]
    small = {name: _z_rms(o, 1, 100) for name, o in out.items()}  # the 3 mm pebbles
    assert small["alpha"][-1] > 1.5 * small["lam"][-1]
    assert small["alpha"][-1] > small["alpha"][0]

    ref = out["alpha"]
    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(four / "data.swiftest" / name).equals(_read(ref / name))
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(_read(ref / "pl_states.arrows"))
    led_ref = _read(ref / "ledger.arrows").to_pydict()
    led = _read(split / "data.swiftest" / "ledger.arrows").to_pydict()
    assert led["name"] == led_ref["name"] and led["time"] == led_ref["time"]
    np.testing.assert_allclose(led["E"], led_ref["E"], rtol=1e-13, atol=0)


def _gen_schedule(simdir: Path, rng: np.random.Generator) -> np.ndarray:
    """Writes a generation file of 12 pebble tracers (two of them at once, one at t = 0, one after the end of the run)
    on circular orbits at 0.97-1.03 AU, and returns its times and radii.
    """
    t = np.array([0.0, 0.5, 1.2, 1.2, 2.0, 3.1, 4.5, 4.52, 6.0, 7.7, 9.9, 20.0])
    s = S_PEB * rng.uniform(0.5, 2.0, t.size)
    a = rng.uniform(0.97, 1.03, t.size)
    th = rng.uniform(0, 2 * np.pi, t.size)
    v = 2 * np.pi / np.sqrt(a)
    with (simdir / "gen.in").open("w") as f:
        f.write("# t  radius_ps  x y z vx vy vz\n")
        for k in range(t.size):
            xv = [a[k] * np.cos(th[k]), a[k] * np.sin(th[k]), 0.0, -v[k] * np.sin(th[k]), v[k] * np.cos(th[k]), 0.0]
            f.write(" ".join(repr(float(x)) for x in [t[k], s[k], *xv]) + "\n")
    return np.stack([t, s])


def test_scheduled_tracers_join_the_run(tmp_path):
    """Tracers listed in LIPAD_GEN_FILE join the run at the opening of the first statistical block at or after their
    time, with the planetesimal radius of their entry and the mass of the last tracer of the initial conditions. The
    energy and mass they bring are booked in the ledger entry "tracer_generation", so the budget closes. The run does not
    depend on the number of threads, and a run restarted between two entries generates the same tracers at the same
    times.
    """
    rng = np.random.default_rng(13)
    simdir = _pebble_layer(tmp_path / "gen")
    sched = _gen_schedule(simdir, rng)
    _patch(simdir / "param.in", {"LIPAD_GEN_FILE": "gen.in", "ISTEP_OUT": "30"})
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(simdir, four)
    shutil.copytree(simdir, split)
    run = _run(simdir, "param.in", threads=1)
    assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "4.5"})
    assert _run(split, "param.in").returncode == 0
    restart = (split / "param.restart.in").read_text()
    assert "LIPAD_GEN_NEXT" in restart and "LIPAD_GEN_MASS" in restart
    _patch(split / "param.restart.in", {"TSTOP": "10.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr

    out = simdir / "data.swiftest"
    frames = _read(out / "frames.arrows").to_pydict()
    t = np.array(frames["time"])
    npl = np.array(frames["npl"])
    # Blocks open every 3 steps of 0.01; an entry joins at the first opening at or after its time, after the frame of
    # that time is written
    opening = np.ceil(np.round(sched[0] / 0.03, 6)) * 0.03
    expected = 250 + np.array([np.sum(opening < tk - 1e-9) for tk in t])
    np.testing.assert_array_equal(npl, expected)

    states = _read(out / "pl_states.arrows")
    last = slice(frames["pl_offset"][-1], frames["pl_offset"][-1] + npl[-1])
    ids = np.array(states["id"].to_pylist())[last]
    mass = np.array(states["Gmass"].to_pylist())[last]
    radius_ps = np.array(states["radius_ps"].to_pylist())[last]
    new = ids > ids.min() + 249
    assert new.sum() == 11
    np.testing.assert_allclose(mass[new], mass[~new][-1], rtol=1e-14)
    np.testing.assert_allclose(np.sort(radius_ps[new]), np.sort(sched[1][:11]), rtol=1e-12)

    assert _energy_closure(out) < 1e-10
    E, _ = _ledger(out, "tracer_generation")
    assert E[-1] != 0

    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(four / "data.swiftest" / name).equals(_read(out / name))
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(_read(out / "pl_states.arrows"))


def _dust_disk(simdir: Path) -> Path:
    """100 tracers of 3 mm pebbles in a thin layer at 0.95-1.05 AU with gas drag, and 2000 tracers scheduled after the
    end of the run on the same ring, whose mass is the dust the pebbles sweep up. The dust lies in a layer a twentieth
    as thick as the gas, dense enough to double many of the pebbles within the run.
    """
    rng = np.random.default_rng(17)
    sim = _new_sim(simdir, 10.0)
    _add_tracers(sim, rng, 100, 1e-9, S_PEB / 100, 4e-4, "A")
    sim.save()
    n = 2000
    a = rng.uniform(0.95, 1.05, n)
    th = rng.uniform(0, 2 * np.pi, n)
    v = 2 * np.pi / np.sqrt(a)
    with (simdir / "gen.in").open("w") as f:
        for k in range(n):
            xv = [a[k] * np.cos(th[k]), a[k] * np.sin(th[k]), 0.0, -v[k] * np.sin(th[k]), v[k] * np.cos(th[k]), 0.0]
            f.write(" ".join(repr(float(x)) for x in [100.0, S_PEB / 100, *xv]) + "\n")
    _patch(
        simdir / "param.in",
        {
            **GAS_KEYS,
            "LIPAD_RADIUS_FRAG_MIN": "1e-16",
            "LIPAD_RADIUS_DUST": "1e-17",
            "LIPAD_SHORT_TSTOP": "T",
            "LIPAD_COLLISIONAL_DAMPING": "F",
            "LIPAD_FRAGMENTATION": "F",
            "LIPAD_VISCOUS_STIRRING": "F",
            "LIPAD_DYNAMICAL_FRICTION": "F",
            "LIPAD_MIGRATION": "F",
            "LIPAD_RMIN_DISK": "0.5",
            "LIPAD_RMAX_DISK": "2.0",
            "LIPAD_GEN_FILE": "gen.in",
            "LIPAD_DUST_ACCRETION": "T",
            "LIPAD_DUST_SCALE_RATIO": "0.05",
            "LIPAD_RADIUS_COLLIDE_MIN": "1e-12",
            "ISTEP_OUT": "150",
        },
    )
    return simdir


def _dust_reservoir(param_file: Path) -> tuple[float, int]:
    """Total dust in the reservoir and total cancelled entries written to a restart file (only blocks that hold something
    are written).
    """
    res, can = 0.0, 0
    for line in param_file.read_text().splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0].startswith("LIPAD_DUST_RESERVOIR_"):
            res += sum(float(x) for x in parts[1].split(","))
        elif len(parts) == 2 and parts[0].startswith("LIPAD_GEN_CANCEL_"):
            can += sum(int(x) for x in parts[1].split(","))
    return res, can


def test_pebbles_sweep_up_dust_and_split(tmp_path):
    """With LIPAD_DUST_ACCRETION, pebbles sweep up the dust of the tracers still to come in LIPAD_GEN_FILE, and a tracer
    whose mass has doubled is split into copies, each paid for by cancelling an entry still to come. The mass the
    tracers stand for (their mass times their growth by dust) plus the dust left in the reservoir does not change. The
    copies are booked in the ledger and the energy budget closes; the run does not depend on the number of threads or on
    a restart.
    """
    simdir = _dust_disk(tmp_path / "dust")
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(simdir, four)
    shutil.copytree(simdir, split)
    run = _run(simdir, "param.in", threads=1)
    assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "4.5"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "10.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr

    out = simdir / "data.swiftest"
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    mass = np.array(states["Gmass"].to_pylist())
    growth = np.array(states["dust_growth"].to_pylist())
    radius_ps = np.array(states["radius_ps"].to_pylist())
    first = slice(frames["pl_offset"][0], frames["pl_offset"][0] + frames["npl"][0])
    last = slice(frames["pl_offset"][-1], frames["pl_offset"][-1] + frames["npl"][-1])
    ncopy = frames["npl"][-1] - 100
    assert ncopy > 0
    assert radius_ps[last].max() > 1.2 * radius_ps[first].max()

    reservoir, cancel = _dust_reservoir(simdir / "param.restart.in")
    gm_tr = mass[first][0]
    assert cancel == ncopy
    swarm0 = mass[first].sum() + 2000 * gm_tr
    swarm1 = np.sum(mass[last] * growth[last]) + reservoir * gm_tr / 1e-9
    np.testing.assert_allclose(swarm1, swarm0, rtol=1e-12)
    assert reservoir < 2000 * 1e-9

    assert _energy_closure(out) < 1e-10
    E, _ = _ledger(out, "dust_accretion")
    assert E[-1] != 0

    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(four / "data.swiftest" / name).equals(_read(out / name))
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(_read(out / "pl_states.arrows"))
