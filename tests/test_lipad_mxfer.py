"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Mass transfer between size bins in the SyMBA-LIPAD integrator (LIPAD_MASS_TRANSFER; LIPAD's mxfer): a tracer whose
planetesimals have grown by sweeping up planetesimals at least two size bins smaller turns tracers of those bins into
copies of its size, so that the mass it accreted leaves them.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
pa_ipc = pytest.importorskip("pyarrow.ipc")

from test_lipad_collide import _run  # noqa: E402
from test_lipad_io import _patch, _read, _write  # noqa: E402

import swiftest  # noqa: E402

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 3.0 * AU_CM**3 / MSUN_G  # 3 g/cm^3 in solar masses per cubic AU
KM = 1e5 / AU_CM
S_MIN = 1.0 * KM  # smallest fragment, 1 km
S_BIG = 100.0 * KM
S_SMALL = 5.0 * KM
NPS_BIG = 1000  # planetesimals of a big tracer; every tracer has the same mass
NBIN_S = 20


def _mps(s):
    return 4 / 3 * np.pi * RHO * s**3


def _ring(simdir: Path, nbig, nsmall, tstop, dt, seed, fragmentation=True, **lipad) -> Path:
    """A cold ring at 0.99-1.01 AU of tracers of 100 km planetesimals among tracers of 5 km ones, all of the same mass.
    Only collisions act (no damping, stirring or dynamical friction), and they are gentle, so the big planetesimals
    sweep up the small ones, which are 9 size bins below them.
    """
    rng = np.random.default_rng(seed)
    mtr = NPS_BIG * _mps(S_BIG)
    n = nbig + nsmall
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=dt,
        istep_out=int(round(tstop / dt / 4)),
        dump_cadence=2,
        gmtiny=4 * np.pi**2 * 2 * mtr,
        general_relativity=False,
        collision_model="merge",
        compute_conservation_values=True,
        seed=[17, seed],
        verbose=False,
    )
    sim.clean()
    sim.set_lipad(
        nstat_ratio=2,
        density_ps=RHO,
        radius_frag_min=S_MIN,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=fragmentation,
        migration=False,
        rmin_disk=0.5,
        rmax_disk=2.0,
        nbin_r=40,
        nbin_s=NBIN_S,
        **lipad,
    )
    sim.add_solar_system_body("Sun")
    s = np.r_[np.full(nbig, S_BIG), np.full(nsmall, S_SMALL)]
    sim.add_body(
        name=[f"T{k:04d}" for k in range(n)],
        a=rng.uniform(0.99, 1.01, n),
        e=rng.rayleigh(1e-3 / np.sqrt(2), n),
        inc=np.rad2deg(rng.rayleigh(1e-3 / np.sqrt(2), n)),
        capom=rng.uniform(0, 360, n),
        omega=rng.uniform(0, 360, n),
        capm=rng.uniform(0, 360, n),
        mass=np.full(n, mtr),
        radius=np.full(n, S_BIG),
        mass_ps=_mps(s),
    )
    sim.save()
    return sim.simdir


def _states(out: Path):
    """The columns of pl_states, split by frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    cols = {k: np.array(states[k].to_pylist()) for k in states.column_names if k not in ("info",)}
    return [{k: v[off : off + n] for k, v in cols.items()} for off, n in zip(frames["pl_offset"], frames["npl"], strict=True)]


def _seed_account(simdir: Path, frac: float, dm: float, ibig: int = 0) -> None:
    """Give the big tracer ibig of the initial conditions a mass transfer account: frac tracers' worth, with dm accreted
    from every size bin.
    """
    path = simdir / "init_cond.swiftest" / "pl_states.arrows"
    table = _read(path)
    n = table.num_rows
    row = table.column("id").to_pylist().index(ibig + 1)  # the Sun is id 0
    fr = np.ones(n)
    fr[row] = frac
    table = table.append_column("mxfer_frac", pa.array(fr))
    for k in range(1, NBIN_S + 1):
        col = np.zeros(n)
        col[row] = dm
        table = table.append_column(f"mxfer_dm_{k}", pa.array(col))
    _write(path, table)


@pytest.fixture
def seeded(tmp_path: Path) -> Path:
    """No collisions; one big tracer starts with an account of 3.5 tracers' worth, its growth taken from every size bin."""
    simdir = _ring(tmp_path / "seeded", 1, 60, 2.0, 0.5, 5, fragmentation=False, mass_transfer=True)
    _seed_account(simdir, 3.5, 1.0)
    return simdir


def test_seeded_account_turns_two_tracers(seeded):
    """An account of 3.5 tracers' worth turns int(3.5) - 1 = 2 small tracers into copies of the big tracer's size (to
    within the 1e-3 spread of LIPAD's RFAC). The account keeps the half tracer left over, and its per-bin masses shrink
    in proportion. Nothing else changes: no tracer's mass, orbit or other planetesimals.
    """
    run = _run(seeded, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    frames = _states(seeded / "data.swiftest")
    first, last = frames[0], frames[-1]
    assert "mxfer_frac" in last and "mxfer_dm_1" in last
    big = last["radius_ps"] > 50 * KM
    assert big.sum() == 3
    assert np.all(np.abs(last["radius_ps"][big] / S_BIG - 1) < 1e-2)
    ib = list(last["id"]).index(1)
    assert last["mxfer_frac"][ib] == pytest.approx(1.5)
    dm = np.array([last[f"mxfer_dm_{k}"][ib] for k in range(1, NBIN_S + 1)])
    assert np.allclose(dm, 0.5 / 2.5)
    # The copies start new accounts, and the others never had one
    assert np.all(np.delete(last["mxfer_frac"], ib) == 1.0)
    assert np.all(last["mass"] == first["mass"])
    small = ~big
    assert np.all(last["radius_ps"][small] == pytest.approx(S_SMALL, rel=1e-12))


@pytest.fixture
def accreting(tmp_path: Path) -> Path:
    """40 big tracers sweeping up the planetesimals of 400 small ones, with mass transfer on."""
    return _ring(tmp_path / "on", 40, 400, 6000.0, 0.5, 21, mass_transfer=True)


def test_accretion_turns_small_tracers(accreting, tmp_path):
    """Big planetesimals grow by sweeping up small ones. With mass transfer, small tracers become copies of the big
    ones, by about the number of tracers' worth the big ones accreted, and every account is settled to below 2. Without
    it, the small tracers stay small. The tracers keep their mass either way, and the energy is unchanged (no orbits
    move).
    """
    off = _ring(tmp_path / "off", 40, 400, 6000.0, 0.5, 21, mass_transfer=False)
    for simdir in (accreting, off):
        run = _run(simdir, "param.in", threads=4)
        assert run.returncode == 0, run.stdout + run.stderr
    on_last = _states(accreting / "data.swiftest")[-1]
    off_frames = _states(off / "data.swiftest")
    off_last = off_frames[-1]

    small_off = off_last["radius_ps"] < 20 * KM
    assert small_off.sum() == 400
    growth = off_last["mass_ps"][~small_off] / _mps(S_BIG)
    assert growth.mean() > 1.5  # enough growth from the small bins to need transfers

    big_on = on_last["radius_ps"] >= 20 * KM
    nturned = big_on.sum() - 40
    assert nturned > 0
    assert np.all(on_last["mxfer_frac"] < 2.0)
    # Accreted mass in tracers' worth: what was turned plus what the accounts still hold
    held = np.sum(on_last["mxfer_frac"][big_on] - 1.0)
    accreted_off = np.sum(growth - 1.0)
    # The copies keep growing, and the small tracers that are left are fewer, so the two runs are alike only roughly
    assert 0.5 * accreted_off < nturned + held < 2.0 * accreted_off
    assert np.sum(on_last["mass"]) == pytest.approx(np.sum(off_frames[0]["mass"]), rel=1e-14)
    ledger = _read(accreting / "data.swiftest" / "ledger.arrows").to_pydict()
    assert "mass_transfer" not in ledger["name"]


def test_threads_and_restart_reproduce_the_run(tmp_path):
    """One thread and four give the same run, and a run restarted from a dump continues exactly, the accounts included."""
    ref = _ring(tmp_path / "ref", 20, 200, 600.0, 0.5, 23, mass_transfer=True)
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(ref, four)
    shutil.copytree(ref, split)
    assert _run(ref, "param.in", threads=1).returncode == 0
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "300.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "600.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    expect = _read(ref / "data.swiftest" / "pl_states.arrows")
    assert np.any(np.array(expect["mxfer_frac"].to_pylist()) > 1.0)
    assert _read(four / "data.swiftest" / "pl_states.arrows").equals(expect)
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(expect)


def test_copies_move_with_sigma_a(tmp_path):
    """With LIPAD_MASS_TRANSFER_SIGMA_A, a copy moves to the orbit of the tracer it copies, and the z angular momentum it
    gains or loses is taken back from its neighbors, so the ledger entry "mass_transfer" books a change of energy but
    none of L_z (apart from the central body's reflex motion, of order m / M_sun).
    """
    simdir = _ring(tmp_path / "move", 1, 60, 2.0, 0.5, 7, fragmentation=False, mass_transfer=True, mass_transfer_sigma_a=1e-4)
    _seed_account(simdir, 3.5, 1.0)
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    frames = _states(simdir / "data.swiftest")
    last = frames[-1]
    big = last["radius_ps"] > 50 * KM
    assert big.sum() == 3
    ledger = _read(simdir / "data.swiftest" / "ledger.arrows").to_pydict()
    rows = [i for i, n in enumerate(ledger["name"]) if n == "mass_transfer"]
    assert rows
    E = ledger["E"][rows[-1]]
    L = np.array(ledger["L"][rows[-1]])
    assert E != 0.0
    # A copy moved by up to the ring's width of 0.02 AU changes its L_z by up to about m sqrt(GM / a) * 0.01 AU. Its
    # neighbors give that back exactly in heliocentric terms; the ledger's barycentric L keeps a part of order m / M_sun
    # of it (the reflex motion of the central body)
    lz_moved = 2 * last["mass"][0] * np.sqrt(4 * np.pi**2) * 0.01
    assert abs(L[2]) < 1e-4 * lz_moved
    # The copies sit on the big tracer's orbit, their semimajor axes spread by about 1e-4
    rh = np.array(list(last["rh"]))
    vh = np.array(list(last["vh"]))
    a = 1 / (2 / np.linalg.norm(rh, axis=1) - np.sum(vh**2, axis=1) / (4 * np.pi**2))
    ib = list(last["id"]).index(1)
    assert np.all(np.abs(a[big] / a[ib] - 1) < 1e-3)
