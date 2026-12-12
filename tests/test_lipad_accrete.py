"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Accretion of tracers by sub-embryos and embryos in the SyMBA-LIPAD integrator. As in LIPAD (routine
discard_mass_merge5_mtiny_nogen), a tracer that hits a larger body is always accreted whole, whatever the collision model.
A sub-embryo keeps its own velocity when it accretes a tracer, since the tracers have no direct dynamical effect on it;
the energy and angular momentum this takes from the system are booked to the "subembryo_accretion" ledger entry. A full
embryo conserves momentum.
"""

from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

M_SUB, M_TR = 1e-8, 5e-9  # sub-embryo and tracer masses (solar masses)
R_SUB = 1e-4  # sub-embryo radius (AU), large so that the collision happens within a few steps
DX, DV = 4e-4, 0.05  # starting separation of the tracer (AU) and its approach speed (AU/y)


def _pair(simdir: Path, collision_model: str = "merge", with_tracer: bool = True) -> Path:
    """A sub-embryo on a circular orbit at 1 AU, and a tracer just outside it that falls straight onto it."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=0.05,
        dt=0.0005,
        istep_out=10,
        dump_cadence=0,
        general_relativity=False,
        collision_model=collision_model,
        seed=[7, 8],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * 7e-9, verbose=False)
    sim.set_lipad(
        mass_embryo=1e-7,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        migration=False,
        nbin_r=10,
        nbin_s=10,
    )
    sim.add_solar_system_body("Sun")
    vc = np.sqrt(sim.GU * (1 + M_SUB))
    sim.add_body(name="S", rh=[1.0, 0.0, 0.0], vh=[0.0, vc, 0.0], mass=M_SUB, radius=R_SUB)
    if with_tracer:
        sim.add_body(
            name="T",
            rh=[1.0 + DX, 0.0, 0.0],
            vh=[-DV, vc, 0.0],
            mass=M_TR,
            radius=1e-5,
            mass_ps=M_TR / 1000,
        )
    sim.save()
    return sim.simdir


def _final(out: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Masses, heliocentric positions and velocities of the bodies in the last frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    off, n = frames["pl_offset"][-1], frames["npl"][-1]
    sl = slice(off, off + n)
    gm = np.array(states["Gmass"].to_pylist())[sl]
    return gm, np.array(states["rh"].to_pylist())[sl], np.array(states["vh"].to_pylist())[sl]


def _run_ok(simdir: Path) -> Path:
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    return simdir / "data.swiftest"


def test_subembryo_keeps_its_velocity(tmp_path):
    """A sub-embryo that accretes a tracer follows the orbit it would have followed alone, and the ledger books the energy
    and angular momentum the tracer carried away.
    """
    out = _run_ok(_pair(tmp_path / "pair"))
    alone = _run_ok(_pair(tmp_path / "alone", with_tracer=False))
    gm, rh, vh = _final(out)
    gm0, rh0, vh0 = _final(alone)
    assert len(gm) == 1
    assert gm[0] == pytest.approx(gm0[0] * (1 + M_TR / M_SUB), rel=1e-12)
    # The merged body starts at the center of mass, a fraction of DX away from the sub-embryo, and with its velocity
    assert np.linalg.norm(rh[0] - rh0[0]) < DX
    assert np.linalg.norm(vh[0] - vh0[0]) < 0.02 * DV * M_TR / (M_SUB + M_TR)

    # The energy and angular momentum the sub-embryo's pull gave the tracer on its way in, and those it carried away
    # when it was accreted, are in the ledger, so the books close
    cons = _read(out / "conservation.arrows").to_pydict()
    e_acc, l_acc = _ledger(out, "subembryo_accretion")
    e_enc, l_enc = _ledger(out, "subembryo_encounters")
    assert e_acc[-1] < 0.0
    lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
    assert np.max(np.linalg.norm(lt - lt[0] - l_acc - l_enc, axis=1)) < 1e-14 * np.linalg.norm(lt[0])
    te = np.array(cons["TE"]) - np.array(cons["E_collisions"]) - np.array(cons["E_untracked"])
    assert np.max(np.abs(te - te[0] - e_acc - e_enc)) < 1e-14 * abs(te[0])


def test_embryo_conserves_momentum(tmp_path):
    """A full embryo that accretes a tracer takes the center-of-mass velocity of the pair, and nothing is booked."""
    sim = _pair(tmp_path / "emb")
    _patch(sim / "param.in", {"LIPAD_GMEMBRYO": f"{4 * np.pi**2 * 9e-9:.16e}"})
    out = _run_ok(sim)
    alone = _run_ok(_pair(tmp_path / "alone", with_tracer=False))
    gm, _, vh = _final(out)
    _, _, vh0 = _final(alone)
    assert len(gm) == 1
    dv = vh[0] - vh0[0]
    # Slightly more than the bare momentum transfer, as the pair pull each other in before contact
    assert dv[0] == pytest.approx(-DV * M_TR / (M_SUB + M_TR), rel=0.1)
    e_led, _ = _ledger(out, "subembryo_accretion")
    assert np.all(e_led == 0.0)


def test_tracers_merge_under_fraggle(tmp_path):
    """With Fraggle as the collision model, a tracer hitting a sub-embryo still merges with it and makes no fragments."""
    out = _run_ok(_pair(tmp_path / "fraggle", collision_model="fraggle"))
    alone = _run_ok(_pair(tmp_path / "alone", with_tracer=False))
    gm, _, vh = _final(out)
    _, _, vh0 = _final(alone)
    assert len(gm) == 1
    assert np.linalg.norm(vh[0] - vh0[0]) < 0.02 * DV * M_TR / (M_SUB + M_TR)
