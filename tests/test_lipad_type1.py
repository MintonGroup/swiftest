"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Type I migration and damping by the gas disk in the SyMBA-LIPAD integrator. As in LIPAD (routine a_typeI), a body in the
gas disk feels the acceleration of Papaloizou & Larwood (2000) with the migration and damping times of Tanaka et al.
(2002) and Tanaka & Ward (2004). An embryo alone in the disk is compared with an independent integration of the same
equations of motion, and the energy and angular momentum the disk takes are booked to the "type1" ledger entry.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
solve_ivp = pytest.importorskip("scipy.integrate").solve_ivp

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
MEARTH = 3.0034896e-6
RHO0 = 1.4e-9 * AU_CM**3 / MSUN_G  # Hayashi midplane density at 1 AU, in solar masses per cubic AU
ALPHA, ZS0, FLARE = 2.75, 0.047, 1.25
M_EMB = MEARTH
A0, E0, I0 = 1.0, 0.03, 0.01  # initial semimajor axis (AU), eccentricity, inclination (rad)
TSTOP = 1000.0


def _embryo(simdir: Path, rin: float = 0.0, edge: float = 0.0) -> tuple[Path, float]:
    """An Earth-mass embryo on an eccentric, inclined orbit in a gas disk, with Type I as the only process."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=TSTOP,
        dt=0.01,
        tstep_out=50.0,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[1, 2],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * 1e-9, verbose=False)
    sim.set_lipad(
        mass_embryo=1e-7,
        gas_density0=RHO0,
        gas_density_index=ALPHA,
        gas_scale_height0=ZS0,
        gas_flare=FLARE,
        gas_rin=rin,
        gas_drag=False,
        type1=True,
        type1_edge_width=edge,
        type1_ca_edge=1.0,
        migration=False,
        nbin_r=10,
        nbin_s=10,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name="E", a=A0, e=E0, inc=np.rad2deg(I0), capom=30.0, omega=60.0, capm=0.0, mass=M_EMB, radius=4.26e-5)
    sim.save()
    return sim.simdir, sim.GU


def _accel(r, v, gm_cb, mu, sign=-1.0):
    """The Type I acceleration of LIPAD's a_typeI, written independently of the code."""
    gm = gm_cb * (1 + mu)
    rr = np.linalg.norm(r)
    a = 1 / (2 / rr - v @ v / gm)
    e = np.linalg.norm(np.cross(v, np.cross(r, v)) / gm - r / rr)
    zs = ZS0 * a**FLARE
    h = zs / (np.sqrt(2) * a)
    sigma = np.sqrt(np.pi) * RHO0 * a**-ALPHA * zs
    mud = sigma * a**2  # the central body has unit mass
    omega = np.sqrt(gm / a**3)
    beta = ALPHA - FLARE
    ta = h**2 / ((2.7 + 1.1 * beta) * mu * mud * omega)
    te = h**4 / (0.78 * mu * mud * omega)
    if sign < 0:
        erat = e / h
        ta *= (1 + (erat / 1.3) ** 5) / (1 - (erat / 1.1) ** 4)
        te *= 1 + 0.25 * erat**3
    ti = 1.4 * te
    acc = sign * v / (2 * ta) - 2 * (v @ r) * r / (rr**2 * te)
    acc[2] -= 2 * v[2] / ti
    return acc


def _elements(r, v, gm):
    rr = np.linalg.norm(r)
    h = np.cross(r, v)
    a = 1 / (2 / rr - v @ v / gm)
    e = np.linalg.norm(np.cross(v, h) / gm - r / rr)
    return a, e, np.arccos(h[2] / np.linalg.norm(h))


def test_embryo_migrates_and_damps(tmp_path):
    """The semimajor axis, eccentricity and inclination of the embryo follow an accurate integration of the same model,
    and the type1 ledger entry closes the books on energy and angular momentum.
    """
    simdir, gu = _embryo(tmp_path / "emb")
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"
    states = _read(out / "pl_states.arrows")
    rh, vh = np.array(states["rh"].to_pylist()), np.array(states["vh"].to_pylist())
    gm_cb = gu  # the Sun has unit mass
    mu = M_EMB * gu / gm_cb
    gm = gm_cb * (1 + mu)

    def rhs(_, y):
        r, v = y[:3], y[3:]
        return np.concatenate([v, -gm * r / np.linalg.norm(r) ** 3 + _accel(r, v, gm_cb, mu)])

    ref = solve_ivp(rhs, (0, TSTOP), np.concatenate([rh[0], vh[0]]), method="DOP853", rtol=1e-11, atol=1e-13)
    a0, e0, i0 = _elements(rh[0], vh[0], gm)
    a_ref, e_ref, i_ref = _elements(ref.y[:3, -1], ref.y[3:, -1], gm)
    a, e, inc = _elements(rh[-1], vh[-1], gm)
    # The disk moves the embryo inward and damps its eccentricity and inclination well within the run
    assert a_ref < a0 - 1e-3
    assert e_ref < 0.3 * e0
    assert i_ref < 0.3 * i0
    assert a == pytest.approx(a_ref, abs=1e-3 * (a0 - a_ref))
    assert e == pytest.approx(e_ref, rel=0.02)
    assert inc == pytest.approx(i_ref, rel=0.02)

    cons = _read(out / "conservation.arrows").to_pydict()
    e_led, l_led = _ledger(out, "type1")
    te = np.array(cons["TE"])
    assert e_led[-1] < 0.0
    assert np.max(np.abs(te - te[0] - e_led)) < 1e-12 * abs(te[0])
    # SyMBA itself lets the x and y components of the angular momentum drift slightly (by about 2e-9 of L here, and a
    # little differently on the orbit Type I gives), so the ledger is checked against the same run without Type I, to a
    # millionth of the change Type I makes
    off = tmp_path / "off"
    shutil.copytree(simdir, off, ignore=shutil.ignore_patterns("data.swiftest"))
    _patch(off / "param.in", {"LIPAD_TYPE1": "F"})
    run = _run(off, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr

    def residual(out, l_led):
        c = _read(out / "conservation.arrows").to_pydict()
        lt = np.array(c["L_orbit"]) + np.array(c["L_rot"]) + np.array(c["L_escape"])
        return lt - lt[0] - l_led, np.linalg.norm(lt[0])

    res_on, lnorm = residual(out, l_led)
    res_off, _ = residual(off / "data.swiftest", 0.0)
    assert np.linalg.norm(l_led[-1]) > 1e-4 * lnorm
    assert np.max(np.linalg.norm(res_on - res_off, axis=1)) < 1e-6 * np.linalg.norm(l_led[-1])


def test_outward_at_inner_edge(tmp_path):
    """Inside the inner edge of the gas disk, in the band of width type1_edge_width, the embryo migrates outward."""
    simdir, _ = _embryo(tmp_path / "edge", rin=1.05, edge=0.1)
    _patch(simdir / "param.in", {"TSTOP": "300.0"})
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    states = _read(simdir / "data.swiftest" / "pl_states.arrows")
    rh, vh = np.array(states["rh"].to_pylist()), np.array(states["vh"].to_pylist())
    gm = 4 * np.pi**2
    assert _elements(rh[-1], vh[-1], gm)[0] > _elements(rh[0], vh[0], gm)[0] + 1e-4
