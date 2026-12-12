"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Radial self-gravity of the tracer disk in the SyMBA-LIPAD integrator (LIPAD_SELF_GRAVITY). Tracers do not attract one
another in the N-body integration, so LIPAD adds the radial force of the tracer disk by a particle-mesh (PM) method
(Levison, Duncan & Thommes 2012, Section 2.2). Here a thin disk of tracers on circular orbits, with surface density
proportional to 1/r between 1 and 10 AU, is run for one statistical block with and without self-gravity. The difference
in velocity is compared with the radial force of the same smooth disk found by direct quadrature over rings, which shares
nothing with the PM method. The kernels themselves are compared with LIPAD's routines in tests/lipad
(verify_lipad_kernels, check 11).
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
special = pytest.importorskip("scipy.special")
integrate = pytest.importorskip("scipy.integrate")

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

NBODY = 4000
RIN, ROUT = 1.0, 10.0
MDISK = 1e-4  # solar masses
DT, NSTAT = 1e-3, 2


def _disk(simdir: Path, ecc: float = 0.0, nblock: int = 1) -> tuple[Path, float]:
    """Tracers on coplanar orbits evenly spaced in a (circular by default), so the surface density is proportional to
    1/r, run for nblock statistical blocks.
    """
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=nblock * NSTAT * DT,
        dt=DT,
        tstep_out=nblock * NSTAT * DT / min(nblock, 10),
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[3, 4],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * 1e-7, verbose=False)
    sim.set_lipad(
        nstat_ratio=NSTAT,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        migration=False,
        self_gravity=True,
        rmin_disk=0.5,
        rmax_disk=20.0,
        nbin_r=100,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    a = RIN + (ROUT - RIN) * (np.arange(NBODY) + 0.5) / NBODY
    sim.add_body(
        name=[f"T{i:04d}" for i in range(NBODY)],
        a=a,
        e=np.full(NBODY, ecc),
        inc=np.zeros(NBODY),
        capom=np.zeros(NBODY),
        omega=np.degrees(np.arange(NBODY) * 2.0) % 360,
        capm=np.degrees(np.arange(NBODY) * np.pi * (3 - np.sqrt(5))) % 360,
        mass=np.full(NBODY, MDISK / NBODY),
        radius=np.full(NBODY, 1e-8),
        mass_ps=np.full(NBODY, MDISK / NBODY),
    )
    sim.save()
    return sim.simdir, sim.GU


def _final_state(out: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    off, n = frames["pl_offset"][-1], frames["npl"][-1]
    ids = np.array(states["id"].to_pylist()[off : off + n])
    rh = np.array(states["rh"].to_pylist()[off : off + n])
    vh = np.array(states["vh"].to_pylist()[off : off + n])
    order = np.argsort(ids)
    return ids[order], rh[order], vh[order]


def _direct_ar(r: np.ndarray, gu: float) -> np.ndarray:
    """In-plane radial acceleration of the smooth disk, from the potential of rings (complete elliptic integral K),
    differenced at r(1 -+ h).
    """
    sigma_r = MDISK / (2 * np.pi * (ROUT - RIN))  # Sigma(r') r' is constant

    def phi(x: float) -> float:
        def f(rp: float) -> float:
            m1 = ((x - rp) / (x + rp)) ** 2  # 1 - k^2, exact even next to the singularity at rp = x
            if m1 == 0.0:
                return 0.0
            return -2 * np.pi * sigma_r * 2 * gu * special.ellipkm1(m1) / (np.pi * (x + rp))

        pts = [x] if RIN < x < ROUT else None
        return integrate.quad(f, RIN, ROUT, points=pts, limit=400, epsabs=0, epsrel=1e-10)[0]

    h = 1e-3
    return np.array([-(phi(x * (1 + h)) - phi(x * (1 - h))) / (2 * h * x) for x in r])


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> tuple[Path, Path, float]:
    base = tmp_path_factory.mktemp("selfgrav")
    simdir, gu = _disk(base / "on")
    off = base / "off"
    shutil.copytree(simdir, off)
    _patch(off / "param.in", {"LIPAD_SELF_GRAVITY": "F"})
    for d in (simdir, off):
        res = _run(d, "param.in")
        assert res.returncode == 0, res.stdout + res.stderr
    return simdir, off, gu


def test_force_matches_direct_quadrature(runs):
    on, off, gu = runs
    ids, rh, vh_on = _final_state(on / "data.swiftest")
    ids_off, _, vh_off = _final_state(off / "data.swiftest")
    assert np.array_equal(ids, ids_off)
    rcyl = np.hypot(rh[:, 0], rh[:, 1])
    dv = vh_on - vh_off
    dvr = (dv[:, 0] * rh[:, 0] + dv[:, 1] * rh[:, 1]) / rcyl
    assert np.max(np.abs(dv[:, 2])) < 1e-9 * np.max(np.abs(dvr))  # the force is in the plane

    # Away from the sharp edges of the disk, where the force has a logarithmic peak the PM grid does not resolve
    sel = (rcyl > 2.0) & (rcyl < 8.0)
    rtest = np.geomspace(2.0, 8.0, 13)
    ar_direct = _direct_ar(rtest, gu)
    ar_pm = np.interp(rtest, rcyl[sel][np.argsort(rcyl[sel])], (dvr[sel] / (NSTAT * DT))[np.argsort(rcyl[sel])])
    assert np.all(np.isfinite(ar_direct))
    scale = np.max(np.abs(ar_direct))
    # The PM grid has 100 annuli over a factor of 40 in r; it agrees with the smooth disk to about 1%
    np.testing.assert_allclose(ar_pm, ar_direct, rtol=0, atol=0.025 * scale)


@pytest.fixture(scope="module")
def eccentric(tmp_path_factory) -> tuple[Path, Path]:
    """As runs, but on orbits with e = 0.1, so that the radial kicks change the energy at first order, for 50 blocks."""
    base = tmp_path_factory.mktemp("selfgrav_ecc")
    on, _ = _disk(base / "on", ecc=0.1, nblock=50)
    off = base / "off"
    shutil.copytree(on, off)
    _patch(off / "param.in", {"LIPAD_SELF_GRAVITY": "F"})
    for d in (on, off):
        res = _run(d, "param.in")
        assert res.returncode == 0, res.stdout + res.stderr
    return on, off


def test_ledger_books_the_kicks(eccentric):
    on, off = eccentric
    assert "self_gravity" not in _read(off / "data.swiftest" / "ledger.arrows")["name"].to_pylist()

    def changes(out):
        cons = _read(out / "conservation.arrows").to_pydict()
        te = np.array(cons["TE"])
        lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
        return te - te[0], lt - lt[0], te[0], lt[0]

    de, dl, e0, l0 = changes(on / "data.swiftest")
    de_free, _, _, _ = changes(off / "data.swiftest")
    e_led, l_led = _ledger(on / "data.swiftest", "self_gravity")
    err_e = max(np.max(np.abs(de_free)), 4 * np.spacing(abs(e0)))
    # The disk's pull changes the energy of the tracers, and the ledger accounts for all of it
    assert abs(de[-1]) > 30 * err_e
    assert np.max(np.abs(de - e_led)) < 2 * err_e
    # A radial force changes no angular momentum about the z axis
    assert np.max(np.abs(l_led[:, 2])) < 1e-12 * abs(l0[2])
    assert np.max(np.abs(dl[:, 2])) < 1e-12 * abs(l0[2])


def test_threads_reproduce_the_run(eccentric, tmp_path):
    on, _ = eccentric
    one = tmp_path / "one"
    shutil.copytree(on, one)
    shutil.rmtree(one / "data.swiftest")
    res = _run(one, "param.in", threads=1)
    assert res.returncode == 0, res.stdout + res.stderr
    four = tmp_path / "four"
    shutil.copytree(one, four)
    shutil.rmtree(four / "data.swiftest")
    res = _run(four, "param.in", threads=4)
    assert res.returncode == 0, res.stdout + res.stderr
    _, _, v1 = _final_state(one / "data.swiftest")
    _, _, v4 = _final_state(four / "data.swiftest")
    _, _, v2 = _final_state(on / "data.swiftest")
    assert np.array_equal(v1, v4) and np.array_equal(v1, v2)
