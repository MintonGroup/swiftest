"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Growth and fragmentation in the SyMBA-LIPAD integrator: fast collisions grind tracers down to dust at the rate the
particle-in-a-box estimate gives, gentle ones merge planetesimals, the tracers' masses never change, and the results do
not depend on the number of threads or on a restart. The comparison with Levison, Duncan & Thommes (2012, Section 3.2)
is gallery example 5.5. The product test kernel of Wetherill (1990) reproduces the analytic solution of the
coagulation equation; the runaway growth test of Levison et al. (Section 3.3) is gallery example 5.6.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")

from test_lipad_collide import _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402

import swiftest  # noqa: E402

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 3.0 * AU_CM**3 / MSUN_G  # 3 g/cm^3 in solar masses per cubic AU
S_MIN = 1e5 / AU_CM  # smallest fragment, 1 km


def _ring(simdir: Path, ntracer, nps, radius_km, a, e_rms, i_rms, tstop, dt, seed) -> Path:
    """A ring of tracers whose planetesimals only collide: no damping, stirring or dynamical friction, so the
    velocities do not evolve (as in Levison et al. 2012, Section 3.2).
    """
    rng = np.random.default_rng(seed)
    s = radius_km * 1e5 / AU_CM
    m_ps = 4 / 3 * np.pi * RHO * s**3
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=dt,
        istep_out=int(round(tstop / dt / 10)),
        dump_cadence=5,
        gmtiny=4 * np.pi**2 * 2 * nps * m_ps,
        general_relativity=False,
        collision_model="merge",
        seed=[11, seed],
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
        fragmentation=True,
        rmin_disk=0.5 * a[0],
        rmax_disk=2.0 * a[1],
        nbin_r=40,
        nbin_s=20,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{k:04d}" for k in range(ntracer)],
        a=rng.uniform(*a, ntracer),
        e=rng.rayleigh(e_rms / np.sqrt(2), ntracer),
        inc=np.rad2deg(rng.rayleigh(i_rms / np.sqrt(2), ntracer)),
        capom=rng.uniform(0, 360, ntracer),
        omega=rng.uniform(0, 360, ntracer),
        capm=rng.uniform(0, 360, ntracer),
        mass=np.full(ntracer, nps * m_ps),
        radius=np.full(ntracer, s),
        mass_ps=np.full(ntracer, m_ps),
    )
    sim.save()
    return sim.simdir


def _frames(out: Path):
    """Tracer mass, planetesimal mass and planetesimal radius in each frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows")
    cols = {k: np.array(states[k].to_pylist()) for k in ("mass", "mass_ps", "radius_ps")}
    return [{k: v[off : off + n] for k, v in cols.items()} for off, n in zip(frames["pl_offset"], frames["npl"], strict=True)]


@pytest.fixture
def grinding_ring(tmp_path: Path) -> Path:
    """30 km planetesimals at 2.25-2.75 AU on orbits with e_rms = 0.2, i_rms = 0.0075: every collision turns both
    bodies to dust (Levison et al. 2012, Section 3.2, first test). 500 tracers of 46,000 planetesimals each.
    """
    return _ring(tmp_path / "grind", 500, 46000, 30.0, (2.25, 2.75), 0.2, 0.0075, 20000.0, 5.0, 32)


@pytest.fixture
def accreting_ring(tmp_path: Path) -> Path:
    """100 km planetesimals in a cold ring at 0.99-1.01 AU (e_rms = i_rms = 1e-3), where collisions are gentle and
    planetesimals merge. 200 tracers of 1000 planetesimals each.
    """
    return _ring(tmp_path / "accrete", 200, 1000, 100.0, (0.99, 1.01), 1e-3, 1e-3, 2000.0, 0.5, 33)


def test_grinding(grinding_ring):
    """The fraction of tracers ground to dust follows M / M0 = 1 / (1 + R t), with the collision rate R = 7.8e-6 per
    year per body found by sampling the population's positions and velocities directly. The tracers keep their mass.
    Their planetesimals shrink, apart from the rare pairs that meet slowly enough to merge.
    """
    run = _run(grinding_ring, "param.in", threads=4)
    assert run.returncode == 0, run.stdout + run.stderr
    frames = _frames(grinding_ring / "data.swiftest")
    s0 = frames[0]["radius_ps"][0]
    for fr in frames:
        assert np.sum(fr["mass"]) == pytest.approx(np.sum(frames[0]["mass"]), rel=1e-14)
        assert np.mean(fr["radius_ps"] > s0 * (1 + 1e-12)) < 0.02
    dust = frames[-1]["radius_ps"] < S_MIN
    expected = 1 - 1 / (1 + 7.8e-6 * 20000.0)
    sigma = np.sqrt(expected * (1 - expected) / dust.size)
    assert abs(dust.mean() - expected) < 4 * sigma + 0.2 * expected


def test_accretion(accreting_ring):
    """Gentle collisions merge planetesimals: the number of planetesimals falls, their sizes only grow (apart from the
    tiny loss of cratering), and the tracers keep their mass.
    """
    run = _run(accreting_ring, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    frames = _frames(accreting_ring / "data.swiftest")
    nps = [np.sum(fr["mass"] / fr["mass_ps"]) for fr in frames]
    assert nps[-1] < 0.9 * nps[0]
    assert np.all(np.diff(nps) <= 0)
    m0 = frames[0]["mass_ps"][0]
    assert np.all(frames[-1]["mass_ps"] > 0.999 * m0)
    assert np.all(frames[-1]["mass_ps"] <= frames[-1]["mass"] * (1 + 1e-14))
    assert np.sum(frames[-1]["mass"]) == pytest.approx(np.sum(frames[0]["mass"]), rel=1e-14)


def test_dust_discard(grinding_ring):
    """With LIPAD_DUST = DISCARD the ground-down tracers are removed, and their mass is booked to the ledger."""
    _patch(grinding_ring / "param.in", {"LIPAD_DUST": "DISCARD", "TSTOP": "5000.0"})
    run = _run(grinding_ring, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    frames = _frames(grinding_ring / "data.swiftest")
    assert frames[-1]["mass"].size < frames[0]["mass"].size
    assert np.all(frames[-1]["radius_ps"] >= S_MIN)
    ledger = _read(grinding_ring / "data.swiftest" / "ledger.arrows").to_pydict()
    gm = [g for name, g in zip(ledger["name"], ledger["GM"], strict=True) if name == "dust_discard"]
    states = _read(grinding_ring / "data.swiftest" / "pl_states.arrows")
    gu = states["Gmass"][0].as_py() / states["mass"][0].as_py()
    lost = np.sum(frames[0]["mass"]) - np.sum(frames[-1]["mass"])
    assert -gm[-1] / gu == pytest.approx(lost, rel=1e-10)


def test_threads_and_restart_reproduce_the_run(accreting_ring, tmp_path):
    """One thread and four give the same run, and a run restarted from a dump continues exactly as if it had not
    stopped.
    """
    four = tmp_path / "four"
    split = tmp_path / "split"
    shutil.copytree(accreting_ring, four)
    shutil.copytree(accreting_ring, split)
    assert _run(accreting_ring, "param.in", threads=1).returncode == 0
    assert _run(four, "param.in", threads=4).returncode == 0
    _patch(split / "param.in", {"TSTOP": "1000.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "2000.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    ref = _read(accreting_ring / "data.swiftest" / "pl_states.arrows")
    assert _read(four / "data.swiftest" / "pl_states.arrows").equals(ref)
    assert _read(split / "data.swiftest" / "pl_states.arrows").equals(ref)


def test_promotion(tmp_path):
    """Tracers whose planetesimals have grown to the tracer's whole mass become sub-embryos, their mass raised to just
    above GMTINY, with the changes in mass and energy (including the new gravitational pairs) booked to the "promotion"
    ledger entry. A tracer much lighter than GMTINY is not promoted.
    """
    rng = np.random.default_rng(3)
    sim = swiftest.Simulation(
        simdir=tmp_path / "promo",
        integrator="lipad",
        tstop=1.0,
        dt=0.01,
        istep_out=10,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[1, 2],
        verbose=False,
    )
    # Tracers just below GMTINY, as LIPAD requires
    m_tr = 1e-9
    gmtiny = sim.GU * m_tr * (1 + 1e-10)
    sim.set_parameter(gmtiny=gmtiny, verbose=False)
    sim.clean()
    sim.set_lipad(
        density_ps=RHO,
        radius_frag_min=S_MIN,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        rmin_disk=0.5,
        rmax_disk=2.0,
        nbin_r=20,
        nbin_s=10,
    )
    sim.add_solar_system_body("Sun")
    n = 11
    mass = np.array([m_tr] * 10 + [0.5 * m_tr])
    mass_ps = np.array([m_tr] * 5 + [m_tr / 10] * 5 + [0.5 * m_tr])  # the first five and the last stand for one body
    sim.add_body(
        name=[f"T{k:02d}" for k in range(n)],
        a=np.linspace(0.8, 1.6, n),
        e=np.full(n, 0.01),
        inc=np.full(n, 0.5),
        capom=rng.uniform(0, 360, n),
        omega=rng.uniform(0, 360, n),
        capm=rng.uniform(0, 360, n),
        mass=mass,
        radius=(3 * mass / (4 * np.pi * RHO)) ** (1 / 3),
        mass_ps=mass_ps,
    )
    sim.save()
    run = _run(sim.simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    assert "too light to be promoted" in run.stdout

    out = sim.simdir / "data.swiftest"
    states = _read(out / "pl_states.arrows")
    frames = _read(out / "frames.arrows").to_pydict()
    off, k = frames["pl_offset"][-1], frames["npl"][-1]
    ids = np.array(states["id"].to_pylist()[off : off + k])
    gm = np.array(states["Gmass"].to_pylist()[off : off + k])
    gm_by_id = dict(zip(ids, gm, strict=True))
    first = sorted(gm_by_id)  # ids in the order the bodies were added
    promoted = [gm_by_id[i] for i in first[:5]]
    assert np.all(np.array(promoted) >= gmtiny)
    assert np.all(np.array([gm_by_id[i] for i in first[5:]]) < gmtiny)

    ledger = _read(out / "ledger.arrows").to_pydict()
    rows = [i for i, name in enumerate(ledger["name"]) if name == "promotion"]
    dgm = ledger["GM"][rows[-1]]
    assert dgm == pytest.approx(5 * gmtiny * 3e-10, rel=1e-2)
    cons = _read(out / "conservation.arrows").to_pydict()
    te = np.array(cons["TE"])
    e_led = np.array([ledger["E"][i] for i in rows])
    # The new sub-embryo pairs change the energy, by more than the integration error of this short run
    assert e_led[-1] < 0
    assert abs((te[-1] - te[0]) - e_led[-1]) < 1e-2 * abs(e_led[-1])


def _product_kernel_ring(simdir: Path, ntracer: int, tstop: float) -> Path:
    """Tracers of planetesimals of mass m0 that only merge, under the kernel A_ij = gamma (m_i/m0)(m_j/m0), with
    gamma = 1 / (n0 yr) so that eta = gamma n0 t is the time in years.
    """
    rng = np.random.default_rng(5)
    m0 = 1e6 / MSUN_G
    n0 = 1e20
    mtr = n0 * m0 / ntracer
    s0 = (3 * m0 / (4 * np.pi * RHO)) ** (1 / 3)
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=0.01,
        istep_out=int(round(tstop / 0.01)),
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[12, 1],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * mtr * (1 + 1e-9), verbose=False)
    sim.set_lipad(
        nstat_ratio=1,
        density_ps=RHO,
        radius_frag_min=0.1 * s0,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        collision_kernel="PRODUCT",
        kernel_gamma=1 / n0,
        kernel_mass0=m0,
        rmin_disk=0.5,
        rmax_disk=1.5,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{k:04d}" for k in range(ntracer)],
        a=rng.uniform(0.99, 1.01, ntracer),
        e=np.full(ntracer, 1e-4),
        inc=np.full(ntracer, 1e-3),
        capom=rng.uniform(0, 360, ntracer),
        omega=rng.uniform(0, 360, ntracer),
        capm=rng.uniform(0, 360, ntracer),
        mass=np.full(ntracer, mtr),
        radius=np.full(ntracer, s0),
        mass_ps=np.full(ntracer, m0),
    )
    sim.save()
    return sim.simdir


def test_product_kernel(tmp_path):
    """Under the product kernel, starting from equal masses m0, the fraction of the mass in bodies of k m0 is
    k n_k / n0 = (k eta)^(k-1) exp(-k eta) / k! (Wetherill 1990), and the mass-weighted mean mass is m0 / (1 - eta).
    Each tracer stands for the mass in one size, so the fraction of tracers at each size estimates these fractions.
    The run does not depend on the number of threads.
    """
    eta = 0.5
    ring = _product_kernel_ring(tmp_path / "product", 1000, eta)
    four = tmp_path / "four"
    shutil.copytree(ring, four)
    run = _run(ring, "param.in", threads=1)
    assert run.returncode == 0, run.stdout + run.stderr
    assert _run(four, "param.in", threads=4).returncode == 0
    assert _read(four / "data.swiftest" / "pl_states.arrows").equals(_read(ring / "data.swiftest" / "pl_states.arrows"))

    frames = _frames(ring / "data.swiftest")
    k = np.rint(frames[-1]["mass_ps"] / frames[0]["mass_ps"][0])
    n = k.size
    for kk, expected in ((1, np.exp(-eta)), (2, eta * np.exp(-2 * eta)), (3, 1.5 * eta**2 * np.exp(-3 * eta))):
        sigma = np.sqrt(expected * (1 - expected) / n)
        assert abs(np.mean(k == kk) - expected) < 4 * sigma, kk
    assert np.mean(k) == pytest.approx(1 / (1 - eta), rel=0.1)
    assert np.sum(frames[-1]["mass"]) == pytest.approx(np.sum(frames[0]["mass"]), rel=1e-14)
