"""
Bodies made by a collision partway through a SyMBA step must feel the bodies near them for the rest of the step.

The debris of a disrupted hit and run is launched from the target's surface partway through a step. Most of it is
slower than the escape speed, so it slows down and falls back. Before, the new bodies' encounters were found with the
encounter radii of the recursion level the collision was found at, which are much smaller than the debris arm, so most
of the debris coasted unpulled until the kick at the end of the step, and its motion depended on the step size. The
same collision run with a coarse and a fine step (Fraggle's random numbers fixed by the seed, so both make the same
debris) must give the same falls back onto the target, at the same times, and the same debris afterwards.
"""

import contextlib
import io

import astropy.constants as const
import astropy.units as u
import numpy as np
import pytest

import swiftest

TSTOP = 1.0e-3
DENSITY = 3000.0 * u.kg / u.m**3
GMASS = [1e-7, 1e-8]


def aimed(Gmass, b, speed, distance=10.0):
    """Position and velocity of a target and a projectile that strikes it with impact parameter ``b`` and impact speed
    ``speed`` (in units of the mutual escape speed), from ``distance`` contact radii away (see example 4.1).
    """
    gm = np.asarray(Gmass) * u.au**3 / u.yr**2
    contact = ((3 * gm / (4 * np.pi * const.G * DENSITY)) ** (1 / 3)).sum().to_value(u.au)
    vesc = np.sqrt(2 * gm.sum().to_value(u.au**3 / u.yr**2) / contact)
    vimp = speed * vesc
    start = distance * contact
    v0 = np.sqrt(vimp**2 - vesc**2 * (1.0 - contact / start))
    offset = b * contact * vimp / v0
    vcirc = 2 * np.pi
    rh = [[1.0, 0.0, 0.0], [1.0 + offset, -start, 0.0]]
    vh = [[0.0, vcirc, 0.0], [0.0, vcirc + v0, 0.0]]
    return rh, vh, contact, vesc


def run(simdir, nstep):
    rh, vh, *_ = aimed(GMASS, b=0.6, speed=2.5)
    with contextlib.redirect_stdout(io.StringIO()):
        sim = swiftest.Simulation(
            simdir=simdir,
            integrator="symba",
            rotation=True,
            collision_model="fraggle",
            encounter_save="trajectory",
            verbose=False,
            seed=12345,
        )
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=["Target", "Projectile"],
            Gmass=GMASS,
            rh=rh,
            vh=vh,
            rot=[[0.0, 0.0, 0.0]] * 2,
            density=[DENSITY.value] * 2 * DENSITY.unit,
        )
        sim.run(
            dt=TSTOP / nstep,
            tstop=TSTOP,
            istep_out=nstep,
            gmtiny=0.5 * GMASS[1],
            minimum_fragment_gmass=0.01 * GMASS[1],
            nfrag_reduction=10.0,
        )
    return sim


def final_states(sim):
    """Position and velocity of each body at the end, relative to the target (id 1)"""
    with contextlib.redirect_stdout(io.StringIO()):
        frame = sim.to_xarray().isel(time=-1)
    ids = np.asarray(frame.id)
    rh = np.asarray(frame.rh)
    vh = np.asarray(frame.vh)
    ok = np.isfinite(rh[:, 0])
    ids, rh, vh = ids[ok], rh[ok], vh[ok]
    k = np.where(ids == 1)[0][0]
    return {int(i): (r - rh[k], v - vh[k]) for i, r, v in zip(ids, rh, vh, strict=True) if i != 1}


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    return {n: run(tmp_path_factory.mktemp(f"midstep{n}"), n) for n in (4, 40)}


def test_falls_back_independent_of_step(runs):
    falls = {}
    for n, sim in runs.items():
        tree = sim.collision_tree
        assert len(tree) > 2, "the debris did not fall back onto the target"
        falls[n] = [(float(e.time), sorted(int(i) for i in e.before.id)) for e in tree]
    assert [f[1] for f in falls[4]] == [f[1] for f in falls[40]]
    tc = np.array([f[0] for f in falls[4]])
    tf = np.array([f[0] for f in falls[40]])
    assert tc == pytest.approx(tf, abs=1e-3 * TSTOP)


def test_debris_independent_of_step(runs):
    _, _, contact, vesc = aimed(GMASS, b=0.6, speed=2.5)
    sc, sf = final_states(runs[4]), final_states(runs[40])
    assert sc.keys() == sf.keys()
    assert len(sc) > 2
    for i in sc:
        rc, vc = sc[i]
        rf, vf = sf[i]
        assert np.linalg.norm(rc - rf) < 0.01 * contact
        assert np.linalg.norm(vc - vf) < 1e-3 * vesc
