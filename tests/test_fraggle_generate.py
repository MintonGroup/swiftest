"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of the Fraggle fragment generator. Each case collides two rocky bodies on a heliocentric orbit through SyMBA and
checks the bodies that come out of the collision, from the collision record:

- mass, the velocity of the center of mass, and the angular momentum about it are conserved;
- energy is lost, by no more than the loss the regime model allows (and exactly that loss for a merger);
- no fragment is lighter than the minimum fragment mass, spins faster than the spin limit, or overlaps another;
- the same seed gives the same fragments;
- the debris of a hit and run starts along the projectile's path, stretching homologously;
- the two bodies of a hit and run that makes no debris leave on the relative orbit of Cambioni et al. (2019);
- a hit and run spins up the runner and the target, splitting the angular momentum they take up by their radii.
"""

import functools
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import core

sys.path.insert(0, str(Path(__file__).parent))
import fraggle_harness as fh  # noqa: E402

GM_TARGET = 1.0e-7  # About 6000 km^3/s^2 (a ~280 km body at 3000 kg/m^3)
MIN_FRAG_RATIO = 0.01  # Minimum fragment mass in units of the smaller body

# Projectile to target mass ratio, impact parameter, speed over the mutual escape speed, spin, and expected regime
SPIN = [[0.0, 0.0, 2.0e5], [0.0, 0.0, -1.0e5]]  # deg/y
CASES = {
    "disruption_headon": (1.0, 0.0, 3.0, None, "Disruption"),
    "disruption_small_projectile": (0.1, 0.0, 3.0, None, "Disruption"),
    "disruption_oblique": (0.1, 0.5, 6.0, None, "Disruption"),
    "supercatastrophic_headon": (1.0, 0.0, 6.0, None, "Supercatastrophic"),
    "supercatastrophic_oblique_spinning": (1.0, 0.5, 6.0, SPIN, "Supercatastrophic"),
    "hitandrun_disruptive": (0.1, 0.85, 3.0, None, "Hit and Run"),
    "hitandrun_small_projectile": (0.01, 0.85, 6.0, None, "Hit and Run"),
    "hitandrun_pure": (1.0, 0.5, 3.0, None, "Hit and Run"),
    "hitandrun_runner": (1.0, 0.85, 3.0, None, "Hit and Run"),
    "hitandrun_runner_small": (0.3, 0.85, 2.0, None, "Hit and Run"),
    "merge": (0.1, 0.5, 1.5, None, "Merge"),
    "merge_spinning": (0.1, 0.5, 1.5, SPIN, "Merge"),
}


@functools.cache
def outcome(name, seed=None, min_frag_ratio=MIN_FRAG_RATIO, bounce_mass_ratio=None, fragment_reference_gmass=None, fragment_max=None):
    ratio, b, speed, rot, _ = CASES[name]
    with tempfile.TemporaryDirectory() as simdir:
        return fh.run_collision(
            simdir,
            [GM_TARGET, ratio * GM_TARGET],
            b,
            speed,
            rot=rot,
            seed=seed,
            min_frag_ratio=min_frag_ratio,
            bounce_mass_ratio=bounce_mass_ratio,
            fragment_reference_gmass=fragment_reference_gmass,
            fragment_max=fragment_max,
        )


@pytest.mark.parametrize("name", CASES)
def test_regime(name):
    assert outcome(name).regime.startswith(CASES[name][-1])


@pytest.mark.parametrize("name", CASES)
def test_conservation(name):
    """Mass, the motion of the center of mass, and the angular momentum about it are conserved."""
    o = outcome(name)
    assert o.after.mtot == pytest.approx(o.before.mtot, rel=1e-14)
    vimp = np.linalg.norm(o.before.vh[1] - o.before.vh[0])
    assert np.linalg.norm(o.after.vcom - o.before.vcom) < 1e-10 * vimp
    # Fraggle removes the angular momentum its solver leaves (up to 1e-6) exactly
    assert o.dL < 1e-10, f"angular momentum changed by {o.dL:.2e} of mu (R1 + R2) Vimp"


@pytest.mark.parametrize("name", CASES)
def test_energy_loss(name):
    """
    The collision loses the energy Qloss set by the regime model, as the system records it: exactly for a merger, and for
    fragments after Fraggle corrects its solution against the energy of the whole system. A hit and run that leaves the
    bodies untouched loses nothing.
    """
    o = outcome(name)
    loss = -o.delta_energy
    if o.Qloss == 0.0:
        ke = 0.5 * o.before.mass.prod() / o.before.mtot * np.linalg.norm(o.before.vh[1] - o.before.vh[0]) ** 2
        assert abs(loss) < 1e-8 * ke
    else:
        assert "failed to converge" not in o.log
        assert loss == pytest.approx(o.Qloss, rel=1e-8), f"lost {loss / o.Qloss:.10f} of Qloss"


@pytest.mark.parametrize("name", CASES)
def test_fragments_are_physical(name):
    """No fragment is below the minimum mass, spins faster than the spin limit, or overlaps another body."""
    o = outcome(name)
    min_gmfrag = MIN_FRAG_RATIO * min(o.before.Gmass)
    new = ~np.isin(np.round(o.after.Gmass, 30), np.round(o.before.Gmass, 30))  # Bodies that came out of the collision
    assert np.all(o.after.Gmass[new] >= min_gmfrag * (1.0 - 1e-10))
    assert np.all(np.linalg.norm(o.after.rot, axis=1) <= fh.MAX_ROT * (1.0 + 1e-12))
    if np.any(new):  # A collision that leaves the bodies as they were also leaves them touching as they were
        assert o.after.min_separation() >= 1.0 - 1e-9


def test_fragment_count_respects_minimum_mass():
    """
    The debris of a grazing hit and run is a small fraction of the projectile. The number of fragments is limited so that
    each is at least the minimum fragment mass, instead of splitting the debris into dozens of fragments below it.
    """
    o = outcome("hitandrun_disruptive")
    assert 3 <= len(o.after.Gmass) <= 20


def test_unresolvable_disruption_bounces():
    """
    A disruption whose debris would be lighter than the minimum fragment mass bounces the two bodies instead, losing the
    energy the regime model sets.
    """
    o = outcome("disruption_small_projectile", min_frag_ratio=0.5)
    assert o.regime.startswith("Disruption")
    assert "Bouncing the bodies instead" in o.log
    np.testing.assert_allclose(np.sort(o.after.Gmass), np.sort(o.before.Gmass), rtol=1e-14)
    # The bounce removes the energy the disruption would have lost, as far as the approach along the line of centers allows.
    # It conserves momentum and angular momentum. The bodies are separated so that they just touch, which changes the
    # potential energy slightly.
    vimp = np.linalg.norm(o.before.vh[1] - o.before.vh[0])
    assert np.linalg.norm(o.after.vcom - o.before.vcom) < 1e-10 * vimp
    assert o.dL < 1e-10
    ke = 0.5 * o.before.mass.prod() / o.before.mtot * vimp**2
    assert 0.0 < o.Qloss <= ke
    assert -o.delta_energy == pytest.approx(o.Qloss, abs=1e-3 * ke)
    # The bodies now move apart, and do not overlap
    dr = o.after.rh[1] - o.after.rh[0]
    dv = o.after.vh[1] - o.after.vh[0]
    assert dr @ dv > 0.0
    assert o.after.min_separation() >= 1.0 - 1e-9


@pytest.mark.parametrize("bounce_mass_ratio", [0.05, 0.2])
def test_bounce_mass_ratio(bounce_mass_ratio):
    """
    A disruption whose projectile has less than bounce_mass_ratio of the target's mass bounces the two bodies instead of
    making fragments, keeping all of the mass in them. A larger projectile still makes fragments.
    """
    o = outcome("disruption_small_projectile", bounce_mass_ratio=bounce_mass_ratio)  # Mass ratio 0.1
    assert o.regime.startswith("Disruption")
    if bounce_mass_ratio < 0.1:
        assert "BOUNCE_MASS_RATIO" not in o.log
        assert len(o.after.Gmass) > 2
        return
    assert "The mass ratio is below BOUNCE_MASS_RATIO" in o.log
    np.testing.assert_allclose(np.sort(o.after.Gmass), np.sort(o.before.Gmass), rtol=1e-14)
    vimp = np.linalg.norm(o.before.vh[1] - o.before.vh[0])
    assert np.linalg.norm(o.after.vcom - o.before.vcom) < 1e-10 * vimp
    assert o.dL < 1e-10
    ke = 0.5 * o.before.mass.prod() / o.before.mtot * vimp**2
    assert 0.0 < o.Qloss <= ke
    assert -o.delta_energy == pytest.approx(o.Qloss, abs=1e-3 * ke)
    dr = o.after.rh[1] - o.after.rh[0]
    dv = o.after.vh[1] - o.after.vh[0]
    assert dr @ dv > 0.0


def test_same_seed_same_fragments():
    """The fragment generator is deterministic for a given seed."""
    first = outcome("supercatastrophic_oblique_spinning", seed=31415)
    with tempfile.TemporaryDirectory() as simdir:
        ratio, b, speed, rot, _ = CASES["supercatastrophic_oblique_spinning"]
        second = fh.run_collision(simdir, [GM_TARGET, ratio * GM_TARGET], b, speed, rot=rot, seed=31415)
    for field in ("Gmass", "radius", "rh", "vh", "rot"):
        np.testing.assert_array_equal(getattr(first.after, field), getattr(second.after, field))


@pytest.mark.parametrize("restitution", [1.0, 0.5, 0.0])
def test_bounce_restitution(restitution):
    """
    The bounce collision model reverses the approach speed along the line of centers and multiplies it by the coefficient
    of restitution. It conserves mass, momentum, and angular momentum, and loses the fraction 1 - e^2 of the kinetic energy
    of the approach along the line of centers, which is the energy loss it records.
    """
    with tempfile.TemporaryDirectory() as simdir:
        o = fh.run_collision(simdir, [GM_TARGET, GM_TARGET], 0.3, 6.0, collision_model="bounce", restitution=restitution)
    assert o.regime.startswith("Supercatastrophic")
    np.testing.assert_allclose(o.after.Gmass, o.before.Gmass, rtol=1e-14)
    vimp = np.linalg.norm(o.before.vh[1] - o.before.vh[0])
    assert np.linalg.norm(o.after.vcom - o.before.vcom) < 1e-10 * vimp
    assert o.dL < 1e-10
    ke = 0.5 * o.before.mass.prod() / o.before.mtot * vimp**2

    # The bodies are found overlapping, and are moved back along their two-body orbit until they just touch, which keeps
    # the energy and angular momentum of the relative orbit. The bounce acts on the relative velocity there.
    dr = o.after.rh[1] - o.after.rh[0]
    rc = np.linalg.norm(dr)
    n = dr / rc
    dr0 = o.before.rh[1] - o.before.rh[0]
    dv0 = o.before.vh[1] - o.before.vh[0]
    v2 = dv0 @ dv0 + 2.0 * o.before.Gmass.sum() * (1.0 / rc - 1.0 / np.linalg.norm(dr0))
    vt = np.linalg.norm(np.cross(dr0, dv0)) / rc
    vn = -np.sqrt(v2 - vt**2)  # Approaching along the line of centers
    dv_after = o.after.vh[1] - o.after.vh[0]
    assert dv_after @ n == pytest.approx(-restitution * vn, rel=1e-9, abs=1e-10 * vimp)
    assert np.linalg.norm(dv_after - (dv_after @ n) * n) == pytest.approx(vt, rel=1e-9)
    mu = o.before.mass.prod() / o.before.mtot
    assert o.Qloss == pytest.approx(0.5 * mu * (1.0 - restitution**2) * vn**2, rel=1e-9, abs=1e-14 * ke)
    # Moving the bodies back along their orbit keeps the energy, so the system loses only Qloss
    assert -o.delta_energy == pytest.approx(o.Qloss, abs=1e-8 * ke)
    assert o.after.min_separation() >= 1.0 - 1e-9


def _principal_axes(mass, x):
    """Square root of the ratio of the smallest to largest principal moment of a mass distribution, and its minor axis."""
    x = x - (mass[:, None] * x).sum(axis=0) / mass.sum()
    moment = (mass[:, None, None] * x[:, :, None] * x[:, None, :]).sum(axis=0)
    w, axes = np.linalg.eigh(moment)
    return np.sqrt(w[0] / w[-1]), axes[:, 0]


@pytest.mark.parametrize("name", ["supercatastrophic_headon", "supercatastrophic_oblique_spinning"])
def test_supercatastrophic_disk(name):
    """
    The fragments of a supercatastrophic disruption form a thin disk whose axis is the impact velocity, as in SPH
    simulations of catastrophic impacts.
    """
    o = outcome(name)
    vrel = o.before.vh[1] - o.before.vh[0]
    flattening, axis = _principal_axes(o.after.mass, o.after.rh)
    assert flattening < 0.25
    assert abs(axis @ vrel) / np.linalg.norm(vrel) > 0.95


@pytest.mark.parametrize("name", ["disruption_headon", "disruption_small_projectile", "disruption_oblique"])
def test_disruption_ejecta_cone(name):
    """
    The debris of a disruption leaves the impact point in a cone around the target's surface normal there, as impact
    ejecta do, because the target blocks the other directions. Relative to the largest remnant, the debris moves within
    the 45 degree cone, give or take the velocity changes that conserve momentum and angular momentum.
    """
    o = outcome(name)
    mass = o.after.mass
    k = np.argmax(mass)
    # The target is the body before the collision that is closest to the largest remnant
    t = np.argmin(np.linalg.norm(o.before.rh - o.after.rh[k], axis=1))
    normal = o.before.rh[1 - t] - o.before.rh[t]
    normal /= np.linalg.norm(normal)
    debris = np.arange(len(mass)) != k
    dv = o.after.vh[debris] - o.after.vh[k]
    angle = np.degrees(np.arccos(np.clip(dv @ normal / np.linalg.norm(dv, axis=1), -1.0, 1.0)))
    weight = mass[debris] / mass[debris].sum()
    assert weight @ angle < 45.0
    assert weight @ (angle < 60.0) > 0.9


@pytest.mark.parametrize("name", ["hitandrun_disruptive", "hitandrun_small_projectile"])
def test_hit_and_run_debris_arm(name):
    """
    The runner and the debris of a hit and run start strung along the projectile's path, as the tidal arm of SPH
    simulations of hit and runs: downrange of where the projectile was, close to the line through it along its velocity
    relative to the center of mass, and moving along that line, faster the farther downrange.
    """
    o = outcome(name)
    bf, af = o.before, o.after
    if len(af.mass) <= 2:
        pytest.skip("the hit and run made no debris")
    t, p = np.argmax(bf.mass), np.argmin(bf.mass)
    uhat = bf.vh[p] - bf.vcom
    uhat /= np.linalg.norm(uhat)
    # Positions relative to the target, which stays where it was
    k = np.argmax(af.mass)
    arm = np.arange(len(af.mass)) != k
    d = (af.rh[arm] - af.rh[k]) - (bf.rh[p] - bf.rh[t])
    along = d @ uhat
    across = np.linalg.norm(d - np.outer(along, uhat), axis=1)
    rproj = bf.radius[p]
    assert np.all(along > -rproj), "a fragment starts behind the projectile"
    assert np.all(across < rproj), "a fragment starts off the projectile's path"
    v = af.vh[arm] - af.vcom
    vpar = v @ uhat
    vperp = np.linalg.norm(v - np.outer(vpar, uhat), axis=1)
    assert np.all(vperp < 0.05 * np.abs(vpar).max())
    order = np.argsort(along)
    assert np.all(np.diff(vpar[order]) > 0.0), "the arm does not stretch homologously"


def test_hit_and_run_runner_orbit():
    """
    The two bodies of a hit and run that makes no debris leave each other on the relative orbit that the model of
    Cambioni et al. (2019) predicts: its energy, in units of half the square of the mutual escape speed, and its impact
    parameter (the sine of the angle of departure at contact). They are placed on the outgoing branch where they just
    separate.
    """
    o = outcome("hitandrun_runner")
    assert "leave on the hit and run orbit" in o.log
    bf, af = o.before, o.after
    assert len(af.mass) == 2
    # The regime is chosen at the point where the bodies first touch: move the recorded pair back there along its
    # two-body orbit, as collision_resolve_consolidate_impactors does, and predict from that state, in SI units
    m = bf.mass
    rrel, vrel = bf.rh[1] - bf.rh[0], bf.vh[1] - bf.vh[0]
    rlim, r0 = bf.radius.sum(), np.linalg.norm(rrel)
    vhat = vrel / np.linalg.norm(vrel)
    vdotr = vhat @ rrel
    rc_vec = rrel - (vdotr + np.sqrt(rlim**2 - r0**2 + vdotr**2)) * vhat
    rc = np.linalg.norm(rc_vec)
    h = np.cross(rc_vec, vrel)
    v2 = vrel @ vrel + 2 * bf.Gmass.sum() * (1 / rc - 1 / r0)
    vt = np.linalg.norm(h) / rc
    rhat = rc_vec / rc
    vc_vec = -np.sqrt(max(v2 - vt**2, 0.0)) * rhat + vt * np.cross(h / np.linalg.norm(h), rhat)
    rcom = (m[0] * bf.rh[0] + m[1] * bf.rh[1]) / m.sum()
    vcom = (m[0] * bf.vh[0] + m[1] * bf.vh[1]) / m.sum()
    rb = np.array([rcom - rc_vec * m[1] / m.sum(), rcom + rc_vec * m[0] / m.sum()])
    vb = np.array([vcom - vc_vec * m[1] / m.sum(), vcom + vc_vec * m[0] / m.sum()])
    length, speed = swiftest.AU2M, swiftest.AU2M / swiftest.YR2S
    predicted = core.collision_regime(
        mass=m * swiftest.MSun, radius=bf.radius * length, rb=rb * length, vb=vb * speed, Mcb=swiftest.MSun
    )
    assert predicted["regime_name"] == "Hit and Run"
    E_pred, b_pred = predicted["hr_orbit"][:2]
    dr, dv = af.rh[1] - af.rh[0], af.vh[1] - af.vh[0]
    GM, rsep = af.Gmass.sum(), af.radius.sum()
    eps = 0.5 * dv @ dv - GM / np.linalg.norm(dr)  # Specific orbital energy
    assert eps * rsep / GM == pytest.approx(E_pred, rel=1e-5)
    # The impact parameter is the sine of the angle between the velocity and the line of centers at contact
    v_contact = np.sqrt(2.0 * eps + 2.0 * GM / rsep)
    assert np.linalg.norm(np.cross(dr, dv)) / (rsep * v_contact) == pytest.approx(b_pred, rel=1e-5)
    assert np.linalg.norm(dr) / rsep == pytest.approx(1.01, rel=1e-8)
    assert dr @ dv > 0.0  # Moving apart
    # Masses and radii are kept
    np.testing.assert_allclose(np.sort(af.Gmass), np.sort(bf.Gmass), rtol=1e-14)


def test_collision_parameters_read_back_as_floats(tmp_path):
    """The Fraggle parameters are written to the parameter file and read back as numbers."""
    import swiftest

    param = {
        "NFRAG_REDUCTION": 30.0,
        "COEFFICIENT_OF_RESTITUTION": 0.5,
        "BOUNCE_MASS_RATIO": 1.0e-3,
        "NFRAG_REF_GMASS": 4.0e-11,
    }
    swiftest.io.write_labeled_param(param, tmp_path / "param.in")
    read = swiftest.io.read_swiftest_param(tmp_path / "param.in", {}, verbose=False)
    for key, val in param.items():
        assert isinstance(read[key], float)
        assert read[key] == val
    swiftest.io.write_labeled_param({"NFRAG_MAX": 50}, tmp_path / "param.in")
    assert swiftest.io.read_swiftest_param(tmp_path / "param.in", {}, verbose=False)["NFRAG_MAX"] == 50


def spin_angular_momentum_change(o, k):
    """Change in the spin angular momentum of body k of the collision record (by position), in its own units"""
    bf, af = o.before, o.after
    inertia = af.mass[k] * af.radius[k] ** 2 * af.Ip[k, 2]
    inertia0 = bf.mass[k] * bf.radius[k] ** 2 * bf.Ip[k, 2]
    return inertia * np.radians(af.rot[k]) - inertia0 * np.radians(bf.rot[k])


def test_hit_and_run_spin_split():
    """
    A pure hit and run turns part of the angular momentum of the relative orbit into spin, as in SPH simulations. The
    bodies exchange it through equal and opposite tangential forces where they touch, so each takes the share that its
    radius is of the sum of the radii, and the runner, with the smaller moment of inertia, spins up much faster.
    """
    o = outcome("hitandrun_runner_small")
    assert "leave on the hit and run orbit" in o.log
    bf, af = o.before, o.after
    assert len(af.mass) == 2
    t, p = np.argmax(bf.mass), np.argmin(bf.mass)
    dLt, dLp = spin_angular_momentum_change(o, t), spin_angular_momentum_change(o, p)
    assert np.linalg.norm(dLt) > 0.0
    np.testing.assert_allclose(dLp, dLt * bf.radius[p] / bf.radius[t], rtol=1e-10, atol=1e-12 * np.linalg.norm(dLt))
    assert np.linalg.norm(np.radians(af.rot[p] - bf.rot[p])) > 2.0 * np.linalg.norm(np.radians(af.rot[t] - bf.rot[t]))


def test_hit_and_run_debris_runner_spin():
    """
    In a hit and run with disruption the runner, as well as the target, spins up in the sense of the projectile's orbit
    about the target, and faster than the target.
    """
    o = outcome("hitandrun_disruptive")
    bf, af = o.before, o.after
    if len(af.mass) <= 2:
        pytest.skip("the hit and run made no debris")
    t, p = np.argmax(bf.mass), np.argmin(bf.mass)
    L_orbit = np.cross(bf.rh[p] - bf.rh[t], bf.vh[p] - bf.vh[t])
    # The target is the largest body, and the runner the next largest
    k, r = np.argsort(af.mass)[::-1][:2]
    wt, wr = np.radians(af.rot[k]), np.radians(af.rot[r])
    assert wt @ L_orbit > 0.0
    assert wr @ L_orbit > 0.0
    assert np.linalg.norm(wr) > np.linalg.norm(wt)


NFRAG_MAX = 30
NFRAG_REF_GMASS = 0.5 * GM_TARGET


def expected_nfrag(o, hit_and_run=False):
    """The number of fragments the power law gives for the debris of a collision."""
    m = np.sort(o.after.Gmass)[::-1]
    debris = m.sum() - (m[:2].sum() if hit_and_run else m[0])
    n = int(np.ceil(NFRAG_MAX * min(debris / NFRAG_REF_GMASS, 1.0) ** (1.0 / 3.0)))
    return max(min(n, NFRAG_MAX), 5)


@pytest.mark.parametrize("name", ["disruption_headon", "disruption_small_projectile", "disruption_oblique", "hitandrun_disruptive"])
def test_fragment_count_power_law(name):
    """
    With a reference debris mass set, the number of fragments grows as the cube root of the debris mass, up to fragment_max.
    """
    o = outcome(name, min_frag_ratio=1e-4, fragment_reference_gmass=NFRAG_REF_GMASS, fragment_max=NFRAG_MAX)
    assert o.regime == CASES[name][4]
    # The number Fraggle sets out to make. Its velocity solver may then merge the two largest to find a solution.
    ngen = int(re.search(r"Fraggle generating\s+(\d+)", o.log).group(1))
    assert ngen == expected_nfrag(o, hit_and_run=name.startswith("hitandrun"))
    assert len(o.after.Gmass) in (ngen, ngen - 1)


def test_fragment_count_grows_with_debris():
    """A collision with more debris makes more fragments."""
    kw = {"min_frag_ratio": 1e-4, "fragment_reference_gmass": NFRAG_REF_GMASS, "fragment_max": NFRAG_MAX}
    big = outcome("disruption_headon", **kw)
    small = outcome("disruption_small_projectile", **kw)
    assert len(big.after.Gmass) > len(small.after.Gmass)


def test_cascade_control_parameters(tmp_path):
    """The cascade controls are set through set_parameter, in mass or G*mass, and rejected when out of range."""
    import warnings

    import swiftest

    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sim.set_parameter(collision_model="fraggle", bounce_mass_ratio=1e-3, fragment_reference_mass=1e-12, fragment_max=50)
    assert sim.param["BOUNCE_MASS_RATIO"] == 1e-3
    assert sim.param["NFRAG_REF_GMASS"] == pytest.approx(1e-12 * sim.GU)
    assert sim.param["NFRAG_MAX"] == 50
    for bad in [{"bounce_mass_ratio": 1.5}, {"fragment_max": 0}, {"fragment_reference_mass": -1.0}]:
        with pytest.raises(ValueError):
            sim.set_parameter(**bad)
    with pytest.raises(ValueError):
        sim.set_parameter(fragment_reference_mass=1.0, fragment_reference_gmass=1.0)
