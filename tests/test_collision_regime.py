"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of the collisional regime model (``collision_regime_SI`` in src/collision/collision_regime.f90) against the
independent reference in ``collision_reference.py``.
"""

import itertools
import sys
from pathlib import Path

import numpy as np
import pytest

from swiftest import core

sys.path.insert(0, str(Path(__file__).parent))
import collision_reference as ref  # noqa: E402

MSUN = 1.98840987e30
AU = 1.495978707e11
RHO = 3000.0


def radius_of(mass, density=RHO):
    return np.cbrt(3.0 * mass / (4.0 * np.pi * density))


def geometry(Mtarg, Mp, b, v_over_vesc, rho_targ=RHO, rho_proj=RHO, swap=False):
    """
    A target on a circular orbit at 1 AU, and a projectile touching it with impact parameter b and an impact speed given in
    units of the mutual escape speed from the surfaces. Returns the keyword arguments for ``core.collision_regime``.
    """
    Rt, Rp = radius_of(Mtarg, rho_targ), radius_of(Mp, rho_proj)
    vesc = np.sqrt(2.0 * ref.G * (Mtarg + Mp) / (Rt + Rp))
    d = Rt + Rp
    r_targ = np.array([AU, 0.0, 0.0])
    v_targ = np.array([0.0, np.sqrt(ref.G * MSUN / AU), 0.0])
    r_proj = r_targ + d * np.array([np.sqrt(1.0 - b**2), b, 0.0])
    v_proj = v_targ + v_over_vesc * vesc * np.array([-1.0, 0.0, 0.0])
    mass, radius = [Mtarg, Mp], [Rt, Rp]
    rb, vb = [r_targ, r_proj], [v_targ, v_proj]
    if swap:
        mass, radius, rb, vb = mass[::-1], radius[::-1], rb[::-1], vb[::-1]
    return {"mass": mass, "radius": radius, "rb": np.array(rb), "vb": np.array(vb), "Mcb": MSUN}


MASSES = [1.0e18, 1.0e21, 6.0e23]  # Target masses: ~40 km, ~400 km and ~3600 km bodies
RATIOS = [1.0, 0.5, 0.1, 0.01, 0.0021, 1.0e-3, 1.0e-4]  # Projectile to target; the last two are HG20 cratering impacts
IMPACT_PARAMETERS = [0.0, 0.3, 0.6, 0.75, 0.9]
SPEEDS = [0.7, 1.05, 1.5, 2.0, 3.0, 5.0, 8.0, 15.0, 30.0]
CASES = list(itertools.product(MASSES, RATIOS, IMPACT_PARAMETERS, SPEEDS))


def near_threshold(expected, rtol=1e-6):
    """True if the impact speed is so close to a regime boundary that round-off could flip the regime."""
    keys = ("Vmerge", "Verosion", "Vsupercat", "Vhr")
    return any(k in expected and abs(expected["Vimp"] / expected[k] - 1.0) < rtol for k in keys)


def _check_every_case(check):
    """
    Run check(Mtarg, ratio, b, speed) on every geometry in CASES and fail once, listing every geometry that failed. The
    945 geometries are one test rather than 945, so the test log stays short. check returns False for a geometry it
    skips, which must stay rare.
    """
    failures, nskipped = [], 0
    for case in CASES:
        try:
            if check(*case) is False:
                nskipped += 1
        except AssertionError as err:
            detail = " ".join(str(err).split())[:300]
            failures.append(f"Mtarg={case[0]:g} ratio={case[1]:g} b={case[2]:g} v/vesc={case[3]:g}: {detail}")
    assert not failures, f"{len(failures)} of {len(CASES)} geometries fail:\n" + "\n".join(failures[:25])
    assert nskipped <= len(CASES) // 100, f"{nskipped} of {len(CASES)} geometries were skipped"


def _matches_reference(Mtarg, ratio, b, speed):
    kw = geometry(Mtarg, ratio * Mtarg, b, speed)
    expected = ref.regime(**kw)
    if near_threshold(expected):
        return False  # The impact speed is at a regime boundary, where round-off can flip the regime
    got = core.collision_regime(**kw)
    assert got["regime"] == expected["regime"], (got["regime_name"], expected["regime"])
    np.testing.assert_allclose(got["mass_dist"], expected["mass_dist"], rtol=1e-8, atol=1e-12 * sum(kw["mass"]))
    np.testing.assert_allclose(got["Qloss"], expected["Qloss"], rtol=1e-8, atol=1e-12 * abs(expected["Qloss"]))
    np.testing.assert_allclose(got["hr_orbit"], expected["hr_orbit"], rtol=1e-9, atol=1e-12)


def test_regime_matches_reference():
    """The Fortran regime model gives the same regime, remnant masses and energy loss as the Python reference."""
    _check_every_case(_matches_reference)


def _independent_of_body_order(Mtarg, ratio, b, speed):
    first = core.collision_regime(**geometry(Mtarg, ratio * Mtarg, b, speed))
    second = core.collision_regime(**geometry(Mtarg, ratio * Mtarg, b, speed, swap=True))
    assert first["regime"] == second["regime"], (first["regime_name"], second["regime_name"])
    np.testing.assert_allclose(first["mass_dist"], second["mass_dist"], rtol=1e-12)
    assert first["Qloss"] == pytest.approx(second["Qloss"], rel=1e-9)  # Merger Qloss is a difference of large terms


def test_regime_independent_of_body_order():
    """Which of the two bodies is listed first must not change the outcome."""
    _check_every_case(_independent_of_body_order)


def _mass_distribution_is_consistent(Mtarg, ratio, b, speed):
    kw = geometry(Mtarg, ratio * Mtarg, b, speed)
    got = core.collision_regime(**kw)
    mlr, mslr, mrem = got["mass_dist"]
    mtot = sum(kw["mass"])
    assert min(mlr, mslr, mrem) >= 0.0, got["mass_dist"]
    assert mlr >= mslr, got["mass_dist"]
    assert mlr + mslr + mrem == pytest.approx(mtot, rel=1e-12)
    if got["regime"] == ref.MERGE:
        assert mlr == pytest.approx(mtot, rel=1e-12)


def test_mass_distribution_is_consistent():
    """The remnant masses are non-negative, ordered, and add up to the total mass."""
    _check_every_case(_mass_distribution_is_consistent)


def test_regime_sequence_with_speed():
    """
    For a head-on impact, the regime goes merge -> disruption -> supercatastrophic as the speed increases, and the mass of
    the largest remnant never increases with speed. At the highest speeds the LS12 Equation (44) remnant becomes smaller
    than the Equation (37) second remnant (about 0.026 Mtot), and the two are swapped, so the check stops there.
    """
    order = {ref.MERGE: 0, ref.DISRUPTION: 1, ref.SUPERCATASTROPHIC: 2}
    last_regime, last_mlr = -1, np.inf
    for speed in np.geomspace(0.5, 50.0, 200):
        got = core.collision_regime(**geometry(1.0e21, 1.0e20, 0.0, speed))
        assert got["regime"] in order
        assert order[got["regime"]] >= last_regime
        if got["regime"] != ref.MERGE and got["mass_dist"][0] > 0.03 * 1.1e21:
            assert got["mass_dist"][0] <= last_mlr * (1.0 + 1e-12)
            last_mlr = got["mass_dist"][0]
        last_regime = order[got["regime"]]
    assert last_regime == 2


def test_grazing_impacts_become_hit_and_run():
    """A grazing impact (b > bcrit) between the merging and erosion speeds is a hit and run."""
    kw = geometry(1.0e21, 1.0e20, 0.9, 2.0)
    expected = ref.regime(**kw)
    assert expected["b"] > expected["bcrit"]
    assert expected["Vhr"] < expected["Vimp"] < expected["Verosion"]
    assert core.collision_regime(**kw)["regime"] == ref.HIT_AND_RUN


def test_below_minimum_fragment_mass_merges():
    """A collision involving a body below the minimum fragment mass is a merger, whatever the speed."""
    kw = geometry(1.0e21, 1.0e20, 0.0, 20.0)
    assert core.collision_regime(**kw)["regime"] == ref.SUPERCATASTROPHIC
    got = core.collision_regime(**kw, min_mfrag=2.0e20)
    assert got["regime"] == ref.MERGE
    assert got["below_min"]


def test_spin_barrier_turns_merger_into_hit_and_run():
    """A merger whose angular momentum would spin the merged body past max_rot becomes a hit and run."""
    kw = geometry(1.0e21, 1.0e20, 0.0, 0.7)  # Head on, so the pair has no orbital angular momentum
    assert core.collision_regime(**kw)["regime"] == ref.MERGE
    mtot = sum(kw["mass"])
    radius_merge = np.cbrt(sum(r**3 for r in kw["radius"]))
    Lcrit = 0.4 * mtot * radius_merge**2 * np.radians(ref.MAX_ROT_SI)
    got = core.collision_regime(**kw, Lrot=[[0.0, 0.0, 1.01 * Lcrit], [0.0, 0.0, 0.0]])
    assert got["regime"] == ref.HIT_AND_RUN
    np.testing.assert_allclose(got["mass_dist"][:2], kw["mass"], rtol=1e-12)
    assert core.collision_regime(**kw, Lrot=[[0.0, 0.0, 0.99 * Lcrit], [0.0, 0.0, 0.0]])["regime"] == ref.MERGE


def test_merging_threshold_is_ls12_eq53():
    """
    LS12 merges a grazing impact below the escape speed from a body made of the target and the interacting part of the
    projectile (LS12 Equation 53). At b = 0.95 that speed is above the KG10 graze-and-merge speed. Above the mutual
    escape speed the Cambioni et al. (2019) classifier then chooses between a merger and a hit and run, so check that
    Swiftest agrees with the reference on both sides of the threshold.
    """
    Mtarg, Mp, b = 1.0e21, 1.0e20, 0.95
    Rt, Rp = radius_of(Mtarg), radius_of(Mp)
    ell = (Rt + Rp) * (1.0 - b)
    alpha = ell**2 * (3.0 * Rp - ell) / (4.0 * Rp**3)  # LS12 Equation (11)
    vmerge = np.sqrt(2.0 * ref.G * (Mtarg + alpha * Mp) / np.cbrt(Rt**3 + alpha * Rp**3))
    vesc_mutual = np.sqrt(2.0 * ref.G * (Mtarg + Mp) / (Rt + Rp))
    expected = ref.regime(**geometry(Mtarg, Mp, b, vmerge / vesc_mutual))
    assert expected["Vmerge"] == pytest.approx(vmerge, rel=1e-10)
    assert expected["Vhr"] < vmerge < expected["Verosion"]
    for factor in [0.999, 1.001]:
        kw = geometry(Mtarg, Mp, b, factor * vmerge / vesc_mutual)
        assert core.collision_regime(**kw)["regime"] == ref.regime(**kw)["regime"]


def test_merger_energy_loss():
    """
    The energy lost in a merger is the change in the kinetic energy of the relative motion, the mutual potential energy,
    the self-gravitational binding energy and the spin energy. It must not depend on the bulk motion of the pair.
    """
    Mtarg, Mp = 1.0e21, 1.0e20
    kw = geometry(Mtarg, Mp, 0.0, 0.7)
    got = core.collision_regime(**kw)
    assert got["regime"] == ref.MERGE
    Rt, Rp = kw["radius"]
    mu = Mtarg * Mp / (Mtarg + Mp)
    vrel = np.linalg.norm(kw["vb"][1] - kw["vb"][0])
    Rm = np.cbrt(Rt**3 + Rp**3)
    expected = (
        0.5 * mu * vrel**2
        - ref.G * Mtarg * Mp / (Rt + Rp)
        - 0.6 * ref.G * (Mtarg**2 / Rt + Mp**2 / Rp)
        + 0.6 * ref.G * (Mtarg + Mp) ** 2 / Rm
    )
    assert got["Qloss"] == pytest.approx(expected, rel=1e-10)
    assert got["Qloss"] > 0.0
    boosted = dict(kw, vb=kw["vb"] + np.array([0.0, 0.0, 5.0e3]))
    assert core.collision_regime(**boosted)["Qloss"] == pytest.approx(got["Qloss"], rel=1e-8)


# Hit-and-run rows of E20 Table 1: target mass (Earth masses), mass ratio, impact angle (deg), speed over the mutual
# escape speed, the accretion efficiencies of the two remnants measured in the SPH simulations, and the network's
# prediction computed with the collresolve C code (cambioni2019/accretion_efficiency.c), before the mass conservation limits
E20_TABLE1_HRC = [
    (1.0, 0.70, 52.5, 1.15, (0.02, -0.03), (0.29316729441950562, -0.28064977169019434)),
    (1.0, 0.70, 22.5, 3.00, (-0.58, -0.62), (-0.44804825932726144, -0.620253145355532)),
    (1.0, 0.70, 45.0, 1.30, (0.02, -0.04), (-0.023312810907414772, -0.016042005802987314)),
    (1.0e-2, 0.70, 60.0, 1.70, (0.00, -0.02), (0.018692074646192047, -0.088099910706610274)),
]


@pytest.mark.parametrize("MT,gamma,theta,vratio,sph,network", E20_TABLE1_HRC)
def test_e20_network(MT, gamma, theta, vratio, sph, network):
    """
    The copied E20 network weights give the same accretion efficiencies as the collresolve C code. The network itself
    reproduces the SPH results only approximately: the first row lies close to the boundary between hit and run and graze
    and merge, where the network's error reaches about 0.3.
    """
    xi_L, xi_S = network
    expected = (1.0, -1.0) if xi_L > 1.0 else (xi_L, -xi_L) if xi_L + xi_S > 0.0 else (xi_L, xi_S)
    got = ref.accretion_efficiency_e20(MT * ref.MEARTH_E20, gamma, theta, vratio)
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-13)
    np.testing.assert_allclose(network, sph, atol=0.3)


def test_hit_and_run_uses_e20():
    """The remnants of a hit and run follow the E20 accretion efficiencies, with the debris taking the rest."""
    Mtarg, Mp, b, speed = 6.0e23, 3.0e23, 0.7, 1.4
    kw = geometry(Mtarg, Mp, b, speed)
    got = core.collision_regime(**kw)
    assert got["regime"] == ref.HIT_AND_RUN
    xi_L, xi_S = ref.accretion_efficiency_e20(Mtarg, Mp / Mtarg, np.degrees(np.arcsin(b)), speed)
    np.testing.assert_allclose(got["mass_dist"], [Mtarg + xi_L * Mp, Mp * (1 + xi_S), -(xi_L + xi_S) * Mp], rtol=1e-8)


def test_cratering_uses_hg20():
    """Below a 1:500 mass ratio the regime follows HG20: net erosion of the target is a disruption."""
    for speed in [1.5, 5.0, 20.0, 60.0]:
        kw = geometry(6.0e23, 6.0e23 / 1000.0, 0.5, speed)
        expected = ref.regime(**kw)
        got = core.collision_regime(**kw)
        assert got["regime"] == expected["regime"]
        assert expected["regime"] == (ref.DISRUPTION if expected["M_esc"] >= kw["mass"][1] else ref.MERGE)


# Predictors (log10 target mass in Earth masses, mass ratio, impact angle in degrees, speed over the mutual escape
# speed), and the classifier label and hit and run orbit (energy, impact parameter, pericenter shift) that collresolve's
# C code gives for them
C2019_GOLDEN = [
    ([-1.0, 0.3, 30.0, 1.2], 0, [-1.0297236422413301, 0.72556307588090008, -1.2975191647564701]),
    ([-1.0, 0.3, 60.0, 1.5], 1, [1.0857904081082212, 0.92159262494224758, -0.22084642746182848]),
    ([-0.5, 0.5, 45.0, 2.5], 1, [4.5094931393297166, 0.88351400907311806, -0.25225487363085258]),
    ([-1.5, 0.2, 15.0, 3.5], -1, [1.9970634213738454, 0.64919264600857995, -1.376223833949626]),
    ([0.0, 0.7, 70.0, 1.1], 1, [-0.0083401677704570965, 0.9529269004542823, -0.15606475250260418]),
    ([-2.0, 0.1, 85.0, 3.9], 1, [13.969174493729991, 0.98394792761987881, 0.12391301062370602]),
    ([-1.0, 0.5, 20.0, 3.8], 1, [5.5542945137375899, 0.73322442707435087, -0.87567178227529552]),
]


@pytest.mark.parametrize("x,label,orbit", C2019_GOLDEN)
def test_c2019_models(x, label, orbit):
    """The reference's forward passes of the Cambioni et al. (2019) classifier and orbit model match collresolve."""
    assert ref.collision_classifier(np.array(x)) == label
    np.testing.assert_allclose(ref.orbital_hnr(np.array(x)), orbit, rtol=0, atol=1e-12)


def test_classifier_decides_merge_or_hit_and_run():
    """
    Grazing impacts that LS12 calls a hit and run, but that the Cambioni et al. (2019) classifier calls accretion, merge;
    and a hit and run whose remnants the orbit model predicts to be bound merges too.
    """
    MEARTH = ref.MEARTH_E20
    no_spin_limit = {"max_rot": 1.0e9}
    # LS12 alone says hit and run (b > b_crit and above the KG10 speed), but the classifier says accretion
    Mtarg = 10**-0.89 * MEARTH
    kw = geometry(Mtarg, 0.22 * Mtarg, np.sin(np.radians(44.6)), 1.25)
    got = ref.regime(**kw, **no_spin_limit)
    assert got["b"] > got["bcrit"] and got["Vhr"] < got["Vimp"] < got["Verosion"] and got["Vimp"] > got["Vmerge"]
    assert core.collision_regime(**kw, **no_spin_limit)["regime"] == ref.MERGE
    # Classifier: hit and run, but the remnants are bound (C2019_GOLDEN row 5)
    kw = geometry(MEARTH, 0.7 * MEARTH, np.sin(np.radians(70.0)), 1.1)
    got = core.collision_regime(**kw, **no_spin_limit)
    assert got["hr_orbit"][0] < 0.0
    assert got["regime"] == ref.MERGE
    # Classifier: hit and run, unbound (C2019_GOLDEN row 2)
    kw = geometry(0.1 * MEARTH, 0.03 * MEARTH, np.sin(np.radians(60.0)), 1.5)
    got = core.collision_regime(**kw)
    assert got["regime"] == ref.HIT_AND_RUN
    np.testing.assert_allclose(got["hr_orbit"], C2019_GOLDEN[1][2], rtol=1e-6)


def test_c2019_weight_fixture():
    """The network weights in the test fixture are those of the vendored collresolve C source."""
    if not ref.C2019_DIR.exists():
        pytest.skip("The vendored C source is not in this copy of the tests")
    for group, fname in ref.C2019_FILES.items():
        source = ref.c_arrays(fname)
        fixture = getattr(ref, group)
        assert source.keys() == fixture.keys()
        for name, a in source.items():
            np.testing.assert_array_equal(fixture[name], a)
