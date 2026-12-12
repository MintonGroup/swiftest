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
    keys = ("Vesc", "Verosion", "Vsupercat", "Vhr")
    return any(k in expected and abs(expected["Vimp"] / expected[k] - 1.0) < rtol for k in keys)


@pytest.mark.parametrize("Mtarg,ratio,b,speed", CASES)
def test_regime_matches_reference(Mtarg, ratio, b, speed):
    """The Fortran regime model gives the same regime, remnant masses and energy loss as the Python reference."""
    kw = geometry(Mtarg, ratio * Mtarg, b, speed)
    expected = ref.regime(**kw)
    if near_threshold(expected):
        pytest.skip("impact speed is at a regime boundary")
    got = core.collision_regime(**kw)
    assert got["regime"] == expected["regime"], (got["regime_name"], expected)
    np.testing.assert_allclose(got["mass_dist"], expected["mass_dist"], rtol=1e-8, atol=1e-12 * sum(kw["mass"]))
    if got["regime"] in (ref.DISRUPTION, ref.SUPERCATASTROPHIC):
        np.testing.assert_allclose(got["Qloss"], expected["Qloss"], rtol=1e-8)


@pytest.mark.parametrize("Mtarg,ratio,b,speed", CASES)
def test_regime_independent_of_body_order(Mtarg, ratio, b, speed):
    """Which of the two bodies is listed first must not change the outcome."""
    first = core.collision_regime(**geometry(Mtarg, ratio * Mtarg, b, speed))
    second = core.collision_regime(**geometry(Mtarg, ratio * Mtarg, b, speed, swap=True))
    assert first["regime"] == second["regime"]
    np.testing.assert_allclose(first["mass_dist"], second["mass_dist"], rtol=1e-12)
    assert first["Qloss"] == pytest.approx(second["Qloss"], rel=1e-12)


@pytest.mark.parametrize("Mtarg,ratio,b,speed", CASES)
def test_mass_distribution_is_consistent(Mtarg, ratio, b, speed):
    """The remnant masses are non-negative, ordered, and add up to the total mass."""
    kw = geometry(Mtarg, ratio * Mtarg, b, speed)
    got = core.collision_regime(**kw)
    mlr, mslr, mrem = got["mass_dist"]
    mtot = sum(kw["mass"])
    assert min(mlr, mslr, mrem) >= 0.0
    assert mlr >= mslr
    assert mlr + mslr + mrem == pytest.approx(mtot, rel=1e-12)
    if got["regime"] == ref.MERGE:
        assert mlr == pytest.approx(mtot, rel=1e-12)
    if got["regime"] == ref.HIT_AND_RUN:
        assert mlr == pytest.approx(max(kw["mass"]), rel=1e-12)
        assert mslr <= min(kw["mass"]) * (1.0 + 1e-12)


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
    kw = geometry(1.0e21, 1.0e20, 0.5, 0.7)
    assert core.collision_regime(**kw)["regime"] == ref.MERGE
    mtot = sum(kw["mass"])
    radius_merge = np.cbrt(sum(r**3 for r in kw["radius"]))
    Lcrit = 0.4 * mtot * radius_merge**2 * np.radians(ref.MAX_ROT_SI)
    got = core.collision_regime(**kw, Ltot=[0.0, 0.0, 1.01 * Lcrit])
    assert got["regime"] == ref.HIT_AND_RUN
    np.testing.assert_allclose(got["mass_dist"][:2], kw["mass"], rtol=1e-12)
    assert core.collision_regime(**kw, Ltot=[0.0, 0.0, 0.99 * Lcrit])["regime"] == ref.MERGE


def test_cratering_uses_hg20():
    """Below a 1:500 mass ratio the regime follows HG20: net erosion of the target is a disruption."""
    for speed in [1.5, 5.0, 20.0, 60.0]:
        kw = geometry(6.0e23, 6.0e23 / 1000.0, 0.5, speed)
        expected = ref.regime(**kw)
        got = core.collision_regime(**kw)
        assert got["regime"] == expected["regime"]
        assert expected["regime"] == (ref.DISRUPTION if expected["M_esc"] >= kw["mass"][1] else ref.MERGE)
