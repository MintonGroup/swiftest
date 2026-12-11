"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests for the Kepler (two-body drift) solver: the vectorized kernel (``swiftest_drift_kepler_vec``) and the scalar
WHFast solver it falls back to (``swiftest_drift_one``). The solver is checked against an independent f and g
propagation in the eccentric anomaly, for round trips, for the two-body integrals on hyperbolic and near-parabolic
orbits, and inside a WHM run, where a lone planet follows an exact two-body orbit.
"""

import tempfile
import unittest

import numpy as np

import swiftest
from swiftest import core

MU = 4 * np.pi**2  # AU, y, Msun


def _unit_orbits(n, emax, seed=11):
    """Random orientations and phases of a = 1 orbits (period 1), so one dt is the same fraction of every period."""
    rng = np.random.default_rng(seed)
    mu = np.full(n, MU)
    rh, vh = core.el2xv(
        mu,
        np.ones(n),
        rng.uniform(0.0, emax, n),
        rng.uniform(0.0, 180.0, n),
        rng.uniform(0.0, 360.0, n),
        rng.uniform(0.0, 360.0, n),
        rng.uniform(0.0, 360.0, n),
    )
    return mu, rh, vh


def _kepler_reference(mu, rh, vh, dt):
    """Elliptic two-body propagation with Lagrange f and g in the eccentric anomaly, Kepler's equation solved to
    machine precision by Newton's method. Independent of the solver under test and of el2xv.
    """
    r0 = np.linalg.norm(rh, axis=1)
    v2 = np.sum(vh * vh, axis=1)
    a = 1.0 / (2.0 / r0 - v2 / mu)
    n = np.sqrt(mu / a**3)
    ecos = 1.0 - r0 / a
    esin = np.sum(rh * vh, axis=1) / np.sqrt(mu * a)
    e = np.hypot(ecos, esin)
    e0 = np.arctan2(esin, ecos)
    m = e0 - esin + n * dt
    big_e = m + e * np.sin(m)
    for _ in range(100):
        big_e = big_e - (big_e - e * np.sin(big_e) - m) / (1.0 - e * np.cos(big_e))
    de = big_e - e0
    r = a * (1.0 - e * np.cos(big_e))
    f = 1.0 - a / r0 * (1.0 - np.cos(de))
    g = dt + (np.sin(de) - de) / n
    fdot = -np.sqrt(mu * a) * np.sin(de) / (r * r0)
    gdot = 1.0 - a / r * (1.0 - np.cos(de))
    return f[:, None] * rh + g[:, None] * vh, fdot[:, None] * rh + gdot[:, None] * vh


def _integrals(mu, rh, vh):
    energy = 0.5 * np.sum(vh * vh, axis=1) - mu / np.linalg.norm(rh, axis=1)
    h = np.cross(rh, vh)
    return energy, h


def _rel(x, y):
    return np.linalg.norm(x - y, axis=1) / np.linalg.norm(y, axis=1)


class TestKeplerSolver(unittest.TestCase):
    def test_elliptic_against_reference(self):
        """Steps from 1e-4 to 10.3 periods, both signs, e up to 0.99. Short steps of moderate orbits stay in the vector
        kernel; long steps and pericenter passages of very eccentric orbits exercise the scalar fallback.
        """
        for emax in (0.1, 0.9, 0.99):
            mu, rh, vh = _unit_orbits(2000, emax)
            for frac in (1e-4, 0.013, 0.05, 0.37, 1.0, 10.3, -0.21, -3.7):
                rh_ref, vh_ref = _kepler_reference(mu, rh, vh, frac)
                r1, v1, fl = core.drift_kepler(mu, rh, vh, frac)
                with self.subTest(emax=emax, frac=frac):
                    self.assertTrue(np.all(fl == 0))
                    self.assertLess(np.max(_rel(r1, rh_ref)), 1e-10)
                    self.assertLess(np.max(_rel(v1, vh_ref)), 1e-10)

    def test_round_trip(self):
        """Drifting forward then back by the same dt returns the starting state."""
        rng = np.random.default_rng(3)
        n = 500
        mu = np.full(n, MU)
        rh, vh = core.el2xv(
            mu,
            rng.uniform(0.3, 30.0, n),
            rng.uniform(0.0, 0.99, n),
            rng.uniform(0, 180, n),
            rng.uniform(0, 360, n),
            rng.uniform(0, 360, n),
            rng.uniform(0, 360, n),
        )
        for dt in (1e-3, 0.5, 7.0):
            r1, v1, f1 = core.drift_kepler(mu, rh, vh, dt)
            r2, v2, f2 = core.drift_kepler(mu, r1, v1, -dt)
            with self.subTest(dt=dt):
                self.assertTrue(np.all(f1 == 0) and np.all(f2 == 0))
                self.assertLess(np.max(_rel(r2, rh)), 1e-10)
                self.assertLess(np.max(_rel(v2, vh)), 1e-10)

    def test_hyperbolic_and_near_parabolic(self):
        """Hyperbolic and near-parabolic orbits keep their energy and angular momentum, and round-trip."""
        rng = np.random.default_rng(5)
        n = 300
        q = rng.uniform(0.1, 5.0, n)
        e = np.concatenate(
            [
                rng.uniform(1.0 + 1e-10, 1.0 + 1e-6, n // 3),
                rng.uniform(1.0 - 1e-6, 1.0 - 1e-10, n // 3),
                rng.uniform(1.1, 5.0, n - 2 * (n // 3)),
            ]
        )
        # Start at pericenter, rotated randomly about z and tilted slightly out of the plane
        vp = np.sqrt(MU * (1.0 + e) / q)
        theta = rng.uniform(0, 2 * np.pi, n)
        c, s = np.cos(theta), np.sin(theta)
        rh = np.column_stack([c * q, s * q, np.zeros(n)])
        vh = np.column_stack([-s * vp, c * vp, 0.05 * vp * rng.uniform(-1.0, 1.0, n)])
        mu = np.full(n, MU)
        e0, h0 = _integrals(mu, rh, vh)
        for dt in (0.01, 3.0, -2.0):
            r1, v1, fl = core.drift_kepler(mu, rh, vh, dt)
            e1, h1 = _integrals(mu, r1, v1)
            r2, v2, _ = core.drift_kepler(mu, r1, v1, -dt)
            with self.subTest(dt=dt):
                self.assertTrue(np.all(fl == 0))
                self.assertLess(np.max(np.abs(e1 - e0) / (MU / q)), 1e-10)
                self.assertLess(np.max(_rel(h1, h0)), 1e-10)
                self.assertLess(np.max(_rel(r2, rh)), 1e-9)

    def test_unbound_straight_line(self):
        """A body at ~400 times escape speed (e ~ 3e6; a state from an over-kicked ringmoons run, on which Swift's Danby
        solver failed) is carried along the straight-line limit, as in REBOUND: gravity changes its path by only ~1e-6
        over the step, and the universal-variable expressions cancel to about that level.
        """
        mu = 3.78e31  # Saturn, m^3 / y^2
        rh = np.array([[2.93e12, 5.15e12, 1.2e10]])
        vh = np.array([[-1.087e14, -1.909e14, -4.43e11]])
        r1, v1, fl = core.drift_kepler(mu, rh, vh, 50.0)
        self.assertEqual(fl[0], 0)
        self.assertTrue(np.all(np.isfinite(r1)) and np.all(np.isfinite(v1)))
        np.testing.assert_allclose(r1, rh + vh * 50.0, rtol=1e-6)
        e0, _ = _integrals(np.array([mu]), rh, vh)
        e1, _ = _integrals(np.array([mu]), r1, v1)
        self.assertLess(abs(e1[0] - e0[0]) / abs(e0[0]), 1e-9)

    def test_result_does_not_depend_on_group(self):
        """Bodies are solved in groups of 64, 8 and 4 lanes. A body's result must be bit-identical whether it is drifted
        alone or among others, so that adding or discarding a body never perturbs the rest.
        """
        mu, rh, vh = _unit_orbits(203, 0.95, seed=17)  # 3 groups of 64, 1 of 8, and a partial group of 4
        dt = 0.05
        r_all, v_all, f_all = core.drift_kepler(mu, rh, vh, dt)
        for k in (0, 63, 64, 191, 192, 199, 200, 202):
            r1, v1, f1 = core.drift_kepler(mu[k : k + 1], rh[k : k + 1], vh[k : k + 1], dt)
            with self.subTest(body=k):
                np.testing.assert_array_equal(r1[0], r_all[k])
                np.testing.assert_array_equal(v1[0], v_all[k])

    def test_zero_dt_is_identity(self):
        mu, rh, vh = _unit_orbits(10, 0.5)
        r1, v1, fl = core.drift_kepler(mu, rh, vh, 0.0)
        np.testing.assert_array_equal(r1, rh)
        np.testing.assert_array_equal(v1, vh)
        self.assertTrue(np.all(fl == 0))

    def test_whm_single_planet_is_two_body(self):
        """With one planet (and no GR), WHM's kicks vanish and the run is pure Kepler drift along the two-body orbit."""
        with tempfile.TemporaryDirectory() as simdir:
            sim = swiftest.Simulation(
                simdir=simdir, integrator="whm", tstop=100.0, dt=0.05, tstep_out=100.0, general_relativity=False, verbose=False
            )
            sim.add_solar_system_body(["Sun", "Jupiter"])
            sim.run()
            ds = sim.to_xarray("data")
            jup = ds.sel(name="Jupiter")
            mu = float(ds.sel(name="Sun").Gmass.isel(time=0) + jup.Gmass.isel(time=0))
            rh0 = jup.rh.isel(time=0).values[None, :]
            vh0 = jup.vh.isel(time=0).values[None, :]
            t = float(ds.time[-1] - ds.time[0])
            rh_ref, vh_ref = _kepler_reference(np.array([mu]), rh0, vh0, t)
            self.assertLess(_rel(jup.rh.isel(time=-1).values[None, :], rh_ref)[0], 1e-10)  # 2000 steps of ~1e-14 rounding
            self.assertLess(_rel(jup.vh.isel(time=-1).values[None, :], vh_ref)[0], 1e-10)


if __name__ == "__main__":
    unittest.main()
