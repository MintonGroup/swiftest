"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

import os
import tempfile
import unittest

import numpy as np

import swiftest


class TestXV2EL2XV(unittest.TestCase):
    def setUp(self):
        # Initialize a target and surface for testing
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        # Clean up temporary directory
        self.tmpdir.cleanup()

    def test_xv2el2xv_dims(self):
        """
        Check that the xv2el and el2xv converts correctly with the right dimensions
        """
        print("\ntest_xv2el2xv_dims: Check that the xv2el and el2xv converts with the right dimensions")

        sim = swiftest.Simulation(simdir=self.simdir, tstop=0.5, dt=0.1)

        sim.add_solar_system_body(["Sun", "Mars"])
        xv_dims = sim.init_cond.rh.dims
        el_dims = sim.init_cond.a.dims

        # make dummy changes to the bodies
        sim.modify_body(name="Sun", c_lm=np.ones([2, 3, 3]))
        sim.modify_body(name="Mars", e=0.1)
        sim.init_cond.swiftest.el2xv()
        sim.init_cond.swiftest.xv2el()

        # check that rh and vh have the same dimensions
        self.assertTrue(sim.init_cond.rh.dims == xv_dims)
        self.assertTrue(sim.init_cond.vh.dims == xv_dims)

        # check that all orbital elements have the same dimensions
        self.assertTrue(sim.init_cond.a.dims == el_dims)
        self.assertTrue(sim.init_cond.e.dims == el_dims)
        self.assertTrue(sim.init_cond.inc.dims == el_dims)
        self.assertTrue(sim.init_cond.omega.dims == el_dims)
        self.assertTrue(sim.init_cond.capom.dims == el_dims)
        self.assertTrue(sim.init_cond.capm.dims == el_dims)
        self.assertTrue(sim.init_cond.capf.dims == el_dims)
        self.assertTrue(sim.init_cond.cape.dims == el_dims)
        self.assertTrue(sim.init_cond.varpi.dims == el_dims)
        self.assertTrue(sim.init_cond.lam.dims == el_dims)

        return

    def test_type_mismatch(self):
        """
        Checks that dtypes are converted properly before passing arguments to the el2xv or xv2el methods
        """
        sim = swiftest.Simulation(simdir=self.simdir)
        sim.add_solar_system_body(["Sun", "Mercury"])
        GMcb = swiftest.GMSun * sim.M2DU**3 / sim.S2TU**2
        sim.init_cond.swiftest.xv2el(GMcb)
        sim.init_cond.swiftest.el2xv(GMcb)


class TestHyperbolicAnomaly(unittest.TestCase):
    def test_capf_is_dimensionless(self):
        """xv2el returns the hyperbolic anomaly F itself (not converted to degrees: it is not an angle)."""
        mu, a, e = 1.0, 2.0, 1.5
        for capf_true in (0.7, -0.4):
            # Perifocal position and velocity of a hyperbolic orbit at hyperbolic anomaly F
            fdot = np.sqrt(mu / a**3) / (e * np.cosh(capf_true) - 1.0)
            b = a * np.sqrt(e * e - 1.0)
            rh = np.array([[a * (e - np.cosh(capf_true)), b * np.sinh(capf_true), 0.0]])
            vh = np.array([[-a * np.sinh(capf_true) * fdot, b * np.cosh(capf_true) * fdot, 0.0]])
            el = swiftest.core.xv2el(np.array([mu]), rh, vh)
            capf = el[10][0]
            self.assertAlmostEqual(el[1][0], e, places=12)
            self.assertAlmostEqual(capf, capf_true, places=12)
            # r = a (e cosh F - 1) holds with F as returned
            self.assertAlmostEqual(np.linalg.norm(rh[0]), a * (e * np.cosh(capf) - 1.0), places=12)


if __name__ == "__main__":
    unittest.main()


def test_el2xv_hyperbolic_either_sign_of_a():
    """A hyperbolic orbit gives the same position and velocity whether its semimajor axis is given as positive (the
    convention xv2el returns) or negative.
    """
    from swiftest import core

    mu = np.array([4 * np.pi**2])
    rh = np.array([[1.0, 0.2, 0.05]])
    vh = np.array([[0.5, 12.0, 0.3]])
    el = list(core.xv2el(mu, rh, vh)[:6])
    assert el[0][0] > 0.0 and el[1][0] > 1.0
    r_pos, v_pos = core.el2xv(mu, *el)
    el[0] = -el[0]
    r_neg, v_neg = core.el2xv(mu, *el)
    np.testing.assert_allclose(np.asarray(r_pos), rh, rtol=0, atol=1e-13)
    np.testing.assert_allclose(np.asarray(v_pos), vh, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(np.asarray(r_neg), np.asarray(r_pos))
    np.testing.assert_array_equal(np.asarray(v_neg), np.asarray(v_pos))
