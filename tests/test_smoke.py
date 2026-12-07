"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Fast, offline smoke tests of an installed Swiftest wheel.

These tests exercise the compiled Cython extension and the Fortran library (including its bundled shared-library
dependencies) without contacting JPL/Horizons, so they are suitable for checking every wheel that CI builds. The full test
suite is run on one Python version per platform.
"""

import tempfile
import unittest

import numpy as np

import swiftest


class TestSmoke(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_compiled_extension_loads(self):
        """
        The compiled extension module should import and expose its entry points.
        """
        from swiftest import core

        for name in ("driver", "el2xv", "xv2el"):
            self.assertTrue(hasattr(core, name), msg=f"swiftest.core is missing {name}")

    def test_offline_whm_integration(self):
        """
        Integrate a single planet on a circular orbit with WHM and check that the orbit is preserved.
        """
        sim = swiftest.Simulation(simdir=self.simdir, integrator="whm", tstop=10.0, dt=0.01, tstep_out=1.0, dump_cadence=0)
        sim.add_solar_system_body("Sun")
        sim.add_body(name="Planet", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, Gmass=1e-7, radius=1e-5)
        sim.run()

        a = sim.data.sel(name="Planet").a.values
        self.assertGreater(a.size, 1, msg="No output frames were written")
        self.assertTrue(np.all(np.isfinite(a)), msg=f"Non-finite semimajor axis: {a}")
        np.testing.assert_allclose(a, 1.0, rtol=1e-6)

    def test_offline_symba_integration(self):
        """
        Integrate two massive bodies and a test particle with SyMBA and check that energy is conserved.
        """
        sim = swiftest.Simulation(
            simdir=self.simdir,
            integrator="symba",
            tstop=10.0,
            dt=0.01,
            tstep_out=1.0,
            dump_cadence=0,
            compute_conservation_values=True,
        )
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=["Inner", "Outer"],
            a=[1.0, 2.0],
            e=[0.01, 0.02],
            inc=[0.0, 1.0],
            capom=[0.0, 30.0],
            omega=[0.0, 60.0],
            capm=[0.0, 180.0],
            Gmass=[1e-7, 2e-7],
            radius=[1e-5, 1e-5],
        )
        sim.add_body(name="TestParticle", a=1.5, e=0.05, inc=2.0, capom=10.0, omega=20.0, capm=90.0)
        sim.run()

        E = sim.data.TE.values
        self.assertTrue(np.all(np.isfinite(E)), msg=f"Non-finite total energy: {E}")
        dE = np.abs((E[-1] - E[0]) / E[0])
        self.assertLess(dE, 1e-8, msg=f"Energy not conserved: relative error {dE}")


if __name__ == "__main__":
    unittest.main()
