"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

import tempfile
import unittest

import numpy as np

import swiftest

GM_SUN = 4.0 * np.pi**2


def run_whm(with_escaper):
    """
    Two giant planets with WHM, and optionally a Jupiter-mass body inside them that leaves the system along the z axis
    and is discarded at rmax. Returns the final heliocentric positions of the two planets.
    """
    with tempfile.TemporaryDirectory() as simdir:
        sim = swiftest.Simulation(
            simdir=simdir,
            integrator="whm",
            tstop=500.0,
            dt=0.02,
            tstep_out=500.0,
            rmax=30.0,
            general_relativity=False,
            verbose=False,
        )
        sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], Gmass=GM_SUN, radius=0.00465047)
        sim.add_body(
            name=["P1", "P2"],
            a=[5.2, 9.5],
            e=[0.05, 0.05],
            inc=[1.0, 2.0],
            capom=[100.0, 110.0],
            omega=[270.0, 340.0],
            capm=[20.0, 300.0],
            Gmass=[1e-3 * GM_SUN, 3e-4 * GM_SUN],
            radius=[5e-4, 4e-4],
        )
        if with_escaper:
            sim.add_body(name="Escaper", rh=[0.0, 0.0, 1.0], vh=[0.0, 0.0, 200.0], Gmass=1e-3 * GM_SUN, radius=5e-4)
        sim.run()
        ds = sim.to_xarray("data")
        final = ds.isel(time=-1)
        names = [str(n) for n in ds.name.values]
        lactive = "Escaper" not in names or not np.all(np.isfinite(final.sel(name="Escaper").rh.values))
        return lactive, {n: final.sel(name=n).rh.values for n in ("P1", "P2")}


class TestWHMDiscard(unittest.TestCase):
    def test_planets_after_a_discard_match_a_run_without_the_body(self):
        """
        After a massive body is discarded, the bodies outside it must drift about the remaining interior mass. Before
        the Jacobi masses were rebuilt on a discard, they kept the discarded body's mass, which changed their mean
        motions: after 500 years the planets were about 0.4 AU from where they are without the escaper. The escaper's
        pull while it passes leaves them within a few hundredths of an AU.
        """
        _, reference = run_whm(with_escaper=False)
        lgone, perturbed = run_whm(with_escaper=True)
        self.assertTrue(lgone, msg="the escaper was not discarded")
        for name in ("P1", "P2"):
            with self.subTest(planet=name):
                self.assertLess(np.linalg.norm(perturbed[name] - reference[name]), 0.1)


if __name__ == "__main__":
    unittest.main()
