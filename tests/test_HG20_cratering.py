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

import collision_reference as ref_model
import numpy as np

import swiftest


class TestCollisions(unittest.TestCase):
    def setUp(self):
        # Initialize a target and surface for testing
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        # Clean up temporary directory
        self.tmpdir.cleanup()

    def test_HG20_cratering(self):
        """
        Tests that cratering collisions are handled correctly in the HG20 model.

        HG20: Hyodo, R., Genda, H., 2020. Escape and Accretion by Cratering Impacts: Formulation of Scaling Relations for
                High-speed Ejecta. ApJ 898 30. https://doi.org/10.3847/1538-4357/ab9897
        """
        impact_angles = np.array([30, 45, 60, 75, 90])  # degrees
        impact_velocities = np.array([1.0, 3.0, 5.0, 10.0, 15.0])  # v_escape
        ###################################################################
        # Setup and run through each set of impact angles and velocities

        for angle in impact_angles[:]:
            for velocity in impact_velocities[:]:
                sim = swiftest.Simulation(
                    simdir=self.simdir,
                    tstop=0.01,
                    dt=0.005,
                    collision_model="FRAGGLE",
                    MU2KG=1e15,
                    DU="km",
                    TU="day",
                    verbose=False,
                )

                sim.add_solar_system_body(["Mars", "Phobos", "Deimos"])

                sim.modify_body(name="Deimos", radius=6.203)  # JPL Horizons only gives the longest axis
                deimos_ds = sim.init_cond.sel(name="Deimos", time=0)
                deimos_rh = deimos_ds.rh
                deimos_vh = deimos_ds.vh
                deimos_radius = deimos_ds.radius
                deimos_v_esc = np.sqrt(2 * deimos_ds.Gmass / deimos_radius)

                # set up impactor "behind" deimos => r_hat = - vh_deimos_hat
                # we want the impact in the first time step
                r_mag = 1.07 * float(deimos_radius)  # 1 v_esc * 0.005 days ~ 0.38 deimos radii
                vhat_deimos = np.asarray(deimos_vh, dtype=float) / float(deimos_vh.swiftest.magnitude())
                r_hat = -vhat_deimos
                r = r_mag * r_hat

                # impactor velocity, at "angle" from the horizontal plane at the impactor's position, toward Deimos:
                # v_hat = -sin(angle) r_hat + cos(angle) t_hat, with t_hat perpendicular to r_hat in Deimos's orbital plane
                v_mag = float(velocity * deimos_v_esc)
                pole = np.cross(np.asarray(deimos_rh, dtype=float), vhat_deimos)
                t_hat = np.cross(pole, r_hat)
                t_hat /= np.linalg.norm(t_hat)
                alpha = np.radians(angle)
                v = v_mag * (-np.sin(alpha) * r_hat + np.cos(alpha) * t_hat)

                impactor_radius = 100.0 * sim.M2DU
                impactor_mass = [deimos_ds.mass * impactor_radius**3 / deimos_radius**3]  # [] needed for sim.add_body
                impactor_rh = r + np.asarray(deimos_rh, dtype=float)
                impactor_vh = v + np.asarray(deimos_vh, dtype=float)

                sim.add_body(name="Impactor", radius=impactor_radius, mass=impactor_mass, rh=impactor_rh, vh=impactor_vh)

                sim.run()

                ##########################################################
                # Extract impact data and check

                ctree = sim.collision_tree
                col_ev = ctree[0]
                before = col_ev.before
                after = col_ev.after

                names = [str(n) for n in before.name]
                if "Deimos" not in names:
                    self.fail("Body Deimos not found in collision data")

                # Extract body velocity
                col_body = before[0]
                v_body = col_body.vh
                r_body = col_body.rh
                Gmass_before = float(col_body.Gmass)

                Gmass_after = float(after[0].Gmass)
                Gmass_change = Gmass_after - Gmass_before

                # impact velocity

                # Extract impactor velocity and position
                impactor = before[1]
                impactor_gmass = float(impactor.Gmass)
                v_impactor = impactor.vh - v_body
                r_impactor = impactor.rh - r_body

                # Calculate impactor velocity and position magnitude
                vmag = float(v_impactor.mag)
                rmag = float(r_impactor.mag)

                # The bodies are recorded as they were found, overlapping. The collision is resolved at contact, after moving
                # them back along their two-body orbit, so measure the speed and angle there from the energy and angular
                # momentum of the relative orbit
                rcontact = float(col_body.radius) + float(impactor.radius)
                GMpair = Gmass_before + impactor_gmass
                vmag = np.sqrt(vmag**2 + 2.0 * GMpair * (1.0 / rcontact - 1.0 / rmag))
                hmag = float(r_impactor.cross(v_impactor).mag)

                # impact angle, measured from the horizontal
                impact_angle = np.rad2deg(np.arccos(min(hmag / (rcontact * vmag), 1.0)))  # degrees

                # append to output arrays
                impact_velocity = np.array(vmag / float(deimos_v_esc))
                impact_mass_change = np.array(Gmass_change / impactor_gmass)  # m_impactor units
                impact_angle = np.array(impact_angle)

                self.assertGreater(impact_angle, 0, msg="Impact angle should be positive")
                self.assertAlmostEqual(impact_angle, angle, delta=7, msg="Impact angle not as expected")
                self.assertAlmostEqual(impact_velocity, velocity, delta=0.1 * velocity, msg="Impact velocity not as expected")
                # The mass Deimos gains or loses, in units of the impactor's mass, from the independent implementation of the
                # HG20 model at the speed and angle of the impact at contact
                to_si = 1e9 / 86400.0**2  # km^3/day^2 to m^3/s^2
                theta = np.radians(float(impact_angle))
                ref = ref_model.hg20(
                    Gmass_before * to_si / ref_model.G,
                    impactor_gmass * to_si / ref_model.G,
                    float(col_body.radius) * 1e3,
                    np.zeros(3),
                    np.array([rcontact * 1e3, 0.0, 0.0]),
                    np.zeros(3),
                    vmag * 1e3 / 86400.0 * np.array([-np.sin(theta), np.cos(theta), 0.0]),
                )
                if ref["regime"] == ref_model.MERGE:  # Less than the impactor's mass escapes, and Deimos keeps all of it
                    expected_mass_change = 1.0
                else:
                    expected_mass_change = (ref["Mlr"] - Gmass_before * to_si / ref_model.G) / (
                        impactor_gmass * to_si / ref_model.G
                    )
                self.assertAlmostEqual(
                    impact_mass_change,
                    expected_mass_change,
                    places=2,
                    msg=f"Mass change due to impact not as expected at {angle} deg, {velocity} vesc",
                )

        return


if __name__ == "__main__":
    unittest.main()
