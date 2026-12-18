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

import swiftest


class TestParticleType(unittest.TestCase):
    def setUp(self):
        # Initialize a target and surface for testing
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        # Clean up temporary directory
        self.tmpdir.cleanup()

    def test_correct_particle_types(self):
        """
        Check that a variety of particles are set up with the valid particle types
        """
        print("\ntest_correct_particle_types: Check that a variety of particles are set up with the valid particle types")

        valid_particle_types = [
            swiftest.constants.PL_TINY_TYPE_NAME,
            swiftest.constants.PL_TYPE_NAME,
            swiftest.constants.TP_TYPE_NAME,
            swiftest.constants.CB_TYPE_NAME,
        ]
        sim = swiftest.Simulation(simdir=self.simdir)

        sim.add_solar_system_body(["Sun"])

        # semi-interacting body
        sim.add_body(name=["pl_massive", "pl_semi_int"], a=[1.5, 2.0], e=[0.1, 0.1], mass=[1e-11, 1e-6], radius=[1e-5, 1e-6])

        # test particle
        sim.add_body(name="tp", a=2.0, e=0.01)

        for particle_type in sim.init_cond.particle_type.values:
            self.assertTrue(particle_type in valid_particle_types, msg=f"Invalid particle type set up for {particle_type}")

        return


if __name__ == "__main__":
    unittest.main()


def test_default_names_follow_the_final_ids(tmp_path):
    """Unnamed bodies are named Body{id} from the ids they end up with, also when the central body changes."""

    def bodies(sim):
        ic = sim.init_cond
        return {
            str(n): (int(i), float(g)) for n, i, g in zip(ic.name.values, ic.id.values, ic.Gmass.isel(time=0).values, strict=True)
        }

    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    # The central body is the second one given
    sim.add_body(
        Gmass=[1e-9, 1.0, 2e-9],
        radius=[1e-6, 0.005, 1e-6],
        rh=[[1, 0, 0], [0, 0, 0], [2, 0, 0]],
        vh=[[0, 1, 0], [0, 0, 0], [0, 0.7, 0]],
    )
    assert bodies(sim) == {"Body0": (0, 1.0), "Body1": (1, 1e-9), "Body2": (2, 2e-9)}

    # A heavier body becomes central: it takes id 0, and the old central body takes its id and name
    sim.add_body(Gmass=[2.0], radius=[0.01], rh=[[0, 0, 0]], vh=[[0, 0, 0]])
    assert bodies(sim) == {"Body0": (0, 2.0), "Body1": (1, 1e-9), "Body2": (2, 2e-9), "Body3": (3, 1.0)}
    assert str(sim.init_cond.particle_type.sel(name="Body0").item()) == swiftest.constants.CB_TYPE_NAME
