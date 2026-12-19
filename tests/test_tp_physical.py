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
from pathlib import Path

import numpy as np
import pyarrow as pa

import swiftest

RUN_ARGS = {"tstop": 2.0, "dt": 0.01, "tstep_out": 0.5, "dump_cadence": 1, "verbose": False}
TP_NAMES = ["Point", "Sized", "Zero"]


def _build(simdir: str, integrator: str, physical: bool) -> swiftest.Simulation:
    """Sun and Jupiter with three test particles; with physical, two of them carry physical properties."""
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, DU="AU", TU="y", MU="Msun", clean=True, **RUN_ARGS)
    sim.add_solar_system_body(["Sun", "Jupiter"])
    sim.add_body(name="Point", a=2.5, e=0.1, inc=3.0, capm=10.0)
    if physical:
        sim.add_body(
            name="Sized",
            a=3.0,
            e=0.05,
            inc=5.0,
            capm=120.0,
            radius=1e-9,
            density=2.0e6,
            rot=[0.0, 0.0, 1.0e5],
            albedo=0.1,
            emissivity=0.9,
            rot_k=0.25,
            gamma=300.0,
        )
        sim.add_body(name="Zero", a=3.5, e=0.2, inc=1.0, capm=240.0, radius=0.0)
    else:
        sim.add_body(name="Sized", a=3.0, e=0.05, inc=5.0, capm=120.0)
        sim.add_body(name="Zero", a=3.5, e=0.2, inc=1.0, capm=240.0)
    return sim


def _tp_schema(simdir: str, dataset: str) -> list[str]:
    path = Path(simdir) / dataset / "tp_states.arrows"
    with pa.memory_map(str(path)) as source:
        return pa.ipc.open_stream(source).schema.names


class TestTestParticlePhysicalProperties(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_point_particles_have_no_physical_columns(self):
        """Without a test particle radius the tp stream keeps its old layout."""
        simdir = str(self.root / "point")
        sim = _build(simdir, "whm", physical=False)
        sim.run()
        for dataset in ("init_cond.swiftest", "data.swiftest"):
            names = _tp_schema(simdir, dataset)
            for col in ("radius", "density", "rot"):
                self.assertNotIn(col, names, f"{dataset} has {col}")

    def test_properties_round_trip_and_leave_orbits_unchanged(self):
        """Physical properties are kept through a run, and do not change the orbits without non-gravitational forces."""
        for integrator in ("whm", "helio", "rmvs", "symba"):
            with self.subTest(integrator=integrator):
                phys_dir = str(self.root / f"{integrator}_phys")
                point_dir = str(self.root / f"{integrator}_point")
                sim = _build(phys_dir, integrator, physical=True)
                sim.run()
                ref = _build(point_dir, integrator, physical=False)
                ref.run()

                for dataset in ("init_cond.swiftest", "data.swiftest"):
                    names = _tp_schema(phys_dir, dataset)
                    for col in ("radius", "density", "rot"):
                        self.assertIn(col, names, f"{dataset} lacks {col}")

                data = sim.data
                self.assertEqual(data.sizes["time"], 5)
                sized = data.sel(name="Sized")
                np.testing.assert_array_equal(sized["radius"].values, 1e-9)
                np.testing.assert_array_equal(sized["density"].values, 2.0e6)
                np.testing.assert_array_equal(sized["rot"].values, np.tile([0.0, 0.0, 1.0e5], (5, 1)))
                self.assertEqual(float(sized["albedo"]), 0.1)
                self.assertEqual(float(sized["emissivity"]), 0.9)
                self.assertEqual(float(sized["rot_k"]), 0.25)
                self.assertEqual(float(sized["gamma"]), 300.0)
                # A test particle without a radius is a point among sized ones
                np.testing.assert_array_equal(data.sel(name="Point")["radius"].values, 0.0)
                np.testing.assert_array_equal(data.sel(name="Zero")["radius"].values, 0.0)

                for name in TP_NAMES:
                    np.testing.assert_array_equal(
                        data.sel(name=name)["rh"].values,
                        ref.data.sel(name=name)["rh"].values,
                        err_msg=f"{integrator}: {name} moved differently",
                    )

    def test_restart_keeps_properties(self):
        """A restart reads the physical properties back from the output and reproduces the run."""
        simdir = str(self.root / "restart")
        sim = _build(simdir, "whm", physical=True)
        sim.run()
        full = sim.data.copy(deep=True)

        restarted = swiftest.Simulation(simdir=simdir, integrator="whm", read_data=True, verbose=False)
        restarted.run(restart_from=2)
        data = restarted.data
        self.assertEqual(data.sizes["time"], 5)
        for var in ("rh", "vh", "radius", "density", "rot"):
            np.testing.assert_array_equal(data[var].sel(name=TP_NAMES).values, full[var].sel(name=TP_NAMES).values, err_msg=var)
        self.assertEqual(float(data.sel(name="Sized")["albedo"]), 0.1)

    def test_density_must_be_positive(self):
        sim = swiftest.Simulation(simdir=str(self.root / "bad"), DU="AU", TU="y", MU="Msun", verbose=False)
        sim.add_solar_system_body(["Sun"])
        with self.assertRaises(ValueError):
            sim.add_body(name="Bad", a=1.0, radius=1e-9, density=-1.0)


if __name__ == "__main__":
    unittest.main()
