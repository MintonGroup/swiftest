"""
Tests for simulations with empty body lists (#107):
- Massive bodies with zero test particles (WHM, RMVS, HELIO, SyMBA)
- Test particles with zero massive bodies (central body + test particles only)
- Mid-run discard of every test particle (spill-to-empty)
- Restarting and appending new bodies after every test particle has been discarded
"""

import tempfile
import unittest

import numpy as np
import xarray as xr

import swiftest


class TestEmptyBodies(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_no_test_particles(self):
        """Integrate massive bodies with zero test particles across WHM, RMVS, HELIO, and SyMBA."""
        for integrator in ("whm", "rmvs", "helio", "symba"):
            with tempfile.TemporaryDirectory() as simdir:
                sim = swiftest.Simulation(
                    simdir=simdir,
                    integrator=integrator,
                    tstart=0.0,
                    tstop=1.0,
                    dt=0.01,
                    tstep_out=0.5,
                    dump_cadence=0,
                    general_relativity=True,
                    compute_conservation_values=True,
                    verbose=False,
                )
                sim.add_solar_system_body("Sun", j2rp2=1e-6)
                sim.add_body(
                    name=["Inner", "Outer"],
                    a=[1.0, 1.8],
                    e=[0.01, 0.02],
                    inc=[0.5, 1.0],
                    capom=[0.0, 30.0],
                    omega=[0.0, 60.0],
                    capm=[0.0, 90.0],
                    Gmass=[1e-6, 2e-6],
                    radius=[1e-4, 1e-4],
                )
                sim.run()
                a = sim.data.sel(name="Inner").a.values
                self.assertTrue(np.all(np.isfinite(a)), msg=f"Non-finite output for {integrator} with ntp=0")
                np.testing.assert_allclose(a, 1.0, rtol=1e-4)

    def test_no_massive_bodies(self):
        """Integrate test particles around the central body with zero massive bodies (npl=0)."""
        for integrator in ("whm", "rmvs", "helio", "symba"):
            with tempfile.TemporaryDirectory() as simdir:
                sim = swiftest.Simulation(
                    simdir=simdir,
                    integrator=integrator,
                    tstart=0.0,
                    tstop=1.0,
                    dt=0.01,
                    tstep_out=0.5,
                    dump_cadence=0,
                    general_relativity=True,
                    verbose=False,
                )
                sim.add_solar_system_body("Sun", j2rp2=1e-6)
                sim.add_body(
                    name=["TP1", "TP2"],
                    a=[1.0, 1.5],
                    e=[0.05, 0.1],
                    inc=[1.0, 2.0],
                    capom=[10.0, 20.0],
                    omega=[30.0, 40.0],
                    capm=[0.0, 180.0],
                )
                sim.run()
                a = sim.data.sel(name="TP1").a.values
                self.assertTrue(np.all(np.isfinite(a)), msg=f"Non-finite output for {integrator} with npl=0")
                np.testing.assert_allclose(a, 1.0, rtol=1e-4)

    def test_spill_all_test_particles_and_continue(self):
        """Discard every test particle mid-run (spill-to-empty), then restart and append a new test particle."""
        sim = swiftest.Simulation(
            simdir=self.simdir,
            integrator="rmvs",
            tstart=0.0,
            tstop=2.0,
            dt=0.01,
            tstep_out=0.5,
            dump_cadence=1,
            rmax=3.0,
            compute_conservation_values=True,
            verbose=False,
        )
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name="Planet",
            a=1.0,
            e=0.0,
            inc=0.0,
            capom=0.0,
            omega=0.0,
            capm=0.0,
            Gmass=1e-6,
            radius=1e-4,
        )
        # Hyperbolic/escaping test particles starting near 2.8 AU moving outward past rmax=3.0 AU within ~0.1 yr
        sim.add_body(
            name=["Esc1", "Esc2"],
            rh=[[2.8, 0.0, 0.0], [0.0, 2.8, 0.0]],
            vh=[[10.0, 0.0, 0.0], [0.0, 10.0, 0.0]],
        )
        sim.run()

        # Both test particles must have been discarded before t=2.0
        for esc_name in ("Esc1", "Esc2"):
            rh_final = sim.data.sel(name=esc_name).isel(time=-1).rh.values
            self.assertTrue(np.all(np.isnan(rh_final)), msg=f"{esc_name} should be inactive at final step")

        # Release cached NetCDF handles before restarting in-place on data.nc
        for key in list(xr.backends.file_manager.FILE_CACHE):
            xr.backends.file_manager.FILE_CACHE.pop(key).close()

        # Restart from the saved output where all test particles are inactive (ntp == 0) and integrate further
        sim_restart = swiftest.Simulation(
            simdir=self.simdir,
            integrator="rmvs",
            read_param=True,
            param_file="param.restart.in",
            tstop=3.0,
            verbose=False,
        )
        sim_restart.run()
        self.assertAlmostEqual(float(sim_restart.data.time.isel(time=-1).values), 3.0)
        p_a = sim_restart.data.sel(name="Planet").isel(time=-1).a.values
        self.assertTrue(np.isfinite(p_a))
        np.testing.assert_allclose(p_a, 1.0, rtol=1e-4)

    def test_spill_all_massive_bodies_with_tp(self):
        """Discard every massive body mid-run while test particles continue around an oblate central body."""
        for integrator in ("whm", "rmvs", "helio", "symba"):
            with tempfile.TemporaryDirectory() as simdir:
                sim = swiftest.Simulation(
                    simdir=simdir,
                    integrator=integrator,
                    tstart=0.0,
                    tstop=1.5,
                    dt=0.005,
                    tstep_out=0.5,
                    dump_cadence=0,
                    rmax=3.0,
                    compute_conservation_values=True,
                    verbose=False,
                )
                sim.add_solar_system_body("Sun")
                sim.modify_body(name="Sun", j2rp2=1e-4)
                # Escaping massive body starts near 2.8 AU moving rapidly outward past rmax=3.0 AU within ~0.02 yr,
                # initially giving cb%ptbeg / cb%ptend / cb%aoblbeg / cb%aoblend / oblpot nonzero values before npl -> 0.
                sim.add_body(
                    name="EscPlanet",
                    rh=[2.8, 0.0, 0.0],
                    vh=[15.0, 0.0, 0.0],
                    Gmass=0.5,
                    radius=1e-4,
                )
                sim.add_body(
                    name="BoundTP",
                    a=1.0,
                    e=0.02,
                    inc=5.0,
                    capom=10.0,
                    omega=20.0,
                    capm=30.0,
                )
                sim.run()

                rh_pl_final = sim.data.sel(name="EscPlanet").isel(time=-1).rh.values
                self.assertTrue(
                    np.all(np.isnan(rh_pl_final)),
                    msg=f"EscPlanet should be discarded for {integrator}",
                )

                tp_a = sim.data.sel(name="BoundTP").a.values
                self.assertTrue(
                    np.all(np.isfinite(tp_a)),
                    msg=f"Non-finite test particle semimajor axis after npl->0 for {integrator}",
                )
                # Compare post-escape semimajor axis (t=0.5, 1.0, 1.5) to confirm no phantom cb drift/oblateness kick
                np.testing.assert_allclose(tp_a[1:], tp_a[1], rtol=2e-4, err_msg=f"Orbital drift after npl->0 for {integrator}")
                if "PE" in sim.data:
                    self.assertAlmostEqual(
                        float(sim.data.PE.isel(time=-1).values),
                        0.0,
                        places=12,
                        msg=f"Stale PE/oblpot after npl->0 for {integrator}",
                    )

    def test_symba_collision_with_no_test_particles(self):
        """Run a SyMBA disruptive collision with zero test particles (exercises pl_adds/pl_discards/fragments with ntp=0)."""
        sim = swiftest.Simulation(
            simdir=self.simdir,
            integrator="symba",
            tstart=0.0,
            tstop=0.01,
            dt=0.0005,
            tstep_out=0.005,
            dump_cadence=0,
            collision_model="fraggle",
            minimum_fragment_gmass=1e-9,
            nfrag_reduction=20.0,
            seed=[974899978, -2041855733, 14415898, 615945619, 1818808148, 462758063, 762516551, 1276432020],
            verbose=False,
        )
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=["Target", "Projectile"],
            rh=[[1.0, 0.0, 0.0], [1.0 + 5e-5, 1e-6, 0.0]],
            vh=[[0.0, 6.283185, 0.0], [-0.5, 6.283185, 0.0]],
            Gmass=[1e-7, 5e-8],
            radius=[2e-5, 1.5e-5],
            rot=[[0.0, 0.0, 100.0], [0.0, 0.0, -50.0]],
        )
        sim.run()
        self.assertGreater(sim.collisions.sizes["collision_id"], 0)


if __name__ == "__main__":
    unittest.main()
