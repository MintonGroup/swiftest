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

import concurrent.futures
import os
import pathlib
import subprocess
import sys
import sysconfig
import tempfile
import threading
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
        The compiled extension module should import, expose its entry points, and declare Py_MOD_GIL_NOT_USED on free-threaded Python.
        """
        from swiftest import core

        for name in ("driver", "el2xv", "xv2el", "laplace_coefficient"):
            self.assertTrue(hasattr(core, name), msg=f"swiftest.core is missing {name}")

        if (
            sysconfig.get_config_var("Py_GIL_DISABLED")
            and hasattr(sys, "_is_gil_enabled")
            and os.environ.get("PYTHON_GIL") != "1"
            and sys._xoptions.get("gil") != "1"
        ):
            # Verify in a clean subprocess without PYTHON_GIL overrides (and without third-party cftime)
            # that swiftest.core itself declares Py_MOD_GIL_NOT_USED and keeps the GIL disabled on import.
            core_path = str(pathlib.Path(core.__file__).resolve())
            check_code = (
                "import importlib.util, os, pathlib, sys; "
                f"p = pathlib.Path({core_path!r}); "
                "libs = p.parent.parent / 'swiftest.libs'; "
                "os.add_dll_directory(str(libs)) if hasattr(os, 'add_dll_directory') and libs.is_dir() else None; "
                "spec = importlib.util.spec_from_file_location('swiftest.core', str(p)); "
                "mod = importlib.util.module_from_spec(spec); "
                "spec.loader.exec_module(mod); "
                "assert hasattr(mod, 'el2xv') and hasattr(mod, 'laplace_coefficient'); "
                "assert sys._is_gil_enabled() is False, 'swiftest.core re-enabled the GIL'"
            )
            env = {k: v for k, v in os.environ.items() if k != "PYTHON_GIL"}
            subprocess.run([sys.executable, "-c", check_code], env=env, check=True)

    def test_empty_and_readonly_orbel_arrays(self):
        """
        el2xv and xv2el should handle empty (0-body) and read-only arrays cleanly without mutating flags.
        """
        from swiftest import core

        rh0, vh0 = core.el2xv([], [], [], [], [], [], [])
        self.assertEqual(rh0.shape, (0, 3))
        self.assertEqual(vh0.shape, (0, 3))

        els0 = core.xv2el(np.empty(0), np.empty((0, 3)), np.empty((0, 3)))
        self.assertEqual(len(els0), 11)
        for arr in els0:
            self.assertEqual(arr.shape, (0,))

        mu = np.array([1.0, 1.0], dtype=np.float64)
        a = np.array([1.0, 2.5], dtype=np.float64)
        e = np.array([0.05, 0.15], dtype=np.float64)
        inc = np.array([2.0, 10.0], dtype=np.float64)
        capom = np.array([15.0, 45.0], dtype=np.float64)
        omega = np.array([30.0, 90.0], dtype=np.float64)
        capm = np.array([60.0, 120.0], dtype=np.float64)
        for arr in (mu, a, e, inc, capom, omega, capm):
            arr.flags.writeable = False

        rh, vh = core.el2xv(mu, a, e, inc, capom, omega, capm)
        self.assertFalse(mu.flags.writeable)
        rh.flags.writeable = False
        vh.flags.writeable = False
        els = core.xv2el(mu, rh, vh)
        np.testing.assert_allclose(els[0], a, rtol=1e-12)
        np.testing.assert_allclose(els[1], e, rtol=1e-12)
        np.testing.assert_allclose(els[2], inc, rtol=1e-12)

        # Central body at origin should yield NaN orbital elements
        els_cb = core.xv2el(np.array([1.0]), np.zeros((1, 3)), np.zeros((1, 3)))
        for arr in els_cb:
            self.assertTrue(np.isnan(arr[0]))

    def test_multithreaded_core_concurrency(self):
        """
        Concurrent calls to el2xv, xv2el, and laplace_coefficient across threads should be race-free and deterministic.
        """
        from swiftest import core

        nworkers = 8
        nbody = 128
        rng = np.random.default_rng(42)
        mu = np.ones(nbody, dtype=np.float64)
        mu.flags.writeable = False
        a_ref = rng.uniform(0.5, 30.0, size=nbody)
        e_ref = rng.uniform(0.01, 0.4, size=nbody)
        inc_ref = rng.uniform(0.5, 30.0, size=nbody)
        capom_ref = rng.uniform(0.0, 360.0, size=nbody)
        omega_ref = rng.uniform(0.0, 360.0, size=nbody)
        capm_ref = rng.uniform(0.0, 360.0, size=nbody)
        for arr in (a_ref, e_ref, inc_ref, capom_ref, omega_ref, capm_ref):
            arr.flags.writeable = False

        rh_expected, vh_expected = core.el2xv(mu, a_ref, e_ref, inc_ref, capom_ref, omega_ref, capm_ref)
        els_expected = core.xv2el(mu, rh_expected, vh_expected)
        b_expected = core.laplace_coefficient(0.55, 0.5, 2, 1)

        barrier = threading.Barrier(nworkers)

        def worker(tid: int) -> None:
            barrier.wait()
            for _ in range(8):
                rh, vh = core.el2xv(mu, a_ref, e_ref, inc_ref, capom_ref, omega_ref, capm_ref)
                els = core.xv2el(mu, rh, vh)
                b_val = core.laplace_coefficient(0.55, 0.5, 2, 1)
                np.testing.assert_allclose(rh, rh_expected, rtol=1e-14, atol=1e-14)
                np.testing.assert_allclose(vh, vh_expected, rtol=1e-14, atol=1e-14)
                np.testing.assert_allclose(els[0], els_expected[0], rtol=1e-13, atol=1e-13)
                self.assertEqual(b_val, b_expected)

        if sysconfig.get_config_var("Py_GIL_DISABLED") and os.environ.get("PYTHON_GIL") == "0":
            self.assertFalse(sys._is_gil_enabled())

        with concurrent.futures.ThreadPoolExecutor(max_workers=nworkers) as pool:
            futures = [pool.submit(worker, i) for i in range(nworkers)]
            for fut in futures:
                fut.result()

    def test_offline_whm_integration(self):
        """
        Integrate a single planet on a circular orbit with WHM and check that the orbit is preserved.
        """
        if not swiftest.HAS_ARROW_STACK:
            # Exercise the Fortran driver with ASCII inputs -> Arrow IPC output even when pyarrow/awkward
            # binary wheels are not yet published for a pre-release free-threaded Python (e.g. cp315t).
            sim = swiftest.Simulation(
                simdir=self.simdir,
                integrator="whm",
                init_cond_file_type="ASCII",
                tstop=10.0,
                dt=0.01,
                tstep_out=1.0,
                dump_cadence=0,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(name="Planet", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, Gmass=1e-7, radius=1e-5)
            sim.save()
            from contextlib import chdir

            with chdir(self.simdir):
                swiftest.core.driver("whm", "param.yaml", "quiet")
            frames_path = pathlib.Path(self.simdir) / "data.swiftest" / "frames.arrows"
            self.assertTrue(frames_path.is_file() and frames_path.stat().st_size > 0)
            return

        sim = swiftest.Simulation(simdir=self.simdir, integrator="whm", tstop=10.0, dt=0.01, tstep_out=1.0, dump_cadence=0)
        sim.add_solar_system_body("Sun")
        sim.add_body(name="Planet", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, Gmass=1e-7, radius=1e-5)
        sim.run()

        traj = sim.trajectory("Planet", compute_elements=True)
        a = np.asarray(traj.a)
        self.assertGreater(a.size, 1, msg="No output frames were written")
        self.assertTrue(np.all(np.isfinite(a)), msg=f"Non-finite semimajor axis: {a}")
        np.testing.assert_allclose(a, 1.0, rtol=1e-6)
        sim.close()

    def test_offline_symba_integration(self):
        """
        Integrate two massive bodies and a test particle with SyMBA and check that energy is conserved.
        """
        if not swiftest.HAS_ARROW_STACK:
            sim = swiftest.Simulation(
                simdir=self.simdir,
                integrator="symba",
                init_cond_file_type="ASCII",
                tstop=10.0,
                dt=0.01,
                tstep_out=1.0,
                dump_cadence=0,
                compute_conservation_values=True,
                verbose=False,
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
            sim.save()
            from contextlib import chdir

            with chdir(self.simdir):
                swiftest.core.driver("symba", "param.yaml", "quiet")
            frames_path = pathlib.Path(self.simdir) / "data.swiftest" / "frames.arrows"
            self.assertTrue(frames_path.is_file() and frames_path.stat().st_size > 0)
            return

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

        E = np.asarray(sim.conservation.TE)
        self.assertTrue(np.all(np.isfinite(E)), msg=f"Non-finite total energy: {E}")
        dE = np.abs((E[-1] - E[0]) / E[0])
        self.assertLess(dE, 1e-8, msg=f"Energy not conserved: relative error {dE}")

        self.assertGreater(len(sim.frames), 1)
        self.assertEqual(len(sim.bodies), 4)
        el = sim.frames.pl.xv2el()
        self.assertEqual(len(el), len(sim.frames))
        sim.close()


if __name__ == "__main__":
    unittest.main()
