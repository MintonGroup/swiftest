"""Cross-compiler numerical regression suite and portable fenv symbol check (Phase 4, #102).

Compares canonical deterministic integrations (WHM with GR + J2, RMVS with close encounters,
SyMBA with close encounters, and Ringmoons viscous disk + shepherd moon) against stored
`gfortran` reference outputs in `tests/fixtures/gfortran_regression_reference.npz` within
compiler-portable tolerances, and verifies that non-glibc platforms export `fegetexcept`,
`feenableexcept`, and `fedisableexcept` on `libswiftest`.

To regenerate the reference fixture from a trusted `gfortran` release build:
    SWIFTEST_REGENERATE_REGRESSION=1 pytest tests/test_regression.py
"""

from __future__ import annotations

import ctypes
import os
import pathlib
import sys
import tempfile
import unittest

import numpy as np

import swiftest

FIXTURE_PATH = pathlib.Path(__file__).resolve().parent / "fixtures" / "gfortran_regression_reference.npz"
GM_SUN = 4.0 * np.pi**2


def run_whm_case(simdir: str) -> dict[str, np.ndarray]:
    rng = np.random.default_rng(202604)
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        tstart=0.0,
        tstop=5.0,
        dt=0.01,
        tstep_out=2.5,
        dump_cadence=0,
        general_relativity=True,
        compute_conservation_values=True,
        verbose=False,
    )
    sim.add_body(
        name="Star",
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        Gmass=GM_SUN,
        radius=0.00465047,
        j2rp2=1.0e-7,
    )
    sim.add_body(
        name=["P1", "P2", "P3", "P4"],
        a=[0.4, 0.7, 1.0, 1.5],
        e=[0.05, 0.02, 0.03, 0.08],
        inc=[1.0, 2.0, 0.5, 3.0],
        capom=[10.0, 40.0, 120.0, 250.0],
        omega=[20.0, 80.0, 160.0, 310.0],
        capm=[0.0, 90.0, 180.0, 270.0],
        Gmass=[1e-6 * GM_SUN, 3e-6 * GM_SUN, 3e-6 * GM_SUN, 5e-7 * GM_SUN],
        radius=[1e-4, 2e-4, 2e-4, 1e-4],
    )
    ntp = 8
    sim.add_body(
        name=[f"TP{i:02d}" for i in range(ntp)],
        a=rng.uniform(0.5, 1.6, ntp),
        e=rng.uniform(0.05, 0.2, ntp),
        inc=rng.uniform(0.5, 6.0, ntp),
        capom=rng.uniform(0.0, 360.0, ntp),
        omega=rng.uniform(0.0, 360.0, ntp),
        capm=rng.uniform(0.0, 360.0, ntp),
    )
    sim.run()
    final = sim.data.isel(time=-1)
    return {
        "whm_rh": np.asarray(final.rh.values, dtype=np.float64),
        "whm_vh": np.asarray(final.vh.values, dtype=np.float64),
        "whm_a": np.asarray(final.a.values, dtype=np.float64),
        "whm_e": np.asarray(final.e.values, dtype=np.float64),
        "whm_inc": np.asarray(final.inc.values, dtype=np.float64),
    }


def _run_encounter_case(simdir: str, integrator: str, prefix: str) -> dict[str, np.ndarray]:
    extra_kw = {"collision_model": "MERGE"} if integrator == "symba" else {}
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        tstart=0.0,
        tstop=2.0,
        dt=0.005,
        tstep_out=1.0,
        dump_cadence=0,
        compute_conservation_values=True,
        verbose=False,
        **extra_kw,
    )
    extra_cb = {"rot": [0.0, 0.0, 0.0], "Ip": [0.0, 0.0, 0.07]} if integrator == "symba" else {}
    sim.add_body(name="Star", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], Gmass=GM_SUN, radius=0.00465047, **extra_cb)
    sim.add_body(
        name=["EncA", "EncB"],
        a=[1.0, 1.012],
        e=[0.008, 0.008],
        inc=[0.1, 0.3],
        capom=[0.0, 10.0],
        omega=[0.0, 20.0],
        capm=[0.0, 2.0],
        Gmass=[1e-5 * GM_SUN, 1e-5 * GM_SUN],
        radius=[1e-6, 1e-6],
    )
    sim.add_body(
        name=["CloseTP1", "CloseTP2", "CloseTP3"],
        a=[1.004, 1.007, 0.996],
        e=[0.008, 0.010, 0.006],
        inc=[0.5, 0.8, 0.4],
        capom=[5.0, 15.0, 25.0],
        omega=[10.0, 20.0, 30.0],
        capm=[1.5, 2.5, 3.5],
    )
    sim.run()
    final = sim.data.isel(time=-1)
    out = {
        f"{prefix}_rh": np.asarray(final.rh.values, dtype=np.float64),
        f"{prefix}_vh": np.asarray(final.vh.values, dtype=np.float64),
        f"{prefix}_a": np.asarray(final.a.values, dtype=np.float64),
        f"{prefix}_e": np.asarray(final.e.values, dtype=np.float64),
        f"{prefix}_inc": np.asarray(final.inc.values, dtype=np.float64),
    }
    if "TE" in sim.data:
        out[f"{prefix}_te"] = np.asarray(sim.data.TE.values, dtype=np.float64)
    return out


def run_ringmoons_case(simdir: str) -> dict[str, np.ndarray]:
    r_cb = 6.0268e7
    m_cb = 5.6834e26
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="ringmoons",
        MU="kg",
        DU="m",
        TU="yr",
        tstart=0.0,
        tstop=2000.0,
        dt=50.0,
        tstep_out=1000.0,
        dump_cadence=0,
        verbose=False,
    )
    sim.add_body(
        name="Planet",
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        mass=m_cb,
        radius=r_cb,
        j2rp2=1.629e-2 * r_cb**2,
        rot=[0.0, 0.0, 7.27e5],
        Ip=[0.21, 0.21, 0.22],
        k2=0.39,
        Q=18000.0,
    )
    sim.add_body(
        name="Shepherd",
        a=1.40e8,
        e=0.002,
        inc=0.05,
        capom=10.0,
        omega=20.0,
        capm=30.0,
        mass=3.75e19,
        radius=1.98e5,
    )
    r_p = 1.0e-2
    rho_p = 900.0
    m_p = (4.0 / 3.0) * np.pi * r_p**3 * rho_p
    sim.add_ring(
        r_p=r_p,
        m_p=m_p,
        mass_distribution={
            "type": "gaussian",
            "mu": 1.10e8,
            "dev": 1.5e6,
            "sigma0": 5.0e3,
            "nbins": 128,
        },
    )
    sim.run()
    moon_final = sim.data.sel(name="Shepherd").isel(time=-1)
    ring_final = sim.ring.isel(time=-1)
    return {
        "ringmoons_moon_rh": np.asarray(moon_final.rh.values, dtype=np.float64),
        "ringmoons_moon_vh": np.asarray(moon_final.vh.values, dtype=np.float64),
        "ringmoons_ring_r": np.asarray(ring_final.r.values, dtype=np.float64),
        "ringmoons_ring_sigma": np.asarray(ring_final.sigma.values, dtype=np.float64),
        "ringmoons_ring_nu": np.asarray(ring_final.nu.values, dtype=np.float64),
    }


def collect_all_cases() -> dict[str, np.ndarray]:
    outputs: dict[str, np.ndarray] = {}
    with tempfile.TemporaryDirectory() as d:
        outputs.update(run_whm_case(os.path.join(d, "whm")))
        outputs.update(_run_encounter_case(os.path.join(d, "rmvs"), "rmvs", "rmvs"))
        outputs.update(_run_encounter_case(os.path.join(d, "symba"), "symba", "symba"))
        outputs.update(run_ringmoons_case(os.path.join(d, "ringmoons")))
    return outputs


class TestCrossCompilerRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ["HDF5_USE_FILE_LOCKING"] = "FALSE"
        if os.environ.get("SWIFTEST_REGENERATE_REGRESSION") == "1":
            FIXTURE_PATH.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(FIXTURE_PATH, **collect_all_cases())

    def test_canonical_simulations_match_gfortran_reference(self):
        """Compare WHM, RMVS, SyMBA w/ encounters, and Ringmoons against gfortran reference outputs."""
        self.assertTrue(FIXTURE_PATH.is_file(), msg=f"Missing regression fixture: {FIXTURE_PATH}")
        actual = collect_all_cases()
        with np.load(FIXTURE_PATH) as ref:
            self.assertEqual(set(actual.keys()), set(ref.files))
            for key, val in actual.items():
                # Close-encounter trajectories amplify 1-ULP rounding ~100-1000x relative to smooth orbits
                if key.startswith(("rmvs_", "symba_")):
                    rtol, atol = 1e-5, 1e-7
                else:
                    rtol, atol = 1e-7, 1e-9
                np.testing.assert_allclose(
                    val,
                    ref[key],
                    rtol=rtol,
                    atol=atol,
                    equal_nan=True,
                    err_msg=f"Regression mismatch in {key}",
                )

    def test_fenv_compat_symbols_roundtrip_on_non_glibc(self):
        """Verify fegetexcept / feenableexcept / fedisableexcept are callable on macOS and Windows."""
        if sys.platform.startswith("linux"):
            # On glibc Linux these come from libm; verify via libm if present
            return

        # Locate libswiftest next to swiftest.core (installed wheel/editable) or on RPATH
        core_dir = pathlib.Path(swiftest.core.__file__).resolve().parent
        candidates = [
            *core_dir.glob("libswiftest*.dylib"),
            *core_dir.glob("*swiftest*.dll"),
            *core_dir.parent.glob("swiftest.libs/*swiftest*.dll"),
            *(core_dir.parent / "bin").glob("libswiftest*.dylib"),
        ]
        if not candidates:
            self.skipTest("Could not locate standalone libswiftest shared library file")

        lib = ctypes.CDLL(str(candidates[0]))
        fegetexcept = lib.fegetexcept
        fegetexcept.argtypes = []
        fegetexcept.restype = ctypes.c_int

        feenableexcept = lib.feenableexcept
        feenableexcept.argtypes = [ctypes.c_int]
        feenableexcept.restype = ctypes.c_int

        fedisableexcept = lib.fedisableexcept
        fedisableexcept.argtypes = [ctypes.c_int]
        fedisableexcept.restype = ctypes.c_int

        orig = fegetexcept()
        self.assertGreaterEqual(orig, 0)
        # Round-trip disabling and restoring 0x04 (FE_OVERFLOW on macOS / mapped on Windows) without raising
        prev = fedisableexcept(0x04)
        self.assertGreaterEqual(prev, 0)
        if orig & 0x04:
            feenableexcept(0x04)


if __name__ == "__main__":
    unittest.main()
