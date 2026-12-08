"""Tests for OpenMP thread count selection and caller state restoration (#104)."""

from __future__ import annotations

import os
import pathlib
import re
import subprocess
import sys
import tempfile
import unittest

import numpy as np

NTHREADS_RE = re.compile(r"Number of threads\s*=\s*(\d+)")


def _parse_logged_threads(simdir: str) -> int | None:
    log_path = pathlib.Path(simdir) / "swiftest.log"
    text = log_path.read_text()
    m = NTHREADS_RE.search(text)
    return int(m.group(1)) if m else None


class TestOpenMPThreads(unittest.TestCase):
    def _run_python_snippet(self, code: str, omp_num_threads: str | None) -> str:
        env = os.environ.copy()
        env["HDF5_USE_FILE_LOCKING"] = "FALSE"
        env["OMP_DYNAMIC"] = "FALSE"
        if omp_num_threads is None:
            env.pop("OMP_NUM_THREADS", None)
        else:
            env["OMP_NUM_THREADS"] = omp_num_threads
        res = subprocess.run(
            [sys.executable, "-c", code],
            env=env,
            capture_output=True,
            text=True,
        )
        self.assertEqual(res.returncode, 0, msg=f"Subprocess failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
        return res.stdout.strip()

    def test_small_and_tp_simulations_use_single_thread(self):
        """Small simulations and low-npl test-particle runs select 1 thread even when multiple threads are available."""
        code = """
import pathlib, re, tempfile, numpy as np, swiftest

rng = np.random.default_rng(7)
with tempfile.TemporaryDirectory() as d:
    sim = swiftest.Simulation(
        simdir=d, integrator="symba", tstart=0.0, tstop=0.02, dt=0.01, tstep_out=0.02,
        init_cond_format="XV", output_format="XV", verbose=False,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"P{i}" for i in range(4)],
        rh=[[1.0+i, 0.0, 0.0] for i in range(4)],
        vh=[[0.0, 6.28/np.sqrt(1.0+i), 0.0] for i in range(4)],
        Gmass=[1e-6]*4,
        radius=[1e-5]*4,
    )
    r_tp = rng.uniform(6.0, 20.0, 200)
    rh_tp = np.column_stack([r_tp, np.zeros(200), np.zeros(200)])
    vh_tp = np.column_stack([np.zeros(200), 6.28 / np.sqrt(r_tp), np.zeros(200)])
    sim.add_body(name=[f"TP{i}" for i in range(200)], rh=rh_tp, vh=vh_tp)
    sim.run()
    text = (pathlib.Path(d) / "swiftest.log").read_text()
    m = re.search(r"Number of threads\\s*=\\s*(\\d+)", text)
    print("NO_OMP" if m is None else m.group(1))
"""
        out = self._run_python_snippet(code, omp_num_threads="6")
        if out == "NO_OMP":
            self.skipTest("Swiftest built without OpenMP")
        self.assertEqual(int(out), 1)

    def test_scaling_cap_gmtiny_and_caller_restoration(self):
        """Verify gradual nthreads scaling, OMP_NUM_THREADS cap, gmtiny awareness, and restoration across runs."""
        code = """
import pathlib, re, tempfile, numpy as np, swiftest

def run_npl(npl, gmtiny=None, nplm=None):
    with tempfile.TemporaryDirectory() as d:
        kw = {"gmtiny": gmtiny} if gmtiny is not None else {}
        sim = swiftest.Simulation(
            simdir=d, integrator="symba", tstart=0.0, tstop=0.01, dt=0.005, tstep_out=0.01,
            init_cond_format="XV", output_format="XV", verbose=False, **kw,
        )
        sim.add_solar_system_body("Sun")
        r = np.linspace(1.0, 50.0, npl)
        rh = np.column_stack([r, np.zeros(npl), np.zeros(npl)])
        vh = np.column_stack([np.zeros(npl), 2.0 * np.pi / np.sqrt(r), np.zeros(npl)])
        if nplm is not None:
            gmass = np.concatenate([np.full(nplm, 1e-6), np.full(npl - nplm, 1e-10)])
        else:
            gmass = np.full(npl, 1e-8)
        sim.add_body(
            name=[f"PL{i:04d}" for i in range(npl)],
            rh=rh, vh=vh, Gmass=gmass, radius=np.full(npl, 1e-6),
        )
        sim.run()
        text = (pathlib.Path(d) / "swiftest.log").read_text()
        m = re.search(r"Number of threads\\s*=\\s*(\\d+)", text)
        return None if m is None else int(m.group(1))

# In one process with OMP_NUM_THREADS=6:
# 1) Small run (npl=4) -> 1 thread
t_small = run_npl(4)
if t_small is None:
    print("NO_OMP")
else:
    # 2) Medium run after small run in SAME process (npl=180 -> nplpl=16110 -> int(sqrt(16110/2500)) = 2)
    t_med = run_npl(180)
    # 3) Larger run in SAME process (npl=300 -> nplpl=44850 -> int(sqrt(44850/2500)) = 4)
    t_large = run_npl(300)
    # 4) Semi-interacting gmtiny run (npl=300, nplm=4 -> nplpl=1190 -> 1 thread)
    t_gmtiny = run_npl(300, gmtiny=1e-8, nplm=4)
    print(f"{t_small},{t_med},{t_large},{t_gmtiny}")
"""
        out = self._run_python_snippet(code, omp_num_threads="6")
        if out == "NO_OMP":
            self.skipTest("Swiftest built without OpenMP")
        self.assertEqual(out, "1,2,4,1")

        # Also verify caller cap when OMP_NUM_THREADS=3 on npl=300 (ideal=4, capped at 3)
        out_capped = self._run_python_snippet(code, omp_num_threads="3")
        self.assertEqual(out_capped, "1,2,3,1")


if __name__ == "__main__":
    unittest.main()
