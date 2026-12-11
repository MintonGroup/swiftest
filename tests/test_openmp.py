"""Tests for OpenMP thread selection (#104).

Each parallel region picks its own team size from its work and the thread cost measured on the machine at run start
(``src/misc/omp_tuning_module.f90``), capped at ``OMP_NUM_THREADS``. The measured costs depend on the machine and on its
load (a CI runner running several test workers at once can make a team look free or ruinous), so the tests that check
which regions get a team fix the cost model with ``SWIFTEST_OMP_FORK_COST`` and ``SWIFTEST_OMP_PAIR_COST``; with the
measured costs, only the cap is checked. With ``SWIFTEST_OMP_DEBUG`` set, Swiftest logs a histogram of the regions it ran
(work bin, team size, count).
"""

from __future__ import annotations

import os
import subprocess
import sys
import unittest

_SNIPPET = """
import pathlib, re, tempfile, numpy as np, swiftest

def run(npl, ntp=0, integrator="symba"):
    with tempfile.TemporaryDirectory() as d:
        sim = swiftest.Simulation(
            simdir=d, integrator=integrator, tstart=0.0, tstop=0.02, dt=0.01, tstep_out=0.02,
            init_cond_format="XV", output_format="XV", verbose=False,
        )
        sim.add_solar_system_body("Sun")
        r = np.linspace(1.0, 50.0, npl)
        sim.add_body(
            name=[f"PL{i:05d}" for i in range(npl)],
            rh=np.column_stack([r, np.zeros(npl), np.zeros(npl)]),
            vh=np.column_stack([np.zeros(npl), 2.0 * np.pi / np.sqrt(r), np.zeros(npl)]),
            Gmass=np.full(npl, 1e-9), radius=np.full(npl, 1e-7),
        )
        if ntp:
            rng = np.random.default_rng(7)
            rt = rng.uniform(6.0, 20.0, ntp)
            sim.add_body(
                name=[f"TP{i:05d}" for i in range(ntp)],
                rh=np.column_stack([rt, np.zeros(ntp), np.zeros(ntp)]),
                vh=np.column_stack([np.zeros(ntp), 2.0 * np.pi / np.sqrt(rt), np.zeros(ntp)]),
            )
        sim.run()
        text = (pathlib.Path(d) / "swiftest.log").read_text()
    m = re.search(r"Maximum number of threads\\s*=\\s*(\\d+)", text)
    if m is None:
        return None
    teams = [int(t) for t in re.findall(r"threads\\s+(\\d+)\\s+regions", text)]
    return int(m.group(1)), max(teams, default=1)

small = run(4, ntp=200)
if small is None:
    print("NO_OMP")
else:
    large = run(2000)
    print(f"{small[0]},{small[1]},{large[0]},{large[1]}")
"""


# 10 us for any team of two or more threads and 1 ns per pair: no team pays for itself below 2e4 pairs of work, and
# above that the largest team allowed is fastest
_FIXED_COSTS = {"SWIFTEST_OMP_FORK_COST": "1e-5", "SWIFTEST_OMP_PAIR_COST": "1e-9"}


class TestOpenMPThreads(unittest.TestCase):
    def _run(self, omp_num_threads: str, fixed_costs: bool) -> str:
        env = os.environ.copy()
        env["OMP_DYNAMIC"] = "FALSE"
        env["OMP_NUM_THREADS"] = omp_num_threads
        env["SWIFTEST_OMP_DEBUG"] = "1"
        for key in ("SWIFTEST_OMP_FORK_COST_SCALE", *_FIXED_COSTS):
            env.pop(key, None)
        if fixed_costs:
            env.update(_FIXED_COSTS)
        res = subprocess.run([sys.executable, "-c", _SNIPPET], env=env, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, msg=f"Subprocess failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
        return res.stdout.strip().splitlines()[-1]

    def _teams(self, cap: int, fixed_costs: bool) -> tuple[int, int]:
        out = self._run(str(cap), fixed_costs)
        if out == "NO_OMP":
            self.skipTest("Swiftest built without OpenMP")
        max_small, team_small, max_large, team_large = (int(x) for x in out.split(","))
        # OMP_NUM_THREADS is the cap reported for every run, and no region ever exceeds it
        self.assertEqual(max_small, cap)
        self.assertEqual(max_large, cap)
        self.assertLessEqual(team_small, cap)
        self.assertLessEqual(team_large, cap)
        return team_small, team_large

    def _check_fixed(self, cap: int) -> None:
        team_small, team_large = self._teams(cap, fixed_costs=True)
        # 4 planets + 200 test particles: no region has the 2e4 pairs of work a team needs
        self.assertEqual(team_small, 1)
        # 2000 fully interacting bodies: ~2e6 pairs per force evaluation, so the largest team allowed
        self.assertEqual(team_large, cap)

    def test_small_regions_serial_large_threaded_cap_6(self):
        self._check_fixed(6)

    def test_cap_respected_3(self):
        self._check_fixed(3)

    def test_cap_respected_measured_costs(self):
        self._teams(3, fixed_costs=False)


if __name__ == "__main__":
    unittest.main()
