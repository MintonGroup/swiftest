"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest

import awkward as ak
import numpy as np

import swiftest


def _vec3_to_2d(vec) -> np.ndarray:
    """Convert an Awkward/Vector3D record array with (x, y, z) fields into a plain (N, 3) float64 array."""
    return np.column_stack(
        [
            np.asarray(ak.to_numpy(vec.x), dtype=np.float64),
            np.asarray(ak.to_numpy(vec.y), dtype=np.float64),
            np.asarray(ak.to_numpy(vec.z), dtype=np.float64),
        ]
    )


def _assert_runs_identical(tc: unittest.TestCase, sim_ref: swiftest.Simulation, sim_test: swiftest.Simulation, label: str):
    """Assert exact equivalence of final states, closest-encounter logs, and collision trees."""
    # 1. Final frame state vectors (massive bodies + test particles)
    f_ref = sim_ref.frames[-1]
    f_test = sim_test.frames[-1]

    for btype in ("pl", "tp"):
        ids_ref = np.asarray(ak.to_numpy(getattr(f_ref, btype).id))
        ids_test = np.asarray(ak.to_numpy(getattr(f_test, btype).id))
        np.testing.assert_array_equal(ids_test, ids_ref, err_msg=f"{label}: surviving {btype} IDs differ")
        if len(ids_ref) > 0:
            order_ref = np.argsort(ids_ref)
            order_test = np.argsort(ids_test)
            for vec in ("rh", "vh"):
                v_ref = _vec3_to_2d(getattr(getattr(f_ref, btype), vec))[order_ref]
                v_test = _vec3_to_2d(getattr(getattr(f_test, btype), vec))[order_test]
                np.testing.assert_array_equal(
                    v_test,
                    v_ref,
                    err_msg=f"{label}: final {btype}.{vec} differs (max abs diff = {np.max(np.abs(v_test - v_ref)):.3e})",
                )

    # 2. Closest encounter records (zero false negatives and zero false positives)
    c_ref = sim_ref.encounter_log.closest
    c_test = sim_test.encounter_log.closest
    tc.assertEqual(len(c_test), len(c_ref), msg=f"{label}: closest encounter count differs ({len(c_test)} vs {len(c_ref)})")
    if len(c_ref) > 0:
        for col in ("id1", "id2", "time", "d_min"):
            a_ref = np.asarray(ak.to_numpy(c_ref[col]))
            a_test = np.asarray(ak.to_numpy(c_test[col]))
            np.testing.assert_array_equal(a_test, a_ref, err_msg=f"{label}: encounter_log.closest[{col}] differs")

    # 3. Collision / discard events
    ct_ref = sim_ref.collision_tree
    ct_test = sim_test.collision_tree
    tc.assertEqual(len(ct_test), len(ct_ref), msg=f"{label}: collision_tree count differs ({len(ct_test)} vs {len(ct_ref)})")
    for k in range(len(ct_ref)):
        tc.assertEqual(str(ct_test[k].regime), str(ct_ref[k].regime), msg=f"{label}: collision {k} regime differs")
        tc.assertEqual(float(ct_test[k].time), float(ct_ref[k].time), msg=f"{label}: collision {k} time differs")


class TestEncounterBroadphase(unittest.TestCase):
    """Verify zero false negatives and bit-for-bit parity between SORTSWEEP and TRIANGULAR encounter checks."""

    def _run_pair(self, setup_fn, run_kwargs: dict, label: str, min_encounters: int = 1):
        with tempfile.TemporaryDirectory() as d_tri, tempfile.TemporaryDirectory() as d_sas:
            sim_tri = setup_fn(d_tri, "TRIANGULAR")
            sim_sas = setup_fn(d_sas, "SORTSWEEP")
            sim_tri.run(**run_kwargs)
            sim_sas.run(**run_kwargs)
            if min_encounters > 0:
                self.assertGreaterEqual(
                    len(sim_tri.encounter_log.closest),
                    min_encounters,
                    msg=f"{label}: test setup did not produce >= {min_encounters} closest encounters",
                )
            _assert_runs_identical(self, sim_tri, sim_sas, label)

    def test_symba_plpl_excited_disk_and_mergers(self):
        """All-massive SyMBA disk (N > 32) with cold, eccentric, inclined, and retrograde bodies + mergers."""
        rng = np.random.default_rng(13901)
        npl = 80
        a = rng.uniform(0.5, 2.0, npl)
        e = np.concatenate([rng.uniform(0.01, 0.05, 35), rng.uniform(0.15, 0.40, 45)])
        inc = np.concatenate([rng.uniform(0.0, 2.0, 40), rng.uniform(5.0, 20.0, 30), rng.uniform(160.0, 178.0, 10)])
        capom = rng.uniform(0.0, 360.0, npl)
        omega = rng.uniform(0.0, 360.0, npl)
        capm = rng.uniform(0.0, 360.0, npl)
        mass = rng.uniform(1e-5, 5e-5, npl)
        radius = np.full(npl, 5e-3)

        # Force guaranteed close pairs across radial shells
        a[1] = a[0] + 0.005
        e[1] = e[0]
        inc[1] = inc[0]
        capom[1] = capom[0]
        omega[1] = omega[0]
        capm[1] = (capm[0] + 0.8) % 360.0

        def setup(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                collision_model="merge",
                seed=42,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=[f"PL{i:03d}" for i in range(npl)],
                a=a,
                e=e,
                inc=inc,
                capom=capom,
                omega=omega,
                capm=capm,
                mass=mass,
                radius=radius,
            )
            return sim

        self._run_pair(
            setup,
            {"tstart": 0.0, "tstop": 0.5, "dt": 0.01, "tstep_out": 0.25, "dump_cadence": 0},
            label="SyMBA pl-pl excited disk",
            min_encounters=1,
        )

    def test_symba_plpl_hyperbolic_and_sundivers(self):
        """Massive-body hyperbolic flybys (e > 1) and sundivers (e = 0.96) with large |v_r|*dt >> renc."""
        rng = np.random.default_rng(13902)
        n_bg = 40
        a_bg = rng.uniform(0.6, 4.0, n_bg)
        e_bg = rng.uniform(0.01, 0.3, n_bg)
        inc_bg = rng.uniform(0.0, 5.0, n_bg)
        capom_bg = rng.uniform(0.0, 360.0, n_bg)
        omega_bg = rng.uniform(0.0, 360.0, n_bg)
        capm_bg = rng.uniform(0.0, 360.0, n_bg)

        # Target planet at (1.0, 0.0, 0.0) with circular velocity (0, 2*pi, 0)
        # Hyperbolic interceptor aimed radially across the target mid-step (|v_r|*dt ~ 0.15 AU >> renc ~ 0.03 AU)
        r_target = np.array([1.0, 0.0, 0.0])
        v_target = np.array([0.0, 2.0 * np.pi, 0.0])
        dt = 0.01
        r_hyp = r_target + np.array([0.12, -0.02, 0.001])
        v_hyp = v_target + np.array([-24.0, 4.0, -0.2])  # crosses target at t ~ 0.005 (mid-step!)

        # Sundiver at high eccentricity e=0.96 passing near target
        r_sun = np.array([0.5, 0.05, 0.0])
        v_sun = np.array([12.0, 1.0, 0.0])

        def setup(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                collision_model="merge",
                seed=123,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=[f"BG{i:02d}" for i in range(n_bg)],
                a=a_bg,
                e=e_bg,
                inc=inc_bg,
                capom=capom_bg,
                omega=omega_bg,
                capm=capm_bg,
                mass=np.full(n_bg, 1e-6),
                radius=np.full(n_bg, 1e-4),
            )
            sim.add_body(
                name=["Target", "Hyperbolic", "Sundiver"],
                rh=np.vstack([r_target, r_hyp, r_sun]),
                vh=np.vstack([v_target, v_hyp, v_sun]),
                mass=np.array([1e-4, 1e-6, 1e-6]),
                radius=np.array([1e-3, 1e-4, 1e-4]),
            )
            return sim

        self._run_pair(
            setup,
            {"tstart": 0.0, "tstop": 0.10, "dt": dt, "tstep_out": 0.05, "dump_cadence": 0},
            label="SyMBA pl-pl hyperbolic & sundiver",
            min_encounters=1,
        )

    def test_symba_semi_interacting_plplm_path_a_and_b(self):
        """Semi-interacting SyMBA (mtiny) exercising both Path A (sparse CSR) and Path B (dense radial binary search)."""
        rng = np.random.default_rng(13903)

        # Case 1: Path A — 6 spaced planets + 200 planetesimals (mostly non-crossing belts + crossing swarm)
        nplm_a = 6
        nplt_a = 200
        a_m_a = np.array([0.5, 1.0, 1.8, 3.5, 6.0, 10.0])
        a_t_a = np.concatenate([rng.uniform(2.2, 2.9, 100), rng.uniform(0.45, 10.5, 100)])
        e_t_a = np.concatenate([rng.uniform(0.01, 0.04, 100), rng.uniform(0.05, 0.25, 100)])
        inc_t_a = rng.uniform(0.0, 5.0, nplt_a)
        capom_t_a = rng.uniform(0.0, 360.0, nplt_a)
        omega_t_a = rng.uniform(0.0, 360.0, nplt_a)
        capm_t_a = rng.uniform(0.0, 360.0, nplt_a)
        # Put a planetesimal right on planet 1's orbit for guaranteed encounters
        a_t_a[100] = 1.005
        e_t_a[100] = 0.01
        inc_t_a[100] = 0.1
        capm_t_a[100] = 1.0

        def setup_a(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                collision_model="merge",
                mtiny=1e-6,
                seed=7,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=[f"P{i}" for i in range(nplm_a)],
                a=a_m_a,
                e=np.full(nplm_a, 0.01),
                inc=np.zeros(nplm_a),
                capom=np.zeros(nplm_a),
                omega=np.zeros(nplm_a),
                capm=np.linspace(0.0, 300.0, nplm_a),
                mass=np.full(nplm_a, 5e-5),
                radius=np.full(nplm_a, 1e-3),
            )
            sim.add_body(
                name=[f"T{i:03d}" for i in range(nplt_a)],
                a=a_t_a,
                e=e_t_a,
                inc=inc_t_a,
                capom=capom_t_a,
                omega=omega_t_a,
                capm=capm_t_a,
                mass=np.full(nplt_a, 1e-8),
                radius=np.full(nplt_a, 1e-4),
            )
            return sim

        self._run_pair(
            setup_a,
            {"tstart": 0.0, "tstop": 0.4, "dt": 0.01, "tstep_out": 0.2, "dump_cadence": 0},
            label="SyMBA plm-plt Path A (sparse CSR)",
            min_encounters=1,
        )

        # Case 2: Path B — 25 densely overlapping embryos + 120 eccentric planetesimals (forces Path B!)
        nplm_b = 25
        nplt_b = 120
        a_m_b = rng.uniform(0.8, 1.5, nplm_b)
        e_m_b = rng.uniform(0.05, 0.15, nplm_b)
        a_t_b = rng.uniform(0.75, 1.55, nplt_b)
        e_t_b = rng.uniform(0.05, 0.25, nplt_b)
        inc_m_b = rng.uniform(0.0, 2.0, nplm_b)
        inc_t_b = rng.uniform(0.0, 3.0, nplt_b)
        capom_m_b = rng.uniform(0.0, 360.0, nplm_b)
        omega_m_b = rng.uniform(0.0, 360.0, nplm_b)
        capm_m_b = rng.uniform(0.0, 360.0, nplm_b)
        capom_t_b = rng.uniform(0.0, 360.0, nplt_b)
        omega_t_b = rng.uniform(0.0, 360.0, nplt_b)
        capm_t_b = rng.uniform(0.0, 360.0, nplt_b)

        def setup_b(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                collision_model="merge",
                mtiny=1e-6,
                seed=8,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=[f"E{i:02d}" for i in range(nplm_b)],
                a=a_m_b,
                e=e_m_b,
                inc=inc_m_b,
                capom=capom_m_b,
                omega=omega_m_b,
                capm=capm_m_b,
                mass=np.full(nplm_b, 2e-5),
                radius=np.full(nplm_b, 1e-3),
            )
            sim.add_body(
                name=[f"P{i:03d}" for i in range(nplt_b)],
                a=a_t_b,
                e=e_t_b,
                inc=inc_t_b,
                capom=capom_t_b,
                omega=omega_t_b,
                capm=capm_t_b,
                mass=np.full(nplt_b, 1e-8),
                radius=np.full(nplt_b, 1e-4),
            )
            return sim

        self._run_pair(
            setup_b,
            {"tstart": 0.0, "tstop": 0.3, "dt": 0.01, "tstep_out": 0.15, "dump_cadence": 0},
            label="SyMBA plm-plt Path B (dense binary search)",
            min_encounters=1,
        )

    def test_symba_pltp_opik_noncrossing_and_scattering(self):
        """SyMBA PL-TP with non-crossing belts, planet-crossers, retrograde TPs, and hyperbolic flyby TPs."""
        rng = np.random.default_rng(13904)
        n_belt = 200
        n_cross = 180
        # Non-crossing asteroid belt (2.1 - 3.2 AU) and KBOs (35 - 45 AU)
        a_belt = np.concatenate([rng.uniform(2.1, 3.2, 100), rng.uniform(35.0, 45.0, 100)])
        e_belt = rng.uniform(0.01, 0.05, n_belt)
        inc_belt = rng.uniform(0.0, 10.0, n_belt)

        # Planet-crossing + retrograde TPs across 0.7 - 12 AU
        a_cross = rng.uniform(0.7, 12.0, n_cross)
        e_cross = rng.uniform(0.05, 0.5, n_cross)
        inc_cross = np.concatenate([rng.uniform(0.0, 10.0, 150), rng.uniform(160.0, 179.0, 30)])

        a_tp = np.concatenate([a_belt, a_cross])
        e_tp = np.concatenate([e_belt, e_cross])
        inc_tp = np.concatenate([inc_belt, inc_cross])
        capom_tp = rng.uniform(0.0, 360.0, len(a_tp))
        omega_tp = rng.uniform(0.0, 360.0, len(a_tp))
        capm_tp = rng.uniform(0.0, 360.0, len(a_tp))

        # Aim one crossing TP directly into Jupiter's Hill sphere for strong scattering (tests live skin invalidation)
        a_tp[n_belt] = 5.22
        e_tp[n_belt] = 0.02
        inc_tp[n_belt] = 0.1
        capom_tp[n_belt] = 0.0
        omega_tp[n_belt] = 0.0
        capm_tp[n_belt] = 2.0

        # Add 20 hyperbolic interstellar TPs crossing Earth's orbit at (1, 0, 0)
        n_hyp = 20
        r_hyp = np.column_stack(
            [
                1.0 + rng.uniform(0.05, 0.25, n_hyp),
                rng.uniform(-0.05, 0.05, n_hyp),
                rng.uniform(-0.02, 0.02, n_hyp),
            ]
        )
        v_hyp = np.column_stack(
            [
                rng.uniform(-25.0, -10.0, n_hyp),
                2.0 * np.pi + rng.uniform(-2.0, 2.0, n_hyp),
                rng.uniform(-1.0, 1.0, n_hyp),
            ]
        )

        def setup(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                seed=99,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=["Earth", "Jupiter", "Saturn", "Neptune"],
                a=[1.0, 5.2, 9.5, 30.0],
                e=[0.016, 0.048, 0.054, 0.009],
                inc=[0.0, 1.3, 2.5, 1.8],
                capom=[0.0, 0.0, 0.0, 0.0],
                omega=[0.0, 0.0, 0.0, 0.0],
                capm=[0.0, 0.0, 60.0, 120.0],
                mass=[3e-6, 9.5e-4, 2.85e-4, 5.1e-5],
                radius=[4.2e-5, 4.7e-4, 3.9e-4, 1.6e-4],
            )
            sim.add_body(
                name=[f"TP{i:03d}" for i in range(len(a_tp))],
                a=a_tp,
                e=e_tp,
                inc=inc_tp,
                capom=capom_tp,
                omega=omega_tp,
                capm=capm_tp,
            )
            sim.add_body(
                name=[f"HYP{i:02d}" for i in range(n_hyp)],
                rh=r_hyp,
                vh=v_hyp,
            )
            return sim

        self._run_pair(
            setup,
            {"tstart": 0.0, "tstop": 1.0, "dt": 0.02, "tstep_out": 0.5, "dump_cadence": 0},
            label="SyMBA pl-tp Opik belts + scattering + hyperbolic",
            min_encounters=1,
        )

    def test_symba_pltp_path_b_dense_crossings(self):
        """SyMBA PL-TP with 16 closely spaced planets + 300 eccentric TPs exercising Path B (lhas_renc2=False)."""
        rng = np.random.default_rng(13905)
        npl = 16
        ntp = 300
        a_pl = np.linspace(0.6, 2.1, npl)
        e_pl = rng.uniform(0.02, 0.08, npl)
        a_tp = rng.uniform(0.55, 2.15, ntp)
        e_tp = rng.uniform(0.05, 0.30, ntp)
        inc_tp = rng.uniform(0.0, 3.0, ntp)
        capom_tp = rng.uniform(0.0, 360.0, ntp)
        omega_tp = rng.uniform(0.0, 360.0, ntp)
        capm_tp = rng.uniform(0.0, 360.0, ntp)

        def setup(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                seed=55,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=[f"P{i:02d}" for i in range(npl)],
                a=a_pl,
                e=e_pl,
                inc=np.zeros(npl),
                capom=np.zeros(npl),
                omega=np.zeros(npl),
                capm=np.linspace(0.0, 330.0, npl),
                mass=np.full(npl, 5e-5),
                radius=np.full(npl, 5e-4),
            )
            sim.add_body(
                name=[f"TP{i:03d}" for i in range(ntp)],
                a=a_tp,
                e=e_tp,
                inc=inc_tp,
                capom=capom_tp,
                omega=omega_tp,
                capm=capm_tp,
            )
            return sim

        self._run_pair(
            setup,
            {"tstart": 0.0, "tstop": 0.4, "dt": 0.01, "tstep_out": 0.2, "dump_cadence": 0},
            label="SyMBA pl-tp Path B (dense crossings)",
            min_encounters=1,
        )

    def test_rmvs_pltp_encounters_and_outer_substeps(self):
        """RMVS PL-TP verifying parity across both full-step dt and outer-encounter substeps dto."""
        rng = np.random.default_rng(13906)
        ntp = 300
        a_tp = np.concatenate([rng.uniform(2.2, 3.0, 150), rng.uniform(0.8, 10.0, 150)])
        e_tp = np.concatenate([rng.uniform(0.01, 0.05, 150), rng.uniform(0.05, 0.35, 150)])
        inc_tp = rng.uniform(0.0, 4.0, ntp)
        capom_tp = rng.uniform(0.0, 360.0, ntp)
        omega_tp = rng.uniform(0.0, 360.0, ntp)
        capm_tp = rng.uniform(0.0, 360.0, ntp)

        # Place several TPs near Jupiter to trigger RMVS outer & inner encounter substeps
        for k in range(5):
            a_tp[150 + k] = 5.2 + 0.03 * (k - 2)
            e_tp[150 + k] = 0.02
            inc_tp[150 + k] = 0.2 * k
            capom_tp[150 + k] = 0.0
            omega_tp[150 + k] = 0.0
            capm_tp[150 + k] = 0.5 + 0.6 * k

        def setup(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="rmvs",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                seed=77,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=["Earth", "Jupiter", "Saturn", "Neptune"],
                a=[1.0, 5.2, 9.5, 30.0],
                e=[0.016, 0.048, 0.054, 0.009],
                inc=[0.0, 0.0, 2.0, 1.5],
                capom=[0.0, 0.0, 0.0, 0.0],
                omega=[0.0, 0.0, 0.0, 0.0],
                capm=[0.0, 0.0, 90.0, 180.0],
                mass=[3e-6, 9.5e-4, 2.85e-4, 5.1e-5],
                radius=[4.2e-5, 4.7e-4, 3.9e-4, 1.6e-4],
            )
            sim.add_body(
                name=[f"TP{i:03d}" for i in range(ntp)],
                a=a_tp,
                e=e_tp,
                inc=inc_tp,
                capom=capom_tp,
                omega=omega_tp,
                capm=capm_tp,
            )
            return sim

        with tempfile.TemporaryDirectory() as d_tri, tempfile.TemporaryDirectory() as d_sas:
            sim_tri = setup(d_tri, "TRIANGULAR")
            sim_sas = setup(d_sas, "SORTSWEEP")
            run_kwargs = {"tstart": 0.0, "tstop": 1.0, "dt": 0.02, "tstep_out": 0.5, "dump_cadence": 0}
            sim_tri.run(**run_kwargs)
            sim_sas.run(**run_kwargs)
            # Confirm close encounters occurred in RMVS (strong orbital deflection or planet impact of Jupiter-zone TPs)
            f0 = sim_tri.frames[0]
            f1 = sim_tri.frames[-1]
            self.assertTrue(
                len(sim_tri.collision_tree) > 0
                or float(np.max(np.abs(_vec3_to_2d(f1.tp.rh)[:5] - _vec3_to_2d(f0.tp.rh)[:5]))) > 0.1,
                msg="RMVS test setup did not produce active close encounters",
            )
            _assert_runs_identical(self, sim_tri, sim_sas, "RMVS pl-tp full step + substeps")

    def test_sequential_runs_same_counts_and_unit_invariance(self):
        """Sequential SORTSWEEP runs with identical (npl, ntp) at different scales and unit systems have zero cache leakage."""
        code = """
import tempfile
import awkward as ak
import numpy as np
import swiftest

def vec3(v):
    return np.column_stack([
        np.asarray(ak.to_numpy(v.x), dtype=np.float64),
        np.asarray(ak.to_numpy(v.y), dtype=np.float64),
        np.asarray(ak.to_numpy(v.z), dtype=np.float64),
    ])

rng = np.random.default_rng(13907)
npl = 40
ntp = 150

configs = [
    {"DU": "AU", "TU": "YR", "MU": "MSUN", "a_scale": 1.0, "dt": 0.01, "tstop": 0.1},
    {"DU": "AU", "TU": "YR", "MU": "MSUN", "a_scale": 20.0, "dt": 0.01, "tstop": 0.1},
    {"DU": "M", "TU": "D", "MU": "KG", "a_scale": 1.5e11, "dt": 3.0, "tstop": 30.0},
]

a_pl_unit = rng.uniform(0.8, 1.3, npl)
e_pl = rng.uniform(0.02, 0.15, npl)
inc_pl = rng.uniform(0.0, 3.0, npl)
capom_pl = rng.uniform(0.0, 360.0, npl)
omega_pl = rng.uniform(0.0, 360.0, npl)
capm_pl = rng.uniform(0.0, 360.0, npl)
a_pl_unit[1] = a_pl_unit[0] + 0.005
e_pl[1] = e_pl[0]
inc_pl[1] = inc_pl[0]
capom_pl[1] = capom_pl[0]
omega_pl[1] = omega_pl[0]
capm_pl[1] = (capm_pl[0] + 0.5) % 360.0

a_tp_unit = rng.uniform(0.7, 1.4, ntp)
e_tp = rng.uniform(0.02, 0.20, ntp)
inc_tp = rng.uniform(0.0, 3.0, ntp)
capom_tp = rng.uniform(0.0, 360.0, ntp)
omega_tp = rng.uniform(0.0, 360.0, ntp)
capm_tp = rng.uniform(0.0, 360.0, ntp)

# Prime pltp_cache in Path A first (small npl=4, ntp=300) to exercise Path A -> Path B transitions in-process
with tempfile.TemporaryDirectory() as d_prime:
    print("STEP prime RMVS Path A", flush=True)
    sp = swiftest.Simulation(
        simdir=d_prime, integrator="rmvs", encounter_check_loops="SORTSWEEP", seed=1, verbose=False,
    )
    sp.add_solar_system_body("Sun")
    sp.add_body(
        name=["P0", "P1", "P2", "P3"], a=[1.0, 5.2, 9.5, 30.0], e=[0.01]*4, inc=[0.0]*4,
        capom=[0.0]*4, omega=[0.0]*4, capm=[0.0, 60.0, 120.0, 180.0],
        mass=[3e-6, 9.5e-4, 2.85e-4, 5.1e-5], radius=[4e-5, 4.7e-4, 3.9e-4, 1.6e-4],
    )
    sp.add_body(
        name=[f"TP{i:03d}" for i in range(300)],
        a=rng.uniform(2.0, 35.0, 300), e=rng.uniform(0.01, 0.1, 300), inc=rng.uniform(0.0, 3.0, 300),
        capom=rng.uniform(0.0, 360.0, 300), omega=rng.uniform(0.0, 360.0, 300), capm=rng.uniform(0.0, 360.0, 300),
    )
    sp.run(tstart=0.0, tstop=0.04, dt=0.02, tstep_out=0.04, dump_cadence=0)

for idx, cfg in enumerate(configs):
    a_scale = cfg["a_scale"]
    m_scale = swiftest.MSun if cfg["MU"] == "KG" else 1.0
    r_scale = a_scale * 1e-3

    def run_mode(d, loops):
        print(f"STEP cfg={idx} ({cfg['DU']}/{cfg['TU']}/{cfg['MU']}) loops={loops}", flush=True)
        sim = swiftest.Simulation(
            simdir=d, integrator="symba", DU=cfg["DU"], TU=cfg["TU"], MU=cfg["MU"],
            encounter_check_loops=loops, encounter_save="CLOSEST", seed=200 + idx, verbose=False,
        )
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=[f"PL{i:02d}" for i in range(npl)],
            a=a_pl_unit * a_scale, e=e_pl, inc=inc_pl, capom=capom_pl, omega=omega_pl, capm=capm_pl,
            mass=np.full(npl, 2e-5 * m_scale), radius=np.full(npl, r_scale),
        )
        sim.add_body(
            name=[f"TP{i:03d}" for i in range(ntp)],
            a=a_tp_unit * a_scale, e=e_tp, inc=inc_tp, capom=capom_tp, omega=omega_tp, capm=capm_tp,
        )
        sim.run(tstart=0.0, tstop=cfg["tstop"], dt=cfg["dt"], tstep_out=cfg["tstop"], dump_cadence=0)
        return sim

    with tempfile.TemporaryDirectory() as d_tri, tempfile.TemporaryDirectory() as d_sas:
        s_tri = run_mode(d_tri, "TRIANGULAR")
        s_sas = run_mode(d_sas, "SORTSWEEP")
        c_tri, c_sas = s_tri.encounter_log.closest, s_sas.encounter_log.closest
        assert len(c_sas) == len(c_tri), (
            f"cfg={idx}: len(closest) sas={len(c_sas)} != tri={len(c_tri)}\\n"
            f"  tri={[(int(c_tri.iloop[k]), int(c_tri.id1[k]), int(c_tri.id2[k])) for k in range(len(c_tri))]}\\n"
            f"  sas={[(int(c_sas.iloop[k]), int(c_sas.id1[k]), int(c_sas.id2[k])) for k in range(len(c_sas))]}"
        )
        if len(c_tri) > 0:
            for col in ("id1", "id2", "time", "d_min"):
                np.testing.assert_array_equal(
                    np.asarray(ak.to_numpy(c_sas[col])),
                    np.asarray(ak.to_numpy(c_tri[col])),
                )
        f_tri, f_sas = s_tri.frames[-1], s_sas.frames[-1]
        for btype in ("pl", "tp"):
            id_tri = np.asarray(ak.to_numpy(getattr(f_tri, btype).id))
            id_sas = np.asarray(ak.to_numpy(getattr(f_sas, btype).id))
            np.testing.assert_array_equal(id_sas, id_tri)
            ot, os_ = np.argsort(id_tri), np.argsort(id_sas)
            for vec in ("rh", "vh"):
                np.testing.assert_array_equal(
                    vec3(getattr(getattr(f_sas, btype), vec))[os_],
                    vec3(getattr(getattr(f_tri, btype), vec))[ot],
                )
print("ALL SEQUENTIAL CONFIGS OK", flush=True)
"""
        res = subprocess.run([sys.executable, "-X", "faulthandler", "-c", code], capture_output=True, text=True)
        self.assertEqual(
            res.returncode, 0, msg=f"Sequential test failed (rc={res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )

    def test_symba_fraggle_creation_and_destruction(self):
        """SyMBA + Fraggle fragmentation where npl grows and shrinks dynamically mid-run."""
        rng = np.random.default_rng(13908)
        n_bg = 38  # total npl > PLPL_BRUTE_THRESHOLD (32)
        a_bg = rng.uniform(1.5, 4.0, n_bg)
        e_bg = rng.uniform(0.01, 0.2, n_bg)
        inc_bg = rng.uniform(0.0, 5.0, n_bg)
        capom_bg = rng.uniform(0.0, 360.0, n_bg)
        omega_bg = rng.uniform(0.0, 360.0, n_bg)
        capm_bg = rng.uniform(0.0, 360.0, n_bg)

        # Colliding embryo pair at 1 AU aimed directly at each other to trigger Fraggle disruption + fragment shower
        r1 = np.array([1.0, 0.0, 0.0])
        v1 = np.array([0.0, 2.0 * np.pi, 0.0])
        r2 = np.array([1.003, 0.0, 0.0])
        v2 = np.array([-3.0, 2.0 * np.pi, 0.0])

        def setup(simdir: str, loops: str):
            sim = swiftest.Simulation(
                simdir=simdir,
                integrator="symba",
                encounter_check_loops=loops,
                encounter_save="CLOSEST",
                collision_model="fraggle",
                rotation=True,
                nfrag_reduction=10.0,
                minimum_fragment_gmass=1e-9,
                seed=31415,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            sim.add_body(
                name=[f"BG{i:02d}" for i in range(n_bg)],
                a=a_bg,
                e=e_bg,
                inc=inc_bg,
                capom=capom_bg,
                omega=omega_bg,
                capm=capm_bg,
                mass=np.full(n_bg, 1e-6),
                radius=np.full(n_bg, 2e-4),
                Ip=np.tile([0.4, 0.4, 0.4], (n_bg, 1)),
                rot=np.zeros((n_bg, 3)),
            )
            sim.add_body(
                name=["Target", "Impactor"],
                rh=np.vstack([r1, r2]),
                vh=np.vstack([v1, v2]),
                mass=np.array([3e-6, 1.5e-6]),
                radius=np.array([5e-4, 4e-4]),
                Ip=np.array([[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]]),
                rot=np.zeros((2, 3)),
            )
            return sim

        with tempfile.TemporaryDirectory() as d_tri, tempfile.TemporaryDirectory() as d_sas:
            sim_tri = setup(d_tri, "TRIANGULAR")
            sim_sas = setup(d_sas, "SORTSWEEP")
            run_kwargs = {"tstart": 0.0, "tstop": 0.05, "dt": 0.002, "tstep_out": 0.025, "dump_cadence": 0}
            sim_tri.run(**run_kwargs)
            sim_sas.run(**run_kwargs)
            self.assertGreater(len(sim_tri.collision_tree), 0, msg="Fraggle test did not produce any collision")
            self.assertGreater(len(sim_tri.frames[-1].pl.id), n_bg + 2, msg="Fraggle test did not spawn fragments")
            _assert_runs_identical(self, sim_tri, sim_sas, "SyMBA + Fraggle dynamic npl")

    def test_openmp_parallel_broadphase_parity(self):
        """Multi-threaded OpenMP SORTSWEEP matches TRIANGULAR bit-for-bit on large pl-pl (N=220) and pl-tp (220x2500)."""
        code = """
import tempfile
import awkward as ak
import numpy as np
import swiftest

def vec3(v):
    return np.column_stack([
        np.asarray(ak.to_numpy(v.x), dtype=np.float64),
        np.asarray(ak.to_numpy(v.y), dtype=np.float64),
        np.asarray(ak.to_numpy(v.z), dtype=np.float64),
    ])

rng = np.random.default_rng(13909)
npl = 220
a_pl = rng.uniform(0.5, 5.0, npl)
e_pl = rng.uniform(0.01, 0.25, npl)
inc_pl = rng.uniform(0.0, 5.0, npl)
capom_pl = rng.uniform(0.0, 360.0, npl)
omega_pl = rng.uniform(0.0, 360.0, npl)
capm_pl = rng.uniform(0.0, 360.0, npl)

ntp = 2500
a_tp = np.concatenate([rng.uniform(0.45, 5.5, 1500), rng.uniform(10.0, 20.0, 1000)])
e_tp = rng.uniform(0.01, 0.20, ntp)
inc_tp = rng.uniform(0.0, 5.0, ntp)
capom_tp = rng.uniform(0.0, 360.0, ntp)
omega_tp = rng.uniform(0.0, 360.0, ntp)
capm_tp = rng.uniform(0.0, 360.0, ntp)

def run_mode(d, loops):
    sim = swiftest.Simulation(
        simdir=d, integrator="symba", encounter_check_loops=loops,
        encounter_save="CLOSEST", seed=777, verbose=False,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"PL{i:03d}" for i in range(npl)],
        a=a_pl, e=e_pl, inc=inc_pl, capom=capom_pl, omega=omega_pl, capm=capm_pl,
        mass=np.full(npl, 1e-6), radius=np.full(npl, 2e-4),
    )
    sim.add_body(
        name=[f"TP{i:04d}" for i in range(ntp)],
        a=a_tp, e=e_tp, inc=inc_tp, capom=capom_tp, omega=omega_tp, capm=capm_tp,
    )
    sim.run(tstart=0.0, tstop=0.05, dt=0.01, tstep_out=0.05, dump_cadence=0)
    return sim

with tempfile.TemporaryDirectory() as d_tri, tempfile.TemporaryDirectory() as d_sas:
    s_tri = run_mode(d_tri, "TRIANGULAR")
    s_sas = run_mode(d_sas, "SORTSWEEP")
    assert len(s_tri.encounter_log.closest) >= 1
    assert len(s_sas.encounter_log.closest) == len(s_tri.encounter_log.closest)
    for col in ("id1", "id2", "time", "d_min"):
        np.testing.assert_array_equal(
            np.asarray(ak.to_numpy(s_sas.encounter_log.closest[col])),
            np.asarray(ak.to_numpy(s_tri.encounter_log.closest[col])),
        )
    f_tri, f_sas = s_tri.frames[-1], s_sas.frames[-1]
    for btype in ("pl", "tp"):
        id_tri = np.asarray(ak.to_numpy(getattr(f_tri, btype).id))
        id_sas = np.asarray(ak.to_numpy(getattr(f_sas, btype).id))
        np.testing.assert_array_equal(id_sas, id_tri)
        ot, os_ = np.argsort(id_tri), np.argsort(id_sas)
        for vec in ("rh", "vh"):
            np.testing.assert_array_equal(
                vec3(getattr(getattr(f_sas, btype), vec))[os_],
                vec3(getattr(getattr(f_tri, btype), vec))[ot],
            )
"""
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "4"
        res = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, msg=f"OpenMP subprocess failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")


if __name__ == "__main__":
    os.environ["HDF5_USE_FILE_LOCKING"] = "FALSE"
    unittest.main()
