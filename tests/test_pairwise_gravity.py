# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.

"""
Tests for pairwise gravitational acceleration kernels across triangular/flattened layouts,
semi-interacting massive bodies, test particles, multi-threaded OpenMP execution, and
long-term symplectic energy/angular-momentum conservation.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pytest

import swiftest


def _vec3_to_np(v):
    return np.stack(
        [
            np.asarray(v.x, dtype=np.float64),
            np.asarray(v.y, dtype=np.float64),
            np.asarray(v.z, dtype=np.float64),
        ],
        axis=-1,
    )


def _compute_barycentric_energy_and_angmom(sim):
    """Compute exact barycentric total energy and angular momentum from heliocentric planet states."""
    frames = sim.frames
    t = np.asarray(frames["time"], dtype=np.float64)
    nframes = len(t)

    cb_gm = np.asarray(frames["cb"]["Gmass"], dtype=np.float64)
    cb_m = np.asarray(frames["cb"]["mass"], dtype=np.float64)
    G = cb_gm[0] / cb_m[0]

    pl_m = np.asarray(frames["pl"]["mass"], dtype=np.float64)
    pl_rh = _vec3_to_np(frames["pl"]["rh"])
    pl_vh = _vec3_to_np(frames["pl"]["vh"])

    E = np.empty(nframes, dtype=np.float64)
    L = np.empty((nframes, 3), dtype=np.float64)
    for f in range(nframes):
        m_pl = pl_m[f]
        m_tot = cb_m[f] + np.sum(m_pl)
        cb_rb = -np.sum(m_pl[:, None] * pl_rh[f], axis=0) / m_tot
        cb_vb = -np.sum(m_pl[:, None] * pl_vh[f], axis=0) / m_tot
        r_pl = cb_rb[None, :] + pl_rh[f]
        v_pl = cb_vb[None, :] + pl_vh[f]

        m = np.concatenate(([cb_m[f]], m_pl))
        r = np.vstack((cb_rb[None, :], r_pl))
        v = np.vstack((cb_vb[None, :], v_pl))

        ke = 0.5 * np.sum(m * np.sum(v * v, axis=1))
        pe = 0.0
        for i in range(len(m) - 1):
            dr = r[i + 1 :] - r[i]
            dist = np.linalg.norm(dr, axis=1)
            pe -= G * m[i] * np.sum(m[i + 1 :] / dist)
        E[f] = ke + pe
        L[f] = np.sum(m[:, None] * np.cross(r, v), axis=0)
    return t, E, L


def _build_system(
    simdir,
    integrator,
    npl=24,
    nplm=24,
    ntp=40,
    dt=0.02,
    nsteps=50,
    flatten=False,
    close_encounter_check=True,
    gmtiny=None,
    seed=42,
):
    kwargs = {
        "simdir": simdir,
        "integrator": integrator,
        "t0": 0.0,
        "tstop": dt * nsteps,
        "dt": dt,
        "istep_out": nsteps,
        "dump_cadence": 0,
        "compute_conservation_values": True,
        "verbose": False,
        "close_encounter_check": close_encounter_check,
    }
    if integrator == "symba" and gmtiny is not None:
        kwargs["gmtiny"] = gmtiny

    sim = swiftest.Simulation(**kwargs)
    sim.param["INTERACTION_LOOPS"] = "FLAT" if flatten else "TRIANGULAR"
    sim.add_solar_system_body(["Sun"])

    rng = np.random.default_rng(seed)
    if npl > 0:
        a = np.linspace(0.6, 5.2, npl)
        e = rng.uniform(0.005, 0.03, npl)
        inc = rng.uniform(0.05, 1.5, npl)
        capom = rng.uniform(0.0, 360.0, npl)
        omega = rng.uniform(0.0, 360.0, npl)
        capm = rng.uniform(0.0, 360.0, npl)
        mass = np.empty(npl, dtype=np.float64)
        mass[:nplm] = 5e-6
        if nplm < npl:
            mass[nplm:] = 1e-10
        radius = np.full(npl, 1e-5, dtype=np.float64)
        sim.add_body(
            name=[f"PL{i:04d}" for i in range(npl)],
            a=a,
            e=e,
            inc=inc,
            capom=capom,
            omega=omega,
            capm=capm,
            mass=mass,
            radius=radius,
        )

    if ntp > 0:
        a = rng.uniform(0.7, 5.5, ntp)
        e = rng.uniform(0.005, 0.05, ntp)
        inc = rng.uniform(0.05, 2.5, ntp)
        capom = rng.uniform(0.0, 360.0, ntp)
        omega = rng.uniform(0.0, 360.0, ntp)
        capm = rng.uniform(0.0, 360.0, ntp)
        sim.add_body(
            name=[f"TP{i:05d}" for i in range(ntp)],
            a=a,
            e=e,
            inc=inc,
            capom=capom,
            omega=omega,
            capm=capm,
        )
    return sim


@pytest.mark.parametrize(
    "integrator,close_encounter_check,npl,nplm,gmtiny",
    [
        ("helio", False, 30, 30, None),
        ("helio", True, 30, 30, None),
        ("whm", False, 30, 30, None),
        ("symba", True, 30, 30, None),
        ("symba", True, 36, 8, 1e-7),
        ("symba", True, 36, 24, 1e-7),
    ],
)
def test_triangular_matches_flattened_interactions(integrator, close_encounter_check, npl, nplm, gmtiny):
    """Triangular SIMD N3L kernels must match flattened k_plpl kernels to machine precision."""
    with tempfile.TemporaryDirectory() as d_tri, tempfile.TemporaryDirectory() as d_flat:
        sim_tri = _build_system(
            d_tri,
            integrator,
            npl=npl,
            nplm=nplm,
            ntp=60,
            nsteps=40,
            flatten=False,
            close_encounter_check=close_encounter_check,
            gmtiny=gmtiny,
        )
        sim_tri.run()

        sim_flat = _build_system(
            d_flat,
            integrator,
            npl=npl,
            nplm=nplm,
            ntp=60,
            nsteps=40,
            flatten=True,
            close_encounter_check=close_encounter_check,
            gmtiny=gmtiny,
        )
        sim_flat.run()

        pl_rh_tri = _vec3_to_np(sim_tri.frames["pl"]["rh"][-1])
        pl_rh_flat = _vec3_to_np(sim_flat.frames["pl"]["rh"][-1])
        pl_vh_tri = _vec3_to_np(sim_tri.frames["pl"]["vh"][-1])
        pl_vh_flat = _vec3_to_np(sim_flat.frames["pl"]["vh"][-1])

        np.testing.assert_allclose(pl_rh_tri, pl_rh_flat, rtol=1e-13, atol=1e-13)
        np.testing.assert_allclose(pl_vh_tri, pl_vh_flat, rtol=1e-13, atol=1e-13)

        tp_rh_tri = _vec3_to_np(sim_tri.frames["tp"]["rh"][-1])
        tp_rh_flat = _vec3_to_np(sim_flat.frames["tp"]["rh"][-1])
        np.testing.assert_allclose(tp_rh_tri, tp_rh_flat, rtol=1e-13, atol=1e-13)


@pytest.mark.parametrize(
    "integrator,gmtiny",
    [
        ("whm", None),
        ("helio", None),
        ("symba", None),
        ("symba", 1e-6),
        ("rmvs", None),
    ],
)
def test_symplectic_energy_and_angmom_conservation(integrator, gmtiny):
    """Long-term integration must preserve bounded symplectic energy oscillations and angular momentum."""
    nsteps = 4000
    dt = 0.05
    with tempfile.TemporaryDirectory() as tmpdir:
        kwargs = {
            "simdir": tmpdir,
            "integrator": integrator,
            "t0": 0.0,
            "tstop": nsteps * dt,
            "dt": dt,
            "istep_out": 40,
            "dump_cadence": 0,
            "compute_conservation_values": True,
            "verbose": False,
        }
        if integrator == "symba" and gmtiny is not None:
            kwargs["gmtiny"] = gmtiny
        sim = swiftest.Simulation(**kwargs)
        sim.add_solar_system_body(["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"])

        rng = np.random.default_rng(777)
        n_extra = 8
        sim.add_body(
            name=[f"P{i:02d}" for i in range(n_extra)],
            a=np.linspace(1.3, 3.8, n_extra),
            e=rng.uniform(0.01, 0.04, n_extra),
            inc=rng.uniform(0.1, 1.5, n_extra),
            capom=rng.uniform(0.0, 360.0, n_extra),
            omega=rng.uniform(0.0, 360.0, n_extra),
            capm=rng.uniform(0.0, 360.0, n_extra),
            mass=np.full(n_extra, 1e-8),
            radius=np.full(n_extra, 1e-5),
        )
        sim.run()

        t, E, L = _compute_barycentric_energy_and_angmom(sim)
        dE_rel = (E - E[0]) / abs(E[0])
        dL_rel = np.linalg.norm(L - L[0], axis=1) / np.linalg.norm(L[0])

        assert np.max(np.abs(dE_rel)) < 1e-6, f"{integrator}: max |dE/E0| = {np.max(np.abs(dE_rel)):.2e}"
        assert np.max(dL_rel) < 1e-9, f"{integrator}: max |dL/L0| = {np.max(dL_rel):.2e}"

        # Verify absence of systematic secular drift between first and second halves
        mid = len(dE_rel) // 2
        rms_early = float(np.sqrt(np.mean(dE_rel[:mid] ** 2)))
        rms_late = float(np.sqrt(np.mean(dE_rel[mid:] ** 2)))
        assert rms_late <= max(3.0 * rms_early, 1e-9), (
            f"{integrator}: secular energy growth detected (early RMS={rms_early:.2e}, late RMS={rms_late:.2e})"
        )

        slope_E, _ = np.polyfit(t, dE_rel, 1)
        assert abs(slope_E) * (t[-1] - t[0]) < 1e-7, f"{integrator}: secular energy slope {slope_E:.2e}/yr"


@pytest.mark.parametrize(
    "interaction_loops,close_encounter_check",
    [("TRIANGULAR", True), ("TRIANGULAR", False), ("FLAT", True), ("FLAT", False)],
)
def test_openmp_multithread_large_n_consistency(interaction_loops, close_encounter_check):
    """
    Multi-threaded OpenMP path (N > OMP_PAIR_THRESHOLD for both PL-PL and PL-TP) must match 1-thread. Each pairing of the
    interaction layout and close encounter checking uses its own massive-body kernel, so each is run.
    """
    script = """
import sys, tempfile, numpy as np, swiftest
out_path = sys.argv[1]
interaction_loops = sys.argv[2]
close_encounter_check = sys.argv[3] == "True"
with tempfile.TemporaryDirectory() as d:
    sim = swiftest.Simulation(
        simdir=d,
        integrator="helio",
        t0=0.0,
        tstop=0.05,
        dt=0.01,
        istep_out=5,
        dump_cadence=0,
        compute_conservation_values=False,
        verbose=False,
        close_encounter_check=close_encounter_check,
    )
    sim.param["INTERACTION_LOOPS"] = interaction_loops
    sim.add_solar_system_body(["Sun"])
    rng = np.random.default_rng(99)
    npl = 400
    sim.add_body(
        name=[f"PL{i:04d}" for i in range(npl)],
        a=np.linspace(0.6, 6.0, npl),
        e=rng.uniform(0.001, 0.01, npl),
        inc=rng.uniform(0.01, 0.5, npl),
        capom=rng.uniform(0.0, 360.0, npl),
        omega=rng.uniform(0.0, 360.0, npl),
        capm=rng.uniform(0.0, 360.0, npl),
        mass=np.full(npl, 1e-8),
        radius=np.full(npl, 1e-6),
    )
    ntp = 300
    sim.add_body(
        name=[f"TP{i:04d}" for i in range(ntp)],
        a=rng.uniform(0.7, 5.5, ntp),
        e=rng.uniform(0.001, 0.02, ntp),
        inc=rng.uniform(0.01, 1.0, ntp),
        capom=rng.uniform(0.0, 360.0, ntp),
        omega=rng.uniform(0.0, 360.0, ntp),
        capm=rng.uniform(0.0, 360.0, ntp),
    )
    sim.run()
    pl_rh = sim.frames["pl"]["rh"][-1]
    tp_rh = sim.frames["tp"]["rh"][-1]
    np.savez(
        out_path,
        pl=np.stack([np.asarray(pl_rh.x), np.asarray(pl_rh.y), np.asarray(pl_rh.z)], axis=-1),
        tp=np.stack([np.asarray(tp_rh.x), np.asarray(tp_rh.y), np.asarray(tp_rh.z)], axis=-1),
    )
"""
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        out_1t = tmp_path / "out_1t.npz"
        out_4t = tmp_path / "out_4t.npz"
        for nth, path in [("1", out_1t), ("4", out_4t)]:
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = nth
            proc = subprocess.run(
                [sys.executable, "-c", script, str(path), interaction_loops, str(close_encounter_check)],
                env=env,
                capture_output=True,
                text=True,
            )
            assert proc.returncode == 0, f"OMP_NUM_THREADS={nth} failed:\n{proc.stdout}\n{proc.stderr}"

        with np.load(out_1t) as d1, np.load(out_4t) as d4:
            np.testing.assert_allclose(d4["pl"], d1["pl"], rtol=1e-13, atol=1e-13)
            np.testing.assert_allclose(d4["tp"], d1["tp"], rtol=1e-13, atol=1e-13)
