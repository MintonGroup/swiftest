# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
"""End-to-end Coarray test-particle parallelization tests."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest.cli import _resolve_binary_path


def _find_caf_executable() -> Path | None:
    """Locate the Coarray-enabled ``swiftest_caf`` executable, or return None if unavailable."""
    env_exe = os.environ.get("SWIFTEST_CAF_EXE")
    if env_exe:
        p = Path(env_exe)
        if p.is_file() and os.access(p, os.X_OK):
            return p

    resolved = _resolve_binary_path("swiftest_caf")
    if resolved is not None and resolved.is_file() and os.access(resolved, os.X_OK):
        return resolved

    which_exe = shutil.which("swiftest_caf")
    if which_exe:
        p = Path(which_exe)
        if p.is_file() and os.access(p, os.X_OK):
            return p

    return None


def _uses_mpi_coarrays(exe: Path) -> bool:
    """Return True if ``exe`` is linked against MPI/OpenCoarrays (``libcaf_mpi``) rather than GCC shmem."""
    inspect_cmd = ["otool", "-L", str(exe)] if sys.platform == "darwin" else ["ldd", str(exe)]
    if shutil.which(inspect_cmd[0]) is None:
        return False
    res = subprocess.run(inspect_cmd, capture_output=True, text=True, check=False)  # noqa: S603
    return "caf_mpi" in res.stdout


def _run_caf(exe: Path, simdir: Path, integrator: str, num_images: int = 4, display_style: str = "quiet") -> subprocess.CompletedProcess[str]:
    """Execute ``swiftest_caf`` with ``num_images`` Coarray images using the appropriate runtime launcher."""
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["GFORTRAN_NUM_IMAGES"] = str(num_images)
    env["FOR_COARRAY_NUM_IMAGES"] = str(num_images)
    # Allow running 4 images on 2-core CI runners under OpenMPI / PMIx / PRTE
    env.setdefault("OMPI_MCA_rmaps_base_oversubscribe", "1")
    env.setdefault("PRTE_MCA_rmaps_default_mapping_policy", ":oversubscribe")
    env.setdefault("OMPI_ALLOW_RUN_AS_ROOT", "1")
    env.setdefault("OMPI_ALLOW_RUN_AS_ROOT_CONFIRM", "1")

    if _uses_mpi_coarrays(exe):
        cafrun = shutil.which("cafrun")
        mpirun = shutil.which("mpirun")
        if cafrun is not None:
            cmd = [cafrun, "-n", str(num_images), str(exe), integrator, "param.in", display_style]
        elif mpirun is not None:
            cmd = [mpirun, "-n", str(num_images), str(exe), integrator, "param.in", display_style]
        else:
            pytest.skip("swiftest_caf links libcaf_mpi but neither cafrun nor mpirun is on PATH")
    else:
        cmd = [str(exe), integrator, "param.in", display_style]

    res = subprocess.run(  # noqa: S603
        cmd,
        cwd=str(simdir),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    if res.returncode != 0:
        if "creating shared memory segment failed" in res.stderr:
            pytest.skip("POSIX shared memory (libcaf_shmem) is restricted in this environment")
        raise AssertionError(
            f"{cmd} exited with code {res.returncode}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res


def _build_test_system(
    simdir: Path,
    integrator: str,
    *,
    coarray: bool,
    n_bound: int = 12,
    n_escape: int = 8,
    escape_first: bool = False,
) -> swiftest.Simulation:
    """Create a deterministic Sun + Jupiter + Saturn + bound/escaping test-particle simulation."""
    sim = swiftest.Simulation(
        simdir=str(simdir),
        compute_conservation_values=True,
        general_relativity=False,
        rotation=False,
    )
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="Jupiter",
        a=5.2,
        e=0.048,
        inc=1.3,
        capom=100.0,
        omega=273.0,
        capm=20.0,
        mass=9.5479e-4,
        radius=0.000478,
    )
    sim.add_body(
        name="Saturn",
        a=9.5,
        e=0.056,
        inc=2.5,
        capom=113.0,
        omega=339.0,
        capm=140.0,
        mass=2.8588e-4,
        radius=0.000403,
    )

    rng = np.random.default_rng(42)
    bound_kwargs = {
        "name": [f"tp_bound_{i}" for i in range(n_bound)],
        "a": rng.uniform(1.5, 3.5, size=n_bound),
        "e": rng.uniform(0.01, 0.15, size=n_bound),
        "inc": rng.uniform(0.0, 5.0, size=n_bound),
        "capom": rng.uniform(0.0, 360.0, size=n_bound),
        "omega": rng.uniform(0.0, 360.0, size=n_bound),
        "capm": rng.uniform(0.0, 360.0, size=n_bound),
    }
    escape_kwargs = {
        "name": [f"tp_esc_{i}" for i in range(n_escape)],
        "a": np.linspace(25.0, 35.0, n_escape),
        "e": np.full(n_escape, 0.95),
        "inc": np.zeros(n_escape),
        "capom": np.zeros(n_escape),
        "omega": np.zeros(n_escape),
        "capm": np.full(n_escape, 175.0),
    }

    if escape_first:
        if n_escape > 0:
            sim.add_body(**escape_kwargs)
        if n_bound > 0:
            sim.add_body(**bound_kwargs)
    else:
        if n_bound > 0:
            sim.add_body(**bound_kwargs)
        if n_escape > 0:
            sim.add_body(**escape_kwargs)

    sim.set_parameter(
        t0=0.0,
        tstop=0.5,
        dt=0.01,
        istep_out=10,
        dump_cadence=1,
        integrator=integrator,
        coarray=coarray,
        rmax=40.0,
        rmin=0.01,
    )
    sim.save()
    return sim


@pytest.fixture(scope="module")
def caf_exe() -> Path:
    exe = _find_caf_executable()
    if exe is None:
        pytest.skip("swiftest_caf executable not available (build with -DUSE_COARRAY=ON)")
    return exe


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs"])
def test_coarray_parity_rebalance_and_restart(tmp_path: Path, caf_exe: Path, integrator: str) -> None:
    """Verify 4-image Coarray parity, rebalancing, Arrow shards, and restart across WHM, HELIO, and RMVS."""
    d_ser = tmp_path / "serial"
    d_caf = tmp_path / "coarray"

    sim_ser = _build_test_system(d_ser, integrator, coarray=False)
    _build_test_system(d_caf, integrator, coarray=True)

    sim_ser.run(integrator=integrator, tstop=0.5, dt=0.01, istep_out=10, dump_cadence=1, coarray=False)
    _run_caf(caf_exe, d_caf, integrator, num_images=4)

    # Confirm all 4 per-image Arrow shards were written
    data_dir = d_caf / "data.swiftest"
    for img in range(1, 5):
        assert (data_dir / f"tp_frames.part_{img:04d}.arrows").is_file()
        assert (data_dir / f"tp_states.part_{img:04d}.arrows").is_file()
        assert (data_dir / f"bodies_tp.part_{img:04d}.arrows").is_file()

    reloaded_ser = swiftest.Simulation(simdir=str(d_ser), read_data=True)
    reloaded_caf = swiftest.Simulation(simdir=str(d_caf), read_data=True)

    # Frame times and total active TP counts must match serial exactly
    np.testing.assert_allclose(np.asarray(reloaded_caf.frames.time), np.asarray(reloaded_ser.frames.time))
    np.testing.assert_array_equal(np.asarray(reloaded_caf.frames.ntp), np.asarray(reloaded_ser.frames.ntp))

    # Planets and all 12 bound test particles (including rebalanced ones) must match serial
    for name in ["Jupiter", "Saturn"] + [f"tp_bound_{i}" for i in range(12)]:
        t_ser = reloaded_ser.trajectory(name)
        t_caf = reloaded_caf.trajectory(name)
        assert len(t_caf.time) == len(t_ser.time), f"{name}: frame count mismatch"
        np.testing.assert_allclose(np.asarray(t_caf.time), np.asarray(t_ser.time))
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13)
            np.testing.assert_allclose(np.asarray(getattr(t_caf.vh, comp)), np.asarray(getattr(t_ser.vh, comp)), atol=1e-13, rtol=1e-13)

    # Escaping test particles must be recorded as discarded in merged bodies registry
    bodies_caf = reloaded_caf.bodies
    names_caf = [str(n) for n in bodies_caf.name.to_list()]
    dt_caf = np.asarray(bodies_caf.discard_time)
    for i in range(8):
        idx = names_caf.index(f"tp_esc_{i}")
        assert np.isfinite(dt_caf[idx]) and dt_caf[idx] < 1.0, f"tp_esc_{i} not marked discarded in bodies registry"

    # Restart both serial and 4-image Coarray from t=0.5 to t=1.0
    reloaded_ser.run(integrator=integrator, tstop=1.0, restart=True, coarray=False)
    reloaded_caf.set_parameter(tstop=1.0, restart=True)
    reloaded_caf.save()
    _run_caf(caf_exe, d_caf, integrator, num_images=4)

    post_ser = swiftest.Simulation(simdir=str(d_ser), read_data=True)
    post_caf = swiftest.Simulation(simdir=str(d_caf), read_data=True)

    assert len(post_caf.frames.time) == 11
    np.testing.assert_allclose(np.asarray(post_caf.frames.time), np.asarray(post_ser.frames.time))
    np.testing.assert_array_equal(np.asarray(post_caf.frames.ntp), np.asarray(post_ser.frames.ntp))

    for i in range(12):
        name = f"tp_bound_{i}"
        t_ser = post_ser.trajectory(name)
        t_caf = post_caf.trajectory(name)
        assert len(t_caf.time) == 11
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13)


def test_coarray_rebalance_when_image1_empties(tmp_path: Path, caf_exe: Path) -> None:
    """Verify rebalancing succeeds when Image 1 loses all test particles while Images 2..4 retain active bodies."""
    d_ser = tmp_path / "serial"
    d_caf = tmp_path / "coarray"

    sim_ser = _build_test_system(d_ser, "whm", coarray=False, n_bound=12, n_escape=8, escape_first=True)
    _build_test_system(d_caf, "whm", coarray=True, n_bound=12, n_escape=8, escape_first=True)

    sim_ser.run(integrator="whm", tstop=0.5, dt=0.01, istep_out=10, dump_cadence=1, coarray=False)
    _run_caf(caf_exe, d_caf, "whm", num_images=4)

    reloaded_ser = swiftest.Simulation(simdir=str(d_ser), read_data=True)
    reloaded_caf = swiftest.Simulation(simdir=str(d_caf), read_data=True)

    np.testing.assert_array_equal(np.asarray(reloaded_caf.frames.ntp), np.asarray(reloaded_ser.frames.ntp))
    for i in range(12):
        name = f"tp_bound_{i}"
        t_ser = reloaded_ser.trajectory(name)
        t_caf = reloaded_caf.trajectory(name)
        assert len(t_caf.time) == len(t_ser.time)
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13)


def test_coarray_single_image_and_symba_fallback(tmp_path: Path, caf_exe: Path) -> None:
    """Verify swiftest_caf cleanly falls back to image 1 when COARRAY=F or with SyMBA."""
    # 1. WHM with COARRAY=F launched on 4 images
    d_whm = tmp_path / "whm_no_caf"
    _build_test_system(d_whm, "whm", coarray=False, n_bound=4, n_escape=0)
    _run_caf(caf_exe, d_whm, "whm", num_images=4, display_style="quiet")
    sim_whm = swiftest.Simulation(simdir=str(d_whm), read_data=True)
    assert len(sim_whm.frames.time) == 6
    assert (d_whm / "data.swiftest" / "tp_states.arrows").is_file()
    assert not list((d_whm / "data.swiftest").glob("tp_states.part_*.arrows"))

    # 2. SyMBA with COARRAY=T launched on 4 images (must auto-disable Coarray cleanly)
    d_symba = tmp_path / "symba_fallback"
    sim_symba = swiftest.Simulation(
        simdir=str(d_symba),
        compute_conservation_values=True,
        general_relativity=False,
        rotation=True,
    )
    sim_symba.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim_symba.add_body(
        name="Jupiter",
        a=5.2,
        e=0.048,
        inc=1.3,
        capom=100.0,
        omega=273.0,
        capm=20.0,
        mass=9.5479e-4,
        radius=0.000478,
    )
    sim_symba.set_parameter(
        t0=0.0,
        tstop=0.2,
        dt=0.01,
        istep_out=10,
        dump_cadence=1,
        integrator="symba",
        coarray=True,
    )
    sim_symba.save()
    _run_caf(caf_exe, d_symba, "symba", num_images=4, display_style="quiet")
    reloaded = swiftest.Simulation(simdir=str(d_symba), read_data=True)
    assert len(reloaded.frames.time) == 3
