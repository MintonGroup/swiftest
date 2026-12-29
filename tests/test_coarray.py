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
import xarray as xr
from swiftest.core import el2xv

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

    return None


def _linked_libraries(exe: Path) -> str:
    """The shared libraries ``exe`` links, as ``ldd`` (``otool -L`` on macOS) lists them, or "" without the tool."""
    inspect_cmd = ["otool", "-L", str(exe)] if sys.platform == "darwin" else ["ldd", str(exe)]
    if shutil.which(inspect_cmd[0]) is None:
        return ""
    return subprocess.run(inspect_cmd, capture_output=True, text=True, check=False).stdout  # noqa: S603


def _uses_intel_coarrays(exe: Path) -> bool:
    """Return True if ``exe`` is an Intel (ifx) Coarray build, which starts its own images (``libicaf``)."""
    return "libicaf" in _linked_libraries(exe)


def _uses_mpi_coarrays(exe: Path) -> bool:
    """Return True if ``exe`` is linked against MPI/OpenCoarrays (``libcaf_mpi``) rather than GCC shmem."""
    return any(tok in _linked_libraries(exe) for tok in ("caf_mpi", "caf_openmpi", "caf_mpich", "libmpi"))


def _run_caf(
    exe: Path, simdir: Path, integrator: str, num_images: int = 4, display_style: str = "quiet"
) -> subprocess.CompletedProcess[str]:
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

    if _uses_intel_coarrays(exe):
        # An Intel Coarray program starts FOR_COARRAY_NUM_IMAGES images itself: under mpirun every rank would start a
        # full set. On one node Intel MPI can start them without a job scheduler's launcher.
        env.setdefault("I_MPI_HYDRA_BOOTSTRAP", "fork")
        cmd = [str(exe), integrator, "param.yaml", display_style]
    elif _uses_mpi_coarrays(exe):
        cafrun = shutil.which("cafrun")
        mpirun = shutil.which("mpirun")
        if cafrun is not None:
            cmd = [cafrun, "-n", str(num_images), str(exe), integrator, "param.yaml", display_style]
        elif mpirun is not None:
            cmd = [mpirun, "-n", str(num_images), str(exe), integrator, "param.yaml", display_style]
        else:
            pytest.skip("swiftest_caf links libcaf_mpi but neither cafrun nor mpirun is on PATH")
    else:
        cmd = [str(exe), integrator, "param.yaml", display_style]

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
        logs = "".join(f"\n{log.name}:\n{log.read_text()[-3000:]}" for log in sorted(simdir.rglob("*.log")))
        raise AssertionError(f"{cmd} exited with code {res.returncode}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}\nLOGS:{logs}")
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
        integrator=integrator,
        coarray=coarray,
        compute_conservation_values=True,
        general_relativity=False,
        rotation=False,
        **({"plpl_encounter_check": False} if integrator == "symba" else {}),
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


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs", "symba"])
def test_coarray_parity_rebalance_and_restart(tmp_path: Path, caf_exe: Path, integrator: str) -> None:
    """Verify 4-image Coarray parity, rebalancing, Arrow shards, and restart across WHM, HELIO, RMVS, and SyMBA."""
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
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13
            )
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.vh, comp)), np.asarray(getattr(t_ser.vh, comp)), atol=1e-13, rtol=1e-13
            )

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
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13
            )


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
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13
            )


def test_coarray_single_image_and_symba_fallback(tmp_path: Path, caf_exe: Path) -> None:
    """Verify swiftest_caf falls back cleanly on COARRAY=F (WHM and SyMBA) and 1-image runs, and rejects SyMBA COARRAY+CHK_PLPL."""
    # 1. WHM with COARRAY=F launched on 4 images
    d_whm = tmp_path / "whm_no_caf"
    _build_test_system(d_whm, "whm", coarray=False, n_bound=4, n_escape=0)
    _run_caf(caf_exe, d_whm, "whm", num_images=4, display_style="quiet")
    sim_whm = swiftest.Simulation(simdir=str(d_whm), read_data=True)
    assert len(sim_whm.frames.time) == 6
    assert (d_whm / "data.swiftest" / "tp_states.arrows").is_file()
    assert not list((d_whm / "data.swiftest").glob("tp_states.part_*.arrows"))

    # 2. SyMBA with COARRAY=F launched on 4 images falls back to Image 1 cleanly
    d_symba = tmp_path / "symba_no_caf"
    _build_test_system(d_symba, "symba", coarray=False, n_bound=4, n_escape=0)
    _run_caf(caf_exe, d_symba, "symba", num_images=4, display_style="quiet")
    reloaded = swiftest.Simulation(simdir=str(d_symba), read_data=True)
    assert len(reloaded.frames.time) == 6
    assert (d_symba / "data.swiftest" / "tp_states.arrows").is_file()
    assert not list((d_symba / "data.swiftest").glob("tp_states.part_*.arrows"))

    # 3. Single-image run with COARRAY=T falls back to serial layout cleanly
    d_one = tmp_path / "symba_1img"
    _build_test_system(d_one, "symba", coarray=True, n_bound=4, n_escape=0)
    _run_caf(caf_exe, d_one, "symba", num_images=1, display_style="quiet")
    reloaded_one = swiftest.Simulation(simdir=str(d_one), read_data=True)
    assert len(reloaded_one.frames.time) == 6
    assert (d_one / "data.swiftest" / "tp_states.arrows").is_file()
    assert not list((d_one / "data.swiftest").glob("tp_states.part_*.arrows"))

    # 4. SyMBA with COARRAY=T and explicit CHK_PLPL=T fails cleanly at runtime
    d_bad = tmp_path / "symba_bad_chk_plpl"
    _build_test_system(d_bad, "symba", coarray=True, n_bound=4, n_escape=0)
    param_txt = (d_bad / "param.yaml").read_text().replace("  plpl: false", "  plpl: true")
    assert "  plpl: true" in param_txt
    (d_bad / "param.yaml").write_text(param_txt)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["GFORTRAN_NUM_IMAGES"] = "4"
    env["FOR_COARRAY_NUM_IMAGES"] = "4"
    env.setdefault("OMPI_MCA_rmaps_base_oversubscribe", "1")
    env.setdefault("PRTE_MCA_rmaps_default_mapping_policy", ":oversubscribe")
    env.setdefault("OMPI_ALLOW_RUN_AS_ROOT", "1")
    env.setdefault("OMPI_ALLOW_RUN_AS_ROOT_CONFIRM", "1")
    if _uses_mpi_coarrays(caf_exe):
        launcher = shutil.which("cafrun") or shutil.which("mpirun")
        assert launcher is not None
        cmd = [launcher, "-n", "4", str(caf_exe), "symba", "param.yaml", "quiet"]
    else:
        cmd = [str(caf_exe), "symba", "param.yaml", "quiet"]
    bad_res = subprocess.run(cmd, cwd=str(d_bad), env=env, capture_output=True, text=True, timeout=60, check=False)  # noqa: S603
    if "creating shared memory segment failed" not in bad_res.stderr:
        assert bad_res.returncode != 0


def _build_nested_mars(simdir: Path, *, coarray: bool) -> swiftest.Simulation:
    """
    The Task 4 setup in small: a spinning Mars with a spherical harmonic field and Phobos, the Sun (luminous) and
    Jupiter as external perturbers, and sized, migrating ring particles under radiation pressure, Poynting-Robertson drag
    and Mars's shadow.
    """
    msun, au = 1.98847e30, 1.495978707e11
    mars_m, r_mars, j2 = 6.4171e23 / msun, 3389.5e3 / au, 1.9555e-3
    spin = np.array([0.0, np.sin(np.deg2rad(25.19)), np.cos(np.deg2rad(25.19))]) * 360.0 / 1.025957
    sim = swiftest.Simulation(
        simdir=str(simdir),
        integrator="whm",
        MU="Msun",
        DU="AU",
        TU="d",
        rotation=True,
        poynting_robertson=True,
        general_relativity=False,
        compute_conservation_values=False,
        verbose=False,
    )
    c_lm = np.zeros((2, 5, 5))
    c_lm[0, 0, 0] = 1.0
    c_lm[0, 2, 0] = -j2 / np.sqrt(5.0)
    c_lm[0, 2, 2] = 1e-5
    c_lm[1, 2, 2] = -5e-6
    c_lm[0, 3, 0] = 5e-6
    c_lm[0, 4, 4] = 2e-6
    sim.add_body(name="Mars", mass=mars_m, radius=r_mars, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=spin,
                 Ip=[0.366] * 3, c_lm=c_lm)  # fmt: skip
    sim.add_body(name="Phobos", mass=1.0659e16 / msun, radius=11.1e3 / au, a=9376e3 / au, e=0.0151, inc=1.08,
                 capom=10, omega=20, capm=30)  # fmt: skip
    rng = np.random.default_rng(7)
    n = 12
    sim.add_body(
        name=[f"ring_{i}" for i in range(n)],
        a=rng.uniform(2.0, 2.3, n) * r_mars,
        e=rng.uniform(0.0, 0.01, n),
        inc=rng.uniform(0.0, 2.0, n),
        capom=rng.uniform(0.0, 360.0, n),
        omega=rng.uniform(0.0, 360.0, n),
        capm=rng.uniform(0.0, 360.0, n),
        radius=np.full(n, 1e-5 / au),  # 10 um grains feel the radiation
        density=np.full(n, 2000.0 * au**3 / msun),
        tau_a=np.linspace(10.0, 100.0, n),  # d, so the migration shows in a short run
    )
    mu = np.array([0.000295912208 * (1.0 + mars_m)])
    rh, vh = el2xv(mu, np.array([1.5237]), np.array([0.0934]), np.array([1.85]), np.array([49.6]),
                   np.array([286.5]), np.array([19.4]))  # fmt: skip
    child = sim.add_external_perturbers(host_rh=np.ravel(rh)[:3], host_vh=np.ravel(vh)[:3], verbose=False)
    child.add_solar_system_body("Sun")
    child.add_body(name="Jupiter", mass=9.5479e-4, radius=7e7 / au, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                   capm=20)  # fmt: skip
    sim.set_parameter(tstop=2.0, dt=0.005, istep_out=100, dump_cadence=1, coarray=coarray)
    sim.save()
    return sim


def test_coarray_nested_mars_ring_parity(tmp_path: Path, caf_exe: Path) -> None:
    """
    Every image runs its own copy of the external perturber simulation, so the test particles must follow the serial
    run exactly with nested perturbers, a spinning spherical harmonic Mars, radiation with shadows and migration.
    """
    d_ser = tmp_path / "serial"
    d_caf = tmp_path / "coarray"
    sim_ser = _build_nested_mars(d_ser, coarray=False)
    _build_nested_mars(d_caf, coarray=True)
    sim_ser.run()
    _run_caf(caf_exe, d_caf, "whm", num_images=4)
    for img in range(1, 5):
        assert (d_caf / "data.swiftest" / f"tp_states.part_{img:04d}.arrows").is_file()

    ser = swiftest.Simulation(simdir=str(d_ser), read_data=True, verbose=False)
    caf = swiftest.Simulation(simdir=str(d_caf), read_data=True, verbose=False)
    np.testing.assert_allclose(np.asarray(caf.frames.time), np.asarray(ser.frames.time))
    np.testing.assert_array_equal(np.asarray(caf.frames.ntp), np.asarray(ser.frames.ntp))
    for name in ["Phobos"] + [f"ring_{i}" for i in range(12)]:
        t_ser = ser.trajectory(name)
        t_caf = caf.trajectory(name)
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-16, rtol=1e-12
            )
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.vh, comp)), np.asarray(getattr(t_ser.vh, comp)), atol=1e-16, rtol=1e-12
            )
    # The migration must have done something
    a = ser.to_xarray()["a"].sel(name="ring_0").values
    assert a[-1] < 0.95 * a[0]

    # Restart both from the last frame; every image reads the child back, which the first image has cut back to its dump
    ser.run(tstop=3.0, restart=True)
    caf.set_parameter(tstop=3.0, restart=True)
    caf.save()
    _run_caf(caf_exe, d_caf, "whm", num_images=4)
    ser = swiftest.Simulation(simdir=str(d_ser), read_data=True, verbose=False)
    caf = swiftest.Simulation(simdir=str(d_caf), read_data=True, verbose=False)
    np.testing.assert_allclose(np.asarray(caf.frames.time), np.asarray(ser.frames.time))
    for name in [f"ring_{i}" for i in range(12)]:
        t_ser = ser.trajectory(name)
        t_caf = caf.trajectory(name)
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-16, rtol=1e-12
            )
    # The child's output was written once, not once per image
    child_ser = swiftest.Simulation(simdir=str(d_ser / "external_perturbers"), read_data=True, verbose=False)
    child_caf = swiftest.Simulation(simdir=str(d_caf / "external_perturbers"), read_data=True, verbose=False)
    np.testing.assert_allclose(np.asarray(child_caf.frames.time), np.asarray(child_ser.frames.time))


def _damped_ring(simdir: Path, *, coarray: bool) -> swiftest.Simulation:
    """A Sun and two tilted rings of test particles damped toward the mean plane of their annulus."""
    sim = swiftest.Simulation(simdir=str(simdir), DU="AU", TU="y", MU="Msun", general_relativity=False, verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rng = np.random.default_rng(11)
    n = 16
    a = np.concatenate([rng.uniform(0.9, 1.1, n), rng.uniform(1.9, 2.1, n)])
    inc = np.concatenate([rng.uniform(0.0, 5.0, n), 30.0 + rng.uniform(-5.0, 5.0, n)])
    sim.add_body(
        name=[f"ring_{i:02d}" for i in range(2 * n)],
        a=a,
        e=rng.uniform(0.0, 0.05, 2 * n),
        inc=inc,
        capom=np.concatenate([rng.uniform(0.0, 360.0, n), rng.uniform(-10.0, 10.0, n)]),
        omega=rng.uniform(0.0, 360.0, 2 * n),
        capm=rng.uniform(0.0, 360.0, 2 * n),
    )
    sim.set_parameter(
        t0=0.0,
        tstop=2.0,
        dt=0.005,
        istep_out=100,
        dump_cadence=1,
        integrator="whm",
        coarray=coarray,
        tp_damping_tau_e=1.0,
        tp_damping_tau_i=1.0,
        tp_damping_nbin=2,
        tp_damping_rmin=0.5,
        tp_damping_rmax=2.5,
        tp_damping_plane_steps=30,
    )
    sim.save()
    return sim


def test_coarray_tp_damping_parity(tmp_path: Path, caf_exe: Path) -> None:
    """The annuli's mean planes are summed over every image, so 4 images damp the rings as one process does."""
    d_ser = tmp_path / "serial"
    d_caf = tmp_path / "coarray"
    sim_ser = _damped_ring(d_ser, coarray=False)
    _damped_ring(d_caf, coarray=True)
    sim_ser.run()
    _run_caf(caf_exe, d_caf, "whm", num_images=4)

    ser = swiftest.Simulation(simdir=str(d_ser), read_data=True, verbose=False)
    caf = swiftest.Simulation(simdir=str(d_caf), read_data=True, verbose=False)
    for i in range(32):
        name = f"ring_{i:02d}"
        t_ser = ser.trajectory(name)
        t_caf = caf.trajectory(name)
        for comp in ("x", "y", "z"):
            # The sums run in another order over 4 images, which changes the planes in their last bits
            np.testing.assert_allclose(
                np.asarray(getattr(t_caf.vh, comp)), np.asarray(getattr(t_ser.vh, comp)), atol=1e-12, rtol=1e-10
            )


def _jupiter_impactors(simdir: Path, *, coarray: bool) -> swiftest.Simulation:
    """
    Sun and Jupiter, with test particles that start sunward of Jupiter and fall onto it at staggered times, from 0.15 to
    0.75 days. The speeds are in AU/day, so the time unit is the day: in years, Jupiter fell into the Sun.
    """
    sim = swiftest.Simulation(simdir=str(simdir), integrator="whm", MU="Msun", DU="AU", TU="d", general_relativity=False,
                              rotation=False, verbose=False)  # fmt: skip
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rj = np.array([5.2, 0.0, 0.0])
    vj = np.array([0.0, np.sqrt(2.959122e-4 * (1 + 9.5479e-4) / 5.2), 0.0])
    sim.add_body(name="Jupiter", mass=9.5479e-4, radius=0.000478, rh=rj, vh=vj)
    off = np.linspace(0.002, 0.006, 8)
    sim.add_body(name=[f"imp{i}" for i in range(8)], rh=[rj - [o, 0.0, 0.0] for o in off],
                 vh=[vj + [0.002, 0.0, 0.0] for _ in off])  # fmt: skip
    sim.set_parameter(tstop=1.0, dt=0.0025, istep_out=100, dump_cadence=1, rmin=0.005, rmax=40.0, coarray=coarray)
    sim.save()
    return sim


def _logged_collision_ids(simdir: Path) -> list[int]:
    """The collision ids that every image's collision log records."""
    ids = []
    for log in sorted(simdir.glob("collision_coimage*.log")):
        ids += [int(line.split()[-1]) for line in log.read_text().splitlines() if line.strip().startswith("collision_id")]
    return ids


def _collision_records(simdir: Path) -> xr.Dataset:
    """The collision records of a run, read back."""
    return swiftest.Simulation(simdir=str(simdir), read_data=True, verbose=False).to_xarray("collisions")


def _check_collision_records(caf: xr.Dataset, ser: xr.Dataset) -> None:
    """The Coarray run's collision records match the serial run's, all but the ids, which differ but are distinct."""
    assert caf.sizes["collision_id"] == ser.sizes["collision_id"]
    np.testing.assert_allclose(np.asarray(caf.time), np.sort(np.asarray(ser.time)))
    ids = np.asarray(caf.collision_id)
    assert len(set(ids.tolist())) == len(ids)
    assert len({int(i) % 4 for i in ids}) > 1, "the impacts should come from more than one image"


def test_coarray_collision_records_from_every_image(tmp_path: Path, caf_exe: Path) -> None:
    """
    Test particles hit Jupiter on different images. Each image hands out collision ids from its own residue class, so the
    ids differ from the serial run's 1, 2, 3, ... but all of them are distinct, without the images waiting on each other.
    The other images save their collisions in shards of their own, and the reader merges them in, in order of time.
    """
    _jupiter_impactors(tmp_path / "serial", coarray=False).run()
    _jupiter_impactors(tmp_path / "coarray", coarray=True)
    _run_caf(caf_exe, tmp_path / "coarray", "whm", num_images=4)

    ser = _collision_records(tmp_path / "serial")
    assert ser.sizes["collision_id"] >= 3
    caf = _collision_records(tmp_path / "coarray")
    _check_collision_records(caf, ser)
    assert sorted(_logged_collision_ids(tmp_path / "coarray")) == sorted(np.asarray(caf.collision_id).tolist())

    # Each collision finds its own test particle among the bodies, whichever shard it came from
    tree = swiftest.Simulation(simdir=str(tmp_path / "coarray"), read_data=True, verbose=False).collision_tree
    imps = [n for event in tree for n in (str(b) for b in event.before.name) if n.startswith("imp")]
    assert len(imps) == len(tree) and len(set(imps)) == len(imps)


def test_coarray_collision_records_across_restart(tmp_path: Path, caf_exe: Path) -> None:
    """A Coarray run restarted partway keeps every image's collisions, and the new ones get ids not used before."""
    _jupiter_impactors(tmp_path / "serial", coarray=False).run()
    sim = _jupiter_impactors(tmp_path / "coarray", coarray=True)
    sim.set_parameter(tstop=0.5)
    sim.save()
    _run_caf(caf_exe, tmp_path / "coarray", "whm", num_images=4)
    first = _collision_records(tmp_path / "coarray")
    assert first.sizes["collision_id"] > 0

    reloaded = swiftest.Simulation(simdir=str(tmp_path / "coarray"), read_data=True, verbose=False)
    reloaded.set_parameter(tstop=1.0, restart=True)
    reloaded.save()
    _run_caf(caf_exe, tmp_path / "coarray", "whm", num_images=4)

    ser = _collision_records(tmp_path / "serial")
    assert first.sizes["collision_id"] < ser.sizes["collision_id"], "some impacts should come after the restart"
    _check_collision_records(_collision_records(tmp_path / "coarray"), ser)


def _symba_pltp_encounter_system(simdir: Path, *, coarray: bool, with_tps: bool = True) -> swiftest.Simulation:
    """
    Sun + Jupiter + Saturn with test particles interleaved across 4 images on Jupiter-impacting and close-flyby
    trajectories (with rotation=False and compute_conservation_values=False allowed because massive-body encounters
    are off).
    """
    sim = swiftest.Simulation(
        simdir=str(simdir),
        integrator="symba",
        MU="Msun",
        DU="AU",
        TU="d",
        general_relativity=False,
        rotation=False,
        compute_conservation_values=False,
        plpl_encounter_check=False,
        coarray=coarray,
        verbose=False,
    )
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    gm_sun = 2.959122082855911e-4
    rj = np.array([5.2, 0.0, 0.0])
    vj = np.array([0.0, np.sqrt(gm_sun * (1.0 + 9.5479e-4) / 5.2), 0.0])
    rs = np.array([0.0, 9.5, 0.0])
    vs = np.array([-np.sqrt(gm_sun * (1.0 + 2.8588e-4) / 9.5), 0.0, 0.0])
    sim.add_body(name="Jupiter", mass=9.5479e-4, radius=0.000478, rh=rj, vh=vj)
    sim.add_body(name="Saturn", mass=2.8588e-4, radius=0.000403, rh=rs, vh=vs)
    if with_tps:
        # 16 TPs ordered in 4 blocks of 4 (one block per Coarray image):
        # each block gets an early & late impactor onto Jupiter and an early & late non-colliding flyby inside RH.
        names: list[str] = []
        rhs: list[np.ndarray] = []
        vhs: list[np.ndarray] = []
        for img in range(4):
            names += [f"imp_early_{img}", f"imp_late_{img}", f"enc_early_{img}", f"enc_late_{img}"]
            rhs += [
                rj + np.array([-0.0030 - 0.0004 * img, 0.0, 0.00005 * img]),
                rj + np.array([-0.0085 - 0.0004 * img, 0.0, -0.00005 * img]),
                rj + np.array([-0.04, 0.030 + 0.010 * img, 0.010 * img]),
                rj + np.array([-0.12, 0.035 + 0.010 * img, -0.010 * img]),
            ]
            vhs += [
                vj + np.array([0.015, 0.0, 0.0]),
                vj + np.array([0.015, 0.0, 0.0]),
                vj + np.array([0.20, 0.0, 0.0]),
                vj + np.array([0.20, 0.0, 0.0]),
            ]
        sim.add_body(name=names, rh=rhs, vh=vhs)
    sim.set_parameter(
        t0=0.0,
        tstop=1.0,
        dt=0.01,
        istep_out=10,
        dump_cadence=1,
        encounter_save="BOTH",
        rmin=0.005,
        rmax=40.0,
    )
    sim.save()
    return sim


def test_coarray_symba_pltp_encounters_collisions_and_restart(
    tmp_path: Path, caf_exe: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """
    Verify 4-image Coarray SyMBA with pl-tp encounters, pl-tp collisions, sharded encounter logs
    (closest + trajectory), bit-identical massive-body trajectories, and mid-run restart.
    """
    d_plonly = tmp_path / "plonly"
    d_ser = tmp_path / "serial"
    d_caf = tmp_path / "coarray"

    # Coarrays disable the small-system fast path, so compare against normal-path serial runs
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "0")
    _symba_pltp_encounter_system(d_plonly, coarray=False, with_tps=False).run()
    _symba_pltp_encounter_system(d_ser, coarray=False, with_tps=True).run()
    monkeypatch.delenv("SWIFTEST_FAST_PATH", raising=False)
    _symba_pltp_encounter_system(d_caf, coarray=True, with_tps=True)
    _run_caf(caf_exe, d_caf, "symba", num_images=4)

    sim_plonly = swiftest.Simulation(simdir=str(d_plonly), read_data=True, verbose=False)
    sim_ser = swiftest.Simulation(simdir=str(d_ser), read_data=True, verbose=False)
    sim_caf = swiftest.Simulation(simdir=str(d_caf), read_data=True, verbose=False)

    # Massive bodies must be bit-identical to both serial with TPs and planets-only normal-path serial run
    for name in ("Jupiter", "Saturn"):
        tp_only = sim_plonly.trajectory(name)
        tp_ser = sim_ser.trajectory(name)
        tp_caf = sim_caf.trajectory(name)
        for comp in ("x", "y", "z"):
            np.testing.assert_array_equal(np.asarray(getattr(tp_caf.rh, comp)), np.asarray(getattr(tp_ser.rh, comp)))
            np.testing.assert_array_equal(np.asarray(getattr(tp_caf.vh, comp)), np.asarray(getattr(tp_ser.vh, comp)))
            np.testing.assert_array_equal(np.asarray(getattr(tp_caf.rh, comp)), np.asarray(getattr(tp_only.rh, comp)))
            np.testing.assert_array_equal(np.asarray(getattr(tp_caf.vh, comp)), np.asarray(getattr(tp_only.vh, comp)))

    # Non-colliding encountering test particles must match serial closely
    for img in range(4):
        for prefix in ("enc_early", "enc_late"):
            t_ser = sim_ser.trajectory(f"{prefix}_{img}")
            t_caf = sim_caf.trajectory(f"{prefix}_{img}")
            for comp in ("x", "y", "z"):
                np.testing.assert_allclose(np.asarray(getattr(t_caf.rh, comp)), np.asarray(getattr(t_ser.rh, comp)), atol=1e-13, rtol=1e-13)
                np.testing.assert_allclose(np.asarray(getattr(t_caf.vh, comp)), np.asarray(getattr(t_ser.vh, comp)), atol=1e-13, rtol=1e-13)

    # Collisions across shards match serial
    ser_coll = _collision_records(d_ser)
    caf_coll = _collision_records(d_caf)
    assert ser_coll.sizes["collision_id"] == 8
    _check_collision_records(caf_coll, ser_coll)
    assert len(list((d_caf / "data.swiftest").glob("collisions.part_*.arrows"))) >= 1

    # Sharded encounter logs (closest & trajectory) match serial across multiple shards
    ser_closest = sim_ser.encounter_log.closest
    caf_closest = sim_caf.encounter_log.closest
    assert len(caf_closest) == len(ser_closest) > 0
    assert len(list((d_caf / "data.swiftest").glob("closest_encounters.part_*.arrows"))) >= 2
    ser_order = np.lexsort((np.asarray(ser_closest.id2), np.asarray(ser_closest.id1), np.asarray(ser_closest.time)))
    np.testing.assert_allclose(np.asarray(caf_closest.time), np.asarray(ser_closest.time)[ser_order])
    np.testing.assert_array_equal(np.asarray(caf_closest.id1), np.asarray(ser_closest.id1)[ser_order])
    np.testing.assert_array_equal(np.asarray(caf_closest.id2), np.asarray(ser_closest.id2)[ser_order])
    np.testing.assert_allclose(np.asarray(caf_closest.d_min), np.asarray(ser_closest.d_min)[ser_order], atol=1e-14, rtol=1e-14)

    ser_traj = sim_ser.encounter_log.trajectory
    caf_traj = sim_caf.encounter_log.trajectory
    assert len(caf_traj) > 0 and len(ser_traj) > 0
    ser_irec_nonneg = np.asarray(ser_traj.irec) >= 0
    caf_irec_nonneg = np.asarray(caf_traj.irec) >= 0
    assert np.sum(np.asarray(caf_traj.ntp)[caf_irec_nonneg]) == np.sum(np.asarray(ser_traj.ntp)[ser_irec_nonneg])

    # Mid-run restart preserves encounters and collisions cleanly across shards
    d_rst = tmp_path / "coarray_restart"
    s_rst = _symba_pltp_encounter_system(d_rst, coarray=True, with_tps=True)
    s_rst.set_parameter(tstop=0.45)
    s_rst.save()
    _run_caf(caf_exe, d_rst, "symba", num_images=4)
    first_closest = swiftest.Simulation(simdir=str(d_rst), read_data=True, verbose=False).encounter_log.closest
    assert 0 < len(first_closest) < len(ser_closest)

    reloaded_rst = swiftest.Simulation(simdir=str(d_rst), read_data=True, verbose=False)
    reloaded_rst.set_parameter(tstop=1.0, restart=True)
    reloaded_rst.save()
    _run_caf(caf_exe, d_rst, "symba", num_images=4)

    sim_rst = swiftest.Simulation(simdir=str(d_rst), read_data=True, verbose=False)
    _check_collision_records(_collision_records(d_rst), ser_coll)
    np.testing.assert_allclose(np.asarray(sim_rst.encounter_log.closest.time), np.asarray(ser_closest.time)[ser_order])
    np.testing.assert_array_equal(np.asarray(sim_rst.encounter_log.closest.id2), np.asarray(ser_closest.id2)[ser_order])
