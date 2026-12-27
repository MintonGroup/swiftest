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

from __future__ import annotations

import importlib.util
import shutil
import warnings
from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import io as sw_io
from swiftest.arrow_data import HAS_ARROW_STACK

HAS_NETCDF4 = importlib.util.find_spec("netCDF4") is not None

pytestmark = pytest.mark.skipif(not HAS_ARROW_STACK, reason="Arrow/Awkward stack not installed")


def _write_xr_to_legacy_nc(ds, path: Path) -> None:
    """Write an xarray SwiftestDataset in legacy Fortran-style NetCDF4 layout for migration tests."""
    frame = sw_io._unclean_string_values(ds.copy(deep=True))
    frame = sw_io.reorder_dims(frame)
    path.unlink(missing_ok=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        frame.to_netcdf(path=path, engine="netcdf4")
        frame.close()


def _rewrite_param_to_legacy_nc(param_path: Path, *, ring: bool = False) -> None:
    if not param_path.is_file():
        return
    lines = []
    for line in param_path.read_text(encoding="utf-8").splitlines(keepends=True):
        stripped = line.strip()
        if not stripped or stripped.startswith("!"):
            lines.append(line)
            continue
        parts = stripped.split()
        key = parts[0].upper()
        if key == "IN_TYPE":
            lines.append("IN_TYPE                          NETCDF_DOUBLE\n")
        elif key == "OUT_TYPE":
            lines.append("OUT_TYPE                         NETCDF_DOUBLE\n")
        elif key == "NC_IN":
            val = "data.nc" if "data.swiftest" in line else "init_cond.nc"
            lines.append(f"NC_IN                            {val}\n")
        elif key == "BIN_OUT":
            lines.append("BIN_OUT                          data.nc\n")
        elif key == "RING_FILE" and ring:
            lines.append("RING_FILE                        ring.nc\n")
        else:
            lines.append(line)
    param_path.write_text("".join(lines), encoding="utf-8")


def _convert_run_to_legacy_nc_fixture(sim: swiftest.Simulation, *, has_ring: bool = False) -> None:
    """Materialize a completed Arrow simulation as a legacy NetCDF4 directory for testing swiftest-migrate."""
    simdir = Path(sim.simdir)
    ds_data = sim.to_xarray("data")
    ds_ic = ds_data.isel(time=[0]).copy(deep=True)
    _write_xr_to_legacy_nc(ds_data, simdir / "data.nc")
    _write_xr_to_legacy_nc(ds_ic, simdir / "init_cond.nc")

    if len(sim.collision_tree) > 0:
        _write_xr_to_legacy_nc(sim.to_xarray("collisions"), simdir / "collisions.nc")
    if len(sim.encounter_log.trajectory) > 0:
        _write_xr_to_legacy_nc(sim.to_xarray("encounters"), simdir / "encounters.nc")
    if has_ring and sim.ring is not None:
        _write_xr_to_legacy_nc(sim.ring, simdir / "ring.nc")

    sim.close()

    # The NetCDF4 era also left a param.restart.in to continue from the last dump: the solver's echo of the run, set to
    # restart from the output at TSTOP
    resolved = simdir / "data.swiftest" / "param.resolved.in"
    if resolved.is_file():
        param = sw_io.read_swiftest_param(resolved, {}, verbose=False)
        patch = {"RESTART": "YES", "TSTART": repr(float(param["TSTOP"])), "NC_IN": "data.swiftest", "OUT_STAT": "APPEND"}
        lines = []
        for line in resolved.read_text(encoding="utf-8").splitlines():
            key = line.split()[0].upper() if line.strip() and not line.lstrip().startswith("!") else None
            lines.append(f"{key:<32} {patch.pop(key)}" if key in patch else line)
        lines += [f"{key:<32} {val}" for key, val in patch.items()]
        (simdir / "param.restart.in").write_text("\n".join(lines) + "\n", encoding="utf-8")

    for dname in ("data.swiftest", "init_cond.swiftest"):
        dpath = simdir / dname
        if dpath.exists():
            shutil.rmtree(dpath)

    # The NetCDF4 era wrote only classic parameter files
    if (simdir / "param.yaml").is_file():
        sw_io.write_labeled_param(sw_io.read_yaml_param(simdir / "param.yaml", {}, verbose=False), simdir / "param.in")
        (simdir / "param.yaml").unlink()
    for pfile in simdir.glob("param*.in"):
        _rewrite_param_to_legacy_nc(pfile, ring=has_ring)


def _make_legacy_symba_fixture(simdir: Path, *, tstop: float = 2.0, general_relativity: bool = True) -> None:
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        output_format="XVEL",
        t0=0.0,
        tstop=tstop,
        dt=0.05,
        istep_out=4,
        dump_cadence=2,
        general_relativity=general_relativity,
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
    )
    sim.clean()
    sim.add_solar_system_body("Sun", verbose=False)
    sim.add_body(
        name=["P1", "P2"],
        a=[1.0, 2.0],
        e=[0.05, 0.08],
        inc=[1.0, 2.5],
        capom=[10.0, 40.0],
        omega=[20.0, 70.0],
        capm=[30.0, 120.0],
        mass=[3e-6, 5e-5],
        radius=[4e-5, 1e-4],
        rot=[[0.0, 0.0, 100.0], [0.0, 0.0, -50.0]],
        Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
        verbose=False,
    )
    sim.add_body(
        name=["TP1"],
        a=[1.4],
        e=[0.07],
        inc=[2.0],
        capom=[0.0],
        omega=[30.0],
        capm=[60.0],
        verbose=False,
    )
    sim.run(verbose=False)
    _convert_run_to_legacy_nc_fixture(sim)


def test_detect_legacy_simulation_and_missing_netcdf4_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Detection works without netCDF4; migration raises an actionable ImportError when netCDF4 is missing."""
    simdir = tmp_path / "legacy_stub"
    simdir.mkdir()
    (simdir / "data.nc").write_bytes(b"CDF\x02dummy")
    (simdir / "param.in").write_text("IN_TYPE NETCDF_DOUBLE\nOUT_TYPE NETCDF_DOUBLE\nBIN_OUT data.nc\n", encoding="utf-8")

    info = swiftest.detect_legacy_simulation(simdir)
    assert info.is_legacy
    assert not info.already_migrated
    assert info.data_nc == simdir / "data.nc"
    assert info.legacy_bytes > 0

    dry = swiftest.migrate_simulation(simdir, dry_run=True, verbose=False)
    assert dry.dry_run
    assert not dry.migrated

    import builtins

    real_import = builtins.__import__

    def _block_netcdf4(name, *args, **kwargs):
        if name == "netCDF4":
            raise ImportError("No module named 'netCDF4'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", _block_netcdf4)
    with pytest.raises(ImportError, match=r"swiftest\[legacy\]"):
        swiftest.migrate_simulation(simdir, verbose=False)


@pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] (netCDF4) not installed")
def test_detect_dry_run_and_deprecation_hint(tmp_path: Path):
    """Detect legacy NetCDF4 runs, emit migration guidance on load, and support safe dry-run."""
    simdir = tmp_path / "legacy_run"
    _make_legacy_symba_fixture(simdir, tstop=1.0)

    info = swiftest.detect_legacy_simulation(simdir)
    assert info.is_legacy
    assert not info.already_migrated
    assert info.data_nc == simdir / "data.nc"
    assert info.init_cond_nc == simdir / "init_cond.nc"
    assert info.legacy_bytes > 0

    with pytest.warns(DeprecationWarning, match="swiftest-migrate"):
        sim_open = swiftest.Simulation(simdir=simdir, read_data=True, verbose=False)
    assert sim_open.is_legacy_format

    dry = sim_open.migrate(dry_run=True, remove_legacy=True, verbose=False)
    assert dry.dry_run
    assert not dry.migrated
    assert dry.bytes_before == info.legacy_bytes
    assert (simdir / "data.nc").exists()
    assert not (simdir / "data.swiftest").exists()
    sim_open.close()


@pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] (netCDF4) not installed")
def test_migrate_symba_gr_and_fortran_restart(tmp_path: Path):
    """
    Migrate a legacy NetCDF4 SyMBA+GR simulation in place with remove_legacy=True,
    verify Awkward/Vector API parity, and continue the migrated run via Fortran RESTART = T.
    """
    full_dir = tmp_path / "full_ref"
    part_dir = tmp_path / "part_migrate"

    # Reference unbroken t=0..4 Arrow run
    sim_full = swiftest.Simulation(
        simdir=full_dir,
        integrator="symba",
        output_format="XVEL",
        t0=0.0,
        tstop=4.0,
        dt=0.05,
        istep_out=4,
        dump_cadence=2,
        general_relativity=True,
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
    )
    sim_full.clean()
    sim_full.add_solar_system_body("Sun", verbose=False)
    sim_full.add_body(
        name=["P1", "P2"],
        a=[1.0, 2.0],
        e=[0.05, 0.08],
        inc=[1.0, 2.5],
        capom=[10.0, 40.0],
        omega=[20.0, 70.0],
        capm=[30.0, 120.0],
        mass=[3e-6, 5e-5],
        radius=[4e-5, 1e-4],
        rot=[[0.0, 0.0, 100.0], [0.0, 0.0, -50.0]],
        Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
        verbose=False,
    )
    sim_full.add_body(
        name=["TP1"],
        a=[1.4],
        e=[0.07],
        inc=[2.0],
        capom=[0.0],
        omega=[30.0],
        capm=[60.0],
        verbose=False,
    )
    sim_full.run(verbose=False)
    ref_t = np.asarray(sim_full.frames["time"], dtype=np.float64)
    p1_ref_traj = sim_full.trajectory("P1")
    tp1_ref_traj = sim_full.trajectory("TP1")
    ref_rh_p1 = np.array([float(p1_ref_traj["rh"].x[-1]), float(p1_ref_traj["rh"].y[-1]), float(p1_ref_traj["rh"].z[-1])])
    ref_rh_tp1 = np.array([float(tp1_ref_traj["rh"].x[-1]), float(tp1_ref_traj["rh"].y[-1]), float(tp1_ref_traj["rh"].z[-1])])
    sim_full.close()

    # Legacy t=0..2 NetCDF4 fixture to be migrated and then restarted under Arrow v2
    _make_legacy_symba_fixture(part_dir, tstop=2.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        sim_part = swiftest.Simulation(simdir=part_dir, read_data=True, verbose=False)
    report = sim_part.migrate(remove_legacy=True, verbose=False)

    assert report.migrated
    assert report.verified
    assert report.out_type == "ARROW"
    assert report.out_form == "XV"
    assert report.n_frames == 11
    assert report.n_bodies == 4
    assert not (part_dir / "data.nc").exists()
    assert not (part_dir / "init_cond.nc").exists()
    assert (part_dir / "data.swiftest" / "frames.arrows").exists()
    assert (part_dir / "init_cond.swiftest" / "frames.arrows").exists()
    assert not sim_part.is_legacy_format

    assert len(sim_part.frames) == 11
    assert len(sim_part.bodies) == 4
    # GMbodies, which the NetCDF output did not record, is rebuilt from the migrated state
    assert np.all(np.isfinite(np.asarray(sim_part.conservation.GMbodies, dtype=np.float64)))
    el = sim_part.frames.pl.xv2el()
    assert len(el) == 11

    restart_txt = (part_dir / "param.restart.in").read_text(encoding="utf-8")
    assert "ARROW" in restart_txt
    assert "data.swiftest" in restart_txt
    # The rewritten parameter files keep their originals beside them
    restart_bak = (part_dir / "param.restart.in.bak").read_text(encoding="utf-8")
    assert "NETCDF" in restart_bak
    sim_part.close()

    # Continue the migrated simulation to t=4.0 via Fortran RESTART = T
    updated_restart = restart_txt.replace("2.0000000000000000E+00", "4.0000000000000000E+00")
    if "4.0" not in updated_restart:
        lines = []
        for line in restart_txt.splitlines(keepends=True):
            if line.strip().upper().startswith("TSTOP"):
                lines.append("TSTOP                            4.0\n")
            else:
                lines.append(line)
        updated_restart = "".join(lines)
    (part_dir / "param.restart.in").write_text(updated_restart, encoding="utf-8")

    with chdir(part_dir):
        swiftest.core.driver("symba", "param.restart.in", "QUIET")

    with swiftest.Simulation(simdir=part_dir, param_file="param.restart.in", read_data=True, verbose=False) as sim_res:
        times_res = np.asarray(sim_res.frames["time"], dtype=np.float64)
        np.testing.assert_allclose(times_res, ref_t, rtol=1e-12, atol=1e-13)
        p1_traj = sim_res.trajectory("P1")
        tp1_traj = sim_res.trajectory("TP1")
        p1_end = np.array([float(p1_traj["rh"].x[-1]), float(p1_traj["rh"].y[-1]), float(p1_traj["rh"].z[-1])])
        tp1_end = np.array([float(tp1_traj["rh"].x[-1]), float(tp1_traj["rh"].y[-1]), float(tp1_traj["rh"].z[-1])])
        np.testing.assert_allclose(p1_end, ref_rh_p1, rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(tp1_end, ref_rh_tp1, rtol=1e-10, atol=1e-12)


@pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] (netCDF4) not installed")
def test_migrate_fraggle_collisions_encounters_and_lineage(tmp_path: Path):
    """
    Migrate a legacy NetCDF4 SyMBA + Fraggle simulation with collisions.nc and encounters.nc,
    verify collision_tree, encounter_log, reconstructed lineage, Parquet export, and cleanup.
    """
    simdir = tmp_path / "fraggle_legacy"
    density = 3000.0 * swiftest.AU2M**3 / swiftest.MSun
    gu = swiftest.GMSun * swiftest.YR2S**2 / swiftest.AU2M**3
    body_gmass = [1e-7, 1e-8]
    body_radius = [((gm / gu) / (4.0 / 3.0 * np.pi * density)) ** (1.0 / 3.0) for gm in body_gmass]

    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        rotation=True,
        init_cond_format="XV",
        compute_conservation_values=True,
        collision_model="fraggle",
        encounter_save="both",
        gmtiny=0.50 * body_gmass[1],
        minimum_fragment_gmass=2e-10,
        nfrag_reduction=10.0,
        verbose=False,
    )
    sim.add_solar_system_body("Sun", verbose=False)
    sim.add_body(
        name=["Target", "Projectile"],
        Gmass=body_gmass,
        radius=body_radius,
        rh=[np.array([1.0, -5.0e-05, 0.0]), np.array([1.0, 5.0e-05, 0.0])],
        vh=[np.array([0.0, 6.28, 0.0]), np.array([0.05, 4.28, 0.0])],
        rot=[np.array([0.0, 0.0, 1.0e5]), np.array([0.0, 0.0, -1.0e4])],
        verbose=False,
    )
    sim.run(dt=5.0e-4, tstop=2.0e-3, istep_out=1, dump_cadence=0, verbose=False)
    _convert_run_to_legacy_nc_fixture(sim)

    assert (simdir / "data.nc").exists()
    assert (simdir / "collisions.nc").exists()
    assert (simdir / "encounters.nc").exists()

    report = swiftest.migrate_simulation(
        simdir,
        remove_legacy=True,
        to_parquet=True,
        verbose=False,
    )
    assert report.migrated
    assert report.verified
    assert report.n_collisions >= 1
    assert report.n_encounter_frames >= 1
    assert report.parquet_dir == simdir / "data.parquet"
    assert (simdir / "data.parquet" / "frames.parquet").exists()

    for fname in ("data.nc", "init_cond.nc", "collisions.nc", "encounters.nc"):
        assert not (simdir / fname).exists()

    with swiftest.Simulation(simdir=simdir, read_data=True, verbose=False) as sim_v2:
        assert len(sim_v2.collision_tree) == report.n_collisions
        assert len(sim_v2.encounter_log.trajectory) == report.n_encounter_frames
        lin = sim_v2.follow_lineage("Target")
        assert len(lin.descendant_ids) >= 1
        assert len(lin.collisions) >= 1


@pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] (netCDF4) not installed")
def test_migrate_ringmoons_and_float32_precision(tmp_path: Path):
    """Migrate a legacy NETCDF_DOUBLE Ringmoons run (including ring.nc) and verify float32 downcast option."""
    simdir = tmp_path / "ring_legacy"
    m_cb = 6.4171e23
    r_cb = 3.3895e6

    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": False}},
        MU2KG=m_cb,
        DU2M=r_cb,
        TU="yr",
        tstop=200.0,
        dt=20.0,
        istep_out=5,
        dump_cadence=1,
        yarkovsky_schach=True,
        verbose=False,
    )
    sim.clean()
    sim.add_body(
        name="Mars",
        mass=1.0,
        radius=1.0,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=[0.0, 0.0, 360.0 * 365.25 / 1.025957],
        Ip=[0.366, 0.366, 0.366],
        k2=0.164,
        Q=99.5,
        j2rp2=1.9555e-3,
        j4rp4=-1.5e-5,
        verbose=False,
    )
    # A luminous body of negligible mass where Mars sees the Sun, 25 degrees over its equator, lights the ring
    d = 1.5237 * swiftest.constants.AU2M / sim.DU2M
    eps = np.deg2rad(25.0)
    sim.add_body(
        name="Lamp",
        mass=1e-20,
        radius=swiftest.constants.RSun / sim.DU2M,
        rh=[d * np.cos(eps), 0.0, d * np.sin(eps)],
        vh=[0.0, np.sqrt(sim.GU / d), 0.0],
        luminosity=swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2),
        verbose=False,
    )
    r_p = 0.25 * sim.M2DU
    rho_p = 1500.0 * sim.KG2MU / sim.M2DU**3
    thermal_inertia_scaled = 1500.0 * (sim.TU2S**2.5) / sim.MU2KG
    sim.ringmoons.set_parameter(
        nbins=32,
        r_outer=8.0,
        particle_radius=r_p,
        particle_density=rho_p,
        albedo=0.07,
        emissivity=0.9,
        rot_k=0.25,
        gamma=thermal_inertia_scaled,
    )
    sim.add_ring(
        mass_distribution={
            "type": "powerlaw",
            "sigma0": (1.05e5 * 2 / 115.7181) * sim.KG2MU / sim.M2DU**2,
            "alpha": -8.0,
            "edge": 8.0,
        },
        verbose=False,
    )
    sim.run(verbose=False)
    sigma_ref = sim.ring["sigma"].values.copy()
    _convert_run_to_legacy_nc_fixture(sim, has_ring=True)

    assert (simdir / "ring.nc").exists()
    report = swiftest.migrate_simulation(simdir, precision="float", remove_legacy=True, verbose=False)
    assert report.migrated
    assert report.verified
    assert report.out_type == "ARROW_FLOAT"
    assert report.n_ring_frames == sigma_ref.shape[0]
    assert not (simdir / "ring.nc").exists()
    assert not (simdir / "data.nc").exists()

    with swiftest.Simulation(simdir=simdir, read_data=True, verbose=False) as sim_v2:
        assert sim_v2.param["OUT_TYPE"] == "ARROW_FLOAT"
        assert sim_v2.ring is not None
        np.testing.assert_allclose(sim_v2.ring["sigma"].values, sigma_ref, rtol=1e-5, atol=1e-7)


@pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] (netCDF4) not installed")
def test_cli_recursive_migration_and_out_dir(tmp_path: Path):
    """Test swiftest-migrate CLI for --out-dir copy mode and --recursive batch cleanup."""
    from swiftest.migrate import main as migrate_main

    tree = tmp_path / "project_runs"
    run_a = tree / "batch1" / "run_a"
    run_b = tree / "batch2" / "run_b"
    run_v2 = tree / "already_v2"
    copy_out = tmp_path / "copied_v2"

    _make_legacy_symba_fixture(run_a, tstop=0.5)
    shutil.copytree(run_a, run_b)

    with swiftest.Simulation(
        simdir=run_v2, integrator="whm", tstop=0.5, dt=0.05, istep_out=5, dump_cadence=1, verbose=False
    ) as sv2:
        sv2.add_solar_system_body("Sun", verbose=False)
        sv2.add_body(name="P1", a=1.0, e=0.01, inc=0.0, capom=0.0, omega=0.0, capm=0.0, Gmass=1e-6, radius=1e-5, verbose=False)
        sv2.run(verbose=False)

    rc = migrate_main([str(run_a), "--out-dir", str(copy_out), "--remove-legacy", "--quiet"])
    assert rc == 0
    assert (run_a / "data.nc").exists()
    assert (copy_out / "data.swiftest" / "frames.arrows").exists()
    assert (copy_out / "param.in").exists()

    discovered = swiftest.find_legacy_simulations(tree)
    discovered_dirs = {info.simdir.resolve() for info in discovered}
    assert discovered_dirs == {run_a.resolve(), run_b.resolve()}

    assert migrate_main(["--recursive", "--dry-run", "--quiet", str(tree)]) == 0
    assert not (run_a / "data.swiftest").exists()
    assert not (run_b / "data.swiftest").exists()

    assert migrate_main(["--recursive", "--remove-legacy", "--quiet", str(tree)]) == 0
    assert (run_a / "data.swiftest" / "frames.arrows").exists()
    assert (run_b / "data.swiftest" / "frames.arrows").exists()
    assert not (run_a / "data.nc").exists()
    assert not (run_b / "data.nc").exists()
    assert (run_v2 / "data.swiftest" / "frames.arrows").exists()
    assert swiftest.find_legacy_simulations(tree) == []


def test_split_anomalies_rule():
    """The combined legacy cape column splits into cape (deg, elliptic only) and dimensionless capf (hyperbolic only)."""
    from swiftest.migrate import split_anomalies

    e = np.array([0.5, 1.0, 1.5, 2.0])
    combined = np.array([30.0, 7.0, np.rad2deg(0.7), np.rad2deg(-0.4)])
    cape, capf = split_anomalies(e, combined)
    np.testing.assert_array_equal(cape[:1], [30.0])
    assert np.all(np.isnan(cape[1:]))
    assert np.all(np.isnan(capf[:2]))
    np.testing.assert_allclose(capf[2:], [0.7, -0.4], rtol=1e-14)

    # A separate legacy capf column (degrees) takes precedence over the hyperbolic rows of cape
    _, capf = split_anomalies(e, combined, capf=np.array([0.0, 0.0, np.rad2deg(1.1), np.rad2deg(2.2)]))
    np.testing.assert_allclose(capf[2:], [1.1, 2.2], rtol=1e-14)


def _write_combined_anomaly_stream(path: Path, ids, e, cape, *, float32: bool = False) -> None:
    import pyarrow as pa
    import pyarrow.ipc as pa_ipc

    ftype = pa.float32() if float32 else pa.float64()
    schema = pa.schema([("id", pa.int32()), ("e", ftype), ("cape", ftype), ("capm", ftype)])
    with pa.OSFile(str(path), "wb") as sink, pa_ipc.new_stream(sink, schema) as writer:
        # Two batches, to check the rewrite streams every batch
        for sl in (slice(0, 2), slice(2, None)):
            writer.write_batch(
                pa.RecordBatch.from_arrays(
                    [
                        pa.array(np.asarray(ids[sl], dtype=np.int32)),
                        pa.array(np.asarray(e[sl]), type=ftype),
                        pa.array(np.asarray(cape[sl]), type=ftype),
                        pa.array(np.full(len(ids[sl]), 12.0), type=ftype),
                    ],
                    schema=schema,
                )
            )


def test_cli_split_anomalies_in_arrow_dataset(tmp_path: Path):
    """swiftest-migrate --split-anomalies splits a combined cape column of an existing Arrow dataset in place."""
    import pyarrow as pa
    import pyarrow.ipc as pa_ipc

    from swiftest.migrate import main as migrate_main

    simdir = tmp_path / "run"
    ddir = simdir / "data.swiftest"
    ddir.mkdir(parents=True)
    (ddir / "metadata.json").write_text("{}", encoding="utf-8")
    ids = [1, 2, 3, 4]
    e = np.array([0.1, 1.5, 0.9, 3.0])
    combined = np.array([45.0, np.rad2deg(0.7), 100.0, np.rad2deg(-1.2)])
    _write_combined_anomaly_stream(ddir / "pl_states.arrows", ids, e, combined)
    _write_combined_anomaly_stream(ddir / "tp_states.part_000001.arrows", ids, e, combined, float32=True)

    def read(name: str) -> pa.Table:
        with pa.OSFile(str(ddir / name), "rb") as src:
            return pa_ipc.open_stream(src).read_all()

    assert migrate_main(["--split-anomalies", "--dry-run", "--quiet", str(simdir)]) == 0
    assert "capf" not in read("pl_states.arrows").schema.names

    assert migrate_main(["--split-anomalies", "--quiet", str(simdir)]) == 0
    for name, rtol in (("pl_states.arrows", 1e-14), ("tp_states.part_000001.arrows", 1e-6)):
        tbl = read(name)
        assert tbl.schema.names == ["id", "e", "cape", "capf", "capm"]
        assert tbl.schema.field("capf").type == tbl.schema.field("cape").type
        cape = tbl.column("cape").to_numpy()
        capf = tbl.column("capf").to_numpy()
        np.testing.assert_allclose(cape[[0, 2]], [45.0, 100.0], rtol=rtol)
        assert np.all(np.isnan(cape[[1, 3]]))
        np.testing.assert_allclose(capf[[1, 3]], [0.7, -1.2], rtol=rtol)
        assert np.all(np.isnan(capf[[0, 2]]))
        np.testing.assert_allclose(tbl.column("capm").to_numpy(), 12.0)
    assert not list(ddir.glob("*.splitting"))

    # Already split: a second run leaves the files alone
    before = (ddir / "pl_states.arrows").read_bytes()
    assert migrate_main(["--split-anomalies", "--quiet", str(ddir)]) == 0
    assert (ddir / "pl_states.arrows").read_bytes() == before


@pytest.mark.skipif(not HAS_NETCDF4, reason="netCDF4 not installed")
def test_migrate_splits_legacy_hyperbolic_anomaly(tmp_path: Path):
    """Migrating legacy NetCDF moves the hyperbolic anomaly, stored in degrees in cape, to a dimensionless capf."""
    import pyarrow as pa
    import pyarrow.ipc as pa_ipc

    simdir = tmp_path / "hyp"
    sim = swiftest.Simulation(
        simdir=simdir, integrator="whm", output_format="XVEL", tstop=0.2, dt=0.05, istep_out=2, dump_cadence=1, verbose=False
    )
    sim.clean()
    sim.add_solar_system_body("Sun", verbose=False)
    sim.add_body(name="P1", a=1.0, e=0.1, inc=0.0, capom=0.0, omega=0.0, capm=10.0, Gmass=1e-6, radius=1e-5, verbose=False)
    sim.add_body(name="TP1", a=1.5, e=0.2, inc=1.0, capom=0.0, omega=0.0, capm=50.0, verbose=False)
    sim.run(verbose=False)

    ds = sim.to_xarray("data")
    sim.close()
    # Reproduce the legacy layout: one cape variable, in degrees, holding F for the hyperbolic orbit
    tp = ds["name"].values == "TP1"
    e = ds["e"].values.copy()
    cape = ds["cape"].values.copy()
    tp_axis = ds["e"].dims.index("name")
    tp_idx = (slice(None),) * tp_axis + (tp,)
    e[tp_idx] = 1.5
    cape[tp_idx] = np.rad2deg(0.7)
    ds["e"] = (ds["e"].dims, e)
    ds["cape"] = (ds["cape"].dims, cape)
    ds = ds.drop_vars("capf")
    _write_xr_to_legacy_nc(ds, simdir / "data.nc")
    _write_xr_to_legacy_nc(ds.isel(time=[0]), simdir / "init_cond.nc")
    for dname in ("data.swiftest", "init_cond.swiftest"):
        shutil.rmtree(simdir / dname, ignore_errors=True)
    for pfile in simdir.glob("param*.in"):
        _rewrite_param_to_legacy_nc(pfile)

    swiftest.migrate_simulation(simdir, output_format="XVEL", verbose=False)

    with pa.OSFile(str(simdir / "data.swiftest" / "tp_states.arrows"), "rb") as src:
        tbl = pa_ipc.open_stream(src).read_all()
    assert "capf" in tbl.schema.names
    np.testing.assert_allclose(tbl.column("capf").to_numpy(), 0.7, rtol=1e-12)
    assert np.all(np.isnan(tbl.column("cape").to_numpy()))
    with pa.OSFile(str(simdir / "data.swiftest" / "pl_states.arrows"), "rb") as src:
        pl = pa_ipc.open_stream(src).read_all()
    assert np.all(np.isfinite(pl.column("cape").to_numpy()))
    assert np.all(np.isnan(pl.column("capf").to_numpy()))
