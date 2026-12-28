"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
"""

import gc
import json
import os
import shutil
from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
pa_ipc = pytest.importorskip("pyarrow.ipc")
pc = pytest.importorskip("pyarrow.compute")
ak = pytest.importorskip("awkward")
vector = pytest.importorskip("vector")

from swiftest.core import _arrow_io_selftest, driver  # noqa: E402

import swiftest  # noqa: E402
from swiftest import io as sw_io  # noqa: E402


def _read_arrow_table(path: Path) -> pa.Table:
    """Read an Arrow IPC stream safely on all OSes (OSFile avoids lingering mmap locks on Windows)."""
    with pa.OSFile(str(path), "rb") as src:
        return pa_ipc.open_stream(src).read_all()


def _patch_param_file(param_path: Path, updates: dict[str, str]) -> None:
    """Update or append key-value pairs in a Swiftest parameter file, param.yaml or a classic one."""
    if param_path.suffix == ".yaml":
        param = sw_io.read_yaml_param(param_path, {}, verbose=False)
        param.update({k.upper(): v for k, v in updates.items()})
        sw_io.write_yaml_param(param, param_path)
        return
    lines = param_path.read_text().splitlines()
    seen: set[str] = set()
    out_lines: list[str] = []
    upper_updates = {k.upper(): str(v) for k, v in updates.items()}
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("!"):
            out_lines.append(line)
            continue
        key = stripped.split()[0].upper()
        if key in upper_updates:
            out_lines.append(f"{key:<32} {upper_updates[key]}")
            seen.add(key)
        else:
            out_lines.append(line)
    for key, val in upper_updates.items():
        if key not in seen:
            out_lines.append(f"{key:<32} {val}")
    param_path.write_text("\n".join(out_lines) + "\n")


def _to_vec3(regular_xyz: ak.Array) -> ak.Array:
    """Wrap a zero-copy FixedSizeList[3] Awkward RegularArray as a Scikit-HEP Vector3D array."""
    vector.register_awkward()
    return ak.zip(
        {"x": regular_xyz[..., 0], "y": regular_xyz[..., 1], "z": regular_xyz[..., 2]},
        with_name="Vector3D",
    )


def _add_lamp(sim) -> None:
    """A luminous body of negligible mass where Mars sees the Sun, at 25 degrees over its equator."""
    d = 1.5237 * swiftest.constants.AU2M / sim.DU2M
    eps = np.deg2rad(25.0)
    lum = swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2)
    sim.add_body(
        name="Lamp",
        mass=1e-20,
        radius=swiftest.constants.RSun / sim.DU2M,
        rh=[d * np.cos(eps), 0.0, d * np.sin(eps)],
        vh=[0.0, np.sqrt(sim.GU / d), 0.0],
        luminosity=lum,
        verbose=False,
    )


def test_fortran_arrow_ipc_bidirectional_roundtrip(tmp_path: Path):
    """
    End-to-end verification of Milestone 2.1 (Issue #125):
    1. Fortran writes ragged multi-frame Arrow IPC streams (frames.arrows, pl_states.arrows, 0-row tp_states.arrows).
    2. Python memory-maps the streams with zero copy via PyArrow into Scikit-HEP Awkward Array + Vector3D,
       unflattens active particles per frame (0% NaNs), computes vectorized 3D cross products (r x v),
       and verifies live non-shrinking Fortran APPEND works even while OS mmap views remain open.
    3. After releasing mmap views (required by Windows NT before file truncation), Fortran heals a torn tail,
       writes a transient 3rd batch, truncates to 2 batches, and O(1)-seeks Batch 2 for bitwise-exact RESTART readback.
    4. Python writes py_init_cond.arrows via pyarrow.ipc and Fortran reads it back alongside float32 round-trip checks.
    """
    # Step 1: Fortran creates data.swiftest/*.arrows and writes Batch 1
    assert _arrow_io_selftest(str(tmp_path), 1) == 0

    ds_dir = tmp_path / "data.swiftest"
    frames_path = ds_dir / "frames.arrows"
    pl_path = ds_dir / "pl_states.arrows"
    tp_path = ds_dir / "tp_states.arrows"
    assert frames_path.exists() and pl_path.exists() and tp_path.exists()

    # Step 2: Zero-copy OS mmap read in Python -> Awkward Array + Scikit-HEP Vector3D
    with pa.memory_map(str(frames_path), "r") as mmap_fr, pa.memory_map(str(pl_path), "r") as mmap_pl:
        frames_tbl = pa_ipc.open_stream(mmap_fr).read_all()
        pl_tbl = pa_ipc.open_stream(mmap_pl).read_all()

        frames_ak = ak.from_arrow(frames_tbl)
        pl_flat = ak.from_arrow(pl_tbl)

        # Unflatten 1D CSR active particle stream into ragged per-frame particle collections (2 bodies, then 3 bodies!)
        pl_by_frame = ak.unflatten(pl_flat, frames_ak["npl"])
        assert ak.num(pl_by_frame["id"]).tolist() == [2, 3]
        assert pl_by_frame["name"].tolist() == [
            ["Target", "Projectile"],
            ["Target", "Newbody0000003", "Newbody0000004"],
        ]

        # Vectorized 3D specific angular momentum h = rh x vh across ragged frames with zero NaNs
        rh_vec = _to_vec3(pl_by_frame["rh"])
        vh_vec = _to_vec3(pl_by_frame["vh"])
        h_vec = rh_vec.cross(vh_vec)
        assert np.isclose(float(h_vec[0, 0].z), 6.28, atol=1e-12)
        assert np.isclose(float(h_vec[1, 0].z), 6.28, atol=1e-12)

        # Live non-shrinking Fortran APPEND succeeds even while OS mmap views remain open
        assert _arrow_io_selftest(str(tmp_path), 2) == 0

    # Verify 0-row test-particle batch reads cleanly
    with pa.memory_map(str(tp_path), "r") as mmap_tp:
        tp_tbl = pa_ipc.open_stream(mmap_tp).read_all()
        assert tp_tbl.num_rows == 0

    # Release zero-copy mmap buffer references before truncating pl_states.arrows (Windows NT MmCanFileBeTruncated)
    del frames_tbl, pl_tbl, frames_ak, pl_flat, pl_by_frame, rh_vec, vh_vec, h_vec, tp_tbl
    gc.collect()

    # Simulate an interrupted/torn trailing write before reopening in APPEND mode
    with pl_path.open("ab") as torn:
        torn.write(b"\xff\xff\xff\xff\x90\x00\x00\x00partial_torn_flatbuffer_bytes")

    # Step 3: Fortran APPEND heals torn tail, writes transient Batch 3, truncates to 2 batches, and O(1)-seeks Batch 2
    assert _arrow_io_selftest(str(tmp_path), 3) == 0

    with pa.memory_map(str(pl_path), "r") as mmap_pl2:
        batches = list(pa_ipc.open_stream(mmap_pl2))
        assert len(batches) == 2
        assert batches[0].num_rows == 5
        assert batches[1].num_rows == 2
        assert batches[1]["name"].to_pylist() == ["Target", "Newbody0000004"]
        del batches
    gc.collect()

    # Step 4: Python -> Fortran IPC stream readback + Fortran float32 downcast/upcast round-trip
    py_schema = pa.schema(
        [
            pa.field("id", pa.int32(), nullable=False),
            pa.field("name", pa.string(), nullable=False),
            pa.field("Gmass", pa.float64(), nullable=False),
            pa.field("rh", pa.list_(pa.float64(), 3), nullable=False),
        ]
    )
    rh_flat = pa.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.524, 0.0], type=pa.float64())
    py_batch = pa.RecordBatch.from_arrays(
        [
            pa.array([0, 1, 2], type=pa.int32()),
            pa.array(["Sun", "Earth", "Mars"], type=pa.string()),
            pa.array([39.4784176, 1.185e-4, 1.273e-5], type=pa.float64()),
            pa.FixedSizeListArray.from_arrays(rh_flat, 3),
        ],
        schema=py_schema,
    )
    py_ic_path = tmp_path / "py_init_cond.arrows"
    with pa.OSFile(str(py_ic_path), "wb") as sink, pa_ipc.new_stream(sink, py_schema) as writer:
        writer.write_batch(py_batch)

    assert _arrow_io_selftest(str(tmp_path), 4) == 0


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba"])
def test_fortran_arrow_integrators_and_precision_parity(tmp_path: Path, integrator: str):
    """Verify WHM, RMVS, HELIO, and SyMBA produce consistent Arrow IPC outputs in float64 (ARROW) and float32 (ARROW_FLOAT)."""
    f64_dir = tmp_path / f"f64_{integrator}"
    f32_dir = tmp_path / f"f32_{integrator}"

    common_kwargs = {
        "integrator": integrator,
        "t0": 0.0,
        "tstop": 2.0,
        "dt": 0.05,
        "istep_out": 4,
        "dump_cadence": 3,
        "general_relativity": True,
        "compute_conservation_values": (integrator == "symba"),
        "rotation": (integrator == "symba"),
    }

    sim_f64 = swiftest.Simulation(
        simdir=f64_dir,
        init_cond_file_type="ARROW",
        output_file_type="ARROW",
        output_format="XVEL",
        **common_kwargs,
    )
    sim_f64.clean()
    sim_f64.add_solar_system_body("Sun")
    sim_f64.add_body(
        name=["Planet1", "Planet2"],
        a=[1.0, 2.2],
        e=[0.05, 0.08],
        inc=[1.0, 2.5],
        capom=[10.0, 40.0],
        omega=[20.0, 80.0],
        capm=[30.0, 120.0],
        mass=[3e-6, 1e-4],
        radius=[4e-5, 2e-4],
        rot=[[0.0, 0.0, 100.0], [0.0, 0.0, 50.0]],
        Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
    )
    sim_f64.add_body(
        name=["TP1", "TP2"],
        a=[1.5, 3.0],
        e=[0.1, 0.05],
        inc=[3.0, 1.5],
        capom=[15.0, 60.0],
        omega=[45.0, 90.0],
        capm=[0.0, 180.0],
    )
    sim_f64.save()
    shutil.copytree(f64_dir, f32_dir)

    sim_f64.run(verbose=False)

    _patch_param_file(
        f32_dir / "param.yaml",
        {
            "OUT_TYPE": "ARROW_FLOAT",
            "OUT_FORM": "XVEL",
            "BIN_OUT": "data.swiftest",
        },
    )
    with chdir(f32_dir):
        driver(integrator, "param.yaml", "QUIET")

    for ds_parent, expected_out_type in ((f64_dir, "ARROW"), (f32_dir, "ARROW_FLOAT")):
        ds_dir = ds_parent / "data.swiftest"
        assert (ds_dir / "metadata.json").exists()
        meta = json.loads((ds_dir / "metadata.json").read_text())
        assert meta["format_version"] == 3
        assert meta["out_type"] == expected_out_type

    f64_frames = _read_arrow_table(f64_dir / "data.swiftest" / "frames.arrows")
    f64_pl = _read_arrow_table(f64_dir / "data.swiftest" / "pl_states.arrows")
    f64_tp = _read_arrow_table(f64_dir / "data.swiftest" / "tp_states.arrows")
    f64_bodies = _read_arrow_table(f64_dir / "data.swiftest" / "bodies.arrows")

    f32_frames = _read_arrow_table(f32_dir / "data.swiftest" / "frames.arrows")
    f32_pl = _read_arrow_table(f32_dir / "data.swiftest" / "pl_states.arrows")
    f32_tp = _read_arrow_table(f32_dir / "data.swiftest" / "tp_states.arrows")
    f32_bodies = _read_arrow_table(f32_dir / "data.swiftest" / "bodies.arrows")

    times_f64 = f64_frames["time"].to_numpy()
    times_f32 = f32_frames["time"].to_numpy()
    np.testing.assert_allclose(times_f32, times_f64, rtol=1e-6, atol=1e-6)

    nframes = len(times_f64)
    assert nframes == 11
    assert f64_frames["npl"].to_pylist() == [2] * nframes
    assert f64_frames["ntp"].to_pylist() == [2] * nframes
    assert f64_pl.num_rows == 2 * nframes
    assert f64_tp.num_rows == 2 * nframes
    assert f64_bodies.num_rows == 5  # Sun + 2 pl + 2 tp
    assert f32_bodies.num_rows == 5

    pl64 = ak.unflatten(ak.from_arrow(f64_pl), f64_frames["npl"].to_numpy())
    tp64 = ak.unflatten(ak.from_arrow(f64_tp), f64_frames["ntp"].to_numpy())
    pl32 = ak.unflatten(ak.from_arrow(f32_pl), f32_frames["npl"].to_numpy())
    tp32 = ak.unflatten(ak.from_arrow(f32_tp), f32_frames["ntp"].to_numpy())

    np.testing.assert_allclose(ak.to_numpy(pl32[-1, 0]["rh"]), ak.to_numpy(pl64[-1, 0]["rh"]), rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(ak.to_numpy(tp32[-1, 1]["rh"]), ak.to_numpy(tp64[-1, 1]["rh"]), rtol=1e-6, atol=1e-6)

    # Frames hold state only; the conservation values have their own stream
    assert "TE" not in f64_frames.column_names
    if integrator == "symba":
        f64_cons = _read_arrow_table(f64_dir / "data.swiftest" / "conservation.arrows")
        assert np.array_equal(f64_cons["frame_id"].to_numpy(), f64_frames["frame_id"].to_numpy())
        te = f64_cons["TE"].to_numpy()
        assert np.all(np.isfinite(te))
        assert abs((te[-1] - te[0]) / te[0]) < 1e-4

    # The solver records the parameters it ran with alongside the output
    resolved = sw_io.read_swiftest_param(f64_dir / "data.swiftest" / "param.resolved.in", {}, verbose=False)
    assert resolved["OUT_TYPE"] == "ARROW"
    sim_f64.close()


def test_fortran_arrow_bitwise_exact_restart_and_midbatch_rewind(tmp_path: Path):
    """
    Verify bitwise-exact RESTART = T under SyMBA + GR = T with DUMP_CADENCE > 1:
    1. End-of-run restart (t=0..2 -> t=2..4) matches continuous t=0..4 run bit-for-bit.
    2. Mid-batch rewind restart (restarting at t=1.2 inside a 4-frame RecordBatch)
       truncates trailing rows cleanly with zero duplicate timestamps and bit-identical states.
    """
    full_dir = tmp_path / "full"
    part_dir = tmp_path / "part"

    sim = swiftest.Simulation(
        simdir=full_dir,
        integrator="symba",
        t0=0.0,
        tstop=4.0,
        dt=0.05,
        istep_out=4,
        dump_cadence=4,
        general_relativity=True,
        rotation=True,
        compute_conservation_values=True,
    )
    sim.clean()
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=["P1", "P2"],
        a=[1.0, 1.8],
        e=[0.05, 0.10],
        inc=[1.0, 3.0],
        capom=[10.0, 50.0],
        omega=[20.0, 70.0],
        capm=[30.0, 110.0],
        mass=[3e-6, 5e-5],
        radius=[4e-5, 1e-4],
        rot=[[0.0, 0.0, 100.0], [0.0, 0.0, -80.0]],
        Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
    )
    sim.add_body(name=["T1"], a=[1.35], e=[0.07], inc=[2.0], capom=[0.0], omega=[30.0], capm=[45.0])
    sim.save()

    shutil.copytree(full_dir, part_dir)

    # 1. Continuous reference run t = 0..4
    _patch_param_file(
        full_dir / "param.yaml",
        {"OUT_TYPE": "ARROW", "OUT_FORM": "XV", "BIN_OUT": "data.swiftest"},
    )
    with chdir(full_dir):
        driver("symba", "param.yaml", "QUIET")

    # 2. Split run: t = 0..2, then RESTART from the last frame to t = 4
    _patch_param_file(
        part_dir / "param.yaml",
        {"OUT_TYPE": "ARROW", "OUT_FORM": "XV", "BIN_OUT": "data.swiftest", "TSTOP": "2.0"},
    )
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    _patch_param_file(part_dir / "param.yaml", {"TSTOP": "4.0", "RESTART": True})
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    # Compare full vs end-of-run restart bit-for-bit
    full_fr = _read_arrow_table(full_dir / "data.swiftest" / "frames.arrows")
    part_fr = _read_arrow_table(part_dir / "data.swiftest" / "frames.arrows")
    full_pl = _read_arrow_table(full_dir / "data.swiftest" / "pl_states.arrows")
    part_pl = _read_arrow_table(part_dir / "data.swiftest" / "pl_states.arrows")
    full_tp = _read_arrow_table(full_dir / "data.swiftest" / "tp_states.arrows")
    part_tp = _read_arrow_table(part_dir / "data.swiftest" / "tp_states.arrows")
    full_cons = _read_arrow_table(full_dir / "data.swiftest" / "conservation.arrows")
    part_cons = _read_arrow_table(part_dir / "data.swiftest" / "conservation.arrows")

    assert np.array_equal(part_fr["time"].to_numpy(), full_fr["time"].to_numpy())
    assert len(np.unique(part_fr["time"].to_numpy())) == full_fr.num_rows
    assert np.array_equal(part_fr["frame_id"].to_numpy(), np.arange(full_fr.num_rows, dtype=np.int64))
    assert np.array_equal(part_cons["frame_id"].to_numpy(), part_fr["frame_id"].to_numpy())
    assert np.array_equal(part_cons["time"].to_numpy(), full_cons["time"].to_numpy())
    assert np.array_equal(part_cons["TE"].to_numpy(), full_cons["TE"].to_numpy())
    assert np.array_equal(ak.to_numpy(ak.from_arrow(part_cons["L_orbit"])), ak.to_numpy(ak.from_arrow(full_cons["L_orbit"])))
    assert np.array_equal(ak.to_numpy(ak.from_arrow(part_pl["rh"])), ak.to_numpy(ak.from_arrow(full_pl["rh"])))
    assert np.array_equal(ak.to_numpy(ak.from_arrow(part_pl["gr_pseudo_vh"])), ak.to_numpy(ak.from_arrow(full_pl["gr_pseudo_vh"])))
    assert np.array_equal(ak.to_numpy(ak.from_arrow(part_tp["rh"])), ak.to_numpy(ak.from_arrow(full_tp["rh"])))
    assert np.array_equal(ak.to_numpy(ak.from_arrow(part_tp["gr_pseudo_vh"])), ak.to_numpy(ak.from_arrow(full_tp["gr_pseudo_vh"])))

    # 3. Mid-batch rewind restart: rewind part_dir to t = 1.2 (strictly inside a 4-frame RecordBatch!) and re-run to t = 4.0
    _patch_param_file(part_dir / "param.yaml", {"TSTART": "1.2", "TSTOP": "4.0"})
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    rewind_fr = _read_arrow_table(part_dir / "data.swiftest" / "frames.arrows")
    rewind_pl = _read_arrow_table(part_dir / "data.swiftest" / "pl_states.arrows")
    rewind_tp = _read_arrow_table(part_dir / "data.swiftest" / "tp_states.arrows")
    rewind_cons = _read_arrow_table(part_dir / "data.swiftest" / "conservation.arrows")

    assert np.array_equal(rewind_fr["time"].to_numpy(), full_fr["time"].to_numpy())
    assert len(np.unique(rewind_fr["time"].to_numpy())) == full_fr.num_rows
    assert np.array_equal(rewind_fr["frame_id"].to_numpy(), np.arange(full_fr.num_rows, dtype=np.int64))
    assert np.array_equal(rewind_cons["frame_id"].to_numpy(), rewind_fr["frame_id"].to_numpy())
    assert np.array_equal(rewind_cons["TE"].to_numpy(), full_cons["TE"].to_numpy())
    assert np.array_equal(ak.to_numpy(ak.from_arrow(rewind_pl["rh"])), ak.to_numpy(ak.from_arrow(full_pl["rh"])))
    assert np.array_equal(ak.to_numpy(ak.from_arrow(rewind_tp["rh"])), ak.to_numpy(ak.from_arrow(full_tp["rh"])))


def _convert_to_format_v2(data_dir: Path) -> None:
    """
    Rewrite a format-3 dataset into the format-2 layout of Swiftest v2026.12.2.

    Format 2 kept the conservation columns (without ``GMbodies``) at the end of ``frames.arrows`` and had no
    ``conservation.arrows`` or ``ledger.arrows``, nor the later ``dE_numerical`` and ``dE_modeled``. The frames keep
    ``cb_dLmag``, which a restart needs to continue bit-for-bit.
    """
    frames = _read_arrow_table(data_dir / "frames.arrows")
    cons = _read_arrow_table(data_dir / "conservation.arrows")
    assert np.array_equal(frames["frame_id"].to_numpy(), cons["frame_id"].to_numpy())
    v2_columns = ("KE_orbit", "KE_rot", "PE", "BE", "TE", "E_collisions", "E_untracked", "GMescape", "L_orbit", "L_rot",
                  "L_escape")  # fmt: skip
    for name in v2_columns:
        frames = frames.append_column(cons.schema.field(name), cons[name])
    with pa.OSFile(str(data_dir / "frames.arrows"), "wb") as sink, pa_ipc.new_stream(sink, frames.schema) as writer:
        writer.write_table(frames)
    (data_dir / "conservation.arrows").unlink()
    (data_dir / "ledger.arrows").unlink(missing_ok=True)
    (data_dir / "run_state.arrows").unlink(missing_ok=True)
    (data_dir / "param.resolved.in").unlink(missing_ok=True)
    meta_path = data_dir / "metadata.json"
    meta = json.loads(meta_path.read_text())
    meta["format_version"] = 2
    meta_path.write_text(json.dumps(meta, indent=2))


def _drop_columns(path: Path, names: tuple[str, ...]) -> None:
    """Rewrite an Arrow stream without the named columns."""
    table = _read_arrow_table(path)
    table = table.drop_columns([name for name in names if name in table.column_names])
    with pa.OSFile(str(path), "wb") as sink, pa_ipc.new_stream(sink, table.schema) as writer:
        writer.write_table(table)


def test_restart_keeps_the_layout_of_older_output(tmp_path: Path):
    """
    A restart from output written before cb_dLmag, dE_numerical and dE_modeled were saved keeps writing without them,
    so each stream keeps one schema and reads back.
    """
    _, part_dir = _run_to_format_v2(tmp_path, convert=False)
    data_dir = part_dir / "data.swiftest"
    _drop_columns(data_dir / "frames.arrows", ("cb_dLmag",))
    _drop_columns(data_dir / "conservation.arrows", ("dE_numerical", "dE_modeled"))
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")
    frames = _read_arrow_table(data_dir / "frames.arrows")
    cons = _read_arrow_table(data_dir / "conservation.arrows")
    assert "cb_dLmag" not in frames.column_names
    assert "dE_numerical" not in cons.column_names
    assert frames["time"].to_numpy()[-1] == pytest.approx(4.0)
    assert np.array_equal(cons["frame_id"].to_numpy(), frames["frame_id"].to_numpy())


def _run_to_format_v2(tmp_path: Path, convert: bool = True) -> tuple[Path, Path]:
    """
    Run a SyMBA simulation continuously to t = 4 in ``full/``, and to t = 2 in ``part/``, whose output is converted
    to format 2 (unless ``convert`` is false) and whose ``param.yaml`` is set to restart and continue to t = 4.
    """
    full_dir = tmp_path / "full"
    part_dir = tmp_path / "part"

    sim = swiftest.Simulation(
        simdir=full_dir,
        integrator="symba",
        t0=0.0,
        tstop=4.0,
        dt=0.05,
        istep_out=4,
        dump_cadence=4,
        compute_conservation_values=True,
    )
    sim.clean()
    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
    sim.add_body(name=["T1"], a=[1.35], e=[0.07], inc=[2.0], capom=[0.0], omega=[30.0], capm=[45.0])
    sim.save()
    shutil.copytree(full_dir, part_dir)

    _patch_param_file(full_dir / "param.yaml", {"OUT_TYPE": "ARROW", "OUT_FORM": "XV", "BIN_OUT": "data.swiftest"})
    with chdir(full_dir):
        driver("symba", "param.yaml", "QUIET")

    _patch_param_file(
        part_dir / "param.yaml",
        {"OUT_TYPE": "ARROW", "OUT_FORM": "XV", "BIN_OUT": "data.swiftest", "TSTOP": "2.0"},
    )
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")
    if convert:
        _convert_to_format_v2(part_dir / "data.swiftest")
    _patch_param_file(part_dir / "param.yaml", {"TSTOP": "4.0", "RESTART": True})
    return full_dir, part_dir


def test_fortran_arrow_restart_from_format_v2(tmp_path: Path):
    """
    A restart from format-2 output, which kept the conservation columns in frames.arrows, keeps writing them there so
    the stream has one schema, continues the run bit-for-bit, and is read back through ``sim.conservation``.
    """
    full_dir, part_dir = _run_to_format_v2(tmp_path)
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    data_dir = part_dir / "data.swiftest"
    assert not (data_dir / "conservation.arrows").exists()
    assert not (data_dir / "ledger.arrows").exists()

    full_fr = _read_arrow_table(full_dir / "data.swiftest" / "frames.arrows")
    full_cons = _read_arrow_table(full_dir / "data.swiftest" / "conservation.arrows")
    part_fr = _read_arrow_table(data_dir / "frames.arrows")
    assert "TE" in part_fr.column_names and "GMbodies" not in part_fr.column_names
    assert np.array_equal(part_fr["time"].to_numpy(), full_fr["time"].to_numpy())
    assert np.array_equal(part_fr["frame_id"].to_numpy(), np.arange(full_fr.num_rows, dtype=np.int64))
    assert np.array_equal(part_fr["TE"].to_numpy(), full_cons["TE"].to_numpy())
    assert np.array_equal(part_fr["E_untracked"].to_numpy(), full_cons["E_untracked"].to_numpy())
    assert np.array_equal(ak.to_numpy(ak.from_arrow(part_fr["L_orbit"])), ak.to_numpy(ak.from_arrow(full_cons["L_orbit"])))

    with swiftest.Simulation(simdir=part_dir, read_data=True, verbose=False) as part:
        assert np.array_equal(ak.to_numpy(part.conservation.TE), full_cons["TE"].to_numpy())
        assert part.ledger is None


def test_migrate_upgrade_format_v2(tmp_path: Path):
    """
    ``swiftest-migrate --upgrade`` moves the conservation columns of format-2 output into conservation.arrows and
    ledger.arrows, leaves the state intact, changes nothing on a second run, and the upgraded output restarts
    bit-for-bit.
    """
    from swiftest.migrate import main as migrate_main

    full_dir, part_dir = _run_to_format_v2(tmp_path)
    data_dir = part_dir / "data.swiftest"
    v2_frames = _read_arrow_table(data_dir / "frames.arrows")

    assert migrate_main(["--upgrade", "--dry-run", "-q", str(part_dir)]) == 0
    assert not (data_dir / "conservation.arrows").exists()
    assert migrate_main(["--upgrade", "-q", str(part_dir)]) == 0

    assert json.loads((data_dir / "metadata.json").read_text())["format_version"] == 3
    frames = _read_arrow_table(data_dir / "frames.arrows")
    cons = _read_arrow_table(data_dir / "conservation.arrows")
    assert _read_arrow_table(data_dir / "ledger.arrows").num_rows == 0
    assert "TE" not in frames.column_names
    for name in frames.column_names:
        assert frames[name].equals(v2_frames[name])
    assert np.array_equal(cons["frame_id"].to_numpy(), frames["frame_id"].to_numpy())
    for name in ("time", "TE", "PE", "E_untracked", "GMescape", "L_orbit", "L_escape"):
        assert cons[name].equals(v2_frames[name])
    # GMbodies, which format 2 did not record, is rebuilt from the saved state and matches what the full run recorded
    full_cons_v3 = _read_arrow_table(full_dir / "data.swiftest" / "conservation.arrows")
    np.testing.assert_allclose(
        cons["GMbodies"].to_numpy(), full_cons_v3["GMbodies"].to_numpy()[: cons.num_rows], rtol=1e-14, atol=0.0
    )

    mtimes = {name: (data_dir / name).stat().st_mtime_ns for name in ("frames.arrows", "conservation.arrows")}
    assert migrate_main(["--upgrade", "-q", str(part_dir)]) == 0
    for name, mtime in mtimes.items():
        assert (data_dir / name).stat().st_mtime_ns == mtime

    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")
    full_fr = _read_arrow_table(full_dir / "data.swiftest" / "frames.arrows")
    full_cons = _read_arrow_table(full_dir / "data.swiftest" / "conservation.arrows")
    part_fr = _read_arrow_table(data_dir / "frames.arrows")
    part_cons = _read_arrow_table(data_dir / "conservation.arrows")
    assert part_fr.equals(full_fr)
    assert np.array_equal(part_cons["frame_id"].to_numpy(), full_cons["frame_id"].to_numpy())
    for name in ("time", "TE", "E_untracked", "L_orbit"):
        assert part_cons[name].equals(full_cons[name])
    np.testing.assert_allclose(part_cons["GMbodies"].to_numpy(), full_cons["GMbodies"].to_numpy(), rtol=1e-14, atol=0.0)


def test_rebuild_gmbodies_only_when_the_mass_balance_holds(tmp_path: Path, capsys: pytest.CaptureFixture[str]):
    """
    ``rebuild_arrow_gmbodies`` leaves GMbodies unrecorded when the rebuilt mass balance drifts past the limit the
    Fortran mass check enforces, and fills only the unrecorded values once it holds.
    """
    from swiftest.migrate import rebuild_arrow_gmbodies, split_arrow_conservation

    _, part_dir = _run_to_format_v2(tmp_path)
    data_dir = part_dir / "data.swiftest"
    cons_path = data_dir / "conservation.arrows"
    split_arrow_conservation(data_dir, verbose=False)
    cons = _read_arrow_table(cons_path)
    assert np.all(np.isnan(cons["GMbodies"].to_numpy()))

    # An unbooked loss of mass in the last frame breaks the balance
    gmescape = cons["GMescape"].to_numpy().copy()
    gmescape[-1] -= 1e-6
    tampered = cons.set_column(cons.schema.get_field_index("GMescape"), "GMescape", pa.array(gmescape))
    with pa.OSFile(str(cons_path), "wb") as sink, pa_ipc.new_stream(sink, tampered.schema) as writer:
        writer.write_table(tampered)
    capsys.readouterr()
    assert rebuild_arrow_gmbodies(data_dir) == []
    assert "drifts by" in capsys.readouterr().out
    assert np.all(np.isnan(_read_arrow_table(cons_path)["GMbodies"].to_numpy()))

    # With the balance restored, the unrecorded values are filled and nothing else changes
    with pa.OSFile(str(cons_path), "wb") as sink, pa_ipc.new_stream(sink, cons.schema) as writer:
        writer.write_table(cons)
    assert rebuild_arrow_gmbodies(data_dir, dry_run=True, verbose=False) == [cons_path]
    assert np.all(np.isnan(_read_arrow_table(cons_path)["GMbodies"].to_numpy()))
    assert rebuild_arrow_gmbodies(data_dir, verbose=False) == [cons_path]
    rebuilt = _read_arrow_table(cons_path)
    gm = rebuilt["GMbodies"].to_numpy()
    assert np.all(np.isfinite(gm))
    for name in cons.column_names:
        if name != "GMbodies":
            assert rebuilt[name].equals(cons[name])

    # A recorded value that the rebuilt one does not match stops the rebuild
    gm_partial = np.full(cons.num_rows, np.nan)
    gm_partial[0] = gm[0] * (1.0 + 1e-6)
    partial = rebuilt.set_column(rebuilt.schema.get_field_index("GMbodies"), "GMbodies", pa.array(gm_partial))
    with pa.OSFile(str(cons_path), "wb") as sink, pa_ipc.new_stream(sink, partial.schema) as writer:
        writer.write_table(partial)
    assert rebuild_arrow_gmbodies(data_dir, verbose=False) == []  # disagrees with the recorded value


def test_restart_skips_ids_named_only_in_collision_records(tmp_path: Path):
    """
    A restart numbers new bodies past every id in collision_bodies.arrows, not only past the registered ones. Output
    migrated from NetCDF registers only bodies seen in an output frame, so a fragment made and lost between frames is
    named only in a collision record.
    """
    simdir = tmp_path / "ids"
    density = 3000.0 * swiftest.AU2M**3 / swiftest.MSun
    gu = swiftest.GMSun * swiftest.YR2S**2 / swiftest.AU2M**3
    gmass = [1e-7, 1e-9]
    radii = [((gm / gu) / (4.0 / 3.0 * np.pi * density)) ** (1.0 / 3.0) for gm in gmass]
    # Steps short enough that a frame falls before the collision, to restart from (TSTART = T0 would mean the last frame)
    tstop = 2.0e-4
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        tstop=tstop,
        dt=tstop / 20.0,
        istep_out=1,
        dump_cadence=1,
        collision_model="fraggle",
        nfrag_reduction=10.0,
        minimum_fragment_gmass=0.01 * gmass[1],
        gmtiny=0.50 * gmass[1],
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
    )
    sim.clean()
    sim.add_solar_system_body("Sun", verbose=False)
    sim.add_body(
        name=["Target", "Projectile"],
        rh=[[1.0, -5.0e-5, 0.0], [1.0, 5.0e-5, 0.0]],
        vh=[[0.0, 6.280005, 0.0], [0.0, 3.90, 0.0]],
        Gmass=gmass,
        radius=radii,
        rot=[[0.0, 0.0, 1.0e5], [0.0, 0.0, -5.0e5]],
        Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
        verbose=False,
    )
    sim.run(verbose=False)
    sim.close()

    data_dir = simdir / "data.swiftest"
    colls = _read_arrow_table(data_dir / "collisions.arrows")
    cbodies = _read_arrow_table(data_dir / "collision_bodies.arrows")
    assert colls.num_rows >= 1
    t_coll = colls["time"][0].as_py()
    n_rows = colls["n_before"][0].as_py() + colls["n_after"][0].as_py()
    assert colls["before_offset"][0].as_py() == 0

    def shift(table, name, by):
        field = table.schema.field(name)
        return table.set_column(table.schema.get_field_index(name), field, pc.add(table[name], by).cast(field.type))

    # Put a copy of the first collision at t = 0, naming ids from 1000 up that no frame or registry entry holds
    early_cb = cbodies.slice(0, n_rows)
    early_cb = early_cb.set_column(
        early_cb.schema.get_field_index("id"),
        early_cb.schema.field("id"),
        pa.array(np.arange(1000, 1000 + n_rows), type=pa.int32()),
    )
    early = colls.slice(0, 1).set_column(colls.schema.get_field_index("time"), colls.schema.field("time"), pa.array([0.0]))
    shifted = shift(shift(shift(colls, "collision_id", 1), "before_offset", n_rows), "after_offset", n_rows)
    shifted_cb = shift(cbodies, "collision_id", 1)
    for path, table in (
        (data_dir / "collisions.arrows", pa.concat_tables([early, shifted])),
        (data_dir / "collision_bodies.arrows", pa.concat_tables([early_cb, shifted_cb])),
    ):
        with pa.OSFile(str(path), "wb") as sink, pa_ipc.new_stream(sink, table.schema) as writer:
            writer.write_table(table)

    # Restart from the last dump before the collision; the collision happens again and makes new fragments
    times = _read_arrow_table(data_dir / "frames.arrows")["time"].to_numpy()
    assert np.any(times < t_coll)
    tstart = float(times[times < t_coll].max())
    _patch_param_file(simdir / "param.yaml", {"TSTART": repr(tstart), "TSTOP": repr(tstop), "RESTART": True})
    with chdir(simdir):
        driver("symba", "param.yaml", "QUIET")

    colls = _read_arrow_table(data_dir / "collisions.arrows")
    cbodies = _read_arrow_table(data_dir / "collision_bodies.arrows")
    assert colls.num_rows >= 2
    # Ids 1 and 2 are the target and projectile; every other id in the collision after the restart is new
    new_ids = [i for i in cbodies.slice(n_rows)["id"].to_pylist() if i > 2]
    assert new_ids, "the collision after the restart made no new bodies"
    assert min(new_ids) >= 1000 + n_rows
    ids = _read_arrow_table(data_dir / "bodies.arrows")["id"].to_numpy()
    assert len(np.unique(ids)) == len(ids)


@pytest.mark.parametrize("regime", ["disruption_headon", "supercatastrophic_headon", "hitandrun_disrupt"])
def test_fortran_arrow_fraggle_collisions_genealogy_and_encounters(tmp_path: Path, regime: str):
    """
    Verify D6 (persistent survivor IDs, parent_id, origin_collision_id, discard_collision_id)
    and D7 (closest_encounters.arrows + encounter_frames/pl/tp_states.arrows) in SyMBA + Fraggle.
    """
    simdir = tmp_path / regime
    density = 3000.0 * swiftest.AU2M**3 / swiftest.MSun
    gu = swiftest.GMSun * swiftest.YR2S**2 / swiftest.AU2M**3

    cfg = {
        "disruption_headon": {
            "rh": [[1.0, -5.0e-5, 0.0], [1.0, 5.0e-5, 0.0]],
            "vh": [[0.0, 6.280005, 0.0], [0.0, 3.90, 0.0]],
            "rot": [[0.0, 0.0, 1.0e5], [0.0, 0.0, -5.0e5]],
            "Gmass": [1e-7, 1e-9],
            "radius": None,
            "tstop": 2.0e-3,
            "min_frag_gm": 5e-11,
        },
        "supercatastrophic_headon": {
            "rh": [[1.0, -5.0e-5, 0.0], [1.0, 5.0e-5, 0.0]],
            "vh": [[0.0, 6.28, 0.0], [0.0, 4.28, 0.0]],
            "rot": [[0.0, 0.0, 1.0e5], [0.0, 0.0, -5.0e5]],
            "Gmass": [1e-7, 1e-8],
            "radius": None,
            "tstop": 2.0e-3,
            "min_frag_gm": 2e-10,
        },
        "hitandrun_disrupt": {
            "rh": [[1.0, -4.2e-5, 0.0], [1.0, 4.2e-5, 0.0]],
            "vh": [[0.0, 6.28, 0.0], [-1.45, -6.28, 0.0]],
            "rot": [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0e5]],
            "Gmass": [1e-7, 7e-10],
            "radius": [7e-6, 3.25e-6],
            "tstop": 2.0e-4,
            "min_frag_gm": 1e-11,
        },
    }[regime]

    radii = cfg["radius"] or [((gm / gu) / (4.0 / 3.0 * np.pi * density)) ** (1.0 / 3.0) for gm in cfg["Gmass"]]
    dt = cfg["tstop"] / 4.0

    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        t0=0.0,
        tstop=cfg["tstop"],
        dt=dt,
        istep_out=1,
        dump_cadence=1,
        collision_model="fraggle",
        nfrag_reduction=10.0,
        minimum_fragment_gmass=0.01 * cfg["Gmass"][1],
        gmtiny=0.50 * cfg["Gmass"][1],
        encounter_save="BOTH",
        rotation=True,
        compute_conservation_values=True,
    )
    sim.clean()
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=["Target", "Projectile"],
        rh=cfg["rh"],
        vh=cfg["vh"],
        Gmass=cfg["Gmass"],
        radius=radii,
        rot=cfg["rot"],
        Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
    )
    sim.save()

    _patch_param_file(
        simdir / "param.yaml",
        {"OUT_TYPE": "ARROW", "OUT_FORM": "XV", "BIN_OUT": "data.swiftest"},
    )
    with chdir(simdir):
        driver("symba", "param.yaml", "QUIET")

    ds_dir = simdir / "data.swiftest"
    frames_tbl = _read_arrow_table(ds_dir / "frames.arrows")
    pl_tbl = _read_arrow_table(ds_dir / "pl_states.arrows")
    assert frames_tbl.num_rows >= 1
    assert pl_tbl.num_rows >= 1
    bodies_tbl = _read_arrow_table(ds_dir / "bodies.arrows")
    coll_tbl = _read_arrow_table(ds_dir / "collisions.arrows")
    cbody_tbl = _read_arrow_table(ds_dir / "collision_bodies.arrows")
    closest_tbl = _read_arrow_table(ds_dir / "closest_encounters.arrows")
    ef_tbl = _read_arrow_table(ds_dir / "encounter_frames.arrows")
    epl_tbl = _read_arrow_table(ds_dir / "encounter_pl_states.arrows")

    # Collisions & ragged collision_bodies CSR invariants
    assert coll_tbl.num_rows >= 1
    assert cbody_tbl.num_rows > 0
    for row_i in range(coll_tbl.num_rows):
        b_off = coll_tbl["before_offset"][row_i].as_py()
        n_b = coll_tbl["n_before"][row_i].as_py()
        a_off = coll_tbl["after_offset"][row_i].as_py()
        n_a = coll_tbl["n_after"][row_i].as_py()
        assert a_off == b_off + n_b
        assert n_b >= 1 and n_a >= 1
        assert a_off + n_a <= cbody_tbl.num_rows

    # Bodies genealogy registry invariants (D6)
    bodies_by_id = {bodies_tbl["id"][i].as_py(): i for i in range(bodies_tbl.num_rows)}
    assert 0 in bodies_by_id and 1 in bodies_by_id and 2 in bodies_by_id
    assert bodies_tbl["name"][bodies_by_id[1]].as_py() == "Target"
    assert bodies_tbl["name"][bodies_by_id[2]].as_py() == "Projectile"

    new_ids = [bid for bid in bodies_by_id if bid >= 3]
    assert len(new_ids) >= 3  # Fragments are no lighter than the minimum fragment mass, which limits how many there are
    for bid in new_ids:
        idx = bodies_by_id[bid]
        orig_cid = bodies_tbl["origin_collision_id"][idx].as_py()
        parent_id = bodies_tbl["parent_id"][idx].as_py()
        assert orig_cid >= 1
        assert parent_id in bodies_by_id and parent_id != bid
        if orig_cid == 1:
            assert parent_id in (1, 2)

    if regime == "hitandrun_disrupt":
        # D6: BOTH Target (id=1) AND Projectile/runner largest remnant (id=2) retain their original IDs
        # in the primary Hit-and-Run collision output!
        a0_off = coll_tbl["after_offset"][0].as_py()
        n0_aft = coll_tbl["n_after"][0].as_py()
        after0_ids = set(cbody_tbl["id"][a0_off : a0_off + n0_aft].to_pylist())
        assert 1 in after0_ids
        assert 2 in after0_ids
        # Fragments spawned from the disrupted runner carry parent_id == 2
        runner_children = [bid for bid in new_ids if bodies_tbl["parent_id"][bodies_by_id[bid]].as_py() == 2]
        assert len(runner_children) >= 3
    else:
        # Target survives (id=1) and Projectile (id=2) records discard_collision_id > 0
        p2_idx = bodies_by_id[2]
        assert bodies_tbl["discard_collision_id"][p2_idx].as_py() >= 1
        assert bodies_tbl["discard_body_id"][p2_idx].as_py() == 1

    # D7: Encounter split invariants
    assert ef_tbl.num_rows >= 1
    assert epl_tbl.num_rows == int(np.sum(ef_tbl["npl"].to_numpy()))
    if closest_tbl.num_rows > 0:
        r1 = ak.to_numpy(ak.from_arrow(closest_tbl["r1"]))
        r2 = ak.to_numpy(ak.from_arrow(closest_tbl["r2"]))
        dmin = closest_tbl["d_min"].to_numpy()
        np.testing.assert_allclose(dmin, np.linalg.norm(r2 - r1, axis=1), rtol=1e-12, atol=1e-15)


def test_fortran_arrow_ringmoons_and_restart(tmp_path: Path):
    """Verify D9 Ringmoons ring_states.arrows (FixedSizeList[nbins]) + seed_states.arrows + Arrow RESTART."""
    full_dir = tmp_path / "rm_full"
    part_dir = tmp_path / "rm_part"

    # Offline Mars physical parameters (no JPL/Horizons network query required)
    m_cb = 6.4171e23
    r_cb = 3.3895e6

    sim = swiftest.Simulation(
        simdir=full_dir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": False}},
        MU2KG=m_cb,
        DU2M=r_cb,
        TU="yr",
        tstop=400.0,
        dt=20.0,
        istep_out=5,
        dump_cadence=2,
        yarkovsky_schach=True,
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
    )
    _add_lamp(sim)  # the light the ring's Yarkovsky-Schach torque is eclipsed from

    r_p = 0.25 * sim.M2DU
    rho_p = 1500.0 * sim.KG2MU / sim.M2DU**3
    thermal_inertia_scaled = 1500.0 * (sim.TU2S**2.5) / sim.MU2KG

    sim.ringmoons.set_parameter(
        nbins=64,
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
        }
    )
    sim.save()
    shutil.copytree(full_dir, part_dir)

    # Full Arrow Ringmoons run (t = 0..400)
    _patch_param_file(
        full_dir / "param.yaml",
        {"OUT_TYPE": "ARROW", "OUT_FORM": "XV", "BIN_OUT": "data.swiftest", "RINGMOONS_CONVERSIONS": False},
    )
    with chdir(full_dir):
        driver("symba", "param.yaml", "QUIET")

    # Split Arrow Ringmoons run (t = 0..200 -> Arrow RESTART to t = 400)
    _patch_param_file(
        part_dir / "param.yaml",
        {
            "OUT_TYPE": "ARROW",
            "OUT_FORM": "XV",
            "BIN_OUT": "data.swiftest",
            "TSTOP": "200.0",
            "RINGMOONS_CONVERSIONS": False,
        },
    )
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    _patch_param_file(part_dir / "param.yaml", {"TSTOP": "400.0", "RESTART": True})
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    full_ring = _read_arrow_table(full_dir / "data.swiftest" / "ring_states.arrows")
    part_ring = _read_arrow_table(part_dir / "data.swiftest" / "ring_states.arrows")
    assert full_ring.num_rows == 5  # t = 0, 100, 200, 300, 400
    assert part_ring.num_rows == full_ring.num_rows
    assert np.array_equal(part_ring["time"].to_numpy(), full_ring["time"].to_numpy())

    sig_full = ak.to_numpy(ak.from_arrow(full_ring["sigma"]))
    sig_part = ak.to_numpy(ak.from_arrow(part_ring["sigma"]))
    assert sig_full.shape == (5, 64)
    np.testing.assert_allclose(sig_part, sig_full, rtol=1e-12, atol=1e-18)
