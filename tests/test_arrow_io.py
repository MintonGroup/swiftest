"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
"""

import gc
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
pa_ipc = pytest.importorskip("pyarrow.ipc")
ak = pytest.importorskip("awkward")
vector = pytest.importorskip("vector")

from swiftest.core import _arrow_io_selftest  # noqa: E402


def _to_vec3(regular_xyz: ak.Array) -> ak.Array:
    """Wrap a zero-copy FixedSizeList[3] Awkward RegularArray as a Scikit-HEP Vector3D array."""
    vector.register_awkward()
    return ak.zip(
        {"x": regular_xyz[..., 0], "y": regular_xyz[..., 1], "z": regular_xyz[..., 2]},
        with_name="Vector3D",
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
