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

import argparse
import json
import os
import re
import shutil
import sys
from contextlib import ExitStack, nullcontext
from dataclasses import dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, Literal

import numpy as np

from . import _log, constants, io
from ._fsutil import atomic_write_text, replace_dir
from .arrow_data import (
    HAS_ARROW_STACK,
    SwiftestArrowStore,
    _pa_fixed_list_array,
    _require_arrow_stack,
    _write_arrow_stream,
    is_arrow_dataset_dir,
    is_arrow_type,
    write_arrow_init_cond,
)

if HAS_ARROW_STACK:
    import awkward as ak
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.ipc as pa_ipc

# Orbital element variables a legacy NetCDF dataset must hold for elements to be migrated. Legacy files store the
# eccentric anomaly of elliptic orbits and the hyperbolic anomaly of hyperbolic ones, in degrees, in one ``cape``
# variable; the Arrow layout splits them into ``cape`` (degrees) and a dimensionless ``capf``.
_NC_EL_COLS = ("a", "e", "inc", "capom", "omega", "capm", "varpi", "lam", "f", "cape")
_EL_COLS = (*_NC_EL_COLS, "capf")
_ANOMALY_STATE_FILES = ("pl_states.arrows", "tp_states.arrows")
# Columns of conservation.arrows after frame_id and time, in file order. Format version 2 kept all but GMbodies at the
# end of frames.arrows.
_CONSERVATION_SCALARS = ("KE_orbit", "KE_rot", "PE", "BE", "TE", "E_collisions", "E_untracked", "GMescape", "GMbodies")
_CONSERVATION_VECTORS = ("L_orbit", "L_rot", "L_escape")
# The Arrow dataset layout written by this version, recorded as "format_version" in metadata.json. Version 3 moved
# the conservation values out of frames.arrows into conservation.arrows and ledger.arrows.
ARROW_FORMAT_VERSION = 3
# Largest relative change of the bodies' mass balance (GMbodies + GMescape - ledger GM) that a rebuilt GMbodies may
# show over the recorded frames. It matches MASS_ERROR_TOLERANCE in swiftest_io_conservation_report, which halts a run
# whose balance drifts further than this.
GMBODIES_REBUILD_TOLERANCE = 1e-8
_NF90_FILL_INT_THRESHOLD = -2147483640  # NetCDF-C NF90_FILL_INT == -2147483647
_SKIP_WALK_DIRS = {".git", "__pycache__", "data.swiftest", "init_cond.swiftest", ".venv", "node_modules"}


def split_anomalies(e: np.ndarray, cape: np.ndarray, capf: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """
    Split a combined eccentric/hyperbolic anomaly column into separate ``cape`` and ``capf`` columns.

    Legacy outputs store the eccentric anomaly E of elliptic orbits and the hyperbolic anomaly F of hyperbolic
    orbits in one ``cape`` column, both in degrees. F is not an angle (r = a (e cosh F - 1)), so it is converted
    back to its dimensionless value.

    Parameters
    ----------
    e : np.ndarray
        Eccentricity.
    cape : np.ndarray
        The combined anomaly column (degrees).
    capf : np.ndarray, optional
        A legacy ``capf`` column (degrees) to take the hyperbolic anomaly from instead of ``cape``.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        ``cape`` in degrees, NaN where ``e >= 1``, and the dimensionless ``capf``, NaN where ``e <= 1``.
    """
    e = np.asarray(e, dtype=np.float64)
    cape = np.asarray(cape, dtype=np.float64)
    hyperbolic = cape if capf is None else np.asarray(capf, dtype=np.float64)
    with np.errstate(invalid="ignore"):
        cape_out = np.where(e < 1.0, cape, np.nan)
        capf_out = np.where(e > 1.0, np.deg2rad(hyperbolic), np.nan)
    return cape_out, capf_out


def _combined_anomaly_files(dataset_dir: Path) -> list[Path]:
    """Return the state streams of an Arrow dataset that hold a combined ``cape`` column and no ``capf`` column."""
    candidates = [dataset_dir / name for name in _ANOMALY_STATE_FILES]
    candidates.extend(sorted(dataset_dir.glob("tp_states.part_*.arrows")))
    found = []
    for path in candidates:
        if not path.is_file():
            continue
        with pa.OSFile(str(path), "rb") as src:
            names = pa_ipc.open_stream(src).schema.names
        if "cape" in names and "e" in names and "capf" not in names:
            found.append(path)
    return found


def split_arrow_anomalies(dataset_dir: os.PathLike | str, *, dry_run: bool = False, verbose: bool = True) -> list[Path]:
    """
    Split the combined ``cape`` column of an existing Arrow dataset into separate ``cape`` and ``capf`` columns.

    Arrow datasets written before the hyperbolic anomaly got its own column stored it, in degrees, in ``cape`` for
    hyperbolic orbits. Each ``pl_states``/``tp_states`` stream that has a ``cape`` column and no ``capf`` column is
    rewritten, one record batch at a time, with ``cape`` NaN where ``e >= 1`` and a new dimensionless ``capf``
    column, NaN where ``e <= 1``, just after it (see :func:`split_anomalies`). Each file is replaced atomically.
    Streams that already have ``capf`` are left alone, so running this twice is harmless.

    Parameters
    ----------
    dataset_dir : os.PathLike or str
        A Swiftest Arrow dataset directory, such as ``data.swiftest`` or ``init_cond.swiftest``.
    dry_run : bool, default False
        Report the files that would be rewritten without changing them.
    verbose : bool, default True
        Print each file as it is rewritten.

    Returns
    -------
    list[Path]
        The files that were rewritten (or, with ``dry_run``, would be).
    """
    _require_arrow_stack()
    ddir = Path(dataset_dir)
    if not is_arrow_dataset_dir(ddir):
        raise ValueError(f"{ddir} is not a Swiftest Arrow dataset directory")
    files = _combined_anomaly_files(ddir)
    for path in files:
        _log.info(f"{'Would split' if dry_run else 'Splitting'} cape/capf in {path}", verbose)
        if dry_run:
            continue
        tmp = path.with_name(path.name + ".splitting")
        try:
            with pa.OSFile(str(path), "rb") as src:
                reader = pa_ipc.open_stream(src)
                schema = reader.schema
                icape = schema.get_field_index("cape")
                ftype = schema.field("cape").type
                np_ftype = ftype.to_pandas_dtype()
                new_schema = schema.insert(icape + 1, pa.field("capf", ftype))
                with pa.OSFile(str(tmp), "wb") as sink, pa_ipc.new_stream(sink, new_schema) as writer:
                    for batch in reader:
                        cape, capf = split_anomalies(
                            batch.column("e").to_numpy(zero_copy_only=False),
                            batch.column("cape").to_numpy(zero_copy_only=False),
                        )
                        cols = list(batch.columns)
                        cols[icape] = pa.array(cape.astype(np_ftype), type=ftype)
                        cols.insert(icape + 1, pa.array(capf.astype(np_ftype), type=ftype))
                        writer.write_batch(pa.RecordBatch.from_arrays(cols, schema=new_schema))
            tmp.replace(path)
        finally:
            if tmp.exists():
                tmp.unlink()
    return files


def split_arrow_conservation(dataset_dir: os.PathLike | str, *, dry_run: bool = False, verbose: bool = True) -> list[Path]:
    """
    Move the conservation columns of a format-2 Arrow dataset out of ``frames.arrows``.

    Format 2 (Swiftest v2026.12.2 and earlier) kept the energy, angular momentum and escaped-mass columns at the end
    of ``frames.arrows``. Format 3 keeps ``frames.arrows`` for state only, puts those columns in
    ``conservation.arrows`` (one row per frame, keyed by ``frame_id``) and the per-process ledger in
    ``ledger.arrows``. This rewrites ``frames.arrows`` without the columns, one record batch at a time, and writes
    them to ``conservation.arrows``. ``GMbodies``, which format 2 did not record, is NaN, so a restart starts its
    mass balance from the restart time. ``ledger.arrows`` is written empty, since format 2 had no ledger.

    The new files are written beside the old ones and moved into place, ``frames.arrows`` last, so an interrupted
    run leaves a dataset that this function converts again. A dataset whose ``frames.arrows`` has no conservation
    columns is left alone, so running this twice is harmless.

    Parameters
    ----------
    dataset_dir : os.PathLike or str
        A Swiftest Arrow dataset directory, such as ``data.swiftest``.
    dry_run : bool, default False
        Report the files that would be written without changing them.
    verbose : bool, default True
        Print each dataset as it is converted.

    Returns
    -------
    list[Path]
        The files that were written (or, with ``dry_run``, would be).
    """
    _require_arrow_stack()
    ddir = Path(dataset_dir)
    if not is_arrow_dataset_dir(ddir):
        raise ValueError(f"{ddir} is not a Swiftest Arrow dataset directory")
    frames_path = ddir / "frames.arrows"
    if not frames_path.is_file():
        return []
    with pa.OSFile(str(frames_path), "rb") as src:
        schema = pa_ipc.open_stream(src).schema
    cons_names = (*_CONSERVATION_SCALARS, *_CONSERVATION_VECTORS)
    moved = [name for name in schema.names if name in cons_names]
    if not moved:
        return []
    cons_path = ddir / "conservation.arrows"
    ledger_path = ddir / "ledger.arrows"
    written = [frames_path, cons_path, ledger_path]
    verb = "Would move" if dry_run else "Moving"
    _log.info(f"{verb} conservation columns from {frames_path} to {cons_path.name} and {ledger_path.name}", verbose)
    if dry_run:
        return written

    ftype = schema.field("time").type
    np_ftype = ftype.to_pandas_dtype()
    v3_type = next((schema.field(n).type for n in _CONSERVATION_VECTORS if n in schema.names), pa.list_(ftype, 3))
    cons_schema = _conservation_schema(ftype, v3_type)
    keep = [i for i, name in enumerate(schema.names) if name not in moved]
    frames_schema = pa.schema([schema.field(i) for i in keep], metadata=schema.metadata)
    tmp = {path: path.with_name(path.name + ".upgrading") for path in written}
    try:
        with (
            pa.OSFile(str(frames_path), "rb") as src,
            pa.OSFile(str(tmp[frames_path]), "wb") as frames_sink,
            pa_ipc.new_stream(frames_sink, frames_schema) as frames_writer,
            pa.OSFile(str(tmp[cons_path]), "wb") as cons_sink,
            pa_ipc.new_stream(cons_sink, cons_schema) as cons_writer,
        ):
            next_frame_id = 0
            for batch in pa_ipc.open_stream(src):
                nrows = batch.num_rows
                frames_writer.write_batch(pa.RecordBatch.from_arrays([batch.column(i) for i in keep], schema=frames_schema))
                if "frame_id" in schema.names:
                    frame_id = batch.column("frame_id").cast(pa.int64())
                else:
                    frame_id = pa.array(np.arange(next_frame_id, next_frame_id + nrows, dtype=np.int64))
                next_frame_id += nrows
                cols: list[Any] = [frame_id, batch.column("time")]
                for name in cons_names:
                    target = cons_schema.field(name).type
                    if name in moved:
                        cols.append(batch.column(name).cast(target))
                    elif name in _CONSERVATION_VECTORS:
                        cols.append(_pa_fixed_list_array(np.full((nrows, 3), np.nan, dtype=np_ftype), ftype).cast(target))
                    else:
                        cols.append(pa.array(np.full(nrows, np.nan, dtype=np_ftype), type=target))
                cons_writer.write_batch(pa.RecordBatch.from_arrays(cols, schema=cons_schema))
        _write_arrow_stream(tmp[ledger_path], _ledger_schema(ftype, v3_type).empty_table())
        for path in (cons_path, ledger_path, frames_path):
            tmp[path].replace(path)
    finally:
        for path in tmp.values():
            if path.exists():
                path.unlink()
    return written


def _read_mapped_stream(path: Path, columns: list[str] | None = None) -> Any:
    """Read an Arrow IPC stream through a memory map, keeping only ``columns``; the data are not copied."""
    table = pa_ipc.open_stream(pa.memory_map(str(path), "r")).read_all()
    return table.select(columns) if columns is not None else table


def _rebuilt_gmbodies(ddir: Path, bookkeeping: Any) -> tuple[np.ndarray | None, str]:
    """
    Compute ``GMbodies`` for each frame of an Arrow dataset and decide whether it is safe to record.

    ``GMbodies`` is the mass the Fortran mass check follows: the mass the central body has gained (``cb_dGM``) plus
    the mass of the active massive bodies. ``bookkeeping`` is a table with ``frame_id``, ``GMescape`` and, if
    recorded, ``GMbodies``, one row per frame. The rebuilt values are safe when the balance ``GMbodies + GMescape -
    ledger GM`` stays within :data:`GMBODIES_REBUILD_TOLERANCE` of its first-frame value in every frame, and they
    match every ``GMbodies`` already recorded to the same tolerance.

    Returns
    -------
    values : numpy.ndarray or None
        The rebuilt ``GMbodies``, in the row order of ``bookkeeping``, or None when they must not be recorded.
    reason : str
        Why they must not be recorded, or a summary of the balance check when they may.
    """
    for name in ("ring_states.arrows", "seed_states.arrows"):
        path = ddir / name
        if path.is_file() and _read_mapped_stream(path, ["frame_id"]).num_rows > 0:
            return None, f"it has a Ringmoons ring ({name}), whose mass the frames do not hold"
    frames_path = ddir / "frames.arrows"
    pl_path = ddir / "pl_states.arrows"
    frames = _read_mapped_stream(frames_path)
    missing = [name for name in ("frame_id", "npl", "pl_offset", "cb_dGM") if name not in frames.column_names]
    if missing:
        return None, f"frames.arrows has no {', '.join(missing)} column"
    nframes = frames.num_rows
    if nframes == 0:
        return None, "it has no frames"
    gmescape = np.asarray(bookkeeping["GMescape"].to_numpy(zero_copy_only=False), dtype=np.float64)
    if np.isnan(gmescape).any():
        return None, "GMescape was not recorded in every frame"

    frame_id = frames["frame_id"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
    npl = frames["npl"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
    pl_offset = frames["pl_offset"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
    gm = frames["cb_dGM"].to_numpy(zero_copy_only=False).astype(np.float64)
    if npl.any():
        if not pl_path.is_file():
            return None, "pl_states.arrows is missing"
        pl_gmass = _read_mapped_stream(pl_path, ["Gmass"])["Gmass"]
        if (pl_offset + npl).max() > len(pl_gmass):
            return None, "pl_states.arrows holds fewer rows than frames.arrows points to"
        # Each frame is summed on its own, so the result does not lose precision to a running total over the run
        for k in np.flatnonzero(npl):
            gm[k] += float(pc.sum(pl_gmass.slice(int(pl_offset[k]), int(npl[k]))).as_py())

    row_of = {int(fid): k for k, fid in enumerate(frame_id)}
    book_ids = bookkeeping["frame_id"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
    if len(book_ids) != nframes or any(int(fid) not in row_of for fid in book_ids):
        return None, "its conservation rows do not match its frames one for one"
    values = gm[[row_of[int(fid)] for fid in book_ids]]

    ledger_gm = np.zeros(len(book_ids))
    ledger_path = ddir / "ledger.arrows"
    if ledger_path.is_file():
        ledger = _read_mapped_stream(ledger_path)
        if ledger.num_rows > 0:
            # Each ledger row holds one process's cumulative change up to its frame, so a frame's total is the sum
            # of its rows; a frame with no rows at all would leave the balance unknown
            slot = {int(fid): k for k, fid in enumerate(book_ids)}
            seen = np.zeros(len(book_ids), dtype=bool)
            for fid, dgm in zip(
                ledger["frame_id"].to_numpy(zero_copy_only=False),
                ledger["GM"].to_numpy(zero_copy_only=False),
                strict=True,
            ):
                k = slot.get(int(fid))
                if k is not None:
                    ledger_gm[k] += float(dgm)
                    seen[k] = True
            if not seen.all():
                return None, "ledger.arrows has no entries for some frames"

    balance = values + gmescape - ledger_gm
    if not np.isfinite(balance).all() or balance[0] <= 0.0:
        return None, "the rebuilt mass balance is not finite and positive"
    drift = np.abs(balance - balance[0]) / balance[0]
    worst = int(np.argmax(drift))
    times = bookkeeping["time"].to_numpy(zero_copy_only=False)
    if drift[worst] > GMBODIES_REBUILD_TOLERANCE:
        return None, (
            f"the rebuilt mass balance drifts by {drift[worst]:.3e} at t = {times[worst]:.6e}, more than the "
            f"{GMBODIES_REBUILD_TOLERANCE:.0e} a run allows, so some mass change was not recorded"
        )
    if "GMbodies" in bookkeeping.column_names:
        recorded = np.asarray(bookkeeping["GMbodies"].to_numpy(zero_copy_only=False), dtype=np.float64)
        known = ~np.isnan(recorded)
        if known.any():
            mismatch = np.abs(values[known] - recorded[known]) / np.abs(recorded[known])
            if mismatch.max() > GMBODIES_REBUILD_TOLERANCE:
                return None, f"the rebuilt values differ from the recorded GMbodies by up to {mismatch.max():.3e}"
    return values, f"largest drift of the mass balance {drift[worst]:.3e}, at t = {times[worst]:.6e}"


def rebuild_arrow_gmbodies(dataset_dir: os.PathLike | str, *, dry_run: bool = False, verbose: bool = True) -> list[Path]:
    """
    Fill in the ``GMbodies`` values that an Arrow dataset did not record, when they can be rebuilt safely.

    Output migrated from NetCDF, or upgraded from Arrow format 2, has no ``GMbodies`` (it is NaN in
    ``conservation.arrows``), so a restart from it starts the Fortran mass check over at the restart time. This
    rebuilds ``GMbodies`` in each frame from the saved state, as the Fortran code computes it: the mass the central
    body has gained (``cb_dGM``) plus the mass of the active massive bodies. The values are written only if the
    balance ``GMbodies + GMescape - ledger GM`` stays within :data:`GMBODIES_REBUILD_TOLERANCE` (the limit the
    Fortran mass check enforces) over every frame, and they agree with any ``GMbodies`` already recorded. A restart
    then checks the mass balance against the start of the run. Otherwise the dataset is left as it is, and the reason
    is printed.

    Only NaN entries are filled; ``conservation.arrows`` is rewritten beside the old file and moved into place.
    Datasets with a Ringmoons ring or seeds are left alone, since the frames do not hold the ring's mass.

    Parameters
    ----------
    dataset_dir : os.PathLike or str
        A Swiftest Arrow dataset directory in format version 3, such as ``data.swiftest``.
    dry_run : bool, default False
        Run the check and report what would be written, without changing anything.
    verbose : bool, default True
        Print what was done, or why nothing was.

    Returns
    -------
    list[Path]
        ``conservation.arrows`` if it was rewritten (or, with ``dry_run``, would be); otherwise an empty list.
    """
    _require_arrow_stack()
    ddir = Path(dataset_dir)
    cons_path = ddir / "conservation.arrows"
    if not cons_path.is_file() or not (ddir / "frames.arrows").is_file():
        return []
    # Read into memory rather than through a memory map, so nothing holds the file open when it is replaced
    with pa.OSFile(str(cons_path), "rb") as src:
        cons = pa_ipc.open_stream(src).read_all()
    if "GMbodies" not in cons.column_names:
        return []
    recorded = np.asarray(cons["GMbodies"].to_numpy(zero_copy_only=False), dtype=np.float64)
    missing = np.isnan(recorded)
    if not missing.any():
        return []
    values, reason = _rebuilt_gmbodies(ddir, cons)
    if values is None:
        _log.info(f"Leaving GMbodies unrecorded in {cons_path}: {reason}", verbose)
        return []
    verb = "Would fill" if dry_run else "Filling"
    _log.info(f"{verb} {int(missing.sum())} unrecorded GMbodies value(s) in {cons_path} ({reason})", verbose)
    if dry_run:
        return [cons_path]

    filled = np.where(missing, values, recorded)
    gm_field = cons.schema.field("GMbodies")
    table = cons.set_column(
        cons.schema.get_field_index("GMbodies"),
        gm_field,
        pa.array(filled.astype(gm_field.type.to_pandas_dtype()), type=gm_field.type),
    )
    tmp = cons_path.with_name(cons_path.name + ".upgrading")
    try:
        _write_arrow_stream(tmp, table)
        tmp.replace(cons_path)
    finally:
        if tmp.exists():
            tmp.unlink()
    return [cons_path]


def _upgrade_step_grid(ddir: Path, meta: dict[str, Any], dry_run: bool, verbose: bool) -> list[Path]:
    """Extend legacy fixed-step restart records, preserving record batches and RNG states."""
    path = ddir / "run_state.arrows"
    if not path.is_file():
        return []
    with pa.OSFile(str(path), "rb") as src:
        schema = pa_ipc.open_stream(src).schema
    if {"dt", "tgrid"}.issubset(schema.names):
        return []
    if schema.names != ["frame_id", "time", "firstkick", "firstenergy", "rng_state"]:
        raise ValueError(f"Unrecognized restart schema in {path}")
    dt, t0 = float(meta["dt"]), float(meta["t0"])
    if not np.isfinite([dt, t0]).all() or dt == 0:
        raise ValueError(f"Invalid original step or epoch in {ddir / 'metadata.json'}")
    extended = schema.append(pa.field("dt", pa.float64(), nullable=False)).append(pa.field("tgrid", pa.float64(), nullable=False))
    # Old versions recorded only the original step. Refuse a file whose times contradict that grid.
    with (nullcontext(None) if dry_run else TemporaryDirectory(dir=ddir)) as tmp:
        staged = Path(tmp) / path.name if tmp is not None else None
        with pa.OSFile(str(path), "rb") as src, ExitStack() as stack:
            if staged is not None:
                sink = stack.enter_context(pa.OSFile(str(staged), "wb"))
                writer = stack.enter_context(pa_ipc.new_stream(sink, extended))
            for batch in pa_ipc.open_stream(src):
                times = batch.column("time").to_numpy()
                on_grid = t0 + np.rint((times - t0) / dt) * dt
                tol = 16 * np.finfo(float).eps * np.maximum(abs(times), abs(t0)) + 1e-9 * abs(dt)
                if not np.isfinite(times).all() or np.any(abs(times - on_grid) > tol):
                    raise ValueError(f"Saved times in {path} disagree with the original dt and t0. Cannot infer the step grid.")
                if staged is not None:
                    columns = [*batch.columns, pa.array(np.full(len(batch), dt)), pa.array(np.full(len(batch), t0))]
                    writer.write_batch(pa.RecordBatch.from_arrays(columns, schema=extended))
        if staged is not None:
            staged.replace(path)
    verb = "Would add" if dry_run else "Added"
    _log.info(f"{verb} the original step grid to {path}", verbose)
    return [path]


def upgrade_arrow_dataset(dataset_dir: os.PathLike | str, *, dry_run: bool = False, verbose: bool = True) -> list[Path]:
    """
    Bring an existing Arrow dataset written by an earlier Swiftest version up to the current layout.

    Runs :func:`split_arrow_anomalies` and :func:`split_arrow_conservation`, sets ``format_version`` in
    ``metadata.json`` to :data:`ARROW_FORMAT_VERSION`, and then runs :func:`rebuild_arrow_gmbodies` to fill in the
    ``GMbodies`` values that earlier versions did not record, if that is safe. Each step skips what is already
    current. For older fixed-step output it also records the original step and epoch in each restart frame.

    Parameters
    ----------
    dataset_dir : os.PathLike or str
        A Swiftest Arrow dataset directory, such as ``data.swiftest`` or ``init_cond.swiftest``.
    dry_run : bool, default False
        Report the files that would be rewritten without changing them.
    verbose : bool, default True
        Print each change as it is made.

    Returns
    -------
    list[Path]
        The files that were rewritten (or, with ``dry_run``, would be).
    """
    ddir = Path(dataset_dir)
    changed = split_arrow_anomalies(ddir, dry_run=dry_run, verbose=verbose)
    changed += split_arrow_conservation(ddir, dry_run=dry_run, verbose=verbose)
    meta_path = ddir / "metadata.json"
    if meta_path.is_file():
        meta = json.loads(meta_path.read_text())
        changed += _upgrade_step_grid(ddir, meta, dry_run, verbose)
        old_version = meta.get("format_version", 0)
        if old_version < ARROW_FORMAT_VERSION:
            verb = "Would set" if dry_run else "Setting"
            _log.info(f"{verb} format_version {old_version} -> {ARROW_FORMAT_VERSION} in {meta_path}", verbose)
            if not dry_run:
                meta["format_version"] = ARROW_FORMAT_VERSION
                tmp_meta = meta_path.with_name(meta_path.name + ".upgrading")
                tmp_meta.write_text(json.dumps(meta, indent=2) + "\n")
                tmp_meta.replace(meta_path)
            changed.append(meta_path)
    if dry_run and (ddir / "frames.arrows") in changed:
        _log.info(f"Would then fill the unrecorded GMbodies values in {ddir / 'conservation.arrows'}, if that is safe", verbose)
    else:
        changed += rebuild_arrow_gmbodies(ddir, dry_run=dry_run, verbose=verbose)
    return changed


def _conservation_schema(ftype: Any, v3_type: Any) -> Any:
    """Schema of ``conservation.arrows`` (format version 3), matching the Fortran ``build_conservation_schema``."""
    return pa.schema(
        [
            ("frame_id", pa.int64()),
            ("time", ftype),
            *((name, ftype) for name in _CONSERVATION_SCALARS),
            *((name, v3_type) for name in _CONSERVATION_VECTORS),
        ]
    )


def _ledger_schema(ftype: Any, v3_type: Any) -> Any:
    """Schema of ``ledger.arrows`` (format version 3), matching the Fortran ``build_ledger_schema``."""
    return pa.schema(
        [
            ("frame_id", pa.int64()),
            ("time", ftype),
            ("name", pa.utf8()),
            ("E", ftype),
            ("L", v3_type),
            ("GM", ftype),
        ]
    )


def _import_netcdf4() -> Any:
    try:
        import netCDF4
    except ImportError as exc:
        raise ImportError(
            "Migrating legacy NetCDF4 (.nc) simulations requires the optional 'legacy' extra "
            '(NetCDF4 has been retired from Swiftest core). Install it with: python -m pip install "swiftest[legacy]".'
        ) from exc
    return netCDF4


def _format_bytes(nbytes: int) -> str:
    value = float(nbytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(value) < 1024.0 or unit == "TB":
            return f"{value:.1f} {unit}" if unit != "B" else f"{int(value)} B"
        value /= 1024.0
    return f"{nbytes} B"


def _dir_size_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    if path.is_file():
        return path.stat().st_size
    total = 0
    for p in path.rglob("*"):
        if p.is_file():
            total += p.stat().st_size
    return total


def _decode_nc_strings(raw: np.ndarray) -> list[str]:
    """Decode a NetCDF4 character array (``[..., str_len]`` of ``S1``) or 1D bytes/string array."""
    arr = np.asarray(raw)
    if arr.ndim == 0:
        val = arr.item()
        if isinstance(val, bytes):
            return [val.decode("utf-8", errors="replace").replace("\x00", "").strip()]
        return [str(val).replace("\x00", "").strip()]

    if arr.dtype.kind == "S" and arr.dtype.itemsize == 1 and arr.ndim >= 2:
        # Collapse last dimension of fixed-length S1 bytes into strings
        flat = arr.reshape(-1, arr.shape[-1])
        out: list[str] = []
        for row in flat:
            b = row.tobytes().split(b"\x00", 1)[0]
            out.append(b.decode("utf-8", errors="replace").strip())
        return out

    out = []
    for item in arr.ravel():
        if isinstance(item, (bytes, np.bytes_)):
            out.append(item.decode("utf-8", errors="replace").replace("\x00", "").strip())
        else:
            s = str(item).replace("\x00", "").strip()
            out.append("" if s.lower() == "nan" else s)
    return out


def _read_nc_var_slice(
    var: Any,
    *,
    axis_slices: dict[str, slice | int] | None = None,
    target_dims: tuple[str, ...] | None = None,
) -> np.ndarray:
    """Slice a ``netCDF4.Variable`` along named dimensions and transpose into ``target_dims``."""
    dims = tuple(var.dimensions)
    idx: list[Any] = [slice(None)] * len(dims)
    kept_dims: list[str] = []
    if axis_slices:
        for i, d in enumerate(dims):
            if d in axis_slices:
                s = axis_slices[d]
                idx[i] = s
                if not isinstance(s, int):
                    kept_dims.append(d)
            else:
                kept_dims.append(d)
    else:
        kept_dims = list(dims)

    # A variable that spans two or more unlimited dimensions can be stored narrower than the dimension lengths
    # (e.g. data.nc ``mass(time, name)`` stored as 251 x 6 while ``name`` has length 10, or collisions.nc
    # ``Gmass(collision_id, stage, collision_body)`` stored as 421 x 2 x 2 while ``collision_body`` has length 3).
    # netCDF-C 4.9.2 then misaligns the rows of any read that spans more than one index in a dimension in front
    # of the short one, while reads that fix every such dimension to a single index are correct. So read those
    # variables with every dimension in front of the innermost unlimited dimension fixed to one index at a time.
    unlimited_pos = [k for k, d in enumerate(dims) if var.group().dimensions[d].isunlimited()]
    read_by_row = False
    if len(unlimited_pos) >= 2:
        n_outer = unlimited_pos[-1]
        outer_idx = [[s] if isinstance(s, int) else list(range(var.shape[k])[s]) for k, s in enumerate(idx[:n_outer])]
        outer_shape = tuple(len(o) for o in outer_idx)
        # Only a read spanning more than one row is affected; an empty read goes through the direct path below
        read_by_row = all(n > 0 for n in outer_shape) and any(n > 1 for n in outer_shape)
    if read_by_row:
        inner = tuple(idx[n_outer:])
        pieces = [
            np.asarray(var[tuple(o[c] for o, c in zip(outer_idx, combo, strict=True)) + inner])
            for combo in np.ndindex(*outer_shape)
        ]
        stacked = np.stack(pieces).reshape(outer_shape + pieces[0].shape)
        keep_axes = [k for k, s in enumerate(idx[:n_outer]) if not isinstance(s, int)]
        data = stacked.reshape(tuple(outer_shape[k] for k in keep_axes) + pieces[0].shape)
    else:
        data = np.asarray(var[tuple(idx)])
    if target_dims is not None:
        wanted = [d for d in target_dims if d in kept_dims]
        if tuple(kept_dims) != tuple(wanted) and len(wanted) == len(kept_dims):
            perm = [kept_dims.index(d) for d in wanted]
            data = np.transpose(data, perm)
    return data


def _read_nc_scalar_or_time(var: Any, t_start: int, t_stop: int) -> np.ndarray:
    """Read a 1D ``(time,)`` or scalar NetCDF variable for ``t_start:t_stop`` as float64."""
    nt = t_stop - t_start
    if "time" in var.dimensions:
        arr = np.asarray(_read_nc_var_slice(var, axis_slices={"time": slice(t_start, t_stop)}), dtype=np.float64)
        return arr.reshape(nt)
    raw = np.asarray(var[:], dtype=np.float64).ravel()
    val = float(raw[0]) if raw.size > 0 else 0.0
    return np.full(nt, val, dtype=np.float64)


def _is_netcdf_type(val: str | None) -> bool:
    if not val:
        return False
    return str(val).strip().upper() in {"NETCDF_DOUBLE", "NETCDF_FLOAT"}


def _resolve_existing_nc(simdir: Path, param: dict[str, Any], key: str, fallback_name: str) -> Path | None:
    cand = param.get(key)
    if cand:
        p = Path(cand)
        if not p.is_absolute():
            p = simdir / p
        if p.is_file() and p.suffix.lower() == ".nc":
            return p
    fb = simdir / fallback_name
    if fb.is_file():
        return fb
    return None


@dataclass
class LegacySimulationInfo:
    """Summary of legacy NetCDF4 files detected in a Swiftest simulation directory."""

    simdir: Path
    is_legacy: bool
    already_migrated: bool
    param_files: list[Path] = field(default_factory=list)
    init_cond_nc: Path | None = None
    data_nc: Path | None = None
    collisions_nc: Path | None = None
    encounters_nc: Path | None = None
    ring_nc: Path | None = None
    in_type: str = ""
    out_type: str = ""
    legacy_bytes: int = 0

    @property
    def legacy_files(self) -> list[Path]:
        """List of unique existing legacy NetCDF4 files in this simulation directory."""
        seen: set[Path] = set()
        out: list[Path] = []
        for p in (self.init_cond_nc, self.data_nc, self.collisions_nc, self.encounters_nc, self.ring_nc):
            if p is not None and p.is_file():
                rp = p.resolve()
                if rp not in seen:
                    seen.add(rp)
                    out.append(p)
        return out


@dataclass
class MigrationReport:
    """Result summary returned by :func:`migrate_simulation`."""

    simdir: Path
    output_dir: Path
    migrated: bool
    dry_run: bool = False
    verified: bool = False
    out_type: str = "ARROW"
    out_form: str = "XV"
    bytes_before: int = 0
    bytes_after: int = 0
    n_frames: int = 0
    n_bodies: int = 0
    n_collisions: int = 0
    n_encounter_frames: int = 0
    n_ring_frames: int = 0
    datasets_written: list[Path] = field(default_factory=list)
    params_updated: list[Path] = field(default_factory=list)
    files_removed: list[Path] = field(default_factory=list)
    parquet_dir: Path | None = None
    skipped_reason: str | None = None

    @property
    def bytes_saved(self) -> int:
        return self.bytes_before - self.bytes_after

    @property
    def reduction_percent(self) -> float:
        if self.bytes_before <= 0:
            return 0.0
        return 100.0 * (self.bytes_before - self.bytes_after) / self.bytes_before

    def summary(self) -> str:
        """Return a concise, human-readable summary of the migration."""
        if self.skipped_reason:
            return f"{self.simdir}: skipped ({self.skipped_reason})"
        if self.dry_run:
            return (
                f"[DRY RUN] {self.simdir}: would migrate {_format_bytes(self.bytes_before)} of legacy NetCDF4 data "
                f"to {self.out_type} ({self.out_form}) in {self.output_dir}"
            )
        status = "verified" if self.verified else "unverified"
        parts = [
            f"{self.simdir} -> {self.output_dir} ({self.out_type}/{self.out_form}, {status})",
            f"  size: {_format_bytes(self.bytes_before)} -> {_format_bytes(self.bytes_after)} "
            f"(saved {_format_bytes(self.bytes_saved)}, {self.reduction_percent:.1f}% reduction)",
            f"  records: {self.n_frames} frames, {self.n_bodies} bodies, {self.n_collisions} collisions, "
            f"{self.n_encounter_frames} encounter frames"
            + (f", {self.n_ring_frames} ring frames" if self.n_ring_frames > 0 else ""),
        ]
        if self.params_updated:
            parts.append(f"  params updated: {', '.join(p.name for p in self.params_updated)}")
        if self.files_removed:
            parts.append(f"  legacy files removed: {', '.join(p.name for p in self.files_removed)}")
        if self.parquet_dir is not None:
            parts.append(f"  parquet export: {self.parquet_dir}")
        return "\n".join(parts)


def detect_legacy_simulation(simdir: os.PathLike | str, param_file: str = "param.in") -> LegacySimulationInfo:
    """
    Inspect a simulation directory to detect legacy Swiftest NetCDF4 data files.

    Parameters
    ----------
    simdir : path-like
        Path to a Swiftest simulation directory.
    param_file : str, default "param.in"
        Primary parameter filename to inspect if present.

    Returns
    -------
    LegacySimulationInfo
        Structured report describing any legacy ``.nc`` files, parameter files,
        and whether Swiftest Arrow datasets already exist.
    """
    sdir = Path(simdir)
    if not sdir.is_dir():
        return LegacySimulationInfo(simdir=sdir, is_legacy=False, already_migrated=False)

    param: dict[str, Any] = {}
    pfile = sdir / param_file
    if pfile.is_file():
        try:
            param = io.read_swiftest_param(pfile, param={}, verbose=False)
        except (OSError, ValueError, IndexError):
            param = {}

    param_files: list[Path] = []
    if pfile.is_file():
        param_files.append(pfile)
    for extra in sorted(sdir.glob("param*.in")):
        if extra.is_file() and extra not in param_files:
            param_files.append(extra)

    init_cond_nc = _resolve_existing_nc(sdir, param, "NC_IN", "init_cond.nc")
    data_nc = _resolve_existing_nc(sdir, param, "BIN_OUT", "data.nc")
    # If param.in is a restart file whose NC_IN == data.nc, don't duplicate it as init_cond_nc
    if init_cond_nc is not None and data_nc is not None and init_cond_nc.resolve() == data_nc.resolve():
        fb_ic = sdir / "init_cond.nc"
        init_cond_nc = fb_ic if fb_ic.is_file() and fb_ic.resolve() != data_nc.resolve() else None

    collisions_nc = sdir / "collisions.nc" if (sdir / "collisions.nc").is_file() else None
    encounters_nc = sdir / "encounters.nc" if (sdir / "encounters.nc").is_file() else None
    ring_nc = _resolve_existing_nc(sdir, param, "RING_FILE", "ring.nc")

    in_type = str(param.get("IN_TYPE", "")).strip().upper()
    out_type = str(param.get("OUT_TYPE", "")).strip().upper()

    already_migrated = is_arrow_dataset_dir(sdir / "data.swiftest") or is_arrow_dataset_dir(sdir / "init_cond.swiftest")
    bin_out_cfg = param.get("BIN_OUT")
    if bin_out_cfg and is_arrow_dataset_dir(sdir / str(bin_out_cfg)):
        already_migrated = True

    info = LegacySimulationInfo(
        simdir=sdir,
        is_legacy=False,
        already_migrated=already_migrated,
        param_files=param_files,
        init_cond_nc=init_cond_nc,
        data_nc=data_nc,
        collisions_nc=collisions_nc,
        encounters_nc=encounters_nc,
        ring_nc=ring_nc,
        in_type=in_type,
        out_type=out_type,
    )
    info.legacy_bytes = sum(p.stat().st_size for p in info.legacy_files)
    info.is_legacy = bool(info.legacy_files) or _is_netcdf_type(in_type) or _is_netcdf_type(out_type)
    return info


def find_legacy_simulations(root_dir: os.PathLike | str) -> list[LegacySimulationInfo]:
    """
    Recursively discover directories containing legacy Swiftest NetCDF4 simulations under ``root_dir``.
    """
    root = Path(root_dir)
    if not root.is_dir():
        return []

    found: list[LegacySimulationInfo] = []
    for dirpath, dirnames, _filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d not in _SKIP_WALK_DIRS and not d.endswith(".swiftest"))
        p = Path(dirpath)
        info = detect_legacy_simulation(p)
        if info.is_legacy and info.legacy_files:
            found.append(info)
    return found


def _infer_target_arrow_type(
    nc_type_str: str,
    nc_path: Path | None,
    precision: Literal["preserve", "double", "float"],
) -> str:
    if precision == "double":
        return "ARROW"
    if precision == "float":
        return "ARROW_FLOAT"
    up = str(nc_type_str).strip().upper()
    if up == "NETCDF_FLOAT":
        return "ARROW_FLOAT"
    if up == "NETCDF_DOUBLE":
        return "ARROW"
    if nc_path is not None and nc_path.is_file():
        netCDF4 = _import_netcdf4()

        with netCDF4.Dataset(nc_path, "r") as nc:
            for probe in ("rh", "Gmass", "time"):
                if probe in nc.variables:
                    if np.dtype(nc.variables[probe].dtype) == np.float32:
                        return "ARROW_FLOAT"
                    return "ARROW"
    return "ARROW"


def _write_metadata_json(
    out_dir: Path,
    *,
    param: dict[str, Any],
    out_type: str,
    out_form: str,
    flags: dict[str, bool],
    t0: float,
) -> None:
    meta = {
        "format_version": ARROW_FORMAT_VERSION,
        "format": "swiftest-arrow-ipc",
        "migrated_from": "netcdf4",
        "integrator": str(param.get("INTEGRATOR", "")),
        "out_type": out_type,
        "out_form": out_form,
        "MU2KG": float(param.get("MU2KG", constants.MSun)),
        "DU2M": float(param.get("DU2M", constants.AU2M)),
        "TU2S": float(param.get("TU2S", constants.YR2S)),
        "GU": float(param.get("GU", constants.GMSun * constants.YR2S**2 / constants.AU2M**3)),
        "t0": float(t0),
        "dt": float(param.get("DT", 0.0)),
        "lclose": bool(flags.get("lclose", False)),
        "lenergy": bool(flags.get("lenergy", False)),
        "lgr": bool(flags.get("lgr", False)),
        "lrotation": bool(flags.get("lrotation", False)),
        "ltides": bool(flags.get("ltides", False)),
        "lyarkovsky": bool(flags.get("lyarkovsky", False)),
        "lyarkovsky_schach": bool(flags.get("lyarkovsky_schach", False)),
        "lc_lm_exists": bool(flags.get("lc_lm_exists", False)),
    }
    with (out_dir / "metadata.json").open("w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)


def _migrate_collisions_nc(
    collisions_nc: Path,
    out_dir: Path,
    *,
    ftype: Any,
    np_ftype: Any,
) -> tuple[int, dict[int, int], dict[int, int], dict[int, int]]:
    """
    Convert ``collisions.nc`` to ``collisions.arrows`` + ``collision_bodies.arrows``.

    Returns ``(n_collisions, origin_cid_by_id, parent_by_id, discard_cid_by_id)`` so legacy
    collisional genealogy can be populated in ``bodies.arrows``.
    """
    netCDF4 = _import_netcdf4()

    origin_cid_by_id: dict[int, int] = {}
    parent_by_id: dict[int, int] = {}
    discard_cid_by_id: dict[int, int] = {}

    with netCDF4.Dataset(collisions_nc, "r") as nc:
        nc.set_auto_mask(False)
        if "collision_id" not in nc.dimensions or len(nc.dimensions["collision_id"]) == 0:
            return 0, origin_cid_by_id, parent_by_id, discard_cid_by_id

        nev = len(nc.dimensions["collision_id"])
        cids_raw = np.asarray(nc.variables["collision_id"][:], dtype=np.int32)
        times_raw = np.asarray(nc.variables["time"][:], dtype=np.float64)
        qloss_raw = (
            np.asarray(nc.variables["Qloss"][:], dtype=np.float64) if "Qloss" in nc.variables else np.zeros(nev, dtype=np.float64)
        )
        regimes_raw = _decode_nc_strings(nc.variables["regime"][:]) if "regime" in nc.variables else ["UNKNOWN"] * nev

        # Determine stage index order ("before" -> 0, "after" -> 1)
        before_st, after_st = 0, 1
        if "stage" in nc.variables:
            stage_names = [s.lower() for s in _decode_nc_strings(nc.variables["stage"][:])]
            if "before" in stage_names:
                before_st = stage_names.index("before")
            if "after" in stage_names:
                after_st = stage_names.index("after")

        has_energy = "TE" in nc.variables and "KE_orbit" in nc.variables
        has_L = has_energy and "L_orbit" in nc.variables and "L_rot" in nc.variables
        has_rot = "Ip" in nc.variables and "rot" in nc.variables
        has_rad = "radius" in nc.variables
        has_ptype = "particle_type" in nc.variables

        # Event-level accumulators
        e_cid: list[int] = []
        e_time: list[float] = []
        e_regime: list[str] = []
        e_qloss: list[float] = []
        e_nbef: list[int] = []
        e_boff: list[int] = []
        e_naft: list[int] = []
        e_aoff: list[int] = []

        e_energy: dict[str, list[float]] = {}
        if has_energy:
            for k in ("KE_orbit", "KE_rot", "PE", "BE", "TE"):
                e_energy[f"{k}_before"] = []
                e_energy[f"{k}_after"] = []
        e_L: dict[str, list[np.ndarray]] = {}
        if has_energy:
            for k in ("L_orbit", "L_rot"):
                e_L[f"{k}_before"] = []
                e_L[f"{k}_after"] = []

        # Body-level accumulators
        b_cid: list[int] = []
        b_stage: list[int] = []
        b_id: list[int] = []
        b_name: list[str] = []
        b_ptype: list[str] = []
        b_gm: list[float] = []
        b_rad: list[float] = []
        b_rh: list[np.ndarray] = []
        b_vh: list[np.ndarray] = []
        b_Ip: list[np.ndarray] = []
        b_rot: list[np.ndarray] = []

        # Read event-by-event so huge collision_body padding never blows up memory
        for ev in range(nev):
            cid = int(cids_raw[ev])
            if cid <= 0 or cid < _NF90_FILL_INT_THRESHOLD:
                continue

            ev_ids_2d = _read_nc_var_slice(
                nc.variables["id"],
                axis_slices={"collision_id": ev},
                target_dims=("stage", "collision_body"),
            )
            ev_names_2d = (
                _read_nc_var_slice(
                    nc.variables["name"],
                    axis_slices={"collision_id": ev},
                    target_dims=("stage", "collision_body", "str"),
                )
                if "name" in nc.variables
                else None
            )
            ev_ptypes_2d = (
                _read_nc_var_slice(
                    nc.variables["particle_type"],
                    axis_slices={"collision_id": ev},
                    target_dims=("stage", "collision_body", "str"),
                )
                if has_ptype
                else None
            )
            ev_gm_2d = _read_nc_var_slice(
                nc.variables["Gmass"],
                axis_slices={"collision_id": ev},
                target_dims=("stage", "collision_body"),
            )
            ev_rad_2d = (
                _read_nc_var_slice(
                    nc.variables["radius"],
                    axis_slices={"collision_id": ev},
                    target_dims=("stage", "collision_body"),
                )
                if has_rad
                else None
            )
            ev_rh_3d = _read_nc_var_slice(
                nc.variables["rh"],
                axis_slices={"collision_id": ev},
                target_dims=("stage", "collision_body", "space"),
            )
            ev_vh_3d = _read_nc_var_slice(
                nc.variables["vh"],
                axis_slices={"collision_id": ev},
                target_dims=("stage", "collision_body", "space"),
            )
            ev_Ip_3d = (
                _read_nc_var_slice(
                    nc.variables["Ip"],
                    axis_slices={"collision_id": ev},
                    target_dims=("stage", "collision_body", "space"),
                )
                if has_rot
                else None
            )
            ev_rot_3d = (
                _read_nc_var_slice(
                    nc.variables["rot"],
                    axis_slices={"collision_id": ev},
                    target_dims=("stage", "collision_body", "space"),
                )
                if has_rot
                else None
            )

            before_ids: list[tuple[int, float]] = []
            after_ids: list[int] = []

            boff = len(b_id)
            for stage_code, st_idx in ((0, before_st), (1, after_st)):
                row_ids = np.asarray(ev_ids_2d[st_idx], dtype=np.int64)
                row_gm = np.asarray(ev_gm_2d[st_idx], dtype=np.float64)
                row_rh = np.asarray(ev_rh_3d[st_idx], dtype=np.float64)
                row_vh = np.asarray(ev_vh_3d[st_idx], dtype=np.float64)
                row_names = _decode_nc_strings(ev_names_2d[st_idx]) if ev_names_2d is not None else []
                row_ptypes = _decode_nc_strings(ev_ptypes_2d[st_idx]) if ev_ptypes_2d is not None else []
                row_rad = np.asarray(ev_rad_2d[st_idx], dtype=np.float64) if ev_rad_2d is not None else None
                row_Ip = np.asarray(ev_Ip_3d[st_idx], dtype=np.float64) if ev_Ip_3d is not None else None
                row_rot = np.asarray(ev_rot_3d[st_idx], dtype=np.float64) if ev_rot_3d is not None else None

                valid_slots = [
                    j
                    for j in range(len(row_ids))
                    if row_ids[j] >= 0
                    and (np.isfinite(row_gm[j]) or np.all(np.isfinite(row_rh[j])) or (j < len(row_names) and bool(row_names[j])))
                ]
                for j in valid_slots:
                    bid = int(row_ids[j])
                    gm_val = float(row_gm[j]) if np.isfinite(row_gm[j]) else 0.0
                    rad_val = float(row_rad[j]) if (row_rad is not None and np.isfinite(row_rad[j])) else 0.0
                    rh_val = np.where(np.isfinite(row_rh[j]), row_rh[j], 0.0)
                    vh_val = np.where(np.isfinite(row_vh[j]), row_vh[j], 0.0)
                    b_cid.append(cid)
                    b_stage.append(stage_code)
                    b_id.append(bid)
                    b_name.append(row_names[j] if j < len(row_names) else f"Body{bid}")
                    b_ptype.append(row_ptypes[j] if j < len(row_ptypes) else "")
                    b_gm.append(gm_val)
                    b_rad.append(rad_val)
                    b_rh.append(rh_val)
                    b_vh.append(vh_val)
                    if has_rot and row_Ip is not None and row_rot is not None:
                        ip_val = np.where(np.isfinite(row_Ip[j]), row_Ip[j], 0.0)
                        rot_val = np.where(np.isfinite(row_rot[j]), row_rot[j], 0.0)
                        b_Ip.append(ip_val)
                        b_rot.append(rot_val)
                    if stage_code == 0:
                        before_ids.append((bid, gm_val))
                    else:
                        after_ids.append(bid)

                if stage_code == 0:
                    nbef = len(valid_slots)
                    aoff = len(b_id)
                else:
                    naft = len(valid_slots)

            # Reconstruct best-effort genealogy from before -> after participants
            before_set = {bid for bid, _ in before_ids}
            after_set = set(after_ids)
            primary_parent = max(before_ids, key=lambda x: x[1])[0] if before_ids else -1
            for bid in before_set - after_set:
                discard_cid_by_id[bid] = cid
            for bid in after_set - before_set:
                origin_cid_by_id.setdefault(bid, cid)
                if primary_parent >= 0 and primary_parent != bid:
                    parent_by_id.setdefault(bid, primary_parent)

            e_cid.append(cid)
            e_time.append(float(times_raw[ev]))
            e_regime.append(regimes_raw[ev] if ev < len(regimes_raw) else "UNKNOWN")
            e_qloss.append(float(qloss_raw[ev]) if np.isfinite(qloss_raw[ev]) else 0.0)
            e_nbef.append(nbef)
            e_boff.append(boff)
            e_naft.append(naft)
            e_aoff.append(aoff)

            if has_energy:
                for k in ("KE_orbit", "KE_rot", "PE", "BE", "TE"):
                    if k in nc.variables:
                        vals = np.asarray(
                            _read_nc_var_slice(
                                nc.variables[k],
                                axis_slices={"collision_id": ev},
                                target_dims=("stage",),
                            ),
                            dtype=np.float64,
                        )
                        vb = float(vals[before_st]) if np.isfinite(vals[before_st]) else 0.0
                        va = float(vals[after_st]) if np.isfinite(vals[after_st]) else 0.0
                    else:
                        vb, va = 0.0, 0.0
                    e_energy[f"{k}_before"].append(vb)
                    e_energy[f"{k}_after"].append(va)
                for k in ("L_orbit", "L_rot"):
                    if has_L and k in nc.variables:
                        vals = np.asarray(
                            _read_nc_var_slice(
                                nc.variables[k],
                                axis_slices={"collision_id": ev},
                                target_dims=("stage", "space"),
                            ),
                            dtype=np.float64,
                        )
                        vb = np.where(np.isfinite(vals[before_st]), vals[before_st], 0.0)
                        va = np.where(np.isfinite(vals[after_st]), vals[after_st], 0.0)
                    else:
                        vb = np.zeros(3, dtype=np.float64)
                        va = np.zeros(3, dtype=np.float64)
                    e_L[f"{k}_before"].append(vb)
                    e_L[f"{k}_after"].append(va)

    n_written = len(e_cid)
    if n_written == 0:
        return 0, origin_cid_by_id, parent_by_id, discard_cid_by_id

    c_cols: list[tuple[str, Any]] = [
        ("collision_id", pa.array(e_cid, type=pa.int32())),
        ("time", pa.array(np.asarray(e_time, dtype=np_ftype), type=ftype)),
        ("regime", pa.array(e_regime, type=pa.string())),
        ("Qloss", pa.array(np.asarray(e_qloss, dtype=np_ftype), type=ftype)),
        ("n_before", pa.array(e_nbef, type=pa.int32())),
        ("before_offset", pa.array(e_boff, type=pa.int64())),
        ("n_after", pa.array(e_naft, type=pa.int32())),
        ("after_offset", pa.array(e_aoff, type=pa.int64())),
    ]
    if has_energy:
        for k in ("KE_orbit", "KE_rot", "PE", "BE", "TE"):
            c_cols.append((f"{k}_before", pa.array(np.asarray(e_energy[f"{k}_before"], dtype=np_ftype), type=ftype)))
            c_cols.append((f"{k}_after", pa.array(np.asarray(e_energy[f"{k}_after"], dtype=np_ftype), type=ftype)))
        for k in ("L_orbit", "L_rot"):
            c_cols.append((f"{k}_before", _pa_fixed_list_array(np.vstack(e_L[f"{k}_before"]), ftype)))
            c_cols.append((f"{k}_after", _pa_fixed_list_array(np.vstack(e_L[f"{k}_after"]), ftype)))

    c_tbl = pa.table(dict(c_cols))
    with pa.OSFile(str(out_dir / "collisions.arrows"), "wb") as sink, pa_ipc.new_stream(sink, c_tbl.schema) as writer:
        writer.write_table(c_tbl)

    nb_tot = len(b_id)
    cb_cols: list[tuple[str, Any]] = [
        ("collision_id", pa.array(b_cid, type=pa.int32())),
        ("stage", pa.array(b_stage, type=pa.int32())),
        ("id", pa.array(b_id, type=pa.int32())),
        ("name", pa.array(b_name, type=pa.string())),
        ("particle_type", pa.array(b_ptype, type=pa.string())),
        ("Gmass", pa.array(np.asarray(b_gm, dtype=np_ftype), type=ftype)),
        ("radius", pa.array(np.asarray(b_rad, dtype=np_ftype), type=ftype)),
        ("rh", _pa_fixed_list_array(np.vstack(b_rh) if nb_tot else np.zeros((0, 3), dtype=np.float64), ftype)),
        ("vh", _pa_fixed_list_array(np.vstack(b_vh) if nb_tot else np.zeros((0, 3), dtype=np.float64), ftype)),
    ]
    if has_rot:
        cb_cols.append(("Ip", _pa_fixed_list_array(np.vstack(b_Ip) if nb_tot else np.zeros((0, 3), dtype=np.float64), ftype)))
        cb_cols.append(("rot", _pa_fixed_list_array(np.vstack(b_rot) if nb_tot else np.zeros((0, 3), dtype=np.float64), ftype)))
    cb_tbl = pa.table(dict(cb_cols))
    with pa.OSFile(str(out_dir / "collision_bodies.arrows"), "wb") as sink, pa_ipc.new_stream(sink, cb_tbl.schema) as writer:
        if nb_tot > 0:
            writer.write_table(cb_tbl)

    return n_written, origin_cid_by_id, parent_by_id, discard_cid_by_id


def _migrate_encounters_nc(
    encounters_nc: Path,
    out_dir: Path,
    *,
    ftype: Any,
    np_ftype: Any,
    batch_frames: int = 128,
) -> int:
    """Stream ``encounters.nc`` into ``encounter_frames.arrows`` + ``encounter_{pl,tp}_states.arrows``."""
    netCDF4 = _import_netcdf4()

    v3_type = pa.list_(ftype, 3)

    with netCDF4.Dataset(encounters_nc, "r") as nc:
        nc.set_auto_mask(False)
        if "time" not in nc.dimensions or len(nc.dimensions["time"]) == 0:
            return 0
        nt = len(nc.dimensions["time"])
        ids_all = np.asarray(nc.variables["id"][:], dtype=np.int32)
        ptypes_all = (
            _decode_nc_strings(nc.variables["particle_type"][:]) if "particle_type" in nc.variables else [""] * len(ids_all)
        )
        is_tp_body = np.array([pt == constants.TP_TYPE_NAME for pt in ptypes_all], dtype=bool)
        valid_body_slot = ids_all >= 0

        has_rad = "radius" in nc.variables
        has_rot = "Ip" in nc.variables and "rot" in nc.variables
        has_gm = "Gmass" in nc.variables

        ef_schema = pa.schema(
            [
                ("enc_frame_id", pa.int64()),
                ("time", ftype),
                ("iloop", pa.int64()),
                ("irec", pa.int32()),
                ("npl", pa.int32()),
                ("ntp", pa.int32()),
                ("pl_offset", pa.int64()),
                ("tp_offset", pa.int64()),
            ]
        )
        epl_fields = [("id", pa.int32()), ("Gmass", ftype), ("rh", v3_type), ("vh", v3_type)]
        if has_rad:
            epl_fields.append(("radius", ftype))
        if has_rot:
            epl_fields.extend([("Ip", v3_type), ("rot", v3_type)])
        epl_schema = pa.schema(epl_fields)
        etp_schema = pa.schema([("id", pa.int32()), ("rh", v3_type), ("vh", v3_type)])

        # Also create an empty closest_encounters.arrows so the dataset directory schema is complete
        closest_schema = pa.schema(
            [
                ("time", ftype),
                ("iloop", pa.int64()),
                ("id1", pa.int32()),
                ("id2", pa.int32()),
                ("d_min", ftype),
                ("r1", v3_type),
                ("v1", v3_type),
                ("r2", v3_type),
                ("v2", v3_type),
                ("Gmass1", ftype),
                ("Gmass2", ftype),
            ]
        )
        with pa.OSFile(str(out_dir / "closest_encounters.arrows"), "wb") as sink, pa_ipc.new_stream(sink, closest_schema):
            pass

        pl_offset = 0
        tp_offset = 0

        with (
            pa.OSFile(str(out_dir / "encounter_frames.arrows"), "wb") as ef_sink,
            pa_ipc.new_stream(ef_sink, ef_schema) as ef_writer,
            pa.OSFile(str(out_dir / "encounter_pl_states.arrows"), "wb") as epl_sink,
            pa_ipc.new_stream(epl_sink, epl_schema) as epl_writer,
            pa.OSFile(str(out_dir / "encounter_tp_states.arrows"), "wb") as etp_sink,
            pa_ipc.new_stream(etp_sink, etp_schema) as etp_writer,
        ):
            for t0 in range(0, nt, batch_frames):
                t1 = min(nt, t0 + batch_frames)
                nb_t = t1 - t0
                t_slice = slice(t0, t1)

                times_b = np.asarray(nc.variables["time"][t_slice], dtype=np.float64)
                rh_b = np.asarray(
                    _read_nc_var_slice(nc.variables["rh"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")),
                    dtype=np.float64,
                )
                vh_b = np.asarray(
                    _read_nc_var_slice(nc.variables["vh"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")),
                    dtype=np.float64,
                )
                gm_b = (
                    np.asarray(
                        _read_nc_var_slice(nc.variables["Gmass"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                        dtype=np.float64,
                    )
                    if has_gm
                    else np.full(rh_b.shape[:2], np.nan, dtype=np.float64)
                )
                rad_b = (
                    np.asarray(
                        _read_nc_var_slice(nc.variables["radius"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                        dtype=np.float64,
                    )
                    if has_rad
                    else None
                )
                Ip_b = (
                    np.asarray(
                        _read_nc_var_slice(
                            nc.variables["Ip"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")
                        ),
                        dtype=np.float64,
                    )
                    if has_rot
                    else None
                )
                rot_b = (
                    np.asarray(
                        _read_nc_var_slice(
                            nc.variables["rot"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")
                        ),
                        dtype=np.float64,
                    )
                    if has_rot
                    else None
                )

                active_mask = valid_body_slot[None, :] & np.isfinite(rh_b[:, :, 0])
                tp_mask = active_mask & (is_tp_body[None, :] | ~np.isfinite(gm_b))
                pl_mask = active_mask & ~tp_mask

                npl_arr = np.sum(pl_mask, axis=1, dtype=np.int32)
                ntp_arr = np.sum(tp_mask, axis=1, dtype=np.int32)

                pl_offs = np.empty(nb_t, dtype=np.int64)
                tp_offs = np.empty(nb_t, dtype=np.int64)
                for k in range(nb_t):
                    pl_offs[k] = pl_offset
                    tp_offs[k] = tp_offset
                    pl_offset += int(npl_arr[k])
                    tp_offset += int(ntp_arr[k])

                ef_batch = pa.RecordBatch.from_arrays(
                    [
                        pa.array(np.arange(t0, t1, dtype=np.int64), type=pa.int64()),
                        pa.array(times_b.astype(np_ftype), type=ftype),
                        pa.array(np.zeros(nb_t, dtype=np.int64), type=pa.int64()),
                        pa.array(np.zeros(nb_t, dtype=np.int32), type=pa.int32()),
                        pa.array(npl_arr, type=pa.int32()),
                        pa.array(ntp_arr, type=pa.int32()),
                        pa.array(pl_offs, type=pa.int64()),
                        pa.array(tp_offs, type=pa.int64()),
                    ],
                    schema=ef_schema,
                )
                ef_writer.write_batch(ef_batch)

                pl_t_idx, pl_b_idx = np.nonzero(pl_mask)
                if len(pl_b_idx) > 0:
                    epl_arrs: list[Any] = [
                        pa.array(ids_all[pl_b_idx], type=pa.int32()),
                        pa.array(np.nan_to_num(gm_b[pl_t_idx, pl_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                        _pa_fixed_list_array(rh_b[pl_t_idx, pl_b_idx, :], ftype),
                        _pa_fixed_list_array(vh_b[pl_t_idx, pl_b_idx, :], ftype),
                    ]
                    if has_rad and rad_b is not None:
                        epl_arrs.append(pa.array(np.nan_to_num(rad_b[pl_t_idx, pl_b_idx], nan=0.0).astype(np_ftype), type=ftype))
                    if has_rot and Ip_b is not None and rot_b is not None:
                        epl_arrs.append(_pa_fixed_list_array(np.nan_to_num(Ip_b[pl_t_idx, pl_b_idx, :], nan=0.0), ftype))
                        epl_arrs.append(_pa_fixed_list_array(np.nan_to_num(rot_b[pl_t_idx, pl_b_idx, :], nan=0.0), ftype))
                    epl_writer.write_batch(pa.RecordBatch.from_arrays(epl_arrs, schema=epl_schema))

                tp_t_idx, tp_b_idx = np.nonzero(tp_mask)
                if len(tp_b_idx) > 0:
                    etp_writer.write_batch(
                        pa.RecordBatch.from_arrays(
                            [
                                pa.array(ids_all[tp_b_idx], type=pa.int32()),
                                _pa_fixed_list_array(rh_b[tp_t_idx, tp_b_idx, :], ftype),
                                _pa_fixed_list_array(vh_b[tp_t_idx, tp_b_idx, :], ftype),
                            ],
                            schema=etp_schema,
                        )
                    )
        return nt


def _migrate_ring_nc(
    ring_nc: Path,
    out_dir: Path,
    *,
    ftype: Any,
    np_ftype: Any,
    batch_frames: int = 128,
) -> int:
    """Stream ``ring.nc`` into ``ring_states.arrows`` (``FixedSizeList[nbins]``)."""
    netCDF4 = _import_netcdf4()

    with netCDF4.Dataset(ring_nc, "r") as nc:
        nc.set_auto_mask(False)
        if "ringbin" not in nc.dimensions or len(nc.dimensions["ringbin"]) == 0:
            return 0
        nbins = len(nc.dimensions["ringbin"])
        nt = len(nc.dimensions["time"]) if "time" in nc.dimensions else 1
        if nt == 0:
            return 0

        list_type = pa.list_(ftype, nbins)
        has_ys = "Y_21" in nc.variables and "delta" in nc.variables
        q_var_name = "Q_toomre" if "Q_toomre" in nc.variables else ("Q" if "Q" in nc.variables else None)

        r_fields = [
            ("frame_id", pa.int64()),
            ("time", ftype),
            ("r_inner", ftype),
            ("r_outer", ftype),
            ("r", list_type),
            ("sigma", list_type),
            ("r_p", list_type),
            ("m_p", list_type),
            ("tau", list_type),
            ("nu", list_type),
            ("Q_toomre", list_type),
            ("vrel_p", list_type),
        ]
        if has_ys:
            r_fields.extend(
                [
                    ("albedo", ftype),
                    ("emissivity", ftype),
                    ("rot_k", ftype),
                    ("gamma", ftype),
                    ("a_pl", ftype),
                    ("obliquity", ftype),
                    ("Y_21", list_type),
                    ("delta", list_type),
                ]
            )
        r_schema = pa.schema(r_fields)

        def _read_ring_2d(vname: str | None, t0: int, t1: int) -> np.ndarray:
            n = t1 - t0
            if vname is None or vname not in nc.variables:
                return np.zeros((n, nbins), dtype=np.float64)
            var = nc.variables[vname]
            if "time" in var.dimensions:
                arr = np.asarray(
                    _read_nc_var_slice(var, axis_slices={"time": slice(t0, t1)}, target_dims=("time", "ringbin")),
                    dtype=np.float64,
                )
            else:
                one = np.asarray(var[:], dtype=np.float64).reshape(1, nbins)
                arr = np.repeat(one, n, axis=0)
            return np.where(np.isnan(arr), 0.0, arr)

        with pa.OSFile(str(out_dir / "ring_states.arrows"), "wb") as sink, pa_ipc.new_stream(sink, r_schema) as writer:
            for t0 in range(0, nt, batch_frames):
                t1 = min(nt, t0 + batch_frames)
                n = t1 - t0
                times = (
                    np.asarray(nc.variables["time"][t0:t1], dtype=np.float64)
                    if "time" in nc.variables
                    else np.zeros(n, dtype=np.float64)
                )
                r_inner = _read_nc_scalar_or_time(nc.variables["r_inner"], t0, t1) if "r_inner" in nc.variables else np.zeros(n)
                r_outer = _read_nc_scalar_or_time(nc.variables["r_outer"], t0, t1) if "r_outer" in nc.variables else np.zeros(n)

                arrs: list[Any] = [
                    pa.array(np.arange(t0, t1, dtype=np.int64), type=pa.int64()),
                    pa.array(times.astype(np_ftype), type=ftype),
                    pa.array(r_inner.astype(np_ftype), type=ftype),
                    pa.array(r_outer.astype(np_ftype), type=ftype),
                    _pa_fixed_list_array(_read_ring_2d("r", t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d("sigma", t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d("r_p", t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d("m_p", t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d("tau", t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d("nu", t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d(q_var_name, t0, t1), ftype),
                    _pa_fixed_list_array(_read_ring_2d("vrel_p", t0, t1), ftype),
                ]
                if has_ys:
                    for sname in ("albedo", "emissivity", "rot_k", "gamma", "a_pl", "obliquity"):
                        sv = _read_nc_scalar_or_time(nc.variables[sname], t0, t1) if sname in nc.variables else np.zeros(n)
                        arrs.append(pa.array(np.nan_to_num(sv, nan=0.0).astype(np_ftype), type=ftype))
                    arrs.append(_pa_fixed_list_array(_read_ring_2d("Y_21", t0, t1), ftype))
                    arrs.append(_pa_fixed_list_array(_read_ring_2d("delta", t0, t1), ftype))
                writer.write_batch(pa.RecordBatch.from_arrays(arrs, schema=r_schema))
        return nt


def _migrate_data_nc(
    data_nc: Path,
    out_dir: Path,
    *,
    param: dict[str, Any],
    out_type: str,
    out_form: str,
    ring_nc: Path | None,
    collisions_nc: Path | None,
    encounters_nc: Path | None,
    batch_frames: int = 128,
) -> dict[str, int]:
    """Stream a legacy ``data.nc`` (plus optional companion ``.nc`` files) into a Swiftest Arrow dataset directory."""
    netCDF4 = _import_netcdf4()

    is_f32 = out_type == "ARROW_FLOAT"
    ftype = pa.float32() if is_f32 else pa.float64()
    np_ftype = np.float32 if is_f32 else np.float64
    v3_type = pa.list_(ftype, 3)

    lxv = out_form in {"XV", "XVEL"}
    lel = out_form in {"EL", "XVEL"}
    gu = float(param.get("GU", constants.GMSun * constants.YR2S**2 / constants.AU2M**3))

    # Migrate collisions first so we can enrich bodies.arrows genealogy with collision IDs & parent IDs
    n_collisions = 0
    origin_cid_map: dict[int, int] = {}
    parent_map: dict[int, int] = {}
    discard_cid_map: dict[int, int] = {}
    if collisions_nc is not None and collisions_nc.is_file():
        n_collisions, origin_cid_map, parent_map, discard_cid_map = _migrate_collisions_nc(
            collisions_nc, out_dir, ftype=ftype, np_ftype=np_ftype
        )

    n_enc_frames = 0
    if encounters_nc is not None and encounters_nc.is_file():
        n_enc_frames = _migrate_encounters_nc(encounters_nc, out_dir, ftype=ftype, np_ftype=np_ftype, batch_frames=batch_frames)

    n_ring_frames = 0
    if ring_nc is not None and ring_nc.is_file():
        n_ring_frames = _migrate_ring_nc(ring_nc, out_dir, ftype=ftype, np_ftype=np_ftype, batch_frames=batch_frames)

    with netCDF4.Dataset(data_nc, "r") as nc:
        nc.set_auto_mask(False)
        nt = len(nc.dimensions["time"]) if "time" in nc.dimensions else 0
        nb_raw = len(nc.dimensions["name"]) if "name" in nc.dimensions else 0
        if nt == 0 or nb_raw == 0:
            raise ValueError(f"{data_nc} contains no frames or bodies (time={nt}, name={nb_raw}).")

        ids_raw = np.asarray(nc.variables["id"][:], dtype=np.int64)
        names_raw = _decode_nc_strings(nc.variables["name"][:]) if "name" in nc.variables else [f"Body{i}" for i in range(nb_raw)]
        ptypes_raw = _decode_nc_strings(nc.variables["particle_type"][:]) if "particle_type" in nc.variables else [""] * nb_raw

        # Keep only valid populated body slots (NetCDF4 files can have empty -2147483647 slots from intermediate discards)
        valid_body_idx = np.array([i for i in range(nb_raw) if ids_raw[i] >= 0], dtype=np.int64)
        if len(valid_body_idx) == 0:
            raise ValueError(f"{data_nc} contains no valid body IDs.")

        ids_valid = ids_raw[valid_body_idx].astype(np.int32)
        names_valid = [names_raw[i] if names_raw[i] else f"Body{int(ids_raw[i])}" for i in valid_body_idx]
        ptypes_valid = [ptypes_raw[i] for i in valid_body_idx]

        # Identify central body slot (in valid_body_idx coordinates)
        cb_candidates = [pos for pos, pt in enumerate(ptypes_valid) if pt == constants.CB_TYPE_NAME]
        if not cb_candidates:
            cb_candidates = [pos for pos, bid in enumerate(ids_valid) if int(bid) == 0]
        cb_pos = cb_candidates[0] if cb_candidates else 0
        cb_raw_idx = int(valid_body_idx[cb_pos])

        # Classify non-CB body slots into seed / tp / pl
        is_seed_slot = np.array([pt == constants.SEED_TYPE_NAME for pt in ptypes_valid], dtype=bool)
        is_tp_slot = np.array([pt == constants.TP_TYPE_NAME for pt in ptypes_valid], dtype=bool)
        is_cb_slot = np.zeros(len(valid_body_idx), dtype=bool)
        is_cb_slot[cb_pos] = True

        # Detect optional feature columns present in data.nc
        has_radius = "radius" in nc.variables
        has_rhill = "rhill" in nc.variables
        has_mass = "mass" in nc.variables
        has_status = "status" in nc.variables
        has_rot = "Ip" in nc.variables and "rot" in nc.variables
        has_gr = "gr_pseudo_vh" in nc.variables
        has_energy = "TE" in nc.variables and "KE_orbit" in nc.variables
        has_nplm = "nplm" in nc.variables
        is_ringmoons = (n_ring_frames > 0) or ("nseed" in nc.variables) or bool(np.any(is_seed_slot))
        has_yark = all(k in nc.variables for k in ("albedo", "emissivity", "rot_k", "gamma"))
        has_tides = all(k in nc.variables for k in ("k2", "Q"))
        has_clm = "c_lm" in nc.variables
        has_el_in_nc = all(k in nc.variables for k in _NC_EL_COLS)
        write_el = lel and has_el_in_nc
        has_xv_in_nc = "rh" in nc.variables and "vh" in nc.variables
        write_xv = lxv and has_xv_in_nc

        flags = {
            "lclose": bool(param.get("CHK_CLOSE", has_radius)),
            "lenergy": has_energy,
            "lgr": has_gr,
            "lrotation": has_rot,
            "ltides": has_tides,
            "lyarkovsky": has_yark,
            "lyarkovsky_schach": bool(param.get("YARKOVSKY_SCHACH", False)),
            "lc_lm_exists": has_clm,
        }
        t0_val = float(nc.variables["time"][0])
        _write_metadata_json(
            out_dir,
            param=param,
            out_type=out_type,
            out_form="XVEL" if (write_xv and write_el) else ("EL" if (write_el and not write_xv) else "XV"),
            flags=flags,
            t0=t0_val,
        )

        # Build exact Fortran-compatible Arrow schemas
        f_fields: list[tuple[str, Any]] = [
            ("frame_id", pa.int64()),
            ("time", ftype),
            ("npl", pa.int32()),
            ("ntp", pa.int32()),
            ("pl_offset", pa.int64()),
            ("tp_offset", pa.int64()),
        ]
        if has_nplm:
            f_fields.append(("nplm", pa.int32()))
        if is_ringmoons:
            f_fields.extend([("nseed", pa.int32()), ("seed_offset", pa.int64())])
        f_fields.extend(
            [
                ("cb_id", pa.int32()),
                ("cb_Gmass", ftype),
                ("cb_mass", ftype),
                ("cb_radius", ftype),
                ("cb_rb", v3_type),
                ("cb_vb", v3_type),
                ("cb_j2rp2", ftype),
                ("cb_j4rp4", ftype),
            ]
        )
        if has_energy or has_radius:
            f_fields.extend([("cb_GM0", ftype), ("cb_dGM", ftype), ("cb_R0", ftype), ("cb_dR", ftype)])
        if has_rot:
            f_fields.extend(
                [
                    ("cb_Ip", v3_type),
                    ("cb_rot", v3_type),
                    ("cb_rotphase", ftype),
                    ("cb_L0", v3_type),
                    ("cb_dL", v3_type),
                ]
            )
        frames_schema = pa.schema(f_fields)
        # Conservation values have their own stream (format version 3). Legacy output has no ledger entries and no
        # GMbodies, which is stored as NaN ("not recorded") so a restart starts its mass balance over
        conservation_schema = _conservation_schema(ftype, v3_type)
        ledger_schema = _ledger_schema(ftype, v3_type)

        pl_fields: list[tuple[str, Any]] = [
            ("id", pa.int32()),
            ("status", pa.int32()),
            ("Gmass", ftype),
            ("mass", ftype),
            ("rhill", ftype),
        ]
        if has_radius:
            pl_fields.append(("radius", ftype))
        if write_xv:
            pl_fields.extend([("rh", v3_type), ("vh", v3_type)])
            if has_gr:
                pl_fields.append(("gr_pseudo_vh", v3_type))
        if write_el:
            for k in _EL_COLS:
                pl_fields.append((k, ftype))
        if has_rot:
            pl_fields.extend([("Ip", v3_type), ("rot", v3_type)])
        pl_schema = pa.schema(pl_fields)

        tp_fields: list[tuple[str, Any]] = [("id", pa.int32()), ("status", pa.int32())]
        if write_xv:
            tp_fields.extend([("rh", v3_type), ("vh", v3_type)])
            if has_gr:
                tp_fields.append(("gr_pseudo_vh", v3_type))
        if write_el:
            for k in _EL_COLS:
                tp_fields.append((k, ftype))
        tp_schema = pa.schema(tp_fields)

        seed_schema = pa.schema(
            [
                ("id", pa.int32()),
                ("status", pa.int32()),
                ("a", ftype),
                ("mass", ftype),
                ("Gmass", ftype),
                ("radius", ftype),
                ("rhill", ftype),
            ]
        )

        # Capture CB t=0 baselines for cb_GM0 / cb_R0 / cb_L0
        cb_gm0 = float(_read_nc_var_slice(nc.variables["Gmass"], axis_slices={"time": 0, "name": cb_raw_idx}))
        cb_rad0 = (
            float(_read_nc_var_slice(nc.variables["radius"], axis_slices={"time": 0, "name": cb_raw_idx}))
            if has_radius
            else float(param.get("CHK_RMIN", 0.0))
        )
        if not np.isfinite(cb_rad0):
            cb_rad0 = float(param.get("CHK_RMIN", 0.0))
        cb_mass0 = (
            float(_read_nc_var_slice(nc.variables["mass"], axis_slices={"time": 0, "name": cb_raw_idx}))
            if has_mass
            else (cb_gm0 / gu if gu > 0 else cb_gm0)
        )
        if not np.isfinite(cb_mass0):
            cb_mass0 = cb_gm0 / gu if gu > 0 else cb_gm0
        if has_rot:
            cb_ip0 = np.nan_to_num(
                np.asarray(_read_nc_var_slice(nc.variables["Ip"], axis_slices={"time": 0, "name": cb_raw_idx}), dtype=np.float64),
                nan=0.0,
            )
            cb_rot0 = np.nan_to_num(
                np.asarray(_read_nc_var_slice(nc.variables["rot"], axis_slices={"time": 0, "name": cb_raw_idx}), dtype=np.float64),
                nan=0.0,
            )
            cb_L0 = cb_ip0[2] * cb_mass0 * (cb_rad0**2) * cb_rot0 * (np.pi / 180.0)
        else:
            cb_L0 = np.zeros(3, dtype=np.float64)

        # Track whether each body is active at the final frame (for bodies.arrows status)
        ever_active_last_frame = np.zeros(len(valid_body_idx), dtype=bool)
        pl_offset = 0
        tp_offset = 0
        seed_offset = 0

        seed_sink = pa.OSFile(str(out_dir / "seed_states.arrows"), "wb") if is_ringmoons else None
        seed_writer = pa_ipc.new_stream(seed_sink, seed_schema) if seed_sink is not None else None
        cons_sink = pa.OSFile(str(out_dir / "conservation.arrows"), "wb") if has_energy else None
        cons_writer = pa_ipc.new_stream(cons_sink, conservation_schema) if cons_sink is not None else None
        if has_energy:
            _write_arrow_stream(out_dir / "ledger.arrows", ledger_schema.empty_table())
        try:
            with (
                pa.OSFile(str(out_dir / "frames.arrows"), "wb") as fr_sink,
                pa_ipc.new_stream(fr_sink, frames_schema) as fr_writer,
                pa.OSFile(str(out_dir / "pl_states.arrows"), "wb") as pl_sink,
                pa_ipc.new_stream(pl_sink, pl_schema) as pl_writer,
                pa.OSFile(str(out_dir / "tp_states.arrows"), "wb") as tp_sink,
                pa_ipc.new_stream(tp_sink, tp_schema) as tp_writer,
            ):
                for t0 in range(0, nt, batch_frames):
                    t1 = min(nt, t0 + batch_frames)
                    nb_t = t1 - t0
                    t_slice = slice(t0, t1)

                    times_b = np.asarray(nc.variables["time"][t_slice], dtype=np.float64)
                    gm_full = np.asarray(
                        _read_nc_var_slice(nc.variables["Gmass"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                        dtype=np.float64,
                    )[:, valid_body_idx]
                    mass_full = (
                        np.asarray(
                            _read_nc_var_slice(nc.variables["mass"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                            dtype=np.float64,
                        )[:, valid_body_idx]
                        if has_mass
                        else (gm_full / gu if gu > 0 else gm_full)
                    )
                    rad_full = (
                        np.asarray(
                            _read_nc_var_slice(nc.variables["radius"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                            dtype=np.float64,
                        )[:, valid_body_idx]
                        if has_radius
                        else None
                    )
                    rhill_full = (
                        np.asarray(
                            _read_nc_var_slice(nc.variables["rhill"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                            dtype=np.float64,
                        )[:, valid_body_idx]
                        if has_rhill
                        else np.zeros_like(gm_full)
                    )
                    stat_full = (
                        np.asarray(
                            _read_nc_var_slice(nc.variables["status"], axis_slices={"time": t_slice}, target_dims=("time", "name")),
                            dtype=np.int64,
                        )[:, valid_body_idx]
                        if has_status
                        else None
                    )
                    rh_full = (
                        np.asarray(
                            _read_nc_var_slice(
                                nc.variables["rh"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")
                            ),
                            dtype=np.float64,
                        )[:, valid_body_idx, :]
                        if has_xv_in_nc
                        else None
                    )
                    vh_full = (
                        np.asarray(
                            _read_nc_var_slice(
                                nc.variables["vh"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")
                            ),
                            dtype=np.float64,
                        )[:, valid_body_idx, :]
                        if has_xv_in_nc
                        else None
                    )
                    pvh_full = (
                        np.asarray(
                            _read_nc_var_slice(
                                nc.variables["gr_pseudo_vh"],
                                axis_slices={"time": t_slice},
                                target_dims=("time", "name", "space"),
                            ),
                            dtype=np.float64,
                        )[:, valid_body_idx, :]
                        if has_gr
                        else None
                    )
                    Ip_full = (
                        np.asarray(
                            _read_nc_var_slice(
                                nc.variables["Ip"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")
                            ),
                            dtype=np.float64,
                        )[:, valid_body_idx, :]
                        if has_rot
                        else None
                    )
                    rot_full = (
                        np.asarray(
                            _read_nc_var_slice(
                                nc.variables["rot"], axis_slices={"time": t_slice}, target_dims=("time", "name", "space")
                            ),
                            dtype=np.float64,
                        )[:, valid_body_idx, :]
                        if has_rot
                        else None
                    )
                    el_full: dict[str, np.ndarray] = {}
                    if write_el or is_ringmoons or not has_xv_in_nc:
                        needed_els = _EL_COLS if (write_el or not has_xv_in_nc) else ("a",)
                        for k in needed_els:
                            if k in nc.variables:
                                el_full[k] = np.asarray(
                                    _read_nc_var_slice(
                                        nc.variables[k], axis_slices={"time": t_slice}, target_dims=("time", "name")
                                    ),
                                    dtype=np.float64,
                                )[:, valid_body_idx]
                        if write_el:
                            el_full["cape"], el_full["capf"] = split_anomalies(el_full["e"], el_full["cape"], el_full.get("capf"))

                    # Determine active bodies per frame (non-NaN kinematics or valid status)
                    if rh_full is not None:
                        kin_valid = np.isfinite(rh_full[:, :, 0])
                    elif "a" in el_full:
                        kin_valid = np.isfinite(el_full["a"])
                    else:
                        kin_valid = np.isfinite(gm_full)

                    if stat_full is not None:
                        stat_active = (stat_full >= 0) & (stat_full > _NF90_FILL_INT_THRESHOLD)
                        active_non_cb = (
                            (~is_cb_slot[None, :]) & (kin_valid | (is_seed_slot[None, :] & np.isfinite(gm_full))) & stat_active
                        )
                    else:
                        active_non_cb = (~is_cb_slot[None, :]) & (kin_valid | (is_seed_slot[None, :] & np.isfinite(gm_full)))

                    seed_mask = active_non_cb & is_seed_slot[None, :]
                    tp_mask = active_non_cb & (~is_seed_slot[None, :]) & (is_tp_slot[None, :] | ~np.isfinite(gm_full))
                    pl_mask = active_non_cb & (~is_seed_slot[None, :]) & (~tp_mask)

                    if t1 == nt:
                        ever_active_last_frame = (pl_mask[-1] | tp_mask[-1] | seed_mask[-1] | is_cb_slot).copy()

                    npl_arr = np.sum(pl_mask, axis=1, dtype=np.int32)
                    ntp_arr = np.sum(tp_mask, axis=1, dtype=np.int32)
                    nseed_arr = np.sum(seed_mask, axis=1, dtype=np.int32)

                    pl_offs = np.empty(nb_t, dtype=np.int64)
                    tp_offs = np.empty(nb_t, dtype=np.int64)
                    seed_offs = np.empty(nb_t, dtype=np.int64)
                    for fi in range(nb_t):
                        pl_offs[fi] = pl_offset
                        tp_offs[fi] = tp_offset
                        seed_offs[fi] = seed_offset
                        pl_offset += int(npl_arr[fi])
                        tp_offset += int(ntp_arr[fi])
                        seed_offset += int(nseed_arr[fi])

                    # Central body per-frame columns
                    cb_gm_b = np.nan_to_num(gm_full[:, cb_pos], nan=cb_gm0)
                    cb_mass_b = np.nan_to_num(mass_full[:, cb_pos], nan=cb_mass0)
                    cb_rad_b = (
                        np.nan_to_num(rad_full[:, cb_pos], nan=cb_rad0)
                        if rad_full is not None
                        else np.full(nb_t, cb_rad0, dtype=np.float64)
                    )
                    cb_j2_b = _read_nc_scalar_or_time(nc.variables["j2rp2"], t0, t1) if "j2rp2" in nc.variables else np.zeros(nb_t)
                    cb_j4_b = _read_nc_scalar_or_time(nc.variables["j4rp4"], t0, t1) if "j4rp4" in nc.variables else np.zeros(nb_t)
                    cb_j2_b = np.nan_to_num(cb_j2_b, nan=0.0)
                    cb_j4_b = np.nan_to_num(cb_j4_b, nan=0.0)

                    # Reconstruct cb_rb, cb_vb from heliocentric massive-body positions & velocities for exact barycentric restarts
                    cb_rb_b = np.zeros((nb_t, 3), dtype=np.float64)
                    cb_vb_b = np.zeros((nb_t, 3), dtype=np.float64)
                    if rh_full is not None and vh_full is not None:
                        for fi in range(nb_t):
                            pl_k = np.nonzero(pl_mask[fi])[0]
                            if len(pl_k) > 0:
                                m_pl = np.nan_to_num(mass_full[fi, pl_k], nan=0.0)
                                m_tot = cb_mass_b[fi] + float(np.sum(m_pl))
                                if m_tot > 0.0:
                                    cb_rb_b[fi] = (
                                        -np.sum(m_pl[:, None] * np.nan_to_num(rh_full[fi, pl_k, :], nan=0.0), axis=0) / m_tot
                                    )
                                    cb_vb_b[fi] = (
                                        -np.sum(m_pl[:, None] * np.nan_to_num(vh_full[fi, pl_k, :], nan=0.0), axis=0) / m_tot
                                    )

                    fr_arrs: list[Any] = [
                        pa.array(np.arange(t0, t1, dtype=np.int64), type=pa.int64()),
                        pa.array(times_b.astype(np_ftype), type=ftype),
                        pa.array(npl_arr, type=pa.int32()),
                        pa.array(ntp_arr, type=pa.int32()),
                        pa.array(pl_offs, type=pa.int64()),
                        pa.array(tp_offs, type=pa.int64()),
                    ]
                    if has_nplm:
                        nplm_b = np.asarray(nc.variables["nplm"][t_slice], dtype=np.int32)
                        fr_arrs.append(pa.array(nplm_b, type=pa.int32()))
                    if is_ringmoons:
                        fr_arrs.append(pa.array(nseed_arr, type=pa.int32()))
                        fr_arrs.append(pa.array(seed_offs, type=pa.int64()))
                    fr_arrs.extend(
                        [
                            pa.array(np.full(nb_t, int(ids_valid[cb_pos]), dtype=np.int32), type=pa.int32()),
                            pa.array(cb_gm_b.astype(np_ftype), type=ftype),
                            pa.array(cb_mass_b.astype(np_ftype), type=ftype),
                            pa.array(cb_rad_b.astype(np_ftype), type=ftype),
                            _pa_fixed_list_array(cb_rb_b, ftype),
                            _pa_fixed_list_array(cb_vb_b, ftype),
                            pa.array(cb_j2_b.astype(np_ftype), type=ftype),
                            pa.array(cb_j4_b.astype(np_ftype), type=ftype),
                        ]
                    )
                    if has_energy or has_radius:
                        fr_arrs.extend(
                            [
                                pa.array(np.full(nb_t, cb_gm0, dtype=np_ftype), type=ftype),
                                pa.array((cb_gm_b - cb_gm0).astype(np_ftype), type=ftype),
                                pa.array(np.full(nb_t, cb_rad0, dtype=np_ftype), type=ftype),
                                pa.array((cb_rad_b - cb_rad0).astype(np_ftype), type=ftype),
                            ]
                        )
                    if has_rot and Ip_full is not None and rot_full is not None:
                        cb_ip_b = np.nan_to_num(Ip_full[:, cb_pos, :], nan=0.0)
                        cb_rot_b = np.nan_to_num(rot_full[:, cb_pos, :], nan=0.0)
                        cb_rotphase_b = (
                            np.nan_to_num(_read_nc_scalar_or_time(nc.variables["rotphase"], t0, t1), nan=0.0)
                            if "rotphase" in nc.variables
                            else np.zeros(nb_t, dtype=np.float64)
                        )
                        cb_L_b = (cb_ip_b[:, 2:3] * cb_mass_b[:, None] * (cb_rad_b[:, None] ** 2)) * cb_rot_b * (np.pi / 180.0)
                        cb_L0_b = np.repeat(cb_L0[None, :], nb_t, axis=0)
                        fr_arrs.extend(
                            [
                                _pa_fixed_list_array(cb_ip_b, ftype),
                                _pa_fixed_list_array(cb_rot_b, ftype),
                                pa.array(cb_rotphase_b.astype(np_ftype), type=ftype),
                                _pa_fixed_list_array(cb_L0_b, ftype),
                                _pa_fixed_list_array(cb_L_b - cb_L0_b, ftype),
                            ]
                        )
                    if cons_writer is not None:
                        cons_arrs: list[Any] = [
                            pa.array(np.arange(t0, t1, dtype=np.int64), type=pa.int64()),
                            pa.array(times_b.astype(np_ftype), type=ftype),
                        ]
                        for scol in ("KE_orbit", "KE_rot", "PE", "BE", "TE", "E_collisions", "E_untracked", "GMescape"):
                            sv = (
                                np.nan_to_num(_read_nc_scalar_or_time(nc.variables[scol], t0, t1), nan=0.0)
                                if scol in nc.variables
                                else np.zeros(nb_t, dtype=np.float64)
                            )
                            cons_arrs.append(pa.array(sv.astype(np_ftype), type=ftype))
                        cons_arrs.append(pa.array(np.full(nb_t, np.nan, dtype=np_ftype), type=ftype))  # GMbodies
                        for vcol in ("L_orbit", "L_rot", "L_escape"):
                            if vcol in nc.variables:
                                vv = np.nan_to_num(
                                    np.asarray(
                                        _read_nc_var_slice(
                                            nc.variables[vcol], axis_slices={"time": t_slice}, target_dims=("time", "space")
                                        ),
                                        dtype=np.float64,
                                    ),
                                    nan=0.0,
                                )
                            else:
                                vv = np.zeros((nb_t, 3), dtype=np.float64)
                            cons_arrs.append(_pa_fixed_list_array(vv, ftype))
                        cons_writer.write_batch(pa.RecordBatch.from_arrays(cons_arrs, schema=conservation_schema))

                    fr_writer.write_batch(pa.RecordBatch.from_arrays(fr_arrs, schema=frames_schema))

                    # Active massive bodies batch
                    pl_t_idx, pl_b_idx = np.nonzero(pl_mask)
                    if len(pl_b_idx) > 0:
                        pl_stat = (
                            stat_full[pl_t_idx, pl_b_idx].astype(np.int32)
                            if stat_full is not None
                            else np.zeros(len(pl_b_idx), dtype=np.int32)
                        )
                        pl_arrs: list[Any] = [
                            pa.array(ids_valid[pl_b_idx], type=pa.int32()),
                            pa.array(pl_stat, type=pa.int32()),
                            pa.array(np.nan_to_num(gm_full[pl_t_idx, pl_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                            pa.array(np.nan_to_num(mass_full[pl_t_idx, pl_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                            pa.array(np.nan_to_num(rhill_full[pl_t_idx, pl_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                        ]
                        if has_radius and rad_full is not None:
                            pl_arrs.append(
                                pa.array(np.nan_to_num(rad_full[pl_t_idx, pl_b_idx], nan=0.0).astype(np_ftype), type=ftype)
                            )
                        if write_xv and rh_full is not None and vh_full is not None:
                            pl_arrs.append(_pa_fixed_list_array(rh_full[pl_t_idx, pl_b_idx, :], ftype))
                            pl_arrs.append(_pa_fixed_list_array(vh_full[pl_t_idx, pl_b_idx, :], ftype))
                            if has_gr and pvh_full is not None:
                                pl_arrs.append(_pa_fixed_list_array(np.nan_to_num(pvh_full[pl_t_idx, pl_b_idx, :], nan=0.0), ftype))
                        if write_el:
                            for k in _EL_COLS:
                                pl_arrs.append(pa.array(el_full[k][pl_t_idx, pl_b_idx].astype(np_ftype), type=ftype))
                        if has_rot and Ip_full is not None and rot_full is not None:
                            pl_arrs.append(_pa_fixed_list_array(np.nan_to_num(Ip_full[pl_t_idx, pl_b_idx, :], nan=0.0), ftype))
                            pl_arrs.append(_pa_fixed_list_array(np.nan_to_num(rot_full[pl_t_idx, pl_b_idx, :], nan=0.0), ftype))
                        pl_writer.write_batch(pa.RecordBatch.from_arrays(pl_arrs, schema=pl_schema))

                    # Active test particles batch
                    tp_t_idx, tp_b_idx = np.nonzero(tp_mask)
                    if len(tp_b_idx) > 0:
                        tp_stat = (
                            stat_full[tp_t_idx, tp_b_idx].astype(np.int32)
                            if stat_full is not None
                            else np.zeros(len(tp_b_idx), dtype=np.int32)
                        )
                        tp_arrs: list[Any] = [
                            pa.array(ids_valid[tp_b_idx], type=pa.int32()),
                            pa.array(tp_stat, type=pa.int32()),
                        ]
                        if write_xv and rh_full is not None and vh_full is not None:
                            tp_arrs.append(_pa_fixed_list_array(rh_full[tp_t_idx, tp_b_idx, :], ftype))
                            tp_arrs.append(_pa_fixed_list_array(vh_full[tp_t_idx, tp_b_idx, :], ftype))
                            if has_gr and pvh_full is not None:
                                tp_arrs.append(_pa_fixed_list_array(np.nan_to_num(pvh_full[tp_t_idx, tp_b_idx, :], nan=0.0), ftype))
                        if write_el:
                            for k in _EL_COLS:
                                tp_arrs.append(pa.array(el_full[k][tp_t_idx, tp_b_idx].astype(np_ftype), type=ftype))
                        tp_writer.write_batch(pa.RecordBatch.from_arrays(tp_arrs, schema=tp_schema))

                    # Optional Ringmoons seeds batch
                    if seed_writer is not None:
                        s_t_idx, s_b_idx = np.nonzero(seed_mask)
                        if len(s_b_idx) > 0:
                            s_stat = (
                                stat_full[s_t_idx, s_b_idx].astype(np.int32)
                                if stat_full is not None
                                else np.zeros(len(s_b_idx), dtype=np.int32)
                            )
                            s_a = (
                                np.nan_to_num(el_full["a"][s_t_idx, s_b_idx], nan=0.0)
                                if "a" in el_full
                                else np.zeros(len(s_b_idx), dtype=np.float64)
                            )
                            s_rad = (
                                np.nan_to_num(rad_full[s_t_idx, s_b_idx], nan=0.0)
                                if rad_full is not None
                                else np.zeros(len(s_b_idx), dtype=np.float64)
                            )
                            seed_writer.write_batch(
                                pa.RecordBatch.from_arrays(
                                    [
                                        pa.array(ids_valid[s_b_idx], type=pa.int32()),
                                        pa.array(s_stat, type=pa.int32()),
                                        pa.array(s_a.astype(np_ftype), type=ftype),
                                        pa.array(np.nan_to_num(mass_full[s_t_idx, s_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                                        pa.array(np.nan_to_num(gm_full[s_t_idx, s_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                                        pa.array(s_rad.astype(np_ftype), type=ftype),
                                        pa.array(np.nan_to_num(rhill_full[s_t_idx, s_b_idx], nan=0.0).astype(np_ftype), type=ftype),
                                    ],
                                    schema=seed_schema,
                                )
                            )
        finally:
            if seed_writer is not None:
                seed_writer.close()
            if seed_sink is not None:
                seed_sink.close()
            if cons_writer is not None:
                cons_writer.close()
            if cons_sink is not None:
                cons_sink.close()

        # Write persistent bodies.arrows registry
        nb_valid = len(valid_body_idx)

        def _body_1d_float(vname: str, default: float) -> np.ndarray:
            if vname not in nc.variables:
                return np.full(nb_valid, default, dtype=np.float64)
            var = nc.variables[vname]
            if "time" in var.dimensions:
                # Take first finite value across time (or time=0)
                arr = np.asarray(_read_nc_var_slice(var, axis_slices={"time": 0}, target_dims=("name",)), dtype=np.float64)[
                    valid_body_idx
                ]
            else:
                arr = np.asarray(var[:], dtype=np.float64)[valid_body_idx]
            return np.where(np.isfinite(arr), arr, default)

        def _body_vec3(vname: str) -> np.ndarray:
            if vname not in nc.variables:
                return np.zeros((nb_valid, 3), dtype=np.float64)
            var = nc.variables[vname]
            if "time" in var.dimensions:
                arr = np.asarray(_read_nc_var_slice(var, axis_slices={"time": 0}, target_dims=("name", "space")), dtype=np.float64)[
                    valid_body_idx, :
                ]
            else:
                arr = np.asarray(_read_nc_var_slice(var, target_dims=("name", "space")), dtype=np.float64)[valid_body_idx, :]
            return np.nan_to_num(arr, nan=0.0)

        origin_types = (
            [s if s else "Initial conditions" for s in np.array(_decode_nc_strings(nc.variables["origin_type"][:]))[valid_body_idx]]
            if "origin_type" in nc.variables
            else ["Initial conditions"] * nb_valid
        )
        fmax = float(np.finfo(np_ftype).max)
        origin_times = np.clip(_body_1d_float("origin_time", t0_val), -fmax, fmax)
        discard_times = np.clip(_body_1d_float("discard_time", fmax), -fmax, fmax)
        origin_rh = np.clip(_body_vec3("origin_rh"), -fmax, fmax)
        origin_vh = np.clip(_body_vec3("origin_vh"), -fmax, fmax)
        discard_rh = np.clip(_body_vec3("discard_rh"), -fmax, fmax)
        discard_vh = np.clip(_body_vec3("discard_vh"), -fmax, fmax)

        if "discard_body_id" in nc.variables:
            dbid_raw = np.asarray(nc.variables["discard_body_id"][:], dtype=np.int64)[valid_body_idx]
            discard_body_ids = np.where(dbid_raw >= 0, dbid_raw, -1).astype(np.int32)
        else:
            discard_body_ids = np.full(nb_valid, -1, dtype=np.int32)

        if "collision_id" in nc.variables and "name" in nc.variables["collision_id"].dimensions:
            ocid_raw = np.asarray(nc.variables["collision_id"][:], dtype=np.int64)[valid_body_idx]
            orig_cids = np.where(ocid_raw > 0, ocid_raw, 0).astype(np.int32)
        else:
            orig_cids = np.zeros(nb_valid, dtype=np.int32)

        parent_ids = np.full(nb_valid, -1, dtype=np.int32)
        disc_cids = np.zeros(nb_valid, dtype=np.int32)
        for pos, bid in enumerate(ids_valid):
            b = int(bid)
            if orig_cids[pos] == 0 and b in origin_cid_map:
                orig_cids[pos] = origin_cid_map[b]
            if b in parent_map:
                parent_ids[pos] = parent_map[b]
            if b in discard_cid_map:
                disc_cids[pos] = discard_cid_map[b]

        statuses = [
            "ACTIVE" if (ever_active_last_frame[pos] and discard_times[pos] >= float(np.finfo(np_ftype).max) * 0.5) else "INACTIVE"
            for pos in range(nb_valid)
        ]

        resolved_ptypes = []
        for pos in range(nb_valid):
            if ptypes_valid[pos]:
                resolved_ptypes.append(ptypes_valid[pos])
            elif pos == cb_pos:
                resolved_ptypes.append(constants.CB_TYPE_NAME)
            elif is_tp_slot[pos]:
                resolved_ptypes.append(constants.TP_TYPE_NAME)
            else:
                resolved_ptypes.append(constants.PL_TYPE_NAME)

        b_cols: list[tuple[str, Any]] = [
            ("id", pa.array(ids_valid, type=pa.int32())),
            ("name", pa.array(names_valid, type=pa.string())),
            ("particle_type", pa.array(resolved_ptypes, type=pa.string())),
            ("status", pa.array(statuses, type=pa.string())),
            ("parent_id", pa.array(parent_ids, type=pa.int32())),
            ("origin_collision_id", pa.array(orig_cids, type=pa.int32())),
            ("origin_type", pa.array(origin_types, type=pa.string())),
            ("origin_time", pa.array(origin_times.astype(np_ftype), type=ftype)),
            ("origin_rh", _pa_fixed_list_array(origin_rh, ftype)),
            ("origin_vh", _pa_fixed_list_array(origin_vh, ftype)),
            ("discard_collision_id", pa.array(disc_cids, type=pa.int32())),
            ("discard_body_id", pa.array(discard_body_ids, type=pa.int32())),
            ("discard_time", pa.array(discard_times.astype(np_ftype), type=ftype)),
            ("discard_rh", _pa_fixed_list_array(discard_rh, ftype)),
            ("discard_vh", _pa_fixed_list_array(discard_vh, ftype)),
        ]
        if has_yark:
            for col in ("albedo", "emissivity", "rot_k", "gamma"):
                b_cols.append((col, pa.array(_body_1d_float(col, 0.0).astype(np_ftype), type=ftype)))
        if has_tides:
            for col in ("k2", "Q"):
                b_cols.append((col, pa.array(_body_1d_float(col, 0.0).astype(np_ftype), type=ftype)))

        b_tbl = pa.table(dict(b_cols))
        with pa.OSFile(str(out_dir / "bodies.arrows"), "wb") as sink, pa_ipc.new_stream(sink, b_tbl.schema) as writer:
            writer.write_table(b_tbl)

        # Optional spherical harmonics c_lm.arrows
        if has_clm:
            clm_var = nc.variables["c_lm"]
            clm_dims = tuple(clm_var.dimensions)
            if "time" in clm_dims:
                clm_arr = np.asarray(_read_nc_var_slice(clm_var, axis_slices={"time": 0}), dtype=np.float64)
                rem_dims = [d for d in clm_dims if d != "time"]
            else:
                clm_arr = np.asarray(clm_var[:], dtype=np.float64)
                rem_dims = list(clm_dims)
            if set(rem_dims) == {"sign", "l", "m"}:
                clm_arr = np.transpose(clm_arr, [rem_dims.index("sign"), rem_dims.index("l"), rem_dims.index("m")])
            nsign, l_max, m_max = clm_arr.shape
            s_l, l_l, m_l, v_l = [], [], [], []
            for s_i in range(nsign):
                for l_i in range(l_max):
                    for m_i in range(m_max):
                        s_l.append(s_i + 1)
                        l_l.append(l_i)
                        m_l.append(m_i)
                        v_l.append(float(clm_arr[s_i, l_i, m_i]))
            clm_tbl = pa.table(
                {
                    "sign_idx": pa.array(s_l, type=pa.int32()),
                    "l": pa.array(l_l, type=pa.int32()),
                    "m": pa.array(m_l, type=pa.int32()),
                    "c_lm": pa.array(v_l, type=pa.float64()),
                }
            )
            with pa.OSFile(str(out_dir / "c_lm.arrows"), "wb") as sink, pa_ipc.new_stream(sink, clm_tbl.schema) as writer:
                writer.write_table(clm_tbl)

    return {
        "n_frames": nt,
        "n_bodies": nb_valid,
        "n_collisions": n_collisions,
        "n_encounter_frames": n_enc_frames,
        "n_ring_frames": n_ring_frames,
    }


def _verify_migrated_dataset(
    legacy_info: LegacySimulationInfo,
    data_dir: Path | None,
    init_cond_dir: Path | None,
    *,
    out_type: str,
) -> None:
    """Verify migrated Arrow datasets match the source NetCDF4 files on frame counts, timestamps, and sample kinematics."""
    netCDF4 = _import_netcdf4()

    rtol = 1e-5 if out_type == "ARROW_FLOAT" else 1e-11
    atol = 1e-6 if out_type == "ARROW_FLOAT" else 1e-13

    if data_dir is not None and legacy_info.data_nc is not None:
        with SwiftestArrowStore(data_dir) as store, netCDF4.Dataset(legacy_info.data_nc, "r") as nc:
            nc.set_auto_mask(False)
            frames = store.frames
            nc_times = np.asarray(nc.variables["time"][:], dtype=np.float64)
            ar_times = np.asarray(frames["time"], dtype=np.float64)
            if len(ar_times) != len(nc_times):
                raise RuntimeError(f"Frame count mismatch: NetCDF has {len(nc_times)}, Arrow has {len(ar_times)}")
            if not np.allclose(ar_times, nc_times, rtol=rtol, atol=atol):
                raise RuntimeError("Timestamp mismatch between legacy data.nc and migrated frames.arrows")

            # Verify first and last frame active body positions when rh is present
            if "rh" in nc.variables and "rh" in frames["pl"].fields:
                ids_raw = np.asarray(nc.variables["id"][:], dtype=np.int64)
                ptypes_raw = (
                    _decode_nc_strings(nc.variables["particle_type"][:]) if "particle_type" in nc.variables else [""] * len(ids_raw)
                )
                id_to_nc_idx = {int(bid): idx for idx, bid in enumerate(ids_raw) if bid >= 0}
                for t_idx in {0, len(nc_times) - 1}:
                    rh_nc = np.asarray(
                        _read_nc_var_slice(nc.variables["rh"], axis_slices={"time": t_idx}, target_dims=("name", "space")),
                        dtype=np.float64,
                    )
                    for grp_name in ("pl", "tp"):
                        grp = frames[grp_name][t_idx]
                        if len(grp) == 0 or "rh" not in grp.fields:
                            continue
                        g_ids = np.asarray(grp["id"], dtype=np.int64)
                        g_rh = np.column_stack([np.asarray(grp["rh"].x), np.asarray(grp["rh"].y), np.asarray(grp["rh"].z)])
                        for row_i, bid in enumerate(g_ids):
                            nc_i = id_to_nc_idx.get(int(bid))
                            if nc_i is None or ptypes_raw[nc_i] == constants.CB_TYPE_NAME:
                                continue
                            if not np.allclose(g_rh[row_i], rh_nc[nc_i], rtol=rtol, atol=atol):
                                raise RuntimeError(
                                    f"Position mismatch at frame {t_idx} for body id={bid}: "
                                    f"Arrow={g_rh[row_i]} vs NetCDF={rh_nc[nc_i]}"
                                )

            if legacy_info.collisions_nc is not None:
                with netCDF4.Dataset(legacy_info.collisions_nc, "r") as cnc:
                    cnc.set_auto_mask(False)
                    cids = (
                        np.asarray(cnc.variables["collision_id"][:], dtype=np.int64)
                        if "collision_id" in cnc.variables
                        else np.empty(0)
                    )
                    expected_c = int(np.sum(cids > 0))
                actual_c = len(store.collision_tree)
                if actual_c != expected_c:
                    raise RuntimeError(f"Collision count mismatch: NetCDF has {expected_c}, Arrow has {actual_c}")

            if legacy_info.encounters_nc is not None:
                with netCDF4.Dataset(legacy_info.encounters_nc, "r") as enc:
                    expected_ef = len(enc.dimensions["time"]) if "time" in enc.dimensions else 0
                actual_ef = len(store.encounter_log.trajectory)
                if actual_ef != expected_ef:
                    raise RuntimeError(f"Encounter frame count mismatch: NetCDF has {expected_ef}, Arrow has {actual_ef}")

            if legacy_info.ring_nc is not None:
                with netCDF4.Dataset(legacy_info.ring_nc, "r") as rnc:
                    expected_rf = len(rnc.dimensions["time"]) if "time" in rnc.dimensions else 1
                actual_rf = 0 if store.ring is None else int(store.ring.sizes["time"])
                if actual_rf != expected_rf:
                    raise RuntimeError(f"Ring frame count mismatch: NetCDF has {expected_rf}, Arrow has {actual_rf}")

    if init_cond_dir is not None and legacy_info.init_cond_nc is not None:
        with SwiftestArrowStore(init_cond_dir) as ic_store:
            if len(ic_store.frames) != 1:
                raise RuntimeError(f"Migrated init_cond.swiftest expected 1 frame, got {len(ic_store.frames)}")


def _rewrite_param_file_text(
    text: str,
    *,
    in_type: str,
    out_type: str,
    out_form: str,
    ic_name: str,
    data_name: str,
    old_data_name: str | None,
    has_ring: bool,
) -> str:
    """
    Update NetCDF4 keys in a Swiftest parameter file while preserving all comments and unrelated parameters. The removed
    integrator names ringmoons and ringmoons-symba become SYMBA with RINGMOONS (and RINGMOONS_CONVERSIONS) set.
    """
    # Detect whether this param file is a RESTART file (so NC_IN should point to data.swiftest!)
    is_restart = bool(re.search(r"^\s*RESTART\s+(?:T|TRUE|YES|Y|\.TRUE\.)\b", text, flags=re.IGNORECASE | re.MULTILINE))

    # Files from before the Ringmoons extension name the integrator ringmoons (SyMBA with a ring) or ringmoons-symba (and
    # conversions between seeds and bodies): they become SYMBA with RINGMOONS, unless the file sets those keys itself
    given_keys = {ln.split()[0].upper() for ln in text.splitlines() if ln.split() and not ln.strip().startswith("!")}
    added_lines: list[str] = []

    lines = text.splitlines(keepends=True)
    new_lines: list[str] = []
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("!"):
            new_lines.append(line)
            continue

        # Preserve trailing inline comment and line ending
        eol = "\r\n" if line.endswith("\r\n") else ("\n" if line.endswith("\n") else "")
        body = line[: -len(eol)] if eol else line
        comment = ""
        if "!" in body:
            idx = body.index("!")
            comment = body[idx:]
            body = body[:idx]

        tokens = body.split()
        if len(tokens) >= 2:
            key = tokens[0].upper()
            val = tokens[1]
            replacement: str | None = None
            if key == "IN_TYPE" and _is_netcdf_type(val):
                replacement = in_type
            elif key == "OUT_TYPE" and _is_netcdf_type(val):
                replacement = out_type
            elif key == "OUT_FORM" and val.upper() in {"XV", "XVEL", "EL"}:
                replacement = out_form
            elif key == "NC_IN" and val.lower().endswith(".nc"):
                if is_restart or (old_data_name is not None and Path(val).name == old_data_name):
                    replacement = data_name
                else:
                    replacement = ic_name
            elif key == "BIN_OUT" and val.lower().endswith(".nc"):
                replacement = data_name
            elif key == "RING_FILE" and has_ring and val.lower().endswith(".nc"):
                replacement = data_name if is_restart else ic_name
            elif key == "INTEGRATOR" and val.upper().replace("_", "-") in {"RINGMOONS", "RINGMOONS-SYMBA"}:
                replacement = "SYMBA"
                if "RINGMOONS" not in given_keys:
                    added_lines.append("RINGMOONS T")
                if "RINGMOONS_CONVERSIONS" not in given_keys:
                    added_lines.append(f"RINGMOONS_CONVERSIONS {'T' if val.upper() != 'RINGMOONS' else 'F'}")

            if replacement is not None:
                # Preserve spacing between key and value
                m = re.match(r"^(\s*\S+\s+)(\S+)(.*)$", body)
                if m:
                    new_lines.append(f"{m.group(1)}{replacement}{m.group(3)}{comment}{eol}")
                    continue

        new_lines.append(line)
    if added_lines:
        eol = "\r\n" if text.endswith("\r\n") else "\n"
        if new_lines and not new_lines[-1].endswith(("\n", "\r")):
            new_lines[-1] += eol
        new_lines.extend(f"{ln}{eol}" for ln in added_lines)
    return "".join(new_lines)


def _atomic_replace_dir(staging_dir: Path, target_dir: Path) -> None:
    """Replace ``target_dir`` with ``staging_dir``, keeping the old copy until the new one is in place."""
    replace_dir(staging_dir, target_dir)


def migrate_simulation(
    simdir: os.PathLike | str,
    *,
    output_dir: os.PathLike | str | None = None,
    param_file: str = "param.in",
    output_format: Literal["XV", "XVEL"] = "XV",
    precision: Literal["preserve", "double", "float"] = "preserve",
    update_params: bool = True,
    verify: bool = True,
    remove_legacy: bool = False,
    overwrite: bool = False,
    dry_run: bool = False,
    to_parquet: bool = False,
    batch_frames: int = 128,
    verbose: bool = True,
) -> MigrationReport:
    """
    Migrate a legacy Swiftest NetCDF4 simulation directory to the Swiftest Arrow IPC format.

    Streams ``data.nc`` (plus optional ``init_cond.nc``, ``collisions.nc``, ``encounters.nc``,
    and ``ring.nc``) in bounded frame batches directly into ``data.swiftest/`` and
    ``init_cond.swiftest/``, verifies the converted dataset, optionally rewrites parameter
    files (``param.in``, ``param.restart.in``, ``param.*.in``) so Fortran ``RESTART = T`` works
    directly on the migrated run, and optionally removes the legacy ``.nc`` files after
    verification succeeds.

    Parameters
    ----------
    simdir : path-like
        Source Swiftest simulation directory containing legacy NetCDF4 files.
    output_dir : path-like, optional
        Target directory for migrated Arrow datasets and updated parameter files.
        Defaults to migrating in place inside ``simdir``.
    param_file : str, default "param.in"
        Primary Swiftest parameter file name.
    output_format : {"XV", "XVEL"}, default "XV"
        State columns stored in ``pl_states.arrows`` / ``tp_states.arrows`` (``"XV"`` drops
        redundant orbital elements for maximum space savings; elements are computed lazily in Python).
    precision : {"preserve", "double", "float"}, default "preserve"
        Floating-point precision for Arrow streams. ``"preserve"`` maps ``NETCDF_DOUBLE`` to
        ``ARROW`` and ``NETCDF_FLOAT`` to ``ARROW_FLOAT``.
    update_params : bool, default True
        Rewrite ``IN_TYPE``, ``NC_IN``, ``OUT_TYPE``, ``BIN_OUT``, and ``OUT_FORM`` in
        ``param*.in`` files to point to the migrated Arrow datasets.
    verify : bool, default True
        Read back and cross-check migrated Arrow datasets against the legacy NetCDF4 files
        before finalizing (and before any legacy file deletion).
    remove_legacy : bool, default False
        Delete the legacy ``.nc`` files after migration and verification succeed. Requires ``verify=True``.
        Ignored if ``dry_run=True`` or ``output_dir`` differs from ``simdir``.
    overwrite : bool, default False
        Overwrite existing ``data.swiftest/`` or ``init_cond.swiftest/`` directories if present.
    dry_run : bool, default False
        Inspect legacy files and report what would be migrated without modifying disk.
    to_parquet : bool, default False
        Also export the migrated ``data.swiftest/`` directory to compressed Parquet
        (``data.parquet/``).
    batch_frames : int, default 128
        Number of output frames streamed per Arrow ``RecordBatch`` to keep peak memory bounded.
    verbose : bool, default True
        Print progress and summary messages.

    Returns
    -------
    MigrationReport
        Detailed report of migrated datasets, byte savings, verification status, and cleaned files.
    """
    if remove_legacy and not verify:
        raise ValueError("remove_legacy=True requires verify=True: the legacy files are deleted only after verification")
    _require_arrow_stack()
    src_dir = Path(simdir).resolve()
    dst_dir = Path(output_dir).resolve() if output_dir is not None else src_dir
    out_form_u = str(output_format).strip().upper()
    if out_form_u not in {"XV", "XVEL"}:
        raise ValueError(f"output_format must be 'XV' or 'XVEL', got {output_format!r}")
    if precision not in {"preserve", "double", "float"}:
        raise ValueError(f"precision must be 'preserve', 'double', or 'float', got {precision!r}")

    info = detect_legacy_simulation(src_dir, param_file=param_file)
    if not info.legacy_files:
        report = MigrationReport(
            simdir=src_dir,
            output_dir=dst_dir,
            migrated=False,
            dry_run=dry_run,
            skipped_reason="no legacy NetCDF4 (.nc) files found",
        )
        _log.info(report.summary(), verbose)
        return report

    out_arrow_type = _infer_target_arrow_type(info.out_type, info.data_nc or info.init_cond_nc, precision)
    in_arrow_type = _infer_target_arrow_type(info.in_type, info.init_cond_nc or info.data_nc, precision)

    data_target = dst_dir / "data.swiftest"
    ic_target = dst_dir / "init_cond.swiftest"

    if not overwrite and not dry_run:
        if info.data_nc is not None and is_arrow_dataset_dir(data_target):
            report = MigrationReport(
                simdir=src_dir,
                output_dir=dst_dir,
                migrated=False,
                bytes_before=info.legacy_bytes,
                bytes_after=_dir_size_bytes(data_target) + _dir_size_bytes(ic_target),
                skipped_reason=f"{data_target.name} already exists (pass overwrite=True to replace)",
            )
            _log.info(report.summary(), verbose)
            return report
        if info.data_nc is None and info.init_cond_nc is not None and is_arrow_dataset_dir(ic_target):
            report = MigrationReport(
                simdir=src_dir,
                output_dir=dst_dir,
                migrated=False,
                bytes_before=info.legacy_bytes,
                bytes_after=_dir_size_bytes(ic_target),
                skipped_reason=f"{ic_target.name} already exists (pass overwrite=True to replace)",
            )
            _log.info(report.summary(), verbose)
            return report

    if dry_run:
        report = MigrationReport(
            simdir=src_dir,
            output_dir=dst_dir,
            migrated=False,
            dry_run=True,
            out_type=out_arrow_type,
            out_form=out_form_u,
            bytes_before=info.legacy_bytes,
        )
        _log.info(report.summary(), verbose)
        return report

    dst_dir.mkdir(parents=True, exist_ok=True)
    param: dict[str, Any] = {}
    pfile = src_dir / param_file
    if pfile.is_file():
        param = io.read_swiftest_param(pfile, param={}, verbose=False)
    if "GU" not in param:
        mu2kg = float(param.get("MU2KG", constants.MSun))
        du2m = float(param.get("DU2M", constants.AU2M))
        tu2s = float(param.get("TU2S", constants.YR2S))
        param["GU"] = constants.GC * mu2kg * (tu2s**2) / (du2m**3)

    datasets_written: list[Path] = []
    stats = {"n_frames": 0, "n_bodies": 0, "n_collisions": 0, "n_encounter_frames": 0, "n_ring_frames": 0}
    migrated_data_dir: Path | None = None
    migrated_ic_dir: Path | None = None

    # 1. Migrate data.nc (+ companion collisions.nc, encounters.nc, ring.nc) via atomic staging directory
    if info.data_nc is not None:
        staging_data = dst_dir / ".data.swiftest.migrating"
        if staging_data.exists():
            shutil.rmtree(staging_data)
        staging_data.mkdir(parents=True, exist_ok=True)
        try:
            stats = _migrate_data_nc(
                info.data_nc,
                staging_data,
                param=param,
                out_type=out_arrow_type,
                out_form=out_form_u,
                ring_nc=info.ring_nc,
                collisions_nc=info.collisions_nc,
                encounters_nc=info.encounters_nc,
                batch_frames=batch_frames,
            )
            rebuild_arrow_gmbodies(staging_data, verbose=verbose)
            _atomic_replace_dir(staging_data, data_target)
            migrated_data_dir = data_target
            datasets_written.append(data_target)
        except Exception:
            if staging_data.exists():
                shutil.rmtree(staging_data)
            raise

    # 2. Migrate init_cond.nc (+ t=0 ring.nc if Ringmoons) via atomic staging directory
    if info.init_cond_nc is not None:
        import xarray as xr

        staging_ic = dst_dir / ".init_cond.swiftest.migrating"
        if staging_ic.exists():
            shutil.rmtree(staging_ic)
        try:
            with xr.open_dataset(info.init_cond_nc, mask_and_scale=False) as raw_ic:
                raw_ic.load()
                ic_param = param.copy()
                ic_param["OUT_TYPE"] = info.in_type or ("NETCDF_FLOAT" if in_arrow_type == "ARROW_FLOAT" else "NETCDF_DOUBLE")
                ic_ds = io.process_netcdf_input(raw_ic, ic_param)
            if "e" in ic_ds and "cape" in ic_ds:
                cape_dims = ic_ds["cape"].dims
                ic_cape, ic_capf = split_anomalies(
                    ic_ds["e"].transpose(*cape_dims).values,
                    ic_ds["cape"].values,
                    ic_ds["capf"].transpose(*cape_dims).values if "capf" in ic_ds else None,
                )
                ic_ds["cape"] = (cape_dims, ic_cape)
                ic_ds["capf"] = (cape_dims, ic_capf)

            ring_ic_ds = None
            if info.ring_nc is not None and info.ring_nc.is_file():
                with xr.open_dataset(info.ring_nc, mask_and_scale=False) as raw_ring:
                    raw_ring.load()
                    r_param = param.copy()
                    r_param["OUT_TYPE"] = ic_param["OUT_TYPE"]
                    ring_ic_ds = io.process_netcdf_input(raw_ring, r_param)

            write_arrow_init_cond(
                ic_ds,
                param,
                staging_ic,
                in_type=in_arrow_type,
                ring_ds=ring_ic_ds,
                verbose=False,
            )
            _atomic_replace_dir(staging_ic, ic_target)
            migrated_ic_dir = ic_target
            datasets_written.append(ic_target)
        except Exception:
            if staging_ic.exists():
                shutil.rmtree(staging_ic)
            raise

    # 3. Verify migrated Arrow datasets against legacy NetCDF4 source files
    verified = False
    if verify:
        _verify_migrated_dataset(info, migrated_data_dir, migrated_ic_dir, out_type=out_arrow_type)
        verified = True

    # 4. Update parameter files (in place or copied into output_dir)
    params_updated: list[Path] = []
    if update_params:
        old_data_name = info.data_nc.name if info.data_nc is not None else "data.nc"
        for pf in info.param_files:
            orig_txt = pf.read_text(encoding="utf-8")
            updated_txt = _rewrite_param_file_text(
                orig_txt,
                in_type=in_arrow_type,
                out_type=out_arrow_type,
                out_form=out_form_u,
                ic_name=ic_target.name,
                data_name=data_target.name,
                old_data_name=old_data_name,
                has_ring=(info.ring_nc is not None),
            )
            dst_pf = dst_dir / pf.name
            if dst_dir != src_dir or updated_txt != orig_txt:
                if dst_pf == pf:
                    # Keep the original beside the rewritten file
                    atomic_write_text(pf.with_name(pf.name + ".bak"), orig_txt)
                atomic_write_text(dst_pf, updated_txt)
                params_updated.append(dst_pf)

    # 5. Optional Parquet archive export
    parquet_dir: Path | None = None
    if to_parquet and migrated_data_dir is not None:
        with SwiftestArrowStore(migrated_data_dir) as store:
            parquet_dir = store.to_parquet(dst_dir / "data.parquet")

    # 6. Optional legacy NetCDF4 cleanup (ONLY in-place, ONLY after verification passes if verify=True)
    files_removed: list[Path] = []
    if remove_legacy and dst_dir == src_dir:
        for legacy_f in info.legacy_files:
            if legacy_f.is_file():
                legacy_f.unlink()
                files_removed.append(legacy_f)

    bytes_after = sum(_dir_size_bytes(d) for d in datasets_written)
    report = MigrationReport(
        simdir=src_dir,
        output_dir=dst_dir,
        migrated=True,
        dry_run=False,
        verified=verified,
        out_type=out_arrow_type,
        out_form=out_form_u,
        bytes_before=info.legacy_bytes,
        bytes_after=bytes_after,
        n_frames=stats["n_frames"],
        n_bodies=stats["n_bodies"],
        n_collisions=stats["n_collisions"],
        n_encounter_frames=stats["n_encounter_frames"],
        n_ring_frames=stats["n_ring_frames"],
        datasets_written=datasets_written,
        params_updated=params_updated,
        files_removed=files_removed,
        parquet_dir=parquet_dir,
    )
    _log.info(report.summary(), verbose)
    return report


def _is_yaml_name(path: Path) -> bool:
    return path.suffix.lower() in (".yaml", ".yml")


def _is_flat_yaml(path: Path) -> bool:
    """Whether a file is a param.yaml from before the sections had groups, which the present reader refuses."""
    if not (_is_yaml_name(path) and path.is_file()):
        return False
    try:
        io.read_yaml_param(path, {}, verbose=False)
    except ValueError:
        try:
            io.read_yaml_param(path, {}, verbose=False, flat_form=True)
        except ValueError:
            return False
        return True
    return False


def convert_param_file(
    param_file: os.PathLike | str,
    to: Literal["yaml", "classic"] = "yaml",
    output: os.PathLike | str | None = None,
    overwrite: bool = False,
    dry_run: bool = False,
    verbose: bool = True,
) -> Path:
    """
    Convert a Swiftest parameter file between the classic ``param.in`` form and the YAML form (``param.yaml``).

    A ``param.yaml`` of a development version from before the sections had groups (``physics.tides`` was a switch, for
    instance) is converted to the present layout in place, with the old file kept as ``param.flat.yaml``.

    The source file is kept. Comments of the source are not carried over.

    Parameters
    ----------
    param_file : PathLike or str
        The parameter file to convert, or a simulation directory, whose ``param.in`` (``param.yaml`` when ``to`` is
        "classic") is converted.
    to : {"yaml", "classic"}, default "yaml"
        The form to write.
    output : PathLike or str, optional
        The file to write. Defaults to the source with its suffix replaced by ``.yaml`` or ``.in``.
    overwrite : bool, default False
        Replace ``output`` if it exists.
    dry_run : bool, default False
        Report what would be written without writing it.
    verbose : bool, default True
        Report the conversion.

    Returns
    -------
    Path
        The file written (or that would be written).

    Raises
    ------
    FileNotFoundError
        The parameter file does not exist.
    FileExistsError
        ``output`` exists and ``overwrite`` is False.
    ValueError
        ``to`` is not "yaml" or "classic", or the source is already in that form.
    """
    if to not in ("yaml", "classic"):
        raise ValueError(f'to must be "yaml" or "classic", not {to!r}')
    source = Path(param_file)
    if source.is_dir():
        name = "param.in" if to == "yaml" else "param.yaml"
        if to == "yaml" and _is_flat_yaml(source / "param.yaml"):
            name = "param.yaml"
        source = source / name
    if not source.is_file():
        raise FileNotFoundError(f"Parameter file {source} not found.")
    if to == "yaml" and output is None and _is_flat_yaml(source):
        backup = source.with_suffix(".flat.yaml")
        if backup.exists() and not overwrite:
            raise FileExistsError(f"{backup} exists; pass overwrite=True (--overwrite) to replace it")
        param = io.read_yaml_param(source, {}, verbose=False, flat_form=True)
        # The external perturber simulation inside the run has a parameter file of its own
        child = source.parent / str(param.get("EXT_PERT_DIR") or "external_perturbers") / "param.yaml"
        if child != source and _is_flat_yaml(child):
            convert_param_file(child, overwrite=overwrite, dry_run=dry_run, verbose=verbose)
        if not dry_run:
            shutil.copy2(source, backup)
            io.write_yaml_param(param, source)
        _log.info(f"{'Would convert' if dry_run else 'Converted'} {source} to the nested layout (old file: {backup})", verbose)
        return source
    if _is_yaml_name(source) == (to == "yaml"):
        raise ValueError(f"{source} is already a {'YAML' if to == 'yaml' else 'classic'} parameter file")
    target = Path(output) if output is not None else source.with_suffix(".yaml" if to == "yaml" else ".in")
    if target.exists() and not overwrite:
        raise FileExistsError(f"{target} exists; pass overwrite=True (--overwrite) to replace it")
    if to == "yaml":
        param = io.read_swiftest_param(source, {}, verbose=False)
    else:
        param = io.read_yaml_param(source, {}, verbose=False)
    if not dry_run:
        if to == "yaml":
            io.write_yaml_param(param, target)
        else:
            io.write_labeled_param(param, target)
    _log.info(f"{'Would convert' if dry_run else 'Converted'} {source} -> {target}", verbose)
    return target


def _param_main(args: argparse.Namespace) -> int:
    """Run ``swiftest-migrate --param`` over the parameter files or simulation directories in ``args.paths``."""
    to: Literal["yaml", "classic"] = "classic" if args.to_classic else "yaml"
    errors = 0
    for raw_p in args.paths:
        try:
            convert_param_file(raw_p, to=to, overwrite=args.overwrite, dry_run=args.dry_run, verbose=not args.quiet)
        except Exception as exc:
            errors += 1
            print(f"ERROR converting {raw_p}: {type(exc).__name__}: {exc}", file=sys.stderr)
    return 1 if errors > 0 else 0


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="swiftest-migrate",
        description=(
            "Migrate legacy Swiftest NetCDF4 simulation directories (data.nc, init_cond.nc, "
            "collisions.nc, encounters.nc, ring.nc) to the Swiftest Arrow IPC format "
            "(data.swiftest/, init_cond.swiftest/) and optionally clean up old .nc files. "
            "With --upgrade, bring Arrow datasets written by an earlier Swiftest version up to the current format. "
            "With --param, convert param.in parameter files, and param.yaml files in an earlier layout, to the present "
            "param.yaml."
        ),
    )
    parser.add_argument(
        "paths",
        nargs="+",
        help="One or more simulation directories (or parent directories when used with --recursive).",
    )
    parser.add_argument(
        "-r",
        "--recursive",
        action="store_true",
        help="Recursively scan each path for legacy Swiftest NetCDF4 simulation directories.",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Write migrated datasets to a separate directory (only valid when migrating a single simulation).",
    )
    parser.add_argument(
        "--output-format",
        choices=("XV", "XVEL"),
        default="XV",
        help="State representation stored in Arrow streams (default: XV; orbital elements computed lazily in Python).",
    )
    parser.add_argument(
        "--precision",
        choices=("preserve", "double", "float"),
        default="preserve",
        help="Floating-point precision (default: preserve NETCDF_DOUBLE->ARROW, NETCDF_FLOAT->ARROW_FLOAT).",
    )
    parser.add_argument(
        "--remove-legacy",
        action="store_true",
        help="Delete legacy .nc files after migration and verification succeed (only for in-place migrations).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing data.swiftest/ or init_cond.swiftest/ directories.",
    )
    parser.add_argument(
        "--no-update-params",
        action="store_true",
        help="Do not modify param*.in files.",
    )
    parser.add_argument(
        "--no-verify",
        action="store_true",
        help="Skip post-migration readback verification against the source NetCDF4 files.",
    )
    parser.add_argument(
        "--parquet",
        action="store_true",
        help="Also export each migrated simulation to ZSTD-compressed Parquet (data.parquet/).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Scan and report legacy simulations and sizes without writing or deleting any files.",
    )
    parser.add_argument(
        "--batch-frames",
        type=int,
        default=128,
        help="Number of frames per streamed Arrow RecordBatch (default: 128).",
    )
    parser.add_argument(
        "--split-anomalies",
        action="store_true",
        help=(
            "Instead of migrating NetCDF4 files, split the combined eccentric/hyperbolic anomaly 'cape' column of "
            "existing Arrow datasets (data.swiftest/, init_cond.swiftest/) into separate 'cape' (degrees) and "
            "dimensionless 'capf' columns. Each path may be a simulation directory or an Arrow dataset directory."
        ),
    )
    parser.add_argument(
        "--upgrade",
        action="store_true",
        help=(
            "Instead of migrating NetCDF4 files, upgrade existing Arrow datasets (data.swiftest/, init_cond.swiftest/) "
            f"to format version {ARROW_FORMAT_VERSION}: move the energy, angular momentum and mass columns out of "
            "frames.arrows into conservation.arrows and ledger.arrows, and split the combined 'cape' column as "
            "--split-anomalies does. Add the original step grid to fixed-step restart records. "
            "Each path may be a simulation directory or an Arrow dataset directory. "
            "Up-to-date datasets are left unchanged."
        ),
    )
    parser.add_argument(
        "--param",
        action="store_true",
        help=(
            "Instead of migrating NetCDF4 files, convert parameter files from the classic param.in form to the YAML "
            "form (param.yaml), written beside the source, which is kept. Each path may be a parameter file or a "
            "simulation directory (its param.in). With --overwrite, an existing YAML file is replaced. A param.yaml "
            "written before the sections had groups is rewritten in the present layout, with the old one kept as "
            "param.flat.yaml."
        ),
    )
    parser.add_argument(
        "--to-classic",
        action="store_true",
        help="With --param, convert the other way: a param.yaml to a classic param.in.",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress per-simulation progress output.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """Entry point for the ``swiftest-migrate`` CLI tool."""
    parser = _build_arg_parser()
    args = parser.parse_args(argv)

    if args.upgrade and args.split_anomalies:
        parser.error("--upgrade already splits the anomaly columns; give only one of --upgrade and --split-anomalies.")
    if args.to_classic and not args.param:
        parser.error("--to-classic goes with --param.")
    if args.param and (args.upgrade or args.split_anomalies):
        parser.error("give only one of --param, --upgrade and --split-anomalies.")
    if args.param and args.out_dir is not None:
        parser.error("--out-dir does not apply to --param.")
    if args.param:
        return _param_main(args)
    if args.upgrade:
        return _upgrade_main(args)
    if args.split_anomalies:
        return _split_anomalies_main(args)

    targets: list[Path] = []
    seen: set[Path] = set()
    for raw_p in args.paths:
        p = Path(raw_p).resolve()
        if args.recursive:
            for info in find_legacy_simulations(p):
                rp = info.simdir.resolve()
                if rp not in seen:
                    seen.add(rp)
                    targets.append(rp)
        else:
            if p not in seen:
                seen.add(p)
                targets.append(p)

    if not targets:
        if not args.quiet:
            print("No legacy Swiftest NetCDF4 simulations found.")
        return 0

    if args.out_dir is not None and len(targets) > 1:
        parser.error("--out-dir can only be used when migrating a single simulation directory.")
    if args.remove_legacy and args.no_verify:
        parser.error("--remove-legacy cannot be combined with --no-verify: legacy files are deleted only after verification.")

    reports: list[MigrationReport] = []
    errors = 0
    for tdir in targets:
        try:
            rep = migrate_simulation(
                tdir,
                output_dir=args.out_dir,
                output_format=args.output_format,
                precision=args.precision,
                update_params=not args.no_update_params,
                verify=not args.no_verify,
                remove_legacy=args.remove_legacy,
                overwrite=args.overwrite,
                dry_run=args.dry_run,
                to_parquet=args.parquet,
                batch_frames=args.batch_frames,
                verbose=not args.quiet,
            )
            reports.append(rep)
        except Exception as exc:
            errors += 1
            print(f"ERROR migrating {tdir}: {type(exc).__name__}: {exc}", file=sys.stderr)

    if not args.quiet and len(reports) > 1:
        total_before = sum(r.bytes_before for r in reports if r.migrated or r.dry_run)
        total_after = sum(r.bytes_after for r in reports if r.migrated)
        n_ok = sum(1 for r in reports if r.migrated)
        n_skip = sum(1 for r in reports if r.skipped_reason)
        print("-" * 60)
        if args.dry_run:
            print(f"Dry run complete: {len(reports)} simulation(s) inspected, {_format_bytes(total_before)} legacy NetCDF4 data.")
        else:
            saved = total_before - total_after
            pct = (100.0 * saved / total_before) if total_before > 0 else 0.0
            print(
                f"Migration summary: {n_ok} migrated, {n_skip} skipped, {errors} failed | "
                f"{_format_bytes(total_before)} -> {_format_bytes(total_after)} "
                f"(saved {_format_bytes(saved)}, {pct:.1f}% reduction)"
            )

    return 1 if errors > 0 else 0


def _arrow_datasets_in(args: argparse.Namespace) -> list[Path]:
    """Return the Arrow dataset directories named by, or found under, ``args.paths``."""
    datasets: list[Path] = []
    for raw_p in args.paths:
        p = Path(raw_p).resolve()
        if is_arrow_dataset_dir(p):
            candidates = [p]
        elif args.recursive:
            candidates = sorted(d for name in ("data.swiftest", "init_cond.swiftest") for d in p.rglob(name))
        else:
            candidates = [p / "data.swiftest", p / "init_cond.swiftest"]
        datasets.extend(d for d in candidates if is_arrow_dataset_dir(d) and d not in datasets)
    return datasets


def _split_anomalies_main(args: argparse.Namespace) -> int:
    """Run ``swiftest-migrate --split-anomalies`` over the Arrow datasets found under ``args.paths``."""
    datasets = _arrow_datasets_in(args)
    errors = 0
    nfiles = 0
    for ddir in datasets:
        try:
            nfiles += len(split_arrow_anomalies(ddir, dry_run=args.dry_run, verbose=not args.quiet))
        except Exception as exc:
            errors += 1
            print(f"ERROR splitting anomalies in {ddir}: {type(exc).__name__}: {exc}", file=sys.stderr)
    if not args.quiet:
        verb = "would be split" if args.dry_run else "split"
        print(f"{nfiles} state file(s) in {len(datasets)} Arrow dataset(s) {verb}.")
    return 1 if errors > 0 else 0


def _upgrade_main(args: argparse.Namespace) -> int:
    """Run ``swiftest-migrate --upgrade`` over the Arrow datasets found under ``args.paths``."""
    datasets = _arrow_datasets_in(args)
    errors = 0
    nupgraded = 0
    for ddir in datasets:
        try:
            if upgrade_arrow_dataset(ddir, dry_run=args.dry_run, verbose=not args.quiet):
                nupgraded += 1
        except Exception as exc:
            errors += 1
            print(f"ERROR upgrading {ddir}: {type(exc).__name__}: {exc}", file=sys.stderr)
    if not args.quiet:
        verb = "would be upgraded" if args.dry_run else "upgraded"
        print(
            f"{nupgraded} of {len(datasets)} Arrow dataset(s) {verb} to format version {ARROW_FORMAT_VERSION}; "
            "the rest were already current."
        )
    return 1 if errors > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
