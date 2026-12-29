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

import contextlib
import json
import os
import re
import shutil
import sys
import warnings
from collections import deque
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np
import xarray as xr

from . import _log, _params, extensions
from ._compiled import core
from ._fsutil import replace_dir, staging_dir_for
from .constants import CB_TYPE_NAME, GC, PL_TINY_TYPE_NAME, PL_TYPE_NAME, SEED_TYPE_NAME, TP_TYPE_NAME
from .tool import _SPIN_ELEMENT_NAMES, _angular_momentum_direction, _spin_elements

#: Oldest pyarrow that Swiftest's Arrow stack works with. Awkward >= 2.10 needs pyarrow >= 17 for its Arrow
#: conversions but does not declare it (pyarrow is optional for Awkward): with an older pyarrow it silently disables
#: them and the first Arrow read fails with an opaque "'NoneType' object has no attribute 'lib'".
MIN_PYARROW_VERSION = (17, 0, 0)

#: Why the Arrow stack is unavailable (``None`` when it is available). Reported by ``_require_arrow_stack``.
ARROW_STACK_IMPORT_ERROR: BaseException | None = None


def _version_tuple(version: str) -> tuple[int, int, int]:
    """Leading ``major.minor.patch`` of a version string as integers (missing parts are 0; suffixes ignored)."""
    m = re.match(r"(\d+)(?:\.(\d+))?(?:\.(\d+))?", version.strip())
    if m is None:
        return (0, 0, 0)
    major, minor, patch = (int(g) if g else 0 for g in m.groups())
    return (major, minor, patch)


def _check_pyarrow_version(pyarrow_version: str, awkward_version: str) -> None:
    if _version_tuple(pyarrow_version) < MIN_PYARROW_VERSION:
        raise ImportError(
            f"pyarrow {pyarrow_version} is too old: Swiftest needs pyarrow >= "
            f"{'.'.join(map(str, MIN_PYARROW_VERSION))} (awkward {awkward_version} disables its Arrow support with "
            "older versions)"
        )


try:
    import awkward as ak
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.ipc as pa_ipc
    import vector

    _check_pyarrow_version(pa.__version__, ak.__version__)
    HAS_ARROW_STACK = True
except Exception as exc:  # pragma: no cover - broken installs raise more than ImportError (e.g. NumPy ABI errors)
    ARROW_STACK_IMPORT_ERROR = exc
    ak = None
    pa = None
    pc = None
    pa_ipc = None
    vector = None
    HAS_ARROW_STACK = False


ARROW_TYPES = frozenset({"ARROW", "ARROW_DOUBLE", "ARROW_FLOAT"})

_VECTOR3_COLUMNS = frozenset(
    {
        "rh",
        "vh",
        "gr_pseudo_vh",
        "rot",
        "Ip",
        "cb_rb",
        "cb_vb",
        "cb_Ip",
        "cb_rot",
        "cb_L0",
        "cb_dL",
        "L_orbit",
        "L_rot",
        "L_escape",
        "L_orbit_before",
        "L_orbit_after",
        "L_rot_before",
        "L_rot_after",
        "r1",
        "v1",
        "r2",
        "v2",
        "Ip1",
        "rot1",
        "Ip2",
        "rot2",
        "origin_rh",
        "origin_vh",
        "discard_rh",
        "discard_vh",
    }
)

_BEHAVIORS_REGISTERED = False


def is_arrow_type(type_str: str | None) -> bool:
    """Return True if ``type_str`` selects Swiftest Arrow IPC storage."""
    if not type_str:
        return False
    return str(type_str).strip().upper() in ARROW_TYPES


def is_arrow_dataset_dir(path: os.PathLike | str) -> bool:
    """Return True if ``path`` is an existing Swiftest Arrow dataset directory."""
    p = Path(path)
    return p.is_dir() and ((p / "frames.arrows").is_file() or (p / "metadata.json").is_file())


def _require_arrow_stack() -> None:
    if not HAS_ARROW_STACK:
        err = ARROW_STACK_IMPORT_ERROR
        cause = f" Import failed with {type(err).__name__}: {err}." if err is not None else ""
        raise ImportError(
            "Swiftest Arrow/Awkward support requires 'pyarrow' (>= "
            f"{'.'.join(map(str, MIN_PYARROW_VERSION))}), 'awkward', and 'vector'.{cause} "
            'Install or repair them with: python -m pip install "swiftest[arrow]"'
        ) from err


def _unwrap_unmasked(layout: Any) -> Any:
    """Strip zero-copy UnmaskedArray wrappers so Awkward types are clean non-optional."""
    while isinstance(layout, ak.contents.UnmaskedArray):
        layout = layout.content
    return layout


def _single_array(col: Any) -> Any:
    """
    One contiguous PyArrow Array from an Array or ChunkedArray.

    The writers emit one record batch per output frame, so a whole-stream column has one chunk per frame. Joining
    them is the one copy the conversion makes; a column (or slice) that lies in a single chunk is not copied.
    """
    if isinstance(col, pa.ChunkedArray):
        if col.num_chunks == 1:
            return col.chunk(0)
        if col.num_chunks == 0:
            return pa.array([], type=col.type)
        return col.combine_chunks()
    return col


def _numeric_numpy(arr: Any) -> np.ndarray | None:
    """A null-free integer or floating PyArrow Array as a (zero-copy) NumPy view; ``None`` for any other array."""
    t = arr.type
    if arr.null_count == 0 and (pa.types.is_integer(t) or pa.types.is_floating(t)):
        return arr.to_numpy(zero_copy_only=False)
    return None


def _arrow_col_to_layout(col: Any, *, as_vector3d: bool = False) -> Any:
    """
    Convert a PyArrow Array/ChunkedArray to an Awkward layout.

    Null-free numeric columns and 3-vectors become NumPy views of the Arrow buffers, so the only copy is the join of
    a multi-chunk column (see :func:`_single_array`); the x, y and z of a vector are strided views of one buffer.
    """
    col = _single_array(col)
    if as_vector3d and pa.types.is_fixed_size_list(col.type) and col.type.list_size == 3 and col.null_count == 0:
        # flatten() honours the slice offset of ``col``
        flat = _numeric_numpy(col.flatten())
        if flat is not None:
            xyz = flat.reshape(-1, 3)
            return ak.contents.RecordArray(
                [ak.contents.NumpyArray(xyz[:, k]) for k in range(3)],
                ["x", "y", "z"],
                length=len(xyz),
                parameters={"__record__": "Vector3D"},
            )
    elif not as_vector3d:
        values = _numeric_numpy(col)
        if values is not None:
            return ak.contents.NumpyArray(values)
    arr = ak.from_arrow(col)
    layout = _unwrap_unmasked(arr.layout)
    if as_vector3d:
        if len(arr) == 0:
            empty = ak.from_numpy(np.empty(0, dtype=np.float64)).layout
            return ak.contents.RecordArray(
                [empty, empty, empty],
                ["x", "y", "z"],
                parameters={"__record__": "Vector3D"},
            )
        arr_clean = ak.Array(layout)
        x = _unwrap_unmasked(arr_clean[:, 0].layout)
        y = _unwrap_unmasked(arr_clean[:, 1].layout)
        z = _unwrap_unmasked(arr_clean[:, 2].layout)
        return ak.contents.RecordArray(
            [x, y, z],
            ["x", "y", "z"],
            parameters={"__record__": "Vector3D"},
        )
    return layout


def _vector3d_to_numpy(vec: Any) -> np.ndarray:
    """Materialize a 1D Vector3D Awkward array into a contiguous ``(N, 3)`` float64 NumPy array."""
    n = len(vec)
    if n == 0:
        return np.empty((0, 3), dtype=np.float64)
    if isinstance(vec, ak.Array) and "x" in vec.fields:
        out = np.empty((n, 3), dtype=np.float64)
        out[:, 0] = np.asarray(vec["x"], dtype=np.float64)
        out[:, 1] = np.asarray(vec["y"], dtype=np.float64)
        out[:, 2] = np.asarray(vec["z"], dtype=np.float64)
        return out
    return np.ascontiguousarray(ak.to_numpy(vec), dtype=np.float64)


def _with_spin_elements(traj: Any) -> Any:
    """Attach orbital-frame spin elements to a flat trajectory."""
    missing = np.full((len(traj), 3), np.nan)
    if "rh" in traj.fields and "vh" in traj.fields:
        h = np.cross(_vector3d_to_numpy(traj["rh"]), _vector3d_to_numpy(traj["vh"]))
    elif "inc" in traj.fields and "capom" in traj.fields:
        h = _angular_momentum_direction(ak.to_numpy(traj["inc"]), ak.to_numpy(traj["capom"]))
    else:
        h = missing
    spin = _vector3d_to_numpy(traj["rot"]) if "rot" in traj.fields else missing
    for name, value in zip(_SPIN_ELEMENT_NAMES, _spin_elements(h, spin), strict=True):
        traj = ak.with_field(traj, value, name)
    return traj


def _compute_xv2el_flat(mu: np.ndarray, rh: np.ndarray, vh: np.ndarray) -> Any:
    """Call compiled Fortran/Cython ``core.xv2el`` and return an Awkward record array."""
    a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf = core.xv2el(mu, rh, vh)
    # The eccentric anomaly (deg) exists only for elliptic orbits and the hyperbolic anomaly (dimensionless) only
    # for hyperbolic ones; each column is NaN for the other orbits, matching the Fortran writer
    cape = np.where(e < 1.0, cape, np.nan)
    capf = np.where(e > 1.0, capf, np.nan)
    fields = {
        "a": a,
        "e": e,
        "inc": inc,
        "capom": capom,
        "omega": omega,
        "capm": capm,
        "varpi": varpi,
        "lam": lam,
        "f": f,
        "cape": cape,
        "capf": capf,
    }
    return ak.zip(fields, depth_limit=1)


def _compute_el2xv_flat(
    mu: np.ndarray,
    a: np.ndarray,
    e: np.ndarray,
    inc: np.ndarray,
    capom: np.ndarray,
    omega: np.ndarray,
    capm: np.ndarray,
) -> Any:
    """Call compiled Fortran/Cython ``core.el2xv`` and return ``{rh: Vector3D, vh: Vector3D}``."""
    rh, vh = core.el2xv(mu, a, e, inc, capom, omega, capm)
    rh_v = ak.zip({"x": rh[:, 0], "y": rh[:, 1], "z": rh[:, 2]}, with_name="Vector3D", depth_limit=1)
    vh_v = ak.zip({"x": vh[:, 0], "y": vh[:, 1], "z": vh[:, 2]}, with_name="Vector3D", depth_limit=1)
    return ak.zip({"rh": rh_v, "vh": vh_v}, depth_limit=1)


def _resolve_cb_gmass_for_state(state: Any, cb_Gmass: Any) -> Any:
    if cb_Gmass is not None:
        return cb_Gmass
    if hasattr(state, "fields") and "cb_Gmass" in state.fields:
        return state["cb_Gmass"]
    params = ak.parameters(state)
    if "cb_Gmass" in params:
        return float(params["cb_Gmass"])
    layout = getattr(state, "layout", None)
    while layout is not None:
        lparams = getattr(layout, "parameters", None) or {}
        if "cb_Gmass" in lparams:
            return float(lparams["cb_Gmass"])
        layout = getattr(layout, "content", None)
    raise ValueError(
        "Central body gravitational parameter `cb_Gmass` is required to convert between XV and orbital elements "
        "(pass `cb_Gmass=...` or call `frames.pl_elements()` / `frames.tp_elements()`)."
    )


def _ensure_behaviors_registered() -> None:
    """Register Scikit-HEP ``vector`` and custom Swiftest Awkward behaviors once."""
    global _BEHAVIORS_REGISTERED
    _require_arrow_stack()
    if _BEHAVIORS_REGISTERED:
        return

    vector.register_awkward()

    class SwiftestBodyStateRecord(ak.Record):
        """Scalar Awkward Record for a single Swiftest body state."""

        @property
        def r(self) -> float:
            """Heliocentric distance magnitude ``|rh|``."""
            return float(self["rh"].mag)

        @property
        def v(self) -> float:
            """Heliocentric speed magnitude ``|vh|``."""
            return float(self["vh"].mag)

        @property
        def h(self) -> Any:
            """Specific orbital angular momentum vector ``rh x vh``."""
            return self["rh"].cross(self["vh"])

        def xv2el(self, cb_Gmass: float | None = None) -> Any:
            """Convert this body's Cartesian ``(rh, vh)`` state to orbital elements via Fortran/Cython."""
            gm_cb = float(_resolve_cb_gmass_for_state(self, cb_Gmass))
            gm_body = float(self["Gmass"]) if "Gmass" in self.fields else 0.0
            mu = np.array([gm_cb + gm_body], dtype=np.float64)
            rh = np.array([[float(self["rh"].x), float(self["rh"].y), float(self["rh"].z)]], dtype=np.float64)
            vh = np.array([[float(self["vh"].x), float(self["vh"].y), float(self["vh"].z)]], dtype=np.float64)
            return _compute_xv2el_flat(mu, rh, vh)[0]

        def el2xv(self, cb_Gmass: float | None = None) -> Any:
            """Convert this body's orbital elements to Cartesian ``(rh, vh)`` via Fortran/Cython."""
            gm_cb = float(_resolve_cb_gmass_for_state(self, cb_Gmass))
            gm_body = float(self["Gmass"]) if "Gmass" in self.fields else 0.0
            mu = np.array([gm_cb + gm_body], dtype=np.float64)
            return _compute_el2xv_flat(
                mu,
                np.array([float(self["a"])], dtype=np.float64),
                np.array([float(self["e"])], dtype=np.float64),
                np.array([float(self["inc"])], dtype=np.float64),
                np.array([float(self["capom"])], dtype=np.float64),
                np.array([float(self["omega"])], dtype=np.float64),
                np.array([float(self["capm"])], dtype=np.float64),
            )[0]

    class SwiftestBodyStateArray(ak.Array):
        """1D flat or 2D ragged Awkward Array of Swiftest body states."""

        @property
        def r(self) -> Any:
            """Heliocentric distance magnitude ``|rh|``."""
            return self["rh"].mag

        @property
        def v(self) -> Any:
            """Heliocentric speed magnitude ``|vh|``."""
            return self["vh"].mag

        @property
        def h(self) -> Any:
            """Specific orbital angular momentum vector ``rh x vh``."""
            return self["rh"].cross(self["vh"])

        def xv2el(self, cb_Gmass: float | np.ndarray | ak.Array | None = None) -> Any:
            """
            Convert Cartesian ``(rh, vh)`` to osculating orbital elements using compiled ``swiftest.core.xv2el``.

            Preserves flat or jagged ``(nframes * var * ...)`` Awkward array structure.
            """
            gm_cb = _resolve_cb_gmass_for_state(self, cb_Gmass)
            if self.ndim == 2:
                counts = ak.to_numpy(ak.num(self, axis=1))
                flat = ak.flatten(self, axis=1)
                if np.ndim(gm_cb) == 0:
                    gm_cb_flat = np.full(len(flat), float(gm_cb), dtype=np.float64)
                else:
                    gm_cb_arr = np.asarray(gm_cb, dtype=np.float64)
                    if len(gm_cb_arr) == len(counts):
                        gm_cb_flat = np.repeat(gm_cb_arr, counts)
                    else:
                        gm_cb_flat = gm_cb_arr
                gm_body = np.asarray(flat["Gmass"], dtype=np.float64) if "Gmass" in flat.fields else np.zeros(len(flat))
                mu = gm_cb_flat + gm_body
                rh = _vector3d_to_numpy(flat["rh"])
                vh = _vector3d_to_numpy(flat["vh"])
                el_flat = _compute_xv2el_flat(mu, rh, vh)
                return ak.unflatten(el_flat, counts)

            n = len(self)
            gm_cb_arr = np.full(n, float(gm_cb), dtype=np.float64) if np.ndim(gm_cb) == 0 else np.asarray(gm_cb, dtype=np.float64)
            gm_body = np.asarray(self["Gmass"], dtype=np.float64) if "Gmass" in self.fields else np.zeros(n)
            mu = gm_cb_arr + gm_body
            rh = _vector3d_to_numpy(self["rh"])
            vh = _vector3d_to_numpy(self["vh"])
            return _compute_xv2el_flat(mu, rh, vh)

        def el2xv(self, cb_Gmass: float | np.ndarray | ak.Array | None = None) -> Any:
            """
            Convert orbital elements ``(a, e, inc, capom, omega, capm)`` to ``{rh: Vector3D, vh: Vector3D}``.

            Preserves flat or jagged Awkward array structure.
            """
            gm_cb = _resolve_cb_gmass_for_state(self, cb_Gmass)
            if self.ndim == 2:
                counts = ak.to_numpy(ak.num(self, axis=1))
                flat = ak.flatten(self, axis=1)
                if np.ndim(gm_cb) == 0:
                    gm_cb_flat = np.full(len(flat), float(gm_cb), dtype=np.float64)
                else:
                    gm_cb_arr = np.asarray(gm_cb, dtype=np.float64)
                    gm_cb_flat = np.repeat(gm_cb_arr, counts) if len(gm_cb_arr) == len(counts) else gm_cb_arr
                gm_body = np.asarray(flat["Gmass"], dtype=np.float64) if "Gmass" in flat.fields else np.zeros(len(flat))
                xv_flat = _compute_el2xv_flat(
                    gm_cb_flat + gm_body,
                    np.asarray(flat["a"], dtype=np.float64),
                    np.asarray(flat["e"], dtype=np.float64),
                    np.asarray(flat["inc"], dtype=np.float64),
                    np.asarray(flat["capom"], dtype=np.float64),
                    np.asarray(flat["omega"], dtype=np.float64),
                    np.asarray(flat["capm"], dtype=np.float64),
                )
                return ak.unflatten(xv_flat, counts)

            n = len(self)
            gm_cb_arr = np.full(n, float(gm_cb), dtype=np.float64) if np.ndim(gm_cb) == 0 else np.asarray(gm_cb, dtype=np.float64)
            gm_body = np.asarray(self["Gmass"], dtype=np.float64) if "Gmass" in self.fields else np.zeros(n)
            return _compute_el2xv_flat(
                gm_cb_arr + gm_body,
                np.asarray(self["a"], dtype=np.float64),
                np.asarray(self["e"], dtype=np.float64),
                np.asarray(self["inc"], dtype=np.float64),
                np.asarray(self["capom"], dtype=np.float64),
                np.asarray(self["omega"], dtype=np.float64),
                np.asarray(self["capm"], dtype=np.float64),
            )

    class SwiftestFrameRecord(ak.Record):
        """Scalar Awkward Record representing a single simulation output frame."""

        def pl_elements(self) -> Any:
            """Compute osculating orbital elements for all active massive bodies in this frame."""
            return self["pl"].xv2el(cb_Gmass=float(self["cb"]["Gmass"]))

        def tp_elements(self) -> Any:
            """Compute osculating orbital elements for all active test particles in this frame."""
            return self["tp"].xv2el(cb_Gmass=float(self["cb"]["Gmass"]))

    class SwiftestFrameArray(ak.Array):
        """Awkward Array of Swiftest output frames."""

        def pl_elements(self) -> Any:
            """Compute osculating orbital elements for all active massive bodies across all frames."""
            return self["pl"].xv2el(cb_Gmass=ak.to_numpy(self["cb"]["Gmass"]))

        def tp_elements(self) -> Any:
            """Compute osculating orbital elements for all active test particles across all frames."""
            return self["tp"].xv2el(cb_Gmass=ak.to_numpy(self["cb"]["Gmass"]))

    class SwiftestBodyRegistryArray(ak.Array):
        """Awkward Array representing the persistent body genealogy and static-property registry."""

        def by_id(self, body_id: int) -> Any:
            """Return the body record with matching integer ``id``."""
            ids = ak.to_numpy(self["id"])
            matches = np.flatnonzero(ids == int(body_id))
            if len(matches) == 0:
                raise KeyError(f"Body id {body_id} not found in bodies registry")
            return self[int(matches[0])]

        def by_name(self, name: str) -> Any:
            """Return the body record matching ``name``."""
            names = [str(n).strip() for n in ak.to_list(self["name"])]
            target = name.strip()
            matches = [i for i, n in enumerate(names) if n == target]
            if len(matches) == 0:
                raise KeyError(f"Body name {name!r} not found in bodies registry")
            if len(matches) == 1:
                return self[matches[0]]
            return self[matches]

    ak.behavior["SwiftestBodyState"] = SwiftestBodyStateRecord
    ak.behavior["*", "SwiftestBodyState"] = SwiftestBodyStateArray
    ak.behavior["SwiftestFrame"] = SwiftestFrameRecord
    ak.behavior["*", "SwiftestFrame"] = SwiftestFrameArray
    ak.behavior["*", "SwiftestBodyRegistry"] = SwiftestBodyRegistryArray

    _BEHAVIORS_REGISTERED = True


@dataclass
class SwiftestEncounterLog:
    """
    Container for Swiftest split encounter logs (D7).

    Attributes
    ----------
    closest : ak.Array
        Flat pairwise closest-approach records (``closest_encounters.arrows``).
    trajectory : ak.Array
        Ragged active-only encounter substep snapshots (``encounter_frames.arrows`` +
        ``encounter_{pl,tp}_states.arrows``).
    """

    closest: Any
    trajectory: Any

    def __repr__(self) -> str:
        return f"SwiftestEncounterLog(closest={len(self.closest)} pairs, trajectory={len(self.trajectory)} frames)"


@dataclass
class SwiftestLineage:
    """
    Collisional genealogy result returned by :meth:`SwiftestArrowStore.follow_lineage`.

    Attributes
    ----------
    root_id : int
        Queried body ID.
    body : ak.Record
        Registry record of the queried body.
    ancestor_ids : list[int]
        Chain of ancestor IDs walking upward through ``parent_id``.
    descendant_ids : list[int]
        All descendant body IDs reachable downward from ``root_id``.
    all_ids : list[int]
        Sorted list of ``[root_id] + ancestor_ids + descendant_ids`` (deduplicated).
    bodies : ak.Array
        Filtered slice of ``sim.bodies`` containing ``all_ids``.
    collisions : ak.Array
        Filtered slice of ``sim.collision_tree`` for all collisions involving any body in ``all_ids``.
    """

    root_id: int
    body: Any
    ancestor_ids: list[int]
    descendant_ids: list[int]
    all_ids: list[int]
    bodies: Any
    collisions: Any

    def __repr__(self) -> str:
        return (
            f"SwiftestLineage(root_id={self.root_id}, ancestors={len(self.ancestor_ids)}, "
            f"descendants={len(self.descendant_ids)}, collisions={len(self.collisions)})"
        )


def _table_to_record_layout(
    table: Any,
    *,
    record_name: str | None = None,
    extra_params: dict[str, Any] | None = None,
    drop_cols: set[str] | None = None,
    rename_cols: dict[str, str] | None = None,
    vector_cols: set[str] | None = None,
) -> Any:
    """Build an Awkward ``RecordArray`` layout from a PyArrow Table with Vector3D promotion.

    Columns named in ``_VECTOR3_COLUMNS`` or ``vector_cols`` become Vector3D records.
    """
    contents = []
    fields = []
    drop = drop_cols or set()
    rename = rename_cols or {}
    extra_vec = vector_cols or set()
    for col_name in table.schema.names:
        if col_name in drop:
            continue
        is_vec = col_name in _VECTOR3_COLUMNS or col_name in extra_vec
        contents.append(_arrow_col_to_layout(table[col_name], as_vector3d=is_vec))
        fields.append(rename.get(col_name, col_name))

    params: dict[str, Any] = {}
    if record_name is not None:
        params["__record__"] = record_name
    if extra_params:
        params.update(extra_params)

    return ak.contents.RecordArray(contents, fields, length=table.num_rows, parameters=params or None)


CONSERVATION_COLUMNS = (
    "KE_orbit",
    "KE_rot",
    "PE",
    "BE",
    "TE",
    "E_collisions",
    "E_untracked",
    "GMescape",
    "GMbodies",
    "L_orbit",
    "L_rot",
    "L_escape",
    "dE_numerical",
    "dE_modeled",
    "PE_external_perturbers",
)
"""Columns of ``conservation.arrows``, after ``frame_id`` and ``time``. ``dE_numerical`` and ``dE_modeled`` split the change
of the total energy since the start into numerical error and the change made by modeled sources and sinks; they are
computed without the central body's spin energy at the start, so they keep a precision that ``TE`` loses when that energy
is large. ``PE_external_perturbers``, the potential energy in the field of the external perturbers (part of ``TE``, not of
``PE``), is there only in a run that has them."""


def ledger_names(fields) -> list[str]:
    """Names of the energy ledger entries among a set of variable names (for example, the data variables of ``sim.data``).

    Each process that changes the energy, angular momentum, or mass of the system from outside the N-body problem
    (for example, the Yarkovsky force) has a ledger entry. The xarray view of a run gives each entry the three variables
    ``E_<name>``, ``L_<name>``, and ``GM_<name>``. Each holds the cumulative change the process has made to the system
    (value after minus value before), so ``TE - E_collisions - E_untracked - sum(E_<name>)`` changes only through
    integration error.

    Parameters
    ----------
    fields : iterable of str
        Variable names.

    Returns
    -------
    list of str
        The ledger entry names, in the order of the ``GM_<name>`` variables.
    """
    fields = list(fields)
    present = set(fields)
    return [f[3:] for f in fields if f.startswith("GM_") and f"E_{f[3:]}" in present and f"L_{f[3:]}" in present]


def _read_complete_batches(source: Any, fpath: Path) -> Any | None:
    """
    The complete record batches of the Arrow IPC stream ``source``, as a table.

    A run that is still going may be writing the last batch of a stream: reading stops at it, with a warning, and the
    batches before it are returned. ``None`` if the stream has not got its schema yet.
    """
    try:
        reader = pa_ipc.open_stream(source)
    except (pa.ArrowInvalid, OSError):
        warnings.warn(f"{fpath} has no complete schema yet (is the run still going?): it is read as missing", stacklevel=2)
        return None
    batches = []
    while True:
        try:
            batches.append(reader.read_next_batch())
        except StopIteration:
            break
        except (pa.ArrowInvalid, OSError):
            warnings.warn(f"{fpath} ends in an incomplete record batch, which is left out (is the run still going?)", stacklevel=2)
            break
    return pa.Table.from_batches(batches, schema=reader.schema)


class SwiftestArrowStore:
    """
    Zero-copy Arrow IPC + Scikit-HEP Awkward/Vector reader for Swiftest dataset directories.

    On POSIX (Linux/macOS), ``.arrows`` streams are opened via ``pyarrow.memory_map`` so buffers
    remain OS page-cache backed with near-zero initial RSS. On Windows, ``pyarrow.OSFile`` is used
    and closed immediately to avoid ``ERROR_USER_MAPPED_FILE`` locking during subsequent runs or cleanup.
    """

    def __init__(self, dataset_dir: os.PathLike | str, *, use_mmap: bool | None = None) -> None:
        _ensure_behaviors_registered()
        self.dataset_dir = Path(dataset_dir)
        if use_mmap is None:
            self.use_mmap = sys.platform != "win32"
        else:
            self.use_mmap = bool(use_mmap)

        self._mmaps: list[Any] = []
        self._tables: dict[str, Any] = {}
        self._metadata: dict[str, Any] | None = None
        self._frames_cache: Any = None
        self._conservation_cache: Any = None
        self._ledger_cache: Any = None
        self._bodies_cache: Any = None
        self._collision_tree_cache: Any = None
        self._encounter_log_cache: SwiftestEncounterLog | None = None
        self._ring_cache: xr.Dataset | None = None
        self._ring_loaded = False
        self._clm_cache: np.ndarray | None = None
        self._clm_loaded = False

    def close(self) -> None:
        """Release all open memory-mapped file handles and cached views."""
        self._frames_cache = None
        self._conservation_cache = None
        self._ledger_cache = None
        self._bodies_cache = None
        self._collision_tree_cache = None
        self._encounter_log_cache = None
        self._ring_cache = None
        self._ring_loaded = False
        self._clm_cache = None
        self._clm_loaded = False
        self._tables.clear()
        for mm in self._mmaps:
            with contextlib.suppress(Exception):
                mm.close()
        self._mmaps.clear()

    def __enter__(self) -> SwiftestArrowStore:
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        self.close()

    def _read_stream_table(self, filename: str) -> Any | None:
        """
        Read an ``.arrows`` IPC stream from ``dataset_dir`` (cached).

        The output of a run that is still going can be read: the solver appends record batches to its streams as it
        writes its frames. A stream may end in a batch it is still writing, and that batch is left out (see
        :func:`_read_complete_batches`). ``frames.arrows`` is also cut back to the frames whose rows in the state
        streams are all written (:meth:`_complete_frames`), since the solver writes a frame's row there first.
        """
        if filename in self._tables:
            return self._tables[filename]

        fpath = self.dataset_dir / filename
        if not fpath.is_file():
            return None

        if self.use_mmap:
            mm = pa.memory_map(str(fpath), "r")
            self._mmaps.append(mm)
            table = _read_complete_batches(mm, fpath)
        else:
            with pa.OSFile(str(fpath), "rb") as fh:
                table = _read_complete_batches(fh, fpath)
        if table is None:
            return None
        if filename == "frames.arrows":
            table = self._complete_frames(table)

        self._tables[filename] = table
        return table

    def _complete_frames(self, frames_tbl: Any) -> Any:
        """
        The leading frames of ``frames_tbl`` whose rows in ``pl_states.arrows``, ``tp_states.arrows`` and
        ``seed_states.arrows`` are all written. All of them, for a run that has finished.
        """
        nkeep = frames_tbl.num_rows
        if nkeep == 0:
            return frames_tbl
        names = frames_tbl.schema.names
        streams = [("pl_states.arrows", "pl_offset", "npl"), ("seed_states.arrows", "seed_offset", "nseed")]
        if not self._discover_shards("tp_frames"):
            streams.append(("tp_states.arrows", "tp_offset", "ntp"))
        for stream, off_col, n_col in streams:
            if off_col not in names or n_col not in names:
                continue
            state_tbl = self._read_stream_table(stream)
            nrows = 0 if state_tbl is None else state_tbl.num_rows
            ends = frames_tbl[off_col].to_numpy(zero_copy_only=False).astype(np.int64) + frames_tbl[n_col].to_numpy(
                zero_copy_only=False
            ).astype(np.int64)
            bad = np.flatnonzero(ends > nrows)
            if len(bad) > 0:
                nkeep = min(nkeep, int(bad[0]))
        if nkeep < frames_tbl.num_rows:
            warnings.warn(
                f"{self.dataset_dir}: {frames_tbl.num_rows - nkeep} of {frames_tbl.num_rows} frames are left out: "
                "their bodies are not all written yet (is the run still going?)",
                stacklevel=2,
            )
            return frames_tbl.slice(0, nkeep)
        return frames_tbl

    def addon_stream(self, filename: str) -> Any | None:
        """
        An add-on's output stream, as a ``pyarrow.Table``, or ``None`` if the dataset has none of that name.

        Add-ons write streams of their own next to the core ones (the Fortran hooks ``swiftest_addon%output_streams``
        and ``dump_output``). Those with a row per frame, or several, carry a ``frame_id`` column that matches
        ``frames.arrows``; extensions list theirs in ``swiftest.extensions.Extension.output_streams``.

        Parameters
        ----------
        filename : str
            The stream's file name in the dataset directory, as in ``"ring_states.arrows"``

        Returns
        -------
        pyarrow.Table or None
        """
        if Path(filename).name != filename or not filename.endswith(".arrows"):
            raise ValueError(f"filename must be the name of an .arrows file in the dataset directory, not {filename!r}")
        return self._read_stream_table(filename)

    def _discover_shards(self, prefix: str) -> list[str]:
        """Discover sorted Coarray shard filenames matching ``<prefix>.part_XXXX.arrows``."""
        if not self.dataset_dir.is_dir():
            return []
        return sorted(p.name for p in self.dataset_dir.glob(f"{prefix}.part_*.arrows"))

    @property
    def metadata(self) -> dict[str, Any]:
        """Parsed ``metadata.json`` dictionary for this Arrow dataset."""
        if self._metadata is None:
            meta_path = self.dataset_dir / "metadata.json"
            if meta_path.is_file():
                with meta_path.open("r", encoding="utf-8") as fh:
                    self._metadata = json.load(fh)
            else:
                self._metadata = {}
        return self._metadata

    def _get_cb_gmass_param(self, frames_tbl: Any | None) -> dict[str, Any]:
        if frames_tbl is not None and frames_tbl.num_rows > 0 and "cb_Gmass" in frames_tbl.schema.names:
            gm0 = float(frames_tbl["cb_Gmass"][0].as_py())
            return {"cb_Gmass": gm0}
        return {}

    def _build_tp_jagged_layout(self, frames_tbl: Any, cb_param: dict[str, Any], rows: np.ndarray | None = None) -> Any:
        """
        Build ragged ``nframes * var * SwiftestBodyState`` layout for single-stream or Coarray shards.

        ``frames_tbl`` is the whole frames stream; ``rows`` selects frames from it (all if ``None``).
        """
        nframes = frames_tbl.num_rows if rows is None else len(rows)
        tp_tbl = self._read_stream_table("tp_states.arrows")
        shard_frame_names = self._discover_shards("tp_frames")

        if tp_tbl is not None and len(shard_frame_names) == 0:
            if nframes == 0:
                tp_rows, offs = tp_tbl.slice(0, 0), np.zeros(1, dtype=np.int64)
            else:
                tp_off = frames_tbl["tp_offset"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
                ntp = frames_tbl["ntp"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
                tp_rows, offs = self._ragged_rows(tp_tbl, tp_off, ntp, rows)
            tp_rec = _table_to_record_layout(tp_rows, record_name="SwiftestBodyState", extra_params=cb_param)
            return ak.contents.ListOffsetArray(ak.index.Index64(offs), tp_rec)

        if rows is not None:
            # Coarray shards and the no-tp case are assembled for the whole run, then cut to the selection
            full = self._build_tp_jagged_layout(frames_tbl, cb_param, None)
            return ak.to_layout(ak.Array(full)[rows]).to_ListOffsetArray64(True)

        if len(shard_frame_names) > 0:
            # Merge lock-free per-image Coarray shards per frame sorted by id
            shard_frames = [self._read_stream_table(name) for name in shard_frame_names]
            shard_states = [self._read_stream_table(name.replace("tp_frames", "tp_states")) for name in shard_frame_names]
            valid_pairs = [(sf, ss) for sf, ss in zip(shard_frames, shard_states, strict=True) if sf is not None and ss is not None]
            if not valid_pairs:
                empty_schema = pa.schema([("id", pa.int32()), ("status", pa.int32())])
                empty_rec = _table_to_record_layout(
                    pa.Table.from_pydict({"id": [], "status": []}, schema=empty_schema),
                    record_name="SwiftestBodyState",
                    extra_params=cb_param,
                )
                return ak.contents.ListOffsetArray(ak.index.Index64(np.zeros(nframes + 1, dtype=np.int64)), empty_rec)

            # Concatenate all state tables once, then index per frame across shards
            state_schema = valid_pairs[0][1].schema
            base_offsets = []
            running = 0
            all_state_tables = []
            for _sf, ss in valid_pairs:
                base_offsets.append(running)
                running += ss.num_rows
                all_state_tables.append(ss)
            merged_states = (
                pa.concat_tables(all_state_tables)
                if running > 0
                else pa.Table.from_pydict({f.name: [] for f in state_schema}, schema=state_schema)
            )
            all_ids = merged_states["id"].to_numpy(zero_copy_only=False) if running > 0 else np.empty(0, dtype=np.int32)

            frame_indices: list[np.ndarray] = []
            offs = np.zeros(nframes + 1, dtype=np.int64)
            shard_ntps = [sf["ntp"].to_numpy(zero_copy_only=False) for sf, _ in valid_pairs]
            shard_offs = [sf["tp_offset"].to_numpy(zero_copy_only=False) for sf, _ in valid_pairs]
            for f_i in range(nframes):
                chunks = []
                for s_i, (ntps, soffs) in enumerate(zip(shard_ntps, shard_offs, strict=True)):
                    if f_i < len(ntps) and ntps[f_i] > 0:
                        start = base_offsets[s_i] + int(soffs[f_i])
                        chunks.append(np.arange(start, start + int(ntps[f_i]), dtype=np.int64))
                if chunks:
                    idx = np.concatenate(chunks)
                    order = np.argsort(all_ids[idx], kind="mergesort")
                    idx = idx[order]
                    frame_indices.append(idx)
                    offs[f_i + 1] = offs[f_i] + len(idx)
                else:
                    offs[f_i + 1] = offs[f_i]

            if offs[-1] > 0:
                gather_idx = pa.array(np.concatenate(frame_indices), type=pa.int64())
                reordered = merged_states.take(gather_idx)
            else:
                reordered = merged_states.slice(0, 0)
            tp_rec = _table_to_record_layout(reordered, record_name="SwiftestBodyState", extra_params=cb_param)
            return ak.contents.ListOffsetArray(ak.index.Index64(offs), tp_rec)

        # No test-particle stream present
        empty_tbl = pa.Table.from_pydict({"id": pa.array([], type=pa.int32()), "status": pa.array([], type=pa.int32())})
        empty_rec = _table_to_record_layout(empty_tbl, record_name="SwiftestBodyState", extra_params=cb_param)
        return ak.contents.ListOffsetArray(ak.index.Index64(np.zeros(nframes + 1, dtype=np.int64)), empty_rec)

    @property
    def frames(self) -> Any:
        """
        Ragged Awkward Array of simulation output frames (``nframes * SwiftestFrame``).

        Each frame exposes ``time``, ``frame_id``, ``npl``, ``ntp``, central body record ``cb``, and ragged active
        particle arrays ``pl`` and ``tp`` (plus ``seed`` for Ringmoons). Frames hold the state of the system only: the
        energy, angular momentum, and mass bookkeeping is in :attr:`conservation` and :attr:`ledger`. (Output of format
        version 2 also has the conservation values as frame fields.)

        The whole run is converted at once and kept: the output streams hold one record batch per frame, so this copies
        every state into memory, about the size of the ``*_states.arrows`` files. To work through a long run a few
        frames at a time, use :meth:`read_frames` or :meth:`iter_frames`, which copy only the frames they return.
        """
        if self._frames_cache is None:
            self._frames_cache = self._build_frames(None)
        return self._frames_cache

    @property
    def nframes(self) -> int:
        """Number of output frames, read without converting any of them."""
        return self._frames_table().num_rows

    def read_frames(self, start: int | None = None, stop: int | None = None, step: int | None = None) -> Any:
        """
        Output frames ``start:stop:step`` as a ``SwiftestFrame`` array, the same as ``frames[start:stop:step]``.

        Only the selected frames are copied out of the memory-mapped streams, so the cost follows the number of bodies
        in those frames rather than the length of the run. The result is not cached.
        """
        rows = np.arange(self.nframes)[slice(start, stop, step)]
        return self._build_frames(rows)

    def iter_frames(self, batch_size: int = 64, start: int | None = None, stop: int | None = None) -> Iterator[Any]:
        """
        Iterate over output frames one ``SwiftestFrame`` record at a time.

        Frames are read ``batch_size`` at a time with :meth:`read_frames`, so memory stays bounded by one batch.
        """
        if batch_size < 1:
            raise ValueError("batch_size must be at least 1")
        rows = np.arange(self.nframes)[slice(start, stop)]
        for b in range(0, len(rows), batch_size):
            batch = self._build_frames(rows[b : b + batch_size])
            for k in range(len(batch)):
                yield batch[k]

    def frame_time(self, frame: int) -> float:
        """
        The time of output frame ``frame`` (a negative index counts from the end), in double precision even for
        ``ARROW_FLOAT`` output: it comes from ``run_state.arrows`` when the output has it.
        """
        nframes = self.nframes
        if not -nframes <= frame < nframes:
            raise IndexError(f"Frame {frame} is out of range: the output has {nframes} frames")
        index = frame % nframes
        run_state = self._read_stream_table("run_state.arrows")
        if run_state is not None and run_state.num_rows == nframes:
            return float(run_state.column("time")[index].as_py())
        return float(self._frames_table().column("time")[index].as_py())

    def _frames_table(self) -> Any:
        frames_tbl = self._read_stream_table("frames.arrows")
        if frames_tbl is None:
            raise FileNotFoundError(f"Arrow frames stream not found in {self.dataset_dir}")
        return frames_tbl

    @staticmethod
    def _ragged_rows(state_tbl: Any, offsets: np.ndarray, counts: np.ndarray, rows: np.ndarray | None) -> tuple[Any, np.ndarray]:
        """
        The rows of ``state_tbl`` that belong to frames ``rows`` (all frames if ``None``), and the list offsets of each
        selected frame into them. A contiguous run of frames is a zero-copy slice of the table; any other selection is
        gathered with ``take``.
        """
        if rows is not None:
            offsets = offsets[rows]
            counts = counts[rows]
        list_offs = np.zeros(len(counts) + 1, dtype=np.int64)
        np.cumsum(counts, out=list_offs[1:])
        if len(counts) == 0 or list_offs[-1] == 0:
            return state_tbl.slice(0, 0), list_offs
        first = int(offsets[0])
        if np.array_equal(offsets - first, list_offs[:-1]):
            return state_tbl.slice(first, int(list_offs[-1])), list_offs
        idx = np.concatenate([np.arange(o, o + c, dtype=np.int64) for o, c in zip(offsets, counts, strict=True)])
        return state_tbl.take(pa.array(idx, type=pa.int64())), list_offs

    def _build_frames(self, rows: np.ndarray | None) -> Any:
        """Build the ``SwiftestFrame`` array for frame indices ``rows`` (every frame if ``None``)."""
        full_tbl = self._frames_table()
        # cb_Gmass of the first frame of the run, whichever frames are read
        cb_param = self._get_cb_gmass_param(full_tbl)
        frames_tbl = full_tbl if rows is None else full_tbl.take(pa.array(rows, type=pa.int64()))
        nframes = frames_tbl.num_rows

        def column(name: str) -> np.ndarray:
            return full_tbl[name].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)

        # Build central body sub-record from cb_* columns
        cb_contents = []
        cb_fields = []
        top_contents = []
        top_fields = []
        offset_cols = {"pl_offset", "tp_offset", "seed_offset"}

        for col_name in frames_tbl.schema.names:
            if col_name in offset_cols:
                continue
            is_vec = col_name in _VECTOR3_COLUMNS
            layout = _arrow_col_to_layout(frames_tbl[col_name], as_vector3d=is_vec)
            if col_name.startswith("cb_"):
                cb_contents.append(layout)
                cb_fields.append(col_name[3:])
            else:
                top_contents.append(layout)
                top_fields.append(col_name)

        cb_layout = ak.contents.RecordArray(cb_contents, cb_fields, length=nframes)
        top_contents.append(cb_layout)
        top_fields.append("cb")

        # Ragged pl: only the rows of the selected frames are converted
        pl_tbl = self._read_stream_table("pl_states.arrows")
        if pl_tbl is not None and nframes > 0:
            pl_rows, pl_offs = self._ragged_rows(pl_tbl, column("pl_offset"), column("npl"), rows)
            pl_rec = _table_to_record_layout(pl_rows, record_name="SwiftestBodyState", extra_params=cb_param)
        else:
            empty_pl = pl_tbl.slice(0, 0) if pl_tbl is not None else pa.Table.from_pydict({"id": pa.array([], type=pa.int32())})
            pl_rec = _table_to_record_layout(empty_pl, record_name="SwiftestBodyState", extra_params=cb_param)
            pl_offs = np.zeros(nframes + 1, dtype=np.int64)
        top_contents.append(ak.contents.ListOffsetArray(ak.index.Index64(pl_offs), pl_rec))
        top_fields.append("pl")

        # Ragged tp (single stream or Coarray shards)
        tp_layout = self._build_tp_jagged_layout(full_tbl, cb_param, rows)
        if "ntp" in top_fields and len(self._discover_shards("tp_frames")) > 0:
            total_ntp = np.diff(tp_layout.offsets.data).astype(np.int32)
            top_contents[top_fields.index("ntp")] = ak.from_numpy(total_ntp).layout
        top_contents.append(tp_layout)
        top_fields.append("tp")

        # Optional Ringmoons seeds
        if "nseed" in frames_tbl.schema.names and "seed_offset" in frames_tbl.schema.names:
            seed_tbl = self._read_stream_table("seed_states.arrows")
            if seed_tbl is not None:
                if nframes > 0:
                    seed_rows, s_offs = self._ragged_rows(seed_tbl, column("seed_offset"), column("nseed"), rows)
                else:
                    seed_rows, s_offs = seed_tbl.slice(0, 0), np.zeros(1, dtype=np.int64)
                seed_rec = _table_to_record_layout(seed_rows)
                top_contents.append(ak.contents.ListOffsetArray(ak.index.Index64(s_offs), seed_rec))
                top_fields.append("seed")

        frame_layout = ak.contents.RecordArray(
            top_contents,
            top_fields,
            length=nframes,
            parameters={"__record__": "SwiftestFrame"},
        )
        return ak.Array(frame_layout)

    def _conservation_table(self) -> Any | None:
        """``conservation.arrows``, or for output of format version 2 the conservation columns of ``frames.arrows``."""
        tbl = self._read_stream_table("conservation.arrows")
        if tbl is not None:
            return tbl
        frames_tbl = self._read_stream_table("frames.arrows")
        if frames_tbl is None or "KE_orbit" not in frames_tbl.schema.names:
            return None
        names = frames_tbl.schema.names
        return frames_tbl.select(["frame_id", "time"] + [c for c in CONSERVATION_COLUMNS if c in names])

    @property
    def conservation(self) -> Any | None:
        """
        Awkward Array of the energy, angular momentum, and mass bookkeeping, one record per output frame.

        Each record has ``frame_id`` and ``time`` (matching :attr:`frames`) and:

        - ``KE_orbit``, ``KE_rot``, ``PE``, ``BE``, ``TE``: the system's energies
        - ``L_orbit``, ``L_rot`` (Vector3D): its angular momentum
        - ``GMbodies``: G times the mass of everything but the central body's initial mass
        - ``E_collisions``, ``E_untracked``, ``GMescape``, ``L_escape``: accumulated changes from collisions and escapes
        - ``dE_numerical``, ``dE_modeled``: the change of ``TE`` since the start, split into numerical error and the change
          made by modeled sources and sinks (collisions, escapes, the ledger processes), as the log reports them

        The changes made by other processes are in :attr:`ledger`. ``None`` if the run did not track energy.
        """
        if self._conservation_cache is not None:
            return self._conservation_cache
        tbl = self._conservation_table()
        if tbl is None:
            return None
        self._conservation_cache = ak.Array(_table_to_record_layout(tbl, record_name="SwiftestConservation"))
        return self._conservation_cache

    @property
    def ledger(self) -> Any | None:
        """
        Awkward Array of ledger records, one per output frame and process.

        Each process that changes the energy, angular momentum, or mass of the system from outside the N-body problem
        (for example, the Yarkovsky force) has a ledger entry. Each record has ``frame_id``, ``time``, the process
        ``name``, and the cumulative change the process has made to the system since the start of the run: ``E``,
        ``L`` (Vector3D), and ``GM``. ``None`` if the run did not track energy.
        """
        if self._ledger_cache is not None:
            return self._ledger_cache
        tbl = self._read_stream_table("ledger.arrows")
        if tbl is None:
            return None
        self._ledger_cache = ak.Array(_table_to_record_layout(tbl, record_name="SwiftestLedgerEntry", vector_cols={"L"}))
        return self._ledger_cache

    @property
    def bodies(self) -> Any:
        """
        Persistent body registry Awkward Array (``nbodies * SwiftestBodyRegistry``).

        Stores one row per unique body ever present in the simulation, including identity,
        collisional genealogy (``parent_id``, ``origin_collision_id``, ``discard_collision_id``,
        ``discard_body_id``), origin/discard kinematics, and static physical parameters.
        """
        if self._bodies_cache is not None:
            return self._bodies_cache

        tables = []
        base_tbl = self._read_stream_table("bodies.arrows")
        if base_tbl is not None:
            tables.append(base_tbl)
        for shard_name in self._discover_shards("bodies_tp"):
            st = self._read_stream_table(shard_name)
            if st is not None and st.num_rows > 0:
                tables.append(st)

        if not tables:
            empty_tbl = pa.Table.from_pydict(
                {
                    "id": pa.array([], type=pa.int32()),
                    "name": pa.array([], type=pa.string()),
                    "particle_type": pa.array([], type=pa.string()),
                }
            )
            merged = empty_tbl
        elif len(tables) == 1:
            merged = tables[0]
        else:
            # Deduplicate by id across bodies.arrows and Coarray bodies_tp shards.
            # When a test particle was rebalanced or discarded on a non-1 image, prefer
            # the entry with a finite discard_time over a stale Active copy on image 1.
            combined = pa.concat_tables(tables)
            ids_np = combined["id"].to_numpy(zero_copy_only=False)
            if "discard_time" in combined.schema.names and len(ids_np) > 0:
                dt_np = combined["discard_time"].to_numpy(zero_copy_only=False)
                has_discard = np.isfinite(dt_np) & (dt_np < 1e300)
                order = np.lexsort((~has_discard, ids_np))
                sorted_ids = ids_np[order]
                first_mask = np.empty(len(sorted_ids), dtype=bool)
                first_mask[0] = True
                first_mask[1:] = sorted_ids[1:] != sorted_ids[:-1]
                unique_idx = order[first_mask]
            else:
                _, unique_idx = np.unique(ids_np, return_index=True)
            merged = combined.take(pa.array(unique_idx, type=pa.int64()))

        layout = _table_to_record_layout(merged, record_name="SwiftestBodyRegistry")
        self._bodies_cache = ak.Array(layout)
        return self._bodies_cache

    def _collision_tables(self) -> tuple[Any | None, Any | None]:
        """
        The collisions and collision_bodies tables, with the shards of a Coarray run merged in.

        Images 2 and up of a Coarray run save the collisions of their own test particles in ``collisions.part_XXXX.arrows``
        and ``collision_bodies.part_XXXX.arrows``, whose offsets count within the shard. The merged tables put the shards'
        bodies after the main stream's, shift the offsets to match, and order the collisions by time.
        """
        coll_tbl = self._read_stream_table("collisions.arrows")
        cbody_tbl = self._read_stream_table("collision_bodies.arrows")
        coll_shards = self._discover_shards("collisions")
        if not coll_shards:
            return coll_tbl, cbody_tbl

        coll_parts = [] if coll_tbl is None else [coll_tbl]
        body_parts = [] if cbody_tbl is None else [cbody_tbl]
        nbody_rows = 0 if cbody_tbl is None else cbody_tbl.num_rows
        for name in coll_shards:
            shard_coll = self._read_stream_table(name)
            if shard_coll is None or shard_coll.num_rows == 0:
                continue
            shard_body = self._read_stream_table("collision_bodies" + name[len("collisions") :])
            for col in ("before_offset", "after_offset"):
                idx = shard_coll.schema.get_field_index(col)
                shifted = pc.add(shard_coll[col], pa.scalar(nbody_rows, type=shard_coll.schema.field(col).type))
                shard_coll = shard_coll.set_column(idx, shard_coll.schema.field(col), shifted)
            coll_parts.append(shard_coll)
            if shard_body is not None:
                body_parts.append(shard_body)
                nbody_rows += shard_body.num_rows
        if not coll_parts:
            return coll_tbl, cbody_tbl
        coll_tbl = pa.concat_tables(coll_parts).sort_by([("time", "ascending"), ("collision_id", "ascending")])
        cbody_tbl = pa.concat_tables(body_parts) if body_parts else cbody_tbl
        return coll_tbl, cbody_tbl

    @property
    def collision_tree(self) -> Any:
        """
        Jagged Awkward Array of collision events (``ncollisions * ...``) with zero-copy
        ``before`` and ``after`` participant arrays.
        """
        if self._collision_tree_cache is not None:
            return self._collision_tree_cache

        coll_tbl, cbody_tbl = self._collision_tables()
        frames_tbl = self._read_stream_table("frames.arrows")
        cb_param = self._get_cb_gmass_param(frames_tbl)

        if coll_tbl is None:
            empty_coll = pa.Table.from_pydict(
                {
                    "collision_id": pa.array([], type=pa.int32()),
                    "time": pa.array([], type=pa.float64()),
                    "regime": pa.array([], type=pa.string()),
                    "Qloss": pa.array([], type=pa.float64()),
                }
            )
            empty_cb = pa.Table.from_pydict({"id": pa.array([], type=pa.int32())})
            cbody_layout = _table_to_record_layout(empty_cb, record_name="SwiftestBodyState", extra_params=cb_param)
            zero_idx = ak.index.Index64(np.empty(0, dtype=np.int64))
            contents = [_arrow_col_to_layout(empty_coll[c]) for c in empty_coll.schema.names]
            contents.append(ak.contents.ListArray(zero_idx, zero_idx, cbody_layout))
            contents.append(ak.contents.ListArray(zero_idx, zero_idx, cbody_layout))
            self._collision_tree_cache = ak.Array(
                ak.contents.RecordArray(contents, [*empty_coll.schema.names, "before", "after"], length=0)
            )
            return self._collision_tree_cache

        nev = coll_tbl.num_rows
        if cbody_tbl is None:
            cbody_tbl = pa.Table.from_pydict({"id": pa.array([], type=pa.int32())})

        cbody_layout = _table_to_record_layout(cbody_tbl, record_name="SwiftestBodyState", extra_params=cb_param)
        b_off = coll_tbl["before_offset"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
        n_b = coll_tbl["n_before"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
        a_off = coll_tbl["after_offset"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
        n_a = coll_tbl["n_after"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)

        before_layout = ak.contents.ListArray(ak.index.Index64(b_off), ak.index.Index64(b_off + n_b), cbody_layout)
        after_layout = ak.contents.ListArray(ak.index.Index64(a_off), ak.index.Index64(a_off + n_a), cbody_layout)

        skip = {"before_offset", "after_offset"}
        contents = []
        fields = []
        for col_name in coll_tbl.schema.names:
            if col_name in skip:
                continue
            contents.append(_arrow_col_to_layout(coll_tbl[col_name], as_vector3d=(col_name in _VECTOR3_COLUMNS)))
            fields.append(col_name)
        contents.extend([before_layout, after_layout])
        fields.extend(["before", "after"])

        self._collision_tree_cache = ak.Array(ak.contents.RecordArray(contents, fields, length=nev))
        return self._collision_tree_cache

    def _encounter_closest_table(self) -> Any | None:
        """Merge ``closest_encounters.arrows`` and any Coarray ``closest_encounters.part_XXXX.arrows`` shards."""
        base_tbl = self._read_stream_table("closest_encounters.arrows")
        shards = self._discover_shards("closest_encounters")
        if not shards:
            return base_tbl

        parts = [] if base_tbl is None else [base_tbl]
        for name in shards:
            st = self._read_stream_table(name)
            if st is not None and st.num_rows > 0:
                parts.append(st)
        if not parts:
            return base_tbl
        merged = pa.concat_tables(parts)
        if merged.num_rows > 0:
            merged = merged.sort_by([("time", "ascending"), ("iloop", "ascending"), ("id1", "ascending"), ("id2", "ascending")])
        return merged

    def _encounter_trajectory_tables(self) -> tuple[Any | None, Any | None, Any | None]:
        """Merge ``encounter_frames.arrows`` and state tables across Coarray shards, shifting offsets cleanly."""
        ef_tbl = self._read_stream_table("encounter_frames.arrows")
        epl_tbl = self._read_stream_table("encounter_pl_states.arrows")
        etp_tbl = self._read_stream_table("encounter_tp_states.arrows")
        shards = self._discover_shards("encounter_frames")
        if not shards:
            return ef_tbl, epl_tbl, etp_tbl

        ef_parts = [] if ef_tbl is None else [ef_tbl]
        epl_parts = [] if epl_tbl is None else [epl_tbl]
        etp_parts = [] if etp_tbl is None else [etp_tbl]
        npl_rows = 0 if epl_tbl is None else epl_tbl.num_rows
        ntp_rows = 0 if etp_tbl is None else etp_tbl.num_rows

        for name in shards:
            shard_ef = self._read_stream_table(name)
            if shard_ef is None or shard_ef.num_rows == 0:
                continue
            suffix = name[len("encounter_frames") :]
            shard_epl = self._read_stream_table("encounter_pl_states" + suffix)
            shard_etp = self._read_stream_table("encounter_tp_states" + suffix)

            idx_pl = shard_ef.schema.get_field_index("pl_offset")
            shifted_pl = pc.add(shard_ef["pl_offset"], pa.scalar(npl_rows, type=shard_ef.schema.field("pl_offset").type))
            shard_ef = shard_ef.set_column(idx_pl, shard_ef.schema.field("pl_offset"), shifted_pl)

            idx_tp = shard_ef.schema.get_field_index("tp_offset")
            shifted_tp = pc.add(shard_ef["tp_offset"], pa.scalar(ntp_rows, type=shard_ef.schema.field("tp_offset").type))
            shard_ef = shard_ef.set_column(idx_tp, shard_ef.schema.field("tp_offset"), shifted_tp)

            ef_parts.append(shard_ef)
            if shard_epl is not None and shard_epl.num_rows > 0:
                epl_parts.append(shard_epl)
                npl_rows += shard_epl.num_rows
            if shard_etp is not None and shard_etp.num_rows > 0:
                etp_parts.append(shard_etp)
                ntp_rows += shard_etp.num_rows

        if not ef_parts:
            return ef_tbl, epl_tbl, etp_tbl

        merged_ef = pa.concat_tables(ef_parts)
        if merged_ef.num_rows > 0:
            merged_ef = merged_ef.sort_by([("time", "ascending"), ("iloop", "ascending"), ("irec", "ascending")])
            id_idx = merged_ef.schema.get_field_index("enc_frame_id")
            if id_idx >= 0:
                seq_ids = pa.array(np.arange(merged_ef.num_rows, dtype=np.int64), type=merged_ef.schema.field(id_idx).type)
                merged_ef = merged_ef.set_column(id_idx, merged_ef.schema.field(id_idx), seq_ids)
        merged_epl = pa.concat_tables(epl_parts) if epl_parts else epl_tbl
        merged_etp = pa.concat_tables(etp_parts) if etp_parts else etp_tbl
        return merged_ef, merged_epl, merged_etp

    @property
    def encounter_log(self) -> SwiftestEncounterLog:
        """
        Split encounter logs (:class:`SwiftestEncounterLog`) exposing flat pairwise ``.closest``
        records and ragged active-only substep ``.trajectory`` snapshots.
        """
        if self._encounter_log_cache is not None:
            return self._encounter_log_cache

        frames_tbl = self._read_stream_table("frames.arrows")
        cb_param = self._get_cb_gmass_param(frames_tbl)

        # 1. Flat pairwise closest approaches
        closest_tbl = self._encounter_closest_table()
        if closest_tbl is None:
            closest_tbl = pa.Table.from_pydict(
                {
                    "time": pa.array([], type=pa.float64()),
                    "iloop": pa.array([], type=pa.int64()),
                    "id1": pa.array([], type=pa.int32()),
                    "id2": pa.array([], type=pa.int32()),
                    "d_min": pa.array([], type=pa.float64()),
                }
            )
        closest_arr = ak.Array(_table_to_record_layout(closest_tbl))

        # 2. Ragged active-only encounter trajectory snapshots
        ef_tbl, epl_tbl, etp_tbl = self._encounter_trajectory_tables()
        if ef_tbl is None:
            empty_ef = pa.Table.from_pydict(
                {
                    "enc_frame_id": pa.array([], type=pa.int64()),
                    "time": pa.array([], type=pa.float64()),
                    "iloop": pa.array([], type=pa.int64()),
                    "irec": pa.array([], type=pa.int32()),
                    "npl": pa.array([], type=pa.int32()),
                    "ntp": pa.array([], type=pa.int32()),
                }
            )
            empty_state = _table_to_record_layout(
                pa.Table.from_pydict({"id": pa.array([], type=pa.int32())}),
                record_name="SwiftestBodyState",
                extra_params=cb_param,
            )
            z = ak.index.Index64(np.array([0], dtype=np.int64))
            ef_contents = [_arrow_col_to_layout(empty_ef[c]) for c in empty_ef.schema.names]
            ef_contents.append(ak.contents.ListOffsetArray(z, empty_state))
            ef_contents.append(ak.contents.ListOffsetArray(z, empty_state))
            traj_arr = ak.Array(ak.contents.RecordArray(ef_contents, [*empty_ef.schema.names, "pl", "tp"], length=0))
        else:
            nef = ef_tbl.num_rows
            if epl_tbl is None:
                epl_tbl = pa.Table.from_pydict({"id": pa.array([], type=pa.int32())})
            if etp_tbl is None:
                etp_tbl = pa.Table.from_pydict({"id": pa.array([], type=pa.int32())})

            epl_rec = _table_to_record_layout(epl_tbl, record_name="SwiftestBodyState", extra_params=cb_param)
            etp_rec = _table_to_record_layout(etp_tbl, record_name="SwiftestBodyState", extra_params=cb_param)

            pl_o = ef_tbl["pl_offset"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
            npl = ef_tbl["npl"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
            tp_o = ef_tbl["tp_offset"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
            ntp = ef_tbl["ntp"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)

            ef_contents = []
            ef_fields = []
            for col_name in ef_tbl.schema.names:
                if col_name in {"pl_offset", "tp_offset"}:
                    continue
                ef_contents.append(_arrow_col_to_layout(ef_tbl[col_name]))
                ef_fields.append(col_name)
            ef_contents.append(ak.contents.ListArray(ak.index.Index64(pl_o), ak.index.Index64(pl_o + npl), epl_rec))
            ef_contents.append(ak.contents.ListArray(ak.index.Index64(tp_o), ak.index.Index64(tp_o + ntp), etp_rec))
            ef_fields.extend(["pl", "tp"])
            traj_arr = ak.Array(ak.contents.RecordArray(ef_contents, ef_fields, length=nef))

        self._encounter_log_cache = SwiftestEncounterLog(closest=closest_arr, trajectory=traj_arr)
        return self._encounter_log_cache

    @property
    def ring(self) -> xr.Dataset | None:
        """
        2D ``(time, ringbin)`` xarray Dataset for Ringmoons simulations (D9),
        or ``None`` if ``ring_states.arrows`` is not present.
        """
        if self._ring_loaded:
            return self._ring_cache
        self._ring_loaded = True

        ring_tbl = self._read_stream_table("ring_states.arrows")
        if ring_tbl is None or ring_tbl.num_rows == 0:
            self._ring_cache = None
            return None

        times = ring_tbl["time"].to_numpy(zero_copy_only=False)
        r_2d = np.asarray(ak.to_numpy(ak.from_arrow(ring_tbl["r"])))
        nbins = r_2d.shape[1]

        data_vars: dict[str, Any] = {}
        scalar_cols = {"r_inner", "r_outer", "albedo", "emissivity", "rot_k", "gamma", "a_pl", "obliquity"}
        rename_map = {"Q_toomre": "Q"}
        for col_name in ring_tbl.schema.names:
            if col_name in {"frame_id", "time"}:
                continue
            out_name = rename_map.get(col_name, col_name)
            if col_name in scalar_cols:
                data_vars[out_name] = ("time", ring_tbl[col_name].to_numpy(zero_copy_only=False))
            else:
                mat = np.asarray(ak.to_numpy(ak.from_arrow(ring_tbl[col_name])))
                data_vars[out_name] = (("time", "ringbin"), mat)

        ds = xr.Dataset(
            data_vars=data_vars,
            coords={"time": times, "ringbin": np.arange(nbins, dtype=np.int64)},
        )
        self._ring_cache = ds
        return self._ring_cache

    @property
    def c_lm(self) -> np.ndarray | None:
        """Central body spherical harmonics array ``(2, l_max, m_max)`` if ``c_lm.arrows`` exists."""
        if self._clm_loaded:
            return self._clm_cache
        self._clm_loaded = True
        tbl = self._read_stream_table("c_lm.arrows")
        if tbl is None or tbl.num_rows == 0:
            return None
        sign_idx = tbl["sign_idx"].to_numpy(zero_copy_only=False)
        l_arr = tbl["l"].to_numpy(zero_copy_only=False)
        m_arr = tbl["m"].to_numpy(zero_copy_only=False)
        vals = tbl["c_lm"].to_numpy(zero_copy_only=False)
        l_max = int(np.max(l_arr)) + 1
        m_max = int(np.max(m_arr)) + 1
        out = np.zeros((2, l_max, m_max), dtype=np.float64)
        out[sign_idx - 1, l_arr, m_arr] = vals
        self._clm_cache = out
        return out

    # ------------------------------------------------------------------
    # Fast zero-copy trajectory & genealogy queries
    # ------------------------------------------------------------------

    def resolve_body_id(self, body: int | str) -> int:
        """
        Resolve an integer ID or string name to a body's canonical integer ``id``.

        Raises
        ------
        KeyError
            If no body has that id or name.
        """
        bodies = self.bodies
        if isinstance(body, (int, np.integer)):
            return int(bodies.by_id(int(body))["id"])
        rec = bodies.by_name(str(body))
        if isinstance(rec, ak.Record):
            return int(rec["id"])
        return int(rec[0]["id"])

    def _query_state_stream(
        self,
        state_tbl: Any,
        frame_times: np.ndarray,
        frame_offsets: np.ndarray,
        frame_counts: np.ndarray,
        target_id: int,
        cb_Gmass_per_frame: np.ndarray | None = None,
    ) -> tuple[np.ndarray, Any, np.ndarray | None]:
        """Filter a flat state Arrow table by ``id == target_id`` using Arrow compute kernels."""
        if state_tbl is None or state_tbl.num_rows == 0 or len(frame_times) == 0:
            return np.empty(0, dtype=np.float64), None, None

        mask = pc.equal(state_tbl["id"], pa.scalar(int(target_id), type=pa.int32()))
        mask_np = mask.to_numpy(zero_copy_only=False)
        row_idx = np.flatnonzero(mask_np)
        if len(row_idx) == 0:
            return np.empty(0, dtype=np.float64), None, None

        # Map each matched flat row back to its frame index via offsets + counts
        valid = frame_counts > 0
        v_times = frame_times[valid]
        v_offs = frame_offsets[valid]
        f_idx = np.searchsorted(v_offs, row_idx, side="right") - 1
        matched_times = v_times[f_idx]
        matched_cb_gm = cb_Gmass_per_frame[valid][f_idx] if cb_Gmass_per_frame is not None else None
        filtered_tbl = state_tbl.take(pa.array(row_idx, type=pa.int64()))
        return matched_times, filtered_tbl, matched_cb_gm

    def trajectory(
        self,
        body: int | str,
        *,
        include_encounters: bool = False,
        compute_elements: bool = False,
        compute_spin_elements: bool = False,
    ) -> Any:
        """
        Extract the full time-ordered trajectory of a single body (by integer ``id`` or ``name``)
        using PyArrow columnar filtering without materializing other bodies.

        Parameters
        ----------
        body : int or str
            Body integer ``id`` or string ``name``.
        include_encounters : bool, default False
            If True, merge and time-sort high-cadence substep states from ``encounter_frames.arrows``.
        compute_elements : bool, default False
            If True, attach osculating orbital elements (``a, e, inc, ...``) computed via ``core.xv2el``.

        compute_spin_elements : bool, default False
            Include obliquity and precession angle in degrees and rotation period
            in simulation time units. Undefined values are NaN.

        Returns
        -------
        traj : ak.Array
            1D ``SwiftestBodyState`` Awkward Array sorted by ascending ``time``.
        """
        target_id = self.resolve_body_id(body)
        frames_tbl = self._read_stream_table("frames.arrows")
        if frames_tbl is None or frames_tbl.num_rows == 0:
            raise FileNotFoundError(f"Arrow frames stream not found or empty in {self.dataset_dir}")

        f_times = frames_tbl["time"].to_numpy(zero_copy_only=False)
        cb_gm_frames = frames_tbl["cb_Gmass"].to_numpy(zero_copy_only=False)
        cb_param = self._get_cb_gmass_param(frames_tbl)

        # Central body special case
        if "cb_id" in frames_tbl.schema.names and int(frames_tbl["cb_id"][0].as_py()) == target_id:
            contents = [
                _arrow_col_to_layout(frames_tbl["time"]),
                _arrow_col_to_layout(frames_tbl["cb_id"]),
                _arrow_col_to_layout(frames_tbl["cb_Gmass"]),
                _arrow_col_to_layout(frames_tbl["cb_mass"]),
                _arrow_col_to_layout(frames_tbl["cb_radius"]),
                _arrow_col_to_layout(frames_tbl["cb_rb"], as_vector3d=True),
                _arrow_col_to_layout(frames_tbl["cb_vb"], as_vector3d=True),
            ]
            fields = ["time", "id", "Gmass", "mass", "radius", "rb", "vb"]
            if "cb_rot" in frames_tbl.schema.names:
                contents.append(_arrow_col_to_layout(frames_tbl["cb_rot"], as_vector3d=True))
                fields.append("rot")
            if "cb_Ip" in frames_tbl.schema.names:
                contents.append(_arrow_col_to_layout(frames_tbl["cb_Ip"], as_vector3d=True))
                fields.append("Ip")
            traj = ak.Array(ak.contents.RecordArray(contents, fields, length=frames_tbl.num_rows))
            return _with_spin_elements(traj) if compute_spin_elements else traj

        # Check massive bodies first, then test particles (including Coarray shards)
        pl_tbl = self._read_stream_table("pl_states.arrows")
        times, matched_tbl, matched_cb_gm = self._query_state_stream(
            pl_tbl,
            f_times,
            frames_tbl["pl_offset"].to_numpy(zero_copy_only=False),
            frames_tbl["npl"].to_numpy(zero_copy_only=False),
            target_id,
            cb_Gmass_per_frame=cb_gm_frames,
        )
        is_pl = matched_tbl is not None

        if matched_tbl is None:
            tp_tbl = self._read_stream_table("tp_states.arrows")
            shard_frame_names = self._discover_shards("tp_frames")
            if tp_tbl is not None and len(shard_frame_names) == 0:
                times, matched_tbl, matched_cb_gm = self._query_state_stream(
                    tp_tbl,
                    f_times,
                    frames_tbl["tp_offset"].to_numpy(zero_copy_only=False),
                    frames_tbl["ntp"].to_numpy(zero_copy_only=False),
                    target_id,
                    cb_Gmass_per_frame=cb_gm_frames,
                )
            elif len(shard_frame_names) > 0:
                # A test particle may migrate across Coarray images during load rebalancing,
                # so query all shards and merge/sort its trajectory segments by ascending time.
                shard_times_list: list[np.ndarray] = []
                shard_tbl_list: list[Any] = []
                shard_cb_gm_list: list[np.ndarray] = []
                for sf_name in shard_frame_names:
                    sf_tbl = self._read_stream_table(sf_name)
                    ss_tbl = self._read_stream_table(sf_name.replace("tp_frames", "tp_states"))
                    if sf_tbl is None or ss_tbl is None:
                        continue
                    s_times, s_matched_tbl, s_cb_gm = self._query_state_stream(
                        ss_tbl,
                        sf_tbl["time"].to_numpy(zero_copy_only=False),
                        sf_tbl["tp_offset"].to_numpy(zero_copy_only=False),
                        sf_tbl["ntp"].to_numpy(zero_copy_only=False),
                        target_id,
                        cb_Gmass_per_frame=cb_gm_frames[: sf_tbl.num_rows],
                    )
                    if s_matched_tbl is not None and s_matched_tbl.num_rows > 0:
                        shard_times_list.append(s_times)
                        shard_tbl_list.append(s_matched_tbl)
                        if s_cb_gm is not None:
                            shard_cb_gm_list.append(s_cb_gm)
                if shard_tbl_list:
                    times = np.concatenate(shard_times_list)
                    matched_tbl = pa.concat_tables(shard_tbl_list) if len(shard_tbl_list) > 1 else shard_tbl_list[0]
                    matched_cb_gm = np.concatenate(shard_cb_gm_list) if len(shard_cb_gm_list) == len(shard_tbl_list) else None
                    if len(shard_tbl_list) > 1:
                        order = np.argsort(times, kind="mergesort")
                        times = times[order]
                        matched_tbl = matched_tbl.take(pa.array(order, type=pa.int64()))
                        if matched_cb_gm is not None:
                            matched_cb_gm = matched_cb_gm[order]

        if matched_tbl is None:
            empty_rec = ak.contents.RecordArray(
                [ak.from_numpy(np.empty(0, dtype=np.float64)).layout, ak.from_numpy(np.empty(0, dtype=np.int32)).layout],
                ["time", "id"],
                length=0,
                parameters={"__record__": "SwiftestBodyState", **cb_param},
            )
            traj = ak.Array(empty_rec)
            return _with_spin_elements(traj) if compute_spin_elements else traj

        sources = np.full(len(times), "frame", dtype=object)

        # Optional high-cadence encounter trajectory merge
        if include_encounters:
            ef_tbl = self._read_stream_table("encounter_frames.arrows")
            if ef_tbl is not None and ef_tbl.num_rows > 0:
                enc_state_tbl = self._read_stream_table("encounter_pl_states.arrows" if is_pl else "encounter_tp_states.arrows")
                enc_off_col = "pl_offset" if is_pl else "tp_offset"
                enc_cnt_col = "npl" if is_pl else "ntp"
                e_times, e_tbl, _ = self._query_state_stream(
                    enc_state_tbl,
                    ef_tbl["time"].to_numpy(zero_copy_only=False),
                    ef_tbl[enc_off_col].to_numpy(zero_copy_only=False),
                    ef_tbl[enc_cnt_col].to_numpy(zero_copy_only=False),
                    target_id,
                )
                if e_tbl is not None and e_tbl.num_rows > 0:
                    # Align common columns across main and encounter state streams
                    common_cols = [c for c in matched_tbl.schema.names if c in e_tbl.schema.names]
                    matched_tbl = pa.concat_tables([matched_tbl.select(common_cols), e_tbl.select(common_cols)])
                    times = np.concatenate([times, e_times])
                    sources = np.concatenate([sources, np.full(len(e_times), "encounter", dtype=object)])
                    if matched_cb_gm is not None:
                        e_cb_gm = np.interp(e_times, f_times, cb_gm_frames)
                        matched_cb_gm = np.concatenate([matched_cb_gm, e_cb_gm])
                    order = np.argsort(times, kind="mergesort")
                    times = times[order]
                    sources = sources[order]
                    if matched_cb_gm is not None:
                        matched_cb_gm = matched_cb_gm[order]
                    matched_tbl = matched_tbl.take(pa.array(order, type=pa.int64()))

        # Assemble SwiftestBodyState Awkward Array
        contents = [ak.from_numpy(times).layout]
        fields = ["time"]
        if include_encounters:
            contents.append(ak.Array(sources.tolist()).layout)
            fields.append("source")
        for col_name in matched_tbl.schema.names:
            contents.append(_arrow_col_to_layout(matched_tbl[col_name], as_vector3d=(col_name in _VECTOR3_COLUMNS)))
            fields.append(col_name)
        if matched_cb_gm is not None:
            contents.append(ak.from_numpy(matched_cb_gm).layout)
            fields.append("cb_Gmass")

        traj = ak.Array(
            ak.contents.RecordArray(
                contents,
                fields,
                length=len(times),
                parameters={"__record__": "SwiftestBodyState", **cb_param},
            )
        )

        if compute_elements and "rh" in traj.fields and "vh" in traj.fields and "a" not in traj.fields:
            el = traj.xv2el()
            for el_field in el.fields:
                traj = ak.with_field(traj, el[el_field], el_field)
            traj = ak.with_parameter(traj, "__record__", "SwiftestBodyState")

        return _with_spin_elements(traj) if compute_spin_elements else traj

    def follow_lineage(
        self,
        body: int | str,
        direction: Literal["ancestors", "descendants", "both"] = "both",
    ) -> SwiftestLineage:
        """
        Recursively traverse the collisional genealogy of ``body`` via ``bodies.arrows`` and ``collisions.arrows``.

        Parameters
        ----------
        body : int or str
            Body integer ``id`` or string ``name``.
        direction : {"ancestors", "descendants", "both"}, default "both"
            Which direction(s) of the family tree to traverse.

        Returns
        -------
        lineage : SwiftestLineage
            Structured genealogy object with ancestor/descendant IDs, filtered ``bodies``, and ``collisions``.
        """
        root_id = self.resolve_body_id(body)
        bodies = self.bodies
        ids_np = ak.to_numpy(bodies["id"])
        parents_np = ak.to_numpy(bodies["parent_id"]) if "parent_id" in bodies.fields else np.full(len(ids_np), -1, dtype=np.int32)
        orig_cid_np = (
            ak.to_numpy(bodies["origin_collision_id"])
            if "origin_collision_id" in bodies.fields
            else np.zeros(len(ids_np), dtype=np.int32)
        )
        disc_cid_np = (
            ak.to_numpy(bodies["discard_collision_id"])
            if "discard_collision_id" in bodies.fields
            else np.zeros(len(ids_np), dtype=np.int32)
        )

        id_to_idx = {int(bid): idx for idx, bid in enumerate(ids_np)}
        parent_map = {int(bid): int(pid) for bid, pid in zip(ids_np, parents_np, strict=True)}
        children_map: dict[int, list[int]] = {}
        for bid, pid in parent_map.items():
            if pid >= 0 and pid != bid:
                children_map.setdefault(pid, []).append(bid)

        ancestors: list[int] = []
        if direction in {"ancestors", "both"}:
            cur = parent_map.get(root_id, -1)
            seen = {root_id}
            while cur >= 0 and cur not in seen and cur in id_to_idx:
                ancestors.append(cur)
                seen.add(cur)
                cur = parent_map.get(cur, -1)

        descendants: list[int] = []
        if direction in {"descendants", "both"}:
            q: deque[int] = deque(sorted(children_map.get(root_id, [])))
            seen_d = {root_id}
            while q:
                nxt = q.popleft()
                if nxt in seen_d:
                    continue
                seen_d.add(nxt)
                descendants.append(nxt)
                for ch in sorted(children_map.get(nxt, [])):
                    if ch not in seen_d:
                        q.append(ch)

        all_ids = sorted({root_id, *ancestors, *descendants})
        keep_indices = [id_to_idx[bid] for bid in all_ids if bid in id_to_idx]
        sub_bodies = bodies[keep_indices]

        # Gather all collisions referencing any body in the lineage
        relevant_cids: set[int] = set()
        for idx in keep_indices:
            if orig_cid_np[idx] > 0:
                relevant_cids.add(int(orig_cid_np[idx]))
            if disc_cid_np[idx] > 0:
                relevant_cids.add(int(disc_cid_np[idx]))

        ctree = self.collision_tree
        if len(ctree) > 0:
            cids_np = ak.to_numpy(ctree["collision_id"])
            # Also include collisions where any lineage body appears in before/after (e.g., surviving target/runner)
            all_id_set = set(all_ids)
            c_keep = []
            for ci, cid in enumerate(cids_np):
                if int(cid) in relevant_cids:
                    c_keep.append(ci)
                    continue
                bef_ids = set(ak.to_list(ctree["before"][ci]["id"]))
                aft_ids = set(ak.to_list(ctree["after"][ci]["id"]))
                if (bef_ids | aft_ids) & all_id_set:
                    c_keep.append(ci)
            sub_collisions = ctree[c_keep]
        else:
            sub_collisions = ctree

        return SwiftestLineage(
            root_id=root_id,
            body=bodies[id_to_idx[root_id]],
            ancestor_ids=ancestors,
            descendant_ids=descendants,
            all_ids=all_ids,
            bodies=sub_bodies,
            collisions=sub_collisions,
        )

    # ------------------------------------------------------------------
    # Exports: Parquet (archival), ROOT RNTuple (HEP), Xarray (legacy bridge)
    # ------------------------------------------------------------------

    def to_parquet(
        self,
        output_dir: os.PathLike | str,
        *,
        compression: str = "zstd",
        compression_level: int | None = 3,
    ) -> Path:
        """
        Export all Arrow IPC streams in this dataset to compressed Apache Parquet files (D3/D10).

        Parameters
        ----------
        output_dir : path-like or str
            Destination directory where ``*.parquet`` files and ``metadata.json`` will be written.
        compression : str, default "zstd"
            Parquet compression codec (e.g., ``"zstd"``, ``"snappy"``, ``"gzip"``, ``"none"``).
        compression_level : int or None, default 3
            Compression level passed to ``pyarrow.parquet.write_table``.

        Returns
        -------
        out_path : Path
            Path to the created Parquet dataset directory.
        """
        import pyarrow.parquet as pq

        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)

        meta_src = self.dataset_dir / "metadata.json"
        if meta_src.is_file():
            shutil.copy2(meta_src, out_path / "metadata.json")

        for arrow_file in sorted(self.dataset_dir.glob("*.arrows")):
            tbl = self._read_stream_table(arrow_file.name)
            if tbl is None:
                continue
            pq_path = out_path / f"{arrow_file.stem}.parquet"
            pq_kwargs: dict[str, Any] = {"compression": compression}
            if compression_level is not None and compression.lower() not in {"none", "uncompressed", "snappy"}:
                pq_kwargs["compression_level"] = compression_level
            pq.write_table(tbl, str(pq_path), **pq_kwargs)

        return out_path

    def to_root(self, output_path: os.PathLike | str) -> Path:
        """
        Export this dataset to a CERN ROOT file using ``uproot`` RNTuple (D3/D11).

        Requires the optional ``swiftest[hep]`` extra (``uproot>=5.7.0``).
        """
        try:
            import uproot
        except ImportError as exc:
            raise ImportError(
                "Exporting to ROOT requires 'uproot>=5.7.0'. Install optional HEP extras with: python -m pip install \"swiftest[hep]\""
            ) from exc

        out_path = Path(output_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)

        def _write_obj(root_file: Any, name: str, arr: Any) -> None:
            if len(arr) == 0:
                return
            if hasattr(root_file, "mkrntuple"):
                root_file.mkrntuple(name, arr)
            else:
                root_file[name] = {f: arr[f] for f in arr.fields}

        with uproot.recreate(str(out_path)) as root_file:
            _write_obj(root_file, "frames", self.frames)
            _write_obj(root_file, "bodies", self.bodies)
            if len(self.collision_tree) > 0:
                _write_obj(root_file, "collisions", self.collision_tree)
            enc = self.encounter_log
            if len(enc.closest) > 0:
                _write_obj(root_file, "closest_encounters", enc.closest)
            if len(enc.trajectory) > 0:
                _write_obj(root_file, "encounter_trajectories", enc.trajectory)

        return out_path

    def to_xarray(
        self,
        kind: Literal["data", "collisions", "encounters", "ring", "perturbers"] = "data",
        *,
        compute_elements: bool = True,
        frames: slice | None = None,
    ) -> xr.Dataset:
        """
        Materialize a dense xarray Dataset view from this Arrow dataset (D4/D5).

        Parameters
        ----------
        kind : {"data", "collisions", "encounters", "ring", "perturbers"}, default "data"
            Which dataset view to construct. "perturbers" gives the states of the external perturbers recorded with
            each output frame (see :meth:`_perturbers_to_xarray`).
        compute_elements : bool, default True
            For ``kind="data"``, lazily compute missing orbital elements (``a, e, inc, ...``) via ``core.xv2el``.
            Ringmoons seeds are on circular, equatorial orbits: their ``a``, mass, radius and Hill radius come from the
            seed output, ``e`` and ``inc`` are zero, and their position and velocity are NaN. A body that turns into a
            seed, or a seed into a body, keeps its row.
        frames : slice, optional
            For ``kind="data"``, convert only these output frames (read with :meth:`read_frames`), for example
            ``slice(-1, None)`` for the last one. The default converts the whole run.
        """
        if kind == "ring":
            ring_ds = self.ring
            return ring_ds if ring_ds is not None else xr.Dataset()

        if kind == "collisions":
            return self._collisions_to_xarray()

        if kind == "encounters":
            return self._encounters_to_xarray()

        if kind == "perturbers":
            return self._perturbers_to_xarray()

        if frames is not None and not isinstance(frames, slice):
            raise TypeError(f"frames must be a slice, not {type(frames).__name__}")
        return self._frames_to_xarray(compute_elements=compute_elements, frames=frames)

    def _frames_to_xarray(self, *, compute_elements: bool = True, frames: slice | None = None) -> xr.Dataset:
        frames_tbl = self._read_stream_table("frames.arrows")
        if frames_tbl is None or frames_tbl.num_rows == 0:
            return xr.Dataset()

        selection = frames
        frames = self.frames if selection is None else self.read_frames(selection.start, selection.stop, selection.step)
        if len(frames) == 0:
            return xr.Dataset()
        bodies = self.bodies
        nt = len(frames)
        times = np.asarray(frames["time"], dtype=np.float64)

        # Build unified body ID index ordered ascending (cb id=0 first)
        if len(bodies) > 0:
            all_ids = np.asarray(bodies["id"], dtype=np.int64)
            order = np.argsort(all_ids, kind="mergesort")
            all_ids = all_ids[order]
            bodies_sorted = bodies[order]
            names_arr = np.asarray([str(s).strip() for s in ak.to_list(bodies_sorted["name"])], dtype=str)
            ptypes_arr = np.asarray([str(s).strip() for s in ak.to_list(bodies_sorted["particle_type"])], dtype=str)
        else:
            cb_id = int(frames["cb"]["id"][0])
            pl_ids = (
                np.unique(ak.to_numpy(ak.flatten(frames["pl"]["id"]))) if ak.sum(frames["npl"]) > 0 else np.empty(0, dtype=np.int64)
            )
            tp_ids = (
                np.unique(ak.to_numpy(ak.flatten(frames["tp"]["id"]))) if ak.sum(frames["ntp"]) > 0 else np.empty(0, dtype=np.int64)
            )
            all_ids = np.unique(np.concatenate([[cb_id], pl_ids, tp_ids])).astype(np.int64)
            bodies_sorted = None
            names_arr = np.asarray([f"Body{i}" for i in all_ids], dtype=str)
            ptypes_arr = np.asarray([CB_TYPE_NAME if i == cb_id else PL_TYPE_NAME for i in all_ids], dtype=str)

        nb = len(all_ids)
        id_to_slot = {int(bid): slot for slot, bid in enumerate(all_ids)}
        space_coords = np.asarray(["x", "y", "z"], dtype=str)

        # Allocate dense (name, time[, space]) arrays matching the legacy xarray conventions
        rh = np.full((nb, nt, 3), np.nan, dtype=np.float64)
        vh = np.full((nb, nt, 3), np.nan, dtype=np.float64)
        Gmass = np.full((nb, nt), np.nan, dtype=np.float64)
        mass = np.full((nb, nt), np.nan, dtype=np.float64)
        radius = np.full((nb, nt), np.nan, dtype=np.float64)
        rhill = np.full((nb, nt), np.nan, dtype=np.float64)
        status = np.full((nb, nt), np.nan, dtype=np.float64)

        has_gr = "gr_pseudo_vh" in frames["pl"].fields or "gr_pseudo_vh" in frames["tp"].fields
        gr_pseudo_vh = np.full((nb, nt, 3), np.nan, dtype=np.float64) if has_gr else None
        has_rot = "rot" in frames["cb"].fields or "rot" in frames["pl"].fields or "rot" in frames["tp"].fields
        has_density = "density" in frames["cb"].fields or "density" in frames["pl"].fields or "density" in frames["tp"].fields
        density = np.full((nb, nt), np.nan, dtype=np.float64) if has_density else None
        rot = np.full((nb, nt, 3), np.nan, dtype=np.float64) if has_rot else None
        Ip = np.full((nb, nt, 3), np.nan, dtype=np.float64) if has_rot else None
        tau_a = np.full((nb, nt), np.nan, dtype=np.float64) if "tau_a" in frames["tp"].fields else None
        # The attitude quaternions of the bodies that rotate as rigid bodies (#291)
        has_attitude = "attitude" in frames["pl"].fields or "attitude" in frames["cb"].fields
        attitude = np.full((nb, nt, 4), np.nan, dtype=np.float64) if has_attitude else None
        # The deformation of the figures that respond (#291): the equilibrium response and then each relaxation mode, as
        # xx, yy, zz, xy, xz, yz each, then the angular velocity the equilibrium was taken at and last the spin angular
        # momentum of the mantle when the modes last relaxed, which initial conditions taken from a frame carry on
        has_deformation = "deformation" in frames["pl"].fields or "deformation" in frames["cb"].fields
        # The angular velocity of the fluid cores of the figures that respond (#291), in the inertial frame
        has_core = "core_rot" in frames["pl"].fields or "core_rot" in frames["cb"].fields
        core_rot = np.full((nb, nt, 3), np.nan, dtype=np.float64) if has_core else None
        deformation = None
        if has_deformation:
            if "deformation" in frames["cb"].fields:
                width = ak.to_numpy(frames["cb"]["deformation"]).shape[-1]
            else:
                width = len(ak.flatten(frames["pl"], axis=1)["deformation"][0])
            deformation = np.full((nb, nt, width), np.nan, dtype=np.float64)
        # The thermal state of the Yarkovsky force (VOKROUHLICKY model), which the solver saves for restarts
        thermal = None
        for kind in ("pl", "tp"):
            if thermal is None and "thermal_state" in frames[kind].fields and int(ak.sum(ak.num(frames[kind], axis=1))) > 0:
                width = len(ak.flatten(frames[kind], axis=1)["thermal_state"][0])
                thermal = np.full((nb, nt, width), np.nan, dtype=np.float64)

        # Fill central body across all frames
        cb = frames["cb"]
        cb_id0 = int(cb["id"][0])
        cb_slot = id_to_slot.get(cb_id0, 0)
        Gmass[cb_slot, :] = np.asarray(cb["Gmass"], dtype=np.float64)
        mass[cb_slot, :] = np.asarray(cb["mass"], dtype=np.float64)
        radius[cb_slot, :] = np.asarray(cb["radius"], dtype=np.float64)
        if density is not None and "density" in cb.fields:
            density[cb_slot, :] = np.asarray(cb["density"], dtype=np.float64)
        status[cb_slot, :] = 0.0
        if rot is not None and "rot" in cb.fields:
            rot[cb_slot, :, :] = _vector3d_to_numpy(cb["rot"])
        if Ip is not None and "Ip" in cb.fields:
            Ip[cb_slot, :, :] = _vector3d_to_numpy(cb["Ip"])
        if attitude is not None and "attitude" in cb.fields:
            attitude[cb_slot, :, :] = ak.to_numpy(cb["attitude"]).astype(np.float64)
        if deformation is not None and "deformation" in cb.fields:
            deformation[cb_slot, :, :] = ak.to_numpy(cb["deformation"]).astype(np.float64)
        if core_rot is not None and "core_rot" in cb.fields:
            core_rot[cb_slot, :, :] = _vector3d_to_numpy(cb["core_rot"])

        # Extra per-body columns of registered integrators, read only where the file has them
        extra_pl = {
            col: np.full((nb, nt), np.nan, dtype=np.float64) for col in extensions.pl_state_columns() if col in frames["pl"].fields
        }

        # Fill massive bodies (vectorized scatter over flat pl_states!)
        npl_counts = np.asarray(frames["npl"], dtype=np.int64)
        if int(np.sum(npl_counts)) > 0:
            pl_flat = ak.flatten(frames["pl"], axis=1)
            pl_t_idx = np.repeat(np.arange(nt, dtype=np.int64), npl_counts)
            pl_ids_flat = np.asarray(pl_flat["id"], dtype=np.int64)
            pl_slots = np.array([id_to_slot[int(bid)] for bid in pl_ids_flat], dtype=np.int64)

            if "rh" in pl_flat.fields:
                rh[pl_slots, pl_t_idx, :] = _vector3d_to_numpy(pl_flat["rh"])
            if "vh" in pl_flat.fields:
                vh[pl_slots, pl_t_idx, :] = _vector3d_to_numpy(pl_flat["vh"])
            if gr_pseudo_vh is not None and "gr_pseudo_vh" in pl_flat.fields:
                gr_pseudo_vh[pl_slots, pl_t_idx, :] = _vector3d_to_numpy(pl_flat["gr_pseudo_vh"])
            Gmass[pl_slots, pl_t_idx] = np.asarray(pl_flat["Gmass"], dtype=np.float64)
            if "mass" in pl_flat.fields:
                mass[pl_slots, pl_t_idx] = np.asarray(pl_flat["mass"], dtype=np.float64)
            if "radius" in pl_flat.fields:
                radius[pl_slots, pl_t_idx] = np.asarray(pl_flat["radius"], dtype=np.float64)
            if density is not None and "density" in pl_flat.fields:
                density[pl_slots, pl_t_idx] = np.asarray(pl_flat["density"], dtype=np.float64)
            if "rhill" in pl_flat.fields:
                rhill[pl_slots, pl_t_idx] = np.asarray(pl_flat["rhill"], dtype=np.float64)
            if "status" in pl_flat.fields:
                status[pl_slots, pl_t_idx] = np.asarray(pl_flat["status"], dtype=np.float64)
            if rot is not None and "rot" in pl_flat.fields:
                rot[pl_slots, pl_t_idx, :] = _vector3d_to_numpy(pl_flat["rot"])
            if Ip is not None and "Ip" in pl_flat.fields:
                Ip[pl_slots, pl_t_idx, :] = _vector3d_to_numpy(pl_flat["Ip"])
            if attitude is not None and len(pl_flat) > 0 and "attitude" in pl_flat.fields:
                attitude[pl_slots, pl_t_idx, :] = ak.to_numpy(pl_flat["attitude"]).astype(np.float64)
            if deformation is not None and len(pl_flat) > 0 and "deformation" in pl_flat.fields:
                deformation[pl_slots, pl_t_idx, :] = ak.to_numpy(pl_flat["deformation"]).astype(np.float64)
            if core_rot is not None and len(pl_flat) > 0:
                core_rot[pl_slots, pl_t_idx, :] = _vector3d_to_numpy(pl_flat["core_rot"])
            for col, arr in extra_pl.items():
                arr[pl_slots, pl_t_idx] = np.asarray(pl_flat[col], dtype=np.float64)
            if thermal is not None and "thermal_state" in pl_flat.fields:
                thermal[pl_slots, pl_t_idx, :] = ak.to_numpy(pl_flat["thermal_state"]).astype(np.float64)

        # Fill test particles (vectorized scatter over flat tp_states!)
        ntp_counts = np.asarray(ak.num(frames["tp"], axis=1), dtype=np.int64)
        if int(np.sum(ntp_counts)) > 0:
            tp_flat = ak.flatten(frames["tp"], axis=1)
            tp_t_idx = np.repeat(np.arange(nt, dtype=np.int64), ntp_counts)
            tp_ids_flat = np.asarray(tp_flat["id"], dtype=np.int64)
            tp_slots = np.array([id_to_slot[int(bid)] for bid in tp_ids_flat], dtype=np.int64)

            if "rh" in tp_flat.fields:
                rh[tp_slots, tp_t_idx, :] = _vector3d_to_numpy(tp_flat["rh"])
            if "vh" in tp_flat.fields:
                vh[tp_slots, tp_t_idx, :] = _vector3d_to_numpy(tp_flat["vh"])
            if gr_pseudo_vh is not None and "gr_pseudo_vh" in tp_flat.fields:
                gr_pseudo_vh[tp_slots, tp_t_idx, :] = _vector3d_to_numpy(tp_flat["gr_pseudo_vh"])
            if "status" in tp_flat.fields:
                status[tp_slots, tp_t_idx] = np.asarray(tp_flat["status"], dtype=np.float64)
            # Physical properties of test particles, when they have them (#218)
            if "radius" in tp_flat.fields:
                radius[tp_slots, tp_t_idx] = np.asarray(tp_flat["radius"], dtype=np.float64)
            if density is not None and "density" in tp_flat.fields:
                density[tp_slots, tp_t_idx] = np.asarray(tp_flat["density"], dtype=np.float64)
            if rot is not None and "rot" in tp_flat.fields:
                rot[tp_slots, tp_t_idx, :] = _vector3d_to_numpy(tp_flat["rot"])
            if tau_a is not None and "tau_a" in tp_flat.fields:
                tau_a[tp_slots, tp_t_idx] = np.asarray(tp_flat["tau_a"], dtype=np.float64)
            if thermal is not None and "thermal_state" in tp_flat.fields:
                thermal[tp_slots, tp_t_idx, :] = ak.to_numpy(tp_flat["thermal_state"]).astype(np.float64)

        # Fill Ringmoons seeds. A seed is a satellite on a circular, equatorial orbit whose state is its semimajor axis and
        # mass, so its orbital elements are known but its position and velocity are not (they stay NaN)
        seed_slots = seed_t_idx = seed_flat = None
        if "seed" in frames.fields:
            nseed_counts = np.asarray(ak.num(frames["seed"], axis=1), dtype=np.int64)
            if int(np.sum(nseed_counts)) > 0:
                seed_flat = ak.flatten(frames["seed"], axis=1)
                seed_t_all = np.repeat(np.arange(nt, dtype=np.int64), nseed_counts)
                slots = np.array([id_to_slot.get(int(bid), -1) for bid in np.asarray(seed_flat["id"])], dtype=np.int64)
                known = slots >= 0
                seed_slots, seed_t_idx = slots[known], seed_t_all[known]
                seed_flat = seed_flat[known]
                for col, arr in (("Gmass", Gmass), ("mass", mass), ("radius", radius), ("rhill", rhill), ("status", status)):
                    if col in seed_flat.fields:
                        arr[seed_slots, seed_t_idx] = np.asarray(seed_flat[col], dtype=np.float64)
                if density is None and "density" in seed_flat.fields:
                    density = np.full((nb, nt), np.nan, dtype=np.float64)
                if density is not None and "density" in seed_flat.fields:
                    density[seed_slots, seed_t_idx] = np.asarray(seed_flat["density"], dtype=np.float64)

        data_vars: dict[str, Any] = {
            "id": ("name", all_ids),
            "particle_type": ("name", ptypes_arr),
            "rh": (("name", "time", "space"), rh),
            "vh": (("name", "time", "space"), vh),
            "Gmass": (("name", "time"), Gmass),
            "mass": (("name", "time"), mass),
            "radius": (("name", "time"), radius),
            "rhill": (("name", "time"), rhill),
            "status": (("name", "time"), status),
            "npl": ("time", npl_counts),
            "ntp": ("time", ntp_counts),
            "j2rp2": ("time", np.asarray(cb["j2rp2"], dtype=np.float64)),
            "j4rp4": ("time", np.asarray(cb["j4rp4"], dtype=np.float64)),
        }
        if gr_pseudo_vh is not None:
            data_vars["gr_pseudo_vh"] = (("name", "time", "space"), gr_pseudo_vh)
        if density is not None:
            data_vars["density"] = (("name", "time"), density)
        if rot is not None:
            data_vars["rot"] = (("name", "time", "space"), rot)
        if Ip is not None:
            data_vars["Ip"] = (("name", "time", "space"), Ip)
        if tau_a is not None:
            data_vars["tau_a"] = (("name", "time"), tau_a)
        if attitude is not None:
            data_vars["attitude"] = (("name", "time", "quaternion"), attitude)
        if thermal is not None:
            data_vars["thermal_state"] = (("name", "time", "thermal"), thermal)
        if deformation is not None:
            data_vars["deformation"] = (("name", "time", "deformation_component"), deformation)
        if core_rot is not None:
            data_vars["core_rot"] = (("name", "time", "space"), core_rot)
        for col, arr in extra_pl.items():
            data_vars[col] = (("name", "time"), arr)

        # Orbital elements: use stored columns if present, else compute lazily via core.xv2el
        el_names = ("a", "e", "inc", "capom", "omega", "capm", "varpi", "lam", "f", "cape", "capf")
        if compute_elements:
            el_arrays = {k: np.full((nb, nt), np.nan, dtype=np.float64) for k in el_names}
            if int(np.sum(npl_counts)) > 0:
                if "a" in frames["pl"].fields:
                    pl_flat = ak.flatten(frames["pl"], axis=1)
                    for k in el_names:
                        if k in pl_flat.fields:
                            el_arrays[k][pl_slots, pl_t_idx] = np.asarray(pl_flat[k], dtype=np.float64)
                else:
                    pl_el = ak.flatten(frames.pl_elements(), axis=1)
                    for k in el_names:
                        el_arrays[k][pl_slots, pl_t_idx] = np.asarray(pl_el[k], dtype=np.float64)
            if int(np.sum(ntp_counts)) > 0:
                if "a" in frames["tp"].fields:
                    tp_flat = ak.flatten(frames["tp"], axis=1)
                    for k in el_names:
                        if k in tp_flat.fields:
                            el_arrays[k][tp_slots, tp_t_idx] = np.asarray(tp_flat[k], dtype=np.float64)
                else:
                    tp_el = ak.flatten(frames.tp_elements(), axis=1)
                    for k in el_names:
                        el_arrays[k][tp_slots, tp_t_idx] = np.asarray(tp_el[k], dtype=np.float64)
            if seed_flat is not None:
                el_arrays["a"][seed_slots, seed_t_idx] = np.asarray(seed_flat["a"], dtype=np.float64)
                el_arrays["e"][seed_slots, seed_t_idx] = 0.0
                el_arrays["inc"][seed_slots, seed_t_idx] = 0.0
            for k in el_names:
                data_vars[k] = (("name", "time"), el_arrays[k])
        elif seed_flat is not None:
            # The semimajor axis is a seed's state, not an element computed from it
            a_seed = np.full((nb, nt), np.nan, dtype=np.float64)
            a_seed[seed_slots, seed_t_idx] = np.asarray(seed_flat["a"], dtype=np.float64)
            data_vars["a"] = (("name", "time"), a_seed)

        for col in ("nplm", "nseed"):
            if col in frames.fields:
                data_vars[col] = ("time", np.asarray(frames[col]))
        data_vars.update(self._bookkeeping_data_vars(np.asarray(frames["frame_id"], dtype=np.int64)))

        # Body genealogy & static parameters from bodies.arrows
        if bodies_sorted is not None:
            for col in (
                "parent_id",
                "origin_collision_id",
                "origin_type",
                "origin_time",
                "discard_collision_id",
                "discard_body_id",
                "discard_time",
                "albedo",
                "emissivity",
                "rot_k",
                "gamma",
                "heat_capacity",
                "k2",
                "tidal_time_lag",
                "Q",
                "luminosity",
                "byorp_accel",
            ):
                if col in bodies_sorted.fields:
                    vals = bodies_sorted[col]
                    if col in {"origin_type"}:
                        data_vars[col] = ("name", np.asarray([str(s).strip() for s in ak.to_list(vals)], dtype=str))
                    else:
                        data_vars[col] = ("name", np.asarray(vals))
            for col in ("origin_rh", "origin_vh", "discard_rh", "discard_vh"):
                if col in bodies_sorted.fields:
                    data_vars[col] = (("name", "space"), _vector3d_to_numpy(bodies_sorted[col]))

        # Optional central body c_lm
        coords: dict[str, Any] = {"name": names_arr, "time": times, "space": space_coords}
        if attitude is not None:
            coords["quaternion"] = np.array(["q0", "q1", "q2", "q3"])
        clm = self.c_lm
        if clm is not None:
            data_vars["c_lm"] = (("sign", "l", "m"), clm)
            coords["sign"] = np.array([1, -1], dtype=np.int64)
            coords["l"] = np.arange(clm.shape[1], dtype=np.int64)
            coords["m"] = np.arange(clm.shape[2], dtype=np.int64)

        ds = xr.Dataset(data_vars=data_vars, coords=coords)
        ds = _restore_body_gravity(ds, self.dataset_dir / BODY_GRAVITY_FILENAME, cb_slot)
        ds = self._restore_figures(ds, cb_slot)
        return ds

    def _restore_figures(self, ds: xr.Dataset, central_slot: int) -> xr.Dataset:
        """
        Add the fields of the massive bodies with an attitude (``pl_c_lm.arrows``) and the parameters of the figures that
        respond (``figures.arrows``), as the solver saved them (#291). A saved field replaces a dormant one of the same
        body, and the frozen inertia is the one the solver worked out at the start, so initial conditions taken from a
        frame continue the same figures.
        """
        slots = {int(body_id): i for i, body_id in enumerate(ds.id.values)}
        tbl = self._read_stream_table("pl_c_lm.arrows")
        if tbl is not None and tbl.num_rows > 0:
            ids = tbl["id"].to_numpy(zero_copy_only=False)
            sign_idx = tbl["sign_idx"].to_numpy(zero_copy_only=False)
            l_arr = tbl["l"].to_numpy(zero_copy_only=False)
            m_arr = tbl["m"].to_numpy(zero_copy_only=False)
            vals = tbl["c_lm"].to_numpy(zero_copy_only=False)
            size = int(max(l_arr.max(), m_arr.max())) + 1
            coefficients = {}
            for body_id in np.unique(ids):
                if int(body_id) not in slots:
                    continue
                rows = ids == body_id
                coeff = np.zeros((2, size, size))
                coeff[sign_idx[rows] - 1, l_arr[rows], m_arr[rows]] = vals[rows]
                coefficients[slots[int(body_id)]] = coeff
            ds = _merge_c_lm(ds, coefficients, central_slot)
        tbl = self._read_stream_table("figures.arrows")
        if tbl is not None and tbl.num_rows > 0:
            nb = ds.sizes["name"]
            index = [slots.get(int(body_id), -1) for body_id in tbl["id"].to_numpy(zero_copy_only=False)]
            keep = np.array([i >= 0 for i in index])
            index = np.array(index)[keep]
            values = np.full(nb, np.nan)
            values[index] = tbl["k2_elastic"].to_numpy(zero_copy_only=False)[keep]
            ds["k2_elastic"] = ("name", values)
            for col in ("k2_mode", "relaxation_time", "friction_yield"):
                if col not in tbl.column_names:
                    continue
                modes = np.asarray(ak.to_numpy(ak.from_arrow(tbl[col])), dtype=np.float64)[keep]
                values = np.full((nb, modes.shape[1]), np.nan)
                values[index] = modes
                ds[col] = (("name", "relaxation_mode"), values)
            k2_mode = ds["k2_mode"].values
            ds["k2_fluid"] = (
                "name",
                np.where(np.isnan(k2_mode).all(axis=1), np.nan, ds["k2_elastic"].values + np.nansum(k2_mode, axis=1)),
            )
            ds = ds.assign_coords(relaxation_mode=np.arange(ds.sizes["relaxation_mode"]))
            if "core_inertia" in tbl.column_names:
                for col in ("core_inertia", "core_friction"):
                    values = np.full(nb, np.nan)
                    values[index] = tbl[col].to_numpy(zero_copy_only=False)[keep]
                    ds[col] = ("name", values)
            six = np.asarray(ak.to_numpy(ak.from_arrow(tbl["frozen_inertia"])), dtype=np.float64)[keep]
            frozen = np.full((nb, 3, 3), np.nan)
            frozen[index] = _tensor_from_six(six)
            ds["frozen_inertia"] = (("name", "inertia_row", "inertia_col"), frozen)
            ds = ds.assign_coords(inertia_row=["x", "y", "z"], inertia_col=["x", "y", "z"])
        return ds

    def _bookkeeping_data_vars(self, frame_ids: np.ndarray) -> dict[str, Any]:
        """Conservation values and ledger entries as xarray data variables on the frames' time axis.

        Records are matched to frames by ``frame_id``; frames with no record get NaN. Each ledger entry becomes the
        variables ``E_<name>``, ``L_<name>``, and ``GM_<name>``.
        """
        data_vars: dict[str, Any] = {}
        nt = len(frame_ids)
        slot_of = {int(fid): k for k, fid in enumerate(frame_ids)}

        def _slots(tbl: Any) -> tuple[np.ndarray, np.ndarray]:
            fids = tbl["frame_id"].to_numpy(zero_copy_only=False).astype(np.int64, copy=False)
            slots = np.array([slot_of.get(int(f), -1) for f in fids], dtype=np.int64)
            keep = slots >= 0
            return slots[keep], keep

        def _vec(col: Any) -> np.ndarray:
            return np.asarray(col.combine_chunks().flatten().to_numpy(zero_copy_only=False), dtype=np.float64).reshape(-1, 3)

        cons = self._conservation_table()
        if cons is not None and cons.num_rows > 0:
            slots, keep = _slots(cons)
            for col in CONSERVATION_COLUMNS:
                if col not in cons.schema.names:
                    continue
                if col.startswith("L_"):
                    arr = np.full((nt, 3), np.nan)
                    arr[slots] = _vec(cons[col])[keep]
                    data_vars[col] = (("time", "space"), arr)
                else:
                    arr1 = np.full(nt, np.nan)
                    arr1[slots] = cons[col].to_numpy(zero_copy_only=False)[keep]
                    data_vars[col] = ("time", arr1)

        led = self._read_stream_table("ledger.arrows")
        if led is not None and led.num_rows > 0:
            names = np.asarray(led["name"].to_pylist(), dtype=object)
            slots_all = np.array([slot_of.get(int(f), -1) for f in led["frame_id"].to_numpy(zero_copy_only=False)], dtype=np.int64)
            E = led["E"].to_numpy(zero_copy_only=False)
            GM = led["GM"].to_numpy(zero_copy_only=False)
            L = _vec(led["L"])
            for name in dict.fromkeys(names.tolist()):
                sel = (names == name) & (slots_all >= 0)
                e_arr = np.full(nt, np.nan)
                gm_arr = np.full(nt, np.nan)
                l_arr = np.full((nt, 3), np.nan)
                e_arr[slots_all[sel]] = E[sel]
                gm_arr[slots_all[sel]] = GM[sel]
                l_arr[slots_all[sel]] = L[sel]
                data_vars[f"E_{name}"] = ("time", e_arr)
                data_vars[f"L_{name}"] = (("time", "space"), l_arr)
                data_vars[f"GM_{name}"] = ("time", gm_arr)
        return data_vars

    def _perturbers_to_xarray(self) -> xr.Dataset:
        """
        The external perturbers' states recorded with each output frame of a run with external perturbers
        (``ext_pert_states.arrows``), as a dataset with dimensions ``(name, time[, space])``: ``Gmass``, ``radius``, and
        ``rh`` and ``vh``, the position and velocity relative to this run's central body at the frame's time,
        interpolated across the perturber simulation's step as the forces are. Bodies are named ``Body<id>``.
        Immediate bodies keep their local ids. A direct body inherited from a more distant level has id
        ``-(local_id * nouter + depth)``, where nouter counts levels beyond the immediate child and depth
        counts steps outward from that child. :meth:`Simulation.to_xarray` resolves these ids to body names.
        A perturber that the perturber simulation has discarded has NaN states from then on. The perturber
        simulation's own output, not this record, is what a restart reads.
        """
        tbl = self._read_stream_table("ext_pert_states.arrows")
        if tbl is None or tbl.num_rows == 0:
            return xr.Dataset()
        fid = np.asarray(tbl.column("frame_id").to_numpy(), dtype=np.int64)
        tcol = np.asarray(tbl.column("time").to_numpy(), dtype=np.float64)
        ids = np.asarray(tbl.column("id").to_numpy(), dtype=np.int64)
        frame_ids, first = np.unique(fid, return_index=True)
        times = tcol[first]
        all_ids = np.unique(ids)
        it = np.searchsorted(frame_ids, fid)
        ib = np.searchsorted(all_ids, ids)
        nb, nt = len(all_ids), len(frame_ids)

        def vec(col: str) -> np.ndarray:
            return np.asarray(tbl.column(col).combine_chunks().flatten().to_numpy(), dtype=np.float64).reshape(-1, 3)

        Gmass = np.full((nb, nt), np.nan)
        radius = np.full((nb, nt), np.nan)
        rh = np.full((nb, nt, 3), np.nan)
        vh = np.full((nb, nt, 3), np.nan)
        Gmass[ib, it] = np.asarray(tbl.column("Gmass").to_numpy(), dtype=np.float64)
        radius[ib, it] = np.asarray(tbl.column("radius").to_numpy(), dtype=np.float64)
        rh[ib, it, :] = vec("rh")
        vh[ib, it, :] = vec("vh")
        names = np.asarray([f"Body{i}" for i in all_ids], dtype=str)
        return xr.Dataset(
            data_vars={
                "id": ("name", all_ids),
                "Gmass": (("name", "time"), Gmass),
                "radius": (("name", "time"), radius),
                "rh": (("name", "time", "space"), rh),
                "vh": (("name", "time", "space"), vh),
            },
            coords={"name": names, "time": times, "space": np.asarray(["x", "y", "z"], dtype=str)},
        )

    def _collisions_to_xarray(self) -> xr.Dataset:
        ctree = self.collision_tree
        if len(ctree) == 0:
            return xr.Dataset()

        nev = len(ctree)
        cids = np.asarray(ctree["collision_id"], dtype=np.int64)
        max_b = max(int(ak.max(ak.num(ctree["before"]))), int(ak.max(ak.num(ctree["after"]))), 1)
        stages = np.asarray(["before", "after"], dtype=str)
        space = np.asarray(["x", "y", "z"], dtype=str)

        c_id = np.full((nev, 2, max_b), -1, dtype=np.int64)
        c_name = np.full((nev, 2, max_b), "", dtype=object)
        c_ptype = np.full((nev, 2, max_b), "", dtype=object)
        c_Gmass = np.full((nev, 2, max_b), np.nan, dtype=np.float64)
        c_rad = np.full((nev, 2, max_b), np.nan, dtype=np.float64)
        c_rh = np.full((nev, 2, max_b, 3), np.nan, dtype=np.float64)
        c_vh = np.full((nev, 2, max_b, 3), np.nan, dtype=np.float64)

        has_rot = "rot" in ctree["before"].fields or "rot" in ctree["after"].fields
        has_ip = "Ip" in ctree["before"].fields or "Ip" in ctree["after"].fields
        c_rot = np.full((nev, 2, max_b, 3), np.nan, dtype=np.float64) if has_rot else None
        c_Ip = np.full((nev, 2, max_b, 3), np.nan, dtype=np.float64) if has_ip else None

        for ev_i in range(nev):
            for st_i, key in enumerate(("before", "after")):
                grp = ctree[key][ev_i]
                nb = len(grp)
                if nb == 0:
                    continue
                c_id[ev_i, st_i, :nb] = np.asarray(grp["id"], dtype=np.int64)
                c_name[ev_i, st_i, :nb] = [str(s).strip() for s in ak.to_list(grp["name"])]
                if "particle_type" in grp.fields:
                    c_ptype[ev_i, st_i, :nb] = [str(s).strip() for s in ak.to_list(grp["particle_type"])]
                c_Gmass[ev_i, st_i, :nb] = np.asarray(grp["Gmass"], dtype=np.float64)
                c_rad[ev_i, st_i, :nb] = np.asarray(grp["radius"], dtype=np.float64)
                c_rh[ev_i, st_i, :nb, :] = _vector3d_to_numpy(grp["rh"])
                c_vh[ev_i, st_i, :nb, :] = _vector3d_to_numpy(grp["vh"])
                if c_rot is not None and "rot" in grp.fields:
                    c_rot[ev_i, st_i, :nb, :] = _vector3d_to_numpy(grp["rot"])
                if c_Ip is not None and "Ip" in grp.fields:
                    c_Ip[ev_i, st_i, :nb, :] = _vector3d_to_numpy(grp["Ip"])

        data_vars: dict[str, Any] = {
            "time": ("collision_id", np.asarray(ctree["time"], dtype=np.float64)),
            "regime": ("collision_id", np.asarray([str(s).strip() for s in ak.to_list(ctree["regime"])], dtype=str)),
            "Qloss": ("collision_id", np.asarray(ctree["Qloss"], dtype=np.float64)),
            "id": (("collision_id", "stage", "collision_body"), c_id),
            "name": (("collision_id", "stage", "collision_body"), c_name.astype(str)),
            "particle_type": (("collision_id", "stage", "collision_body"), c_ptype.astype(str)),
            "Gmass": (("collision_id", "stage", "collision_body"), c_Gmass),
            "radius": (("collision_id", "stage", "collision_body"), c_rad),
            "rh": (("collision_id", "stage", "collision_body", "space"), c_rh),
            "vh": (("collision_id", "stage", "collision_body", "space"), c_vh),
        }
        if c_Ip is not None:
            data_vars["Ip"] = (("collision_id", "stage", "collision_body", "space"), c_Ip)
        if c_rot is not None:
            data_vars["rot"] = (("collision_id", "stage", "collision_body", "space"), c_rot)

        # Energy and angular momentum conservation fields along (collision_id, stage[, space])
        for scol in ("KE_orbit", "KE_rot", "PE", "BE", "TE"):
            bkey, akey = f"{scol}_before", f"{scol}_after"
            if bkey in ctree.fields and akey in ctree.fields:
                stacked = np.stack(
                    [np.asarray(ctree[bkey], dtype=np.float64), np.asarray(ctree[akey], dtype=np.float64)],
                    axis=1,
                )
                data_vars[scol] = (("collision_id", "stage"), stacked)
        for vcol in ("L_orbit", "L_rot"):
            bkey, akey = f"{vcol}_before", f"{vcol}_after"
            if bkey in ctree.fields and akey in ctree.fields:
                stacked = np.stack(
                    [_vector3d_to_numpy(ctree[bkey]), _vector3d_to_numpy(ctree[akey])],
                    axis=1,
                )
                data_vars[vcol] = (("collision_id", "stage", "space"), stacked)

        ds = xr.Dataset(
            data_vars=data_vars,
            coords={
                "collision_id": cids,
                "stage": stages,
                "collision_body": np.arange(1, max_b + 1, dtype=np.int64),
                "space": space,
            },
        )
        return ds

    def _encounters_to_xarray(self) -> xr.Dataset:
        enc = self.encounter_log
        traj = enc.trajectory
        if len(traj) == 0:
            if len(enc.closest) == 0:
                return xr.Dataset()
            c = enc.closest
            ds = xr.Dataset(
                data_vars={
                    "time": ("encounter", np.asarray(c["time"], dtype=np.float64)),
                    "iloop": ("encounter", np.asarray(c["iloop"], dtype=np.int64)),
                    "id1": ("encounter", np.asarray(c["id1"], dtype=np.int64)),
                    "id2": ("encounter", np.asarray(c["id2"], dtype=np.int64)),
                    "d_min": ("encounter", np.asarray(c["d_min"], dtype=np.float64)),
                    "r1": (("encounter", "space"), _vector3d_to_numpy(c["r1"])),
                    "v1": (("encounter", "space"), _vector3d_to_numpy(c["v1"])),
                    "r2": (("encounter", "space"), _vector3d_to_numpy(c["r2"])),
                    "v2": (("encounter", "space"), _vector3d_to_numpy(c["v2"])),
                },
                coords={"encounter": np.arange(len(c), dtype=np.int64), "space": np.asarray(["x", "y", "z"], dtype=str)},
            )
            return ds

        nt = len(traj)
        times = np.asarray(traj["time"], dtype=np.float64)
        pl_ids = ak.to_numpy(ak.flatten(traj["pl"]["id"])) if ak.sum(traj["npl"]) > 0 else np.empty(0, dtype=np.int64)
        tp_ids = ak.to_numpy(ak.flatten(traj["tp"]["id"])) if ak.sum(traj["ntp"]) > 0 else np.empty(0, dtype=np.int64)
        all_ids = np.unique(np.concatenate([pl_ids, tp_ids])).astype(np.int64)
        nb = len(all_ids)
        id_to_slot = {int(bid): i for i, bid in enumerate(all_ids)}

        # Map body IDs to names from bodies.arrows if available
        id_to_name: dict[int, str] = {}
        if len(self.bodies) > 0:
            for bid, nm in zip(ak.to_list(self.bodies["id"]), ak.to_list(self.bodies["name"]), strict=True):
                id_to_name[int(bid)] = str(nm).strip()
        names = np.asarray([id_to_name.get(int(bid), f"Body{bid}") for bid in all_ids], dtype=str)

        rh = np.full((nb, nt, 3), np.nan, dtype=np.float64)
        vh = np.full((nb, nt, 3), np.nan, dtype=np.float64)
        Gmass = np.full((nb, nt), np.nan, dtype=np.float64)
        if len(pl_ids) > 0:
            pl_f = ak.flatten(traj["pl"], axis=1)
            pl_t = np.repeat(np.arange(nt, dtype=np.int64), np.asarray(traj["npl"], dtype=np.int64))
            pl_s = np.array([id_to_slot[int(bid)] for bid in pl_ids], dtype=np.int64)
            rh[pl_s, pl_t, :] = _vector3d_to_numpy(pl_f["rh"])
            vh[pl_s, pl_t, :] = _vector3d_to_numpy(pl_f["vh"])
            Gmass[pl_s, pl_t] = np.asarray(pl_f["Gmass"], dtype=np.float64)
        if len(tp_ids) > 0:
            tp_f = ak.flatten(traj["tp"], axis=1)
            tp_t = np.repeat(np.arange(nt, dtype=np.int64), np.asarray(traj["ntp"], dtype=np.int64))
            tp_s = np.array([id_to_slot[int(bid)] for bid in tp_ids], dtype=np.int64)
            rh[tp_s, tp_t, :] = _vector3d_to_numpy(tp_f["rh"])
            vh[tp_s, tp_t, :] = _vector3d_to_numpy(tp_f["vh"])

        ds = xr.Dataset(
            data_vars={
                "id": ("name", all_ids),
                "rh": (("name", "time", "space"), rh),
                "vh": (("name", "time", "space"), vh),
                "Gmass": (("name", "time"), Gmass),
            },
            coords={"name": names, "time": times, "space": np.asarray(["x", "y", "z"], dtype=str)},
        )
        return ds


# =============================================================================
# Arrow Initial-Condition Writer (init_cond.swiftest/)
# =============================================================================


def _pa_fixed_list_array(values_2d: np.ndarray, float_type: Any) -> Any:
    """Create a ``pa.FixedSizeListArray`` of width ``values_2d.shape[1]`` from a 2D array."""
    arr = np.ascontiguousarray(values_2d, dtype=np.float32 if float_type == pa.float32() else np.float64)
    width = arr.shape[1]
    flat = pa.array(arr.ravel(), type=float_type)
    return pa.FixedSizeListArray.from_arrays(flat, width)


def _write_arrow_stream(filepath: Path, table: Any) -> None:
    """Write a PyArrow Table as an uncompressed Arrow IPC Stream (``.arrows``)."""
    with pa.OSFile(str(filepath), "wb") as sink, pa_ipc.new_stream(sink, table.schema) as writer:
        if table.num_rows > 0:
            writer.write_table(table)


def _extract_1d_body_var(ds: xr.Dataset, name: str, default: float = 0.0) -> np.ndarray:
    n = ds.sizes["name"]
    if name not in ds:
        return np.full(n, default, dtype=np.float64)
    val = ds[name]
    if "time" in val.dims:
        val = val.isel(time=0)
    arr = np.asarray(val.values, dtype=np.float64)
    return np.where(np.isnan(arr), default, arr)


def _central_rotphase(ds: xr.Dataset, cb_idx: int) -> float:
    """The central body's rotation phase in degrees, 0 if unset. Initial conditions keep it without a body dimension."""
    if "rotphase" not in ds:
        return 0.0
    if "name" in ds["rotphase"].dims:
        return float(_extract_1d_body_var(ds, "rotphase", 0.0)[cb_idx])
    value = float(np.asarray(ds["rotphase"].values, dtype=np.float64).reshape(-1)[0])
    return 0.0 if np.isnan(value) else value


def _extract_vec3_body_var(ds: xr.Dataset, name: str, default: float = 0.0) -> np.ndarray:
    n = ds.sizes["name"]
    if name not in ds:
        return np.full((n, 3), default, dtype=np.float64)
    val = ds[name]
    if "time" in val.dims:
        val = val.isel(time=0)
    if val.dims == ("space", "name"):
        val = val.transpose("name", "space")
    arr = np.asarray(val.values, dtype=np.float64)
    return np.where(np.isnan(arr), default, arr)


def _extract_str_body_var(ds: xr.Dataset, name: str, default: str = "") -> list[str]:
    n = ds.sizes["name"]
    if name not in ds and name not in ds.coords:
        return [default] * n
    val = ds[name]
    if "time" in val.dims:
        val = val.isel(time=0)
    out = []
    for item in val.values:
        if isinstance(item, bytes):
            s = item.decode("utf-8", errors="replace").strip()
        else:
            s = str(item).strip()
        out.append(s if s and s.lower() != "nan" else default)
    return out


BODY_GRAVITY_FILENAME = "body_gravity.json"
_GRAVITY_FIELDS = ("j2rp2", "j4rp4", "c_lm")


def _gravity_for_body(frame: xr.Dataset, index: int, *, central: bool = False) -> dict:
    """Select gravity coefficients for one body at the input frame."""
    fields = {}
    for key in _GRAVITY_FIELDS:
        if key not in frame:
            continue
        values = frame[key]
        if "time" in values.dims:
            values = values.isel(time=0)
        body_dim = next((dim for dim in ("name", "id") if dim in values.dims), None)
        if body_dim is not None:
            values = values.isel({body_dim: index})
        elif not central:
            continue
        if key == "c_lm":
            coeff = values.transpose("sign", "l", "m").values
            if np.isfinite(coeff).any():
                fields[key] = np.nan_to_num(coeff).tolist()
        elif np.isfinite(values.item()):
            fields[key] = float(values.item())
    return fields


def _restore_body_gravity(ds: xr.Dataset, path: Path, central_slot: int) -> xr.Dataset:
    """Restore dormant fields alongside the central field from the solver."""
    if not path.is_file():
        return ds
    stored = json.loads(path.read_text(encoding="utf-8"))
    if not stored:
        return ds
    indices = {str(int(body_id)): i for i, body_id in enumerate(ds.id.values)}
    for key in _GRAVITY_FIELDS[:2]:
        if not any(key in v for v in stored.values()):
            continue
        values = np.full((ds.sizes["name"], ds.sizes["time"]), np.nan)
        if key in ds:
            values[central_slot] = ds[key].values
        for body_id, record in stored.items():
            if body_id in indices and key in record:
                values[indices[body_id]] = record[key]
        ds[key] = (("name", "time"), values)

    coefficients = {indices[i]: np.asarray(record["c_lm"]) for i, record in stored.items() if i in indices and "c_lm" in record}
    return _merge_c_lm(ds, coefficients, central_slot)


def _merge_c_lm(ds: xr.Dataset, coefficients: dict[int, np.ndarray], central_slot: int) -> xr.Dataset:
    """
    Give the bodies in the slots of ``coefficients`` those fields ``(2, l_max+1, l_max+1)``, keeping the fields the
    dataset has already: the central field alone ``(sign, l, m)``, or one per body ``(name, sign, l, m)``.
    """
    if not coefficients:
        return ds
    if "c_lm" in ds:
        if "name" in ds["c_lm"].dims:
            existing = ds["c_lm"].transpose("name", "sign", "l", "m").values
            for index in range(existing.shape[0]):
                if index not in coefficients and np.isfinite(existing[index]).any():
                    coefficients[index] = existing[index]
        elif central_slot not in coefficients:
            coefficients[central_slot] = ds["c_lm"].values
        ds = ds.drop_vars(["c_lm", "sign", "l", "m"])
    size = max(v.shape[1] for v in coefficients.values())
    values = np.full((ds.sizes["name"], 2, size, size), np.nan)
    for index, coeff in coefficients.items():
        values[index] = 0.0
        values[index, :, : coeff.shape[1], : coeff.shape[2]] = np.nan_to_num(coeff)
    ds["c_lm"] = (("name", "sign", "l", "m"), values)
    return ds.assign_coords(sign=[1, -1], l=np.arange(size), m=np.arange(size))


def _tensor_from_six(six: np.ndarray) -> np.ndarray:
    """Symmetric tensors ``(n, 3, 3)`` from their components ``(n, 6)`` as xx, yy, zz, xy, xz, yz."""
    xx, yy, zz, xy, xz, yz = np.moveaxis(np.asarray(six, dtype=np.float64), -1, 0)
    return np.stack([np.stack([xx, xy, xz], -1), np.stack([xy, yy, yz], -1), np.stack([xz, yz, zz], -1)], -2)


def _c_lm_columns(coeff: Any, body_id: int | None = None) -> dict[str, pa.Array]:
    """The rows of a ``c_lm`` stream for one set of coefficients ``(2, l_max+1, l_max+1)``, with the body's id if given."""
    values = np.asarray(coeff, dtype=float)
    sign, deg, order = np.meshgrid(*(np.arange(n) for n in values.shape), indexing="ij")
    columns = {
        "sign_idx": pa.array(sign.ravel() + 1, type=pa.int32()),
        "l": pa.array(deg.ravel(), type=pa.int32()),
        "m": pa.array(order.ravel(), type=pa.int32()),
        "c_lm": pa.array(values.ravel(), type=pa.float64()),
    }
    if body_id is not None:
        columns["id"] = pa.array(np.full(values.size, body_id), type=pa.int32())
    return columns


def write_arrow_init_cond(
    ds: xr.Dataset,
    param: dict[str, Any],
    outdir: os.PathLike | str,
    *,
    in_type: str = "ARROW",
    ring_ds: xr.Dataset | None = None,
    shapes: dict[int, Any] | None = None,
    verbose: bool = True,
) -> Path:
    """
    Write a Swiftest Arrow IPC initial-condition dataset directory (``init_cond.swiftest/``)
    readable directly by the Fortran engine (``IN_TYPE = ARROW | ARROW_DOUBLE | ARROW_FLOAT``).

    The dataset is built in a hidden directory beside ``outdir`` and swapped into place only once it is complete, so
    an error while writing leaves the previous initial conditions intact.

    Raises
    ------
    FileExistsError
        If ``outdir`` is a file, or a non-empty directory that is not a Swiftest Arrow dataset.
    """
    _require_arrow_stack()
    out_path = Path(outdir)
    if out_path.is_symlink() or (out_path.exists() and not out_path.is_dir()):
        raise FileExistsError(f"Cannot write initial conditions to {out_path}: a file of that name exists")
    if out_path.is_dir() and any(out_path.iterdir()) and not is_arrow_dataset_dir(out_path):
        raise FileExistsError(
            f"Refusing to replace {out_path}: it is not a Swiftest Arrow dataset. "
            "Choose another init_cond_file_name, or move the directory's contents elsewhere."
        )

    _log.info(f"Writing initial conditions to Arrow dataset {out_path}", verbose)

    staging = staging_dir_for(out_path)
    try:
        _write_arrow_init_cond_into(staging, ds, param, in_type=in_type, ring_ds=ring_ds)
        if shapes:
            present = {int(i) for i in np.ravel(ds["id"].values)} if "id" in ds else set(shapes)
            write_shape_streams(staging, {i: shp for i, shp in shapes.items() if i in present})
        replace_dir(staging, out_path)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return out_path


def write_shape_streams(out_path: os.PathLike | str, shapes: dict[int, Any]) -> None:
    """
    Write the shapes of the bodies (:class:`swiftest.shape.BodyShape`, by id) to a dataset directory, as the solver
    reads them for collision detection: ``shapes.arrows`` (one row per body: id, the semi-axes a, b, c of its ellipsoid
    or NaN, the quaternion q0..q3 of the ellipsoid's axes in the body frame, the numbers of vertices and faces of its
    mesh, and whether its mesh gives its gravity), ``shape_vertices.arrows`` (id, x, y, z in DU, body frame) and ``shape_faces.arrows`` (id, v1, v2, v3,
    counted from 0). Nothing is written when there are none.
    """
    if not shapes:
        return
    out_path = Path(out_path)
    ids = sorted(shapes)
    semi = np.full((len(ids), 3), np.nan)
    quat = np.zeros((len(ids), 4))
    nvert = np.zeros(len(ids), dtype=np.int32)
    nface = np.zeros(len(ids), dtype=np.int32)
    grav = np.zeros(len(ids), dtype=np.int32)
    vid, verts, fid, faces = [], [], [], []
    for k, body_id in enumerate(ids):
        shp = shapes[body_id]
        if shp.semi_axes is not None:
            semi[k] = shp.semi_axes
        quat[k] = shp.ellipsoid_frame
        grav[k] = int(getattr(shp, "gravity", False))
        if shp.mesh is not None:
            nvert[k] = shp.mesh.nvert
            nface[k] = shp.mesh.nface
            vid.append(np.full(shp.mesh.nvert, body_id, dtype=np.int32))
            verts.append(shp.mesh.vertices)
            fid.append(np.full(shp.mesh.nface, body_id, dtype=np.int32))
            faces.append(shp.mesh.faces)
    columns = {"id": pa.array(np.asarray(ids, dtype=np.int32))}
    for j, key in enumerate("abc"):
        columns[key] = pa.array(semi[:, j], type=pa.float64())
    for j in range(4):
        columns[f"q{j}"] = pa.array(quat[:, j], type=pa.float64())
    columns["nvert"] = pa.array(nvert, type=pa.int32())
    columns["nface"] = pa.array(nface, type=pa.int32())
    columns["gravity"] = pa.array(grav, type=pa.int32())
    _write_arrow_stream(out_path / "shapes.arrows", pa.table(columns))
    if verts:
        v = np.concatenate(verts)
        f = np.concatenate(faces).astype(np.int32)
        _write_arrow_stream(
            out_path / "shape_vertices.arrows",
            pa.table(
                {
                    "id": pa.array(np.concatenate(vid)),
                    "x": pa.array(v[:, 0], type=pa.float64()),
                    "y": pa.array(v[:, 1], type=pa.float64()),
                    "z": pa.array(v[:, 2], type=pa.float64()),
                }
            ),
        )
        _write_arrow_stream(
            out_path / "shape_faces.arrows",
            pa.table(
                {
                    "id": pa.array(np.concatenate(fid)),
                    "v1": pa.array(f[:, 0]),
                    "v2": pa.array(f[:, 1]),
                    "v3": pa.array(f[:, 2]),
                }
            ),
        )


def read_shape_streams(dataset_dir: os.PathLike | str, du_unit: Any = None) -> dict[int, Any]:
    """
    Read the shapes of the bodies from a dataset directory (see :func:`write_shape_streams`), by id. Empty if it has
    none. ``du_unit`` is the simulation's distance unit, which the meshes are tagged with, or a function that gives it:
    called only when there are shapes, so that a dataset without them does not need astropy.
    """
    from .shape import BodyShape, ShapeModel

    dataset_dir = Path(dataset_dir)
    path = dataset_dir / "shapes.arrows"
    if not path.is_file():
        return {}
    _require_arrow_stack()
    with pa.memory_map(str(path), "r") as source:
        tbl = pa_ipc.open_stream(source).read_all().to_pydict()
    meshes: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    if any(n > 0 for n in tbl["nvert"]):
        with pa.memory_map(str(dataset_dir / "shape_vertices.arrows"), "r") as source:
            vt = pa_ipc.open_stream(source).read_all()
        with pa.memory_map(str(dataset_dir / "shape_faces.arrows"), "r") as source:
            ft = pa_ipc.open_stream(source).read_all()
        vids = vt.column("id").to_numpy()
        xyz = np.column_stack([vt.column(c).to_numpy() for c in ("x", "y", "z")])
        fids = ft.column("id").to_numpy()
        tri = np.column_stack([ft.column(c).to_numpy() for c in ("v1", "v2", "v3")]).astype(np.int64)
        for body_id in set(tbl["id"]):
            meshes[int(body_id)] = (xyz[vids == body_id], tri[fids == body_id])
    if callable(du_unit):
        du_unit = du_unit()
    unit = du_unit if du_unit is not None else "m"
    shapes: dict[int, Any] = {}
    for k, body_id in enumerate(tbl["id"]):
        semi = np.array([tbl["a"][k], tbl["b"][k], tbl["c"][k]], dtype=np.float64)
        mesh = None
        if tbl["nvert"][k] > 0:
            v, f = meshes[int(body_id)]
            mesh = ShapeModel(v, f, unit=unit, name=f"body {body_id}")
        shapes[int(body_id)] = BodyShape(
            mesh=mesh,
            semi_axes=None if np.any(np.isnan(semi)) else semi,
            ellipsoid_frame=np.array([tbl[f"q{j}"][k] for j in range(4)], dtype=np.float64),
            gravity=bool(tbl["gravity"][k]) if "gravity" in tbl else False,
        )
    return shapes


def _write_arrow_init_cond_into(
    out_path: Path,
    ds: xr.Dataset,
    param: dict[str, Any],
    *,
    in_type: str,
    ring_ds: xr.Dataset | None,
) -> None:
    """Write the initial-condition dataset files into the existing, empty directory ``out_path``."""
    is_float32 = str(in_type).strip().upper() == "ARROW_FLOAT"
    ftype = pa.float32() if is_float32 else pa.float64()
    np_ftype = np.float32 if is_float32 else np.float64

    in_form = str(param.get("IN_FORM", "XV")).strip().upper()
    lxv = in_form in {"XV", "XVEL"}
    lel = in_form in {"EL", "XVEL"}
    lclose = bool(param.get("CHK_CLOSE", False))
    lrot = bool(param.get("ROTATION", False))
    lgr = bool(param.get("GR", False))
    lyark = bool(_params.radiation_effect(param, "YARKOVSKY"))
    lrad = bool(_params.radiation_effect(param, "RADIATION"))
    ltides = bool(param.get("TIDES", False))
    lyark_schach = bool(param.get("YARKOVSKY_SCHACH", False))
    if "GU" in param:
        gu = float(param["GU"])
    else:
        # The gravitational constant in the simulation's units, as Simulation.GU computes it
        gu = GC * float(param.get("TU2S", 1.0)) ** 2 * float(param.get("MU2KG", 1.0)) / float(param.get("DU2M", 1.0)) ** 3

    # Handle single-frame selection
    frame = ds.isel(time=[0]) if "time" in ds.dims and ds.sizes["time"] > 1 else ds
    t0 = (
        float(frame["time"].values[0]) if "time" in frame.coords and frame.sizes.get("time", 0) > 0 else float(param.get("T0", 0.0))
    )

    # If caller passed a Ringmoons ring dataset directly into swiftest_xr2infile
    if "ringbin" in frame.dims:
        _write_ring_init_arrow(out_path, frame, ftype, np_ftype, lyark_schach, t0)
        return

    names = _extract_str_body_var(frame, "name", default="UNNAMED")
    ptypes = _extract_str_body_var(frame, "particle_type", default="")
    ids = _extract_1d_body_var(frame, "id", default=0.0).astype(np.int32)
    gm_raw = (
        frame["Gmass"].isel(time=0).values
        if "Gmass" in frame and "time" in frame["Gmass"].dims
        else (frame["Gmass"].values if "Gmass" in frame else np.full(len(ids), np.nan))
    )
    gm_raw = np.asarray(gm_raw, dtype=np.float64)

    # Identify CB, PL, TP indices. Without particle_type, the central body has id 0 and a test particle has a Gmass that
    # is NaN or zero, as Simulation._set_particle_type classifies them.
    if any(ptypes):
        cb_indices = [i for i, pt in enumerate(ptypes) if pt == CB_TYPE_NAME]
    else:
        cb_indices = [int(i) for i in np.flatnonzero(ids == 0)]
    if len(cb_indices) != 1:
        raise ValueError(f"Initial conditions need exactly one central body, found {len(cb_indices)}")
    cb_idx = cb_indices[0]

    pl_indices = []
    tp_indices = []
    for i in range(len(ids)):
        if i == cb_idx:
            continue
        pt = ptypes[i]
        if pt == TP_TYPE_NAME or (pt == "" and (np.isnan(gm_raw[i]) or gm_raw[i] == 0.0)):
            tp_indices.append(i)
        elif pt != SEED_TYPE_NAME:
            pl_indices.append(i)

    tidal_lags = _extract_1d_body_var(frame, "tidal_time_lag", 0.0)
    quality = _extract_1d_body_var(frame, "Q", 0.0)
    if ltides:
        if param.get("TIDE_MODEL") == "CONSTANT_Q":
            if np.any(quality[tp_indices] > 0.0):
                raise ValueError("constant-Q tidal dissipation is supported only for massive bodies")
        elif np.any(tidal_lags[tp_indices] > 0.0):
            raise ValueError("tidal_time_lag is supported only for massive bodies")

    # Extract arrays for all bodies
    gmass_all = _extract_1d_body_var(frame, "Gmass", default=0.0)
    mass_all = _extract_1d_body_var(frame, "mass", default=0.0)
    if "mass" not in frame or np.all(mass_all == 0.0):
        mass_all = gmass_all / gu if gu > 0 else gmass_all
    rad_all = _extract_1d_body_var(frame, "radius", default=0.0)
    # Densities are written only when the frame has them (an output frame used as initial conditions). Where one is
    # missing (NaN) the solver takes the density the mass and radius imply
    has_density = "density" in frame
    dens_all = _extract_1d_body_var(frame, "density", default=np.nan) if has_density else None
    rhill_all = _extract_1d_body_var(frame, "rhill", default=0.0)
    rh_all = _extract_vec3_body_var(frame, "rh", default=0.0)
    vh_all = _extract_vec3_body_var(frame, "vh", default=0.0)
    rot_all = _extract_vec3_body_var(frame, "rot", default=0.0)
    Ip_all = _extract_vec3_body_var(frame, "Ip", default=0.0)
    lrigid = bool(param.get("RIGID_ROTATION", False))
    att_all = np.full((frame.sizes["name"], 4), np.nan)
    if lrigid and "attitude" in frame:
        att = frame["attitude"]
        if "time" in att.dims:
            att = att.isel(time=0)
        att_all = np.asarray(att.transpose("name", "quaternion").values, dtype=np.float64)
    has_pvh = lgr and ("gr_pseudo_vh" in frame)
    pvh_all = _extract_vec3_body_var(frame, "gr_pseudo_vh", default=0.0) if has_pvh else None

    el_cols = ("a", "e", "inc", "capom", "omega", "capm", "varpi", "lam", "f", "cape", "capf")
    el_all = {c: _extract_1d_body_var(frame, c, default=0.0) for c in el_cols} if lel else {}

    # 1. Write metadata.json
    central_gravity = _gravity_for_body(frame, cb_idx, central=True)
    has_clm = "c_lm" in central_gravity
    dormant_fields = {}
    for index in pl_indices:
        fields = _gravity_for_body(frame, index)
        if fields:
            dormant_fields[str(ids[index])] = fields
    if dormant_fields:
        (out_path / BODY_GRAVITY_FILENAME).write_text(json.dumps(dormant_fields), encoding="utf-8")
    meta = {
        "format_version": 3,
        "format": "swiftest-arrow-ipc",
        "integrator": str(param.get("INTEGRATOR", "")),
        "in_type": str(in_type),
        "in_form": in_form,
        "MU2KG": float(param.get("MU2KG", 1.0)),
        "DU2M": float(param.get("DU2M", 1.0)),
        "TU2S": float(param.get("TU2S", 1.0)),
        "GU": gu,
        "t0": t0,
        "dt": float(param.get("DT", 0.0)),
        "lclose": lclose,
        "lenergy": bool(param.get("ENERGY", False)),
        "lgr": lgr,
        "lrotation": lrot,
        "ltides": ltides,
        "tide_model": param.get("TIDE_MODEL", "CONSTANT_TIME_LAG"),
        "lyorp": bool(_params.radiation_effect(param, "YORP")),
        "lyarkovsky": lyark,
        "yarkovsky_model": param.get("YARKOVSKY_MODEL", "VOKROUHLICKY"),
        "yarkovsky_rho_cp": float(param.get("YARKOVSKY_RHO_CP", 1.02e6)),
        "lyarkovsky_schach": lyark_schach,
        "lc_lm_exists": has_clm,
    }
    if param.get("COMPOSITION"):
        meta["composition"] = param["COMPOSITION"]
    with (out_path / "metadata.json").open("w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)

    # 2. Write frames.arrows (1 row)
    j2 = central_gravity.get("j2rp2", 0.0)
    j4 = central_gravity.get("j4rp4", 0.0)
    if has_clm and (j2 != 0.0 or j4 != 0.0):
        raise ValueError("The central body has both J2/J4 and c_lm. Choose one gravity model.")

    is_ringmoons = ring_ds is not None and "ringbin" in ring_ds.dims
    f_cols: list[tuple[str, Any]] = [
        ("frame_id", pa.array([0], type=pa.int64())),
        ("time", pa.array([np_ftype(t0)], type=ftype)),
        ("npl", pa.array([len(pl_indices)], type=pa.int32())),
        ("ntp", pa.array([len(tp_indices)], type=pa.int32())),
        ("pl_offset", pa.array([0], type=pa.int64())),
        ("tp_offset", pa.array([0], type=pa.int64())),
    ]
    if is_ringmoons:
        f_cols.append(("nseed", pa.array([0], type=pa.int32())))
        f_cols.append(("seed_offset", pa.array([0], type=pa.int64())))
    f_cols.extend(
        [
            ("cb_id", pa.array([int(ids[cb_idx])], type=pa.int32())),
            ("cb_Gmass", pa.array([np_ftype(gmass_all[cb_idx])], type=ftype)),
            ("cb_mass", pa.array([np_ftype(mass_all[cb_idx])], type=ftype)),
            ("cb_radius", pa.array([np_ftype(rad_all[cb_idx])], type=ftype)),
            *([("cb_density", pa.array([np_ftype(dens_all[cb_idx])], type=ftype))] if dens_all is not None else []),
            ("cb_rb", _pa_fixed_list_array(np.zeros((1, 3), dtype=np.float64), ftype)),
            ("cb_vb", _pa_fixed_list_array(np.zeros((1, 3), dtype=np.float64), ftype)),
            ("cb_j2rp2", pa.array([np_ftype(j2)], type=ftype)),
            ("cb_j4rp4", pa.array([np_ftype(j4)], type=ftype)),
        ]
    )
    if lrot:
        f_cols.extend(
            [
                ("cb_Ip", _pa_fixed_list_array(Ip_all[cb_idx : cb_idx + 1, :], ftype)),
                ("cb_rot", _pa_fixed_list_array(rot_all[cb_idx : cb_idx + 1, :], ftype)),
                ("cb_rotphase", pa.array([np_ftype(_central_rotphase(frame, cb_idx))], type=ftype)),
            ]
        )
    if lrigid:
        f_cols.append(("cb_attitude", _pa_fixed_list_array(att_all[cb_idx : cb_idx + 1, :], ftype)))
        if "deformation" in frame:
            f_cols.append(("cb_deformation", _pa_fixed_list_array(_body_deformation(frame)[cb_idx : cb_idx + 1], ftype)))
        if "core_rot" in frame:
            # The angular velocity of the central body's fluid core (NaN: it starts with the mantle)
            cb_core = _extract_vec3_body_var(frame, "core_rot", default=np.nan)[cb_idx : cb_idx + 1]
            f_cols.append(("cb_core_rot", _pa_fixed_list_array(cb_core, ftype)))
    frames_tbl = pa.table(dict(f_cols))
    _write_arrow_stream(out_path / "frames.arrows", frames_tbl)

    # 3. Write pl_states.arrows
    pl_idx_arr = np.array(pl_indices, dtype=np.int64)
    npl = len(pl_idx_arr)
    pl_cols: list[tuple[str, Any]] = [
        ("id", pa.array(ids[pl_idx_arr], type=pa.int32())),
        ("status", pa.array(np.zeros(npl, dtype=np.int32), type=pa.int32())),
        ("Gmass", pa.array(gmass_all[pl_idx_arr].astype(np_ftype), type=ftype)),
        ("mass", pa.array(mass_all[pl_idx_arr].astype(np_ftype), type=ftype)),
        ("rhill", pa.array(rhill_all[pl_idx_arr].astype(np_ftype), type=ftype)),
    ]
    if lclose:
        pl_cols.append(("radius", pa.array(rad_all[pl_idx_arr].astype(np_ftype), type=ftype)))
        if dens_all is not None:
            pl_cols.append(("density", pa.array(dens_all[pl_idx_arr].astype(np_ftype), type=ftype)))
    if lxv:
        pl_cols.append(("rh", _pa_fixed_list_array(rh_all[pl_idx_arr], ftype)))
        pl_cols.append(("vh", _pa_fixed_list_array(vh_all[pl_idx_arr], ftype)))
        if has_pvh and pvh_all is not None:
            pl_cols.append(("gr_pseudo_vh", _pa_fixed_list_array(pvh_all[pl_idx_arr], ftype)))
    if lel:
        for c in el_cols:
            pl_cols.append((c, pa.array(el_all[c][pl_idx_arr].astype(np_ftype), type=ftype)))
    if lrot:
        pl_cols.append(("Ip", _pa_fixed_list_array(Ip_all[pl_idx_arr], ftype)))
        pl_cols.append(("rot", _pa_fixed_list_array(rot_all[pl_idx_arr], ftype)))
    if lrigid:
        pl_cols.append(("attitude", _pa_fixed_list_array(att_all[pl_idx_arr].reshape(-1, 4), ftype)))
        if "deformation" in frame:
            # The deformation of the figures that respond, from an output frame, which the solver continues
            deform = _body_deformation(frame)
            pl_cols.append(("deformation", _pa_fixed_list_array(deform[pl_idx_arr].reshape(-1, deform.shape[1]), ftype)))
        if "core_rot" in frame:
            # The angular velocity of the fluid cores, which a run from a frame continues (NaN: it starts with the mantle)
            core_rot = _extract_vec3_body_var(frame, "core_rot", default=np.nan)
            pl_cols.append(("core_rot", _pa_fixed_list_array(core_rot[pl_idx_arr], ftype)))
    # Extra per-body columns of registered integrators, after the standard ones as the Fortran writer puts them
    for col in extensions.pl_state_columns():
        if col in frame:
            vals = _extract_1d_body_var(frame, col, default=0.0)
            pl_cols.append((col, pa.array(vals[pl_idx_arr].astype(np_ftype), type=ftype)))
    _write_arrow_stream(out_path / "pl_states.arrows", pa.table(dict(pl_cols)))

    # 4. Write tp_states.arrows
    tp_idx_arr = np.array(tp_indices, dtype=np.int64)
    ntp = len(tp_idx_arr)
    tp_cols: list[tuple[str, Any]] = [
        ("id", pa.array(ids[tp_idx_arr], type=pa.int32())),
        ("status", pa.array(np.zeros(ntp, dtype=np.int32), type=pa.int32())),
    ]
    if lxv:
        tp_cols.append(("rh", _pa_fixed_list_array(rh_all[tp_idx_arr], ftype)))
        tp_cols.append(("vh", _pa_fixed_list_array(vh_all[tp_idx_arr], ftype)))
        if has_pvh and pvh_all is not None:
            tp_cols.append(("gr_pseudo_vh", _pa_fixed_list_array(pvh_all[tp_idx_arr], ftype)))
    if lel:
        for c in el_cols:
            tp_cols.append((c, pa.array(el_all[c][tp_idx_arr].astype(np_ftype), type=ftype)))
    # Test particles given a radius carry physical properties for the non-gravitational forces: radius, density and
    # spin here, the thermal properties in bodies.arrows. A radius column makes the solver allocate them (#218)
    tp_rad = _extract_1d_body_var(frame, "radius", default=np.nan)[tp_idx_arr]
    ltp_phys = bool(np.isfinite(tp_rad).any())
    if ltp_phys:
        tp_dens = _extract_1d_body_var(frame, "density", default=0.0)[tp_idx_arr]
        tp_cols.append(("radius", pa.array(np.nan_to_num(tp_rad, nan=0.0).astype(np_ftype), type=ftype)))
        tp_cols.append(("density", pa.array(tp_dens.astype(np_ftype), type=ftype)))
        tp_cols.append(("rot", _pa_fixed_list_array(rot_all[tp_idx_arr], ftype)))
    # Test particles given a migration timescale carry it for the migration drag; a tau_a column makes the solver allocate
    # it, and a test particle without one (NaN) does not migrate
    tp_taua = _extract_1d_body_var(frame, "tau_a", default=np.nan)[tp_idx_arr]
    if bool(np.isfinite(tp_taua).any()):
        tp_cols.append(("tau_a", pa.array(np.nan_to_num(tp_taua, nan=0.0).astype(np_ftype), type=ftype)))
    _write_arrow_stream(out_path / "tp_states.arrows", pa.table(dict(tp_cols)))

    # 5. Write bodies.arrows (names, particle types, genealogy defaults, static parameters)
    nb = len(ids)
    resolved_ptypes = []
    gmtiny = float(param.get("GMTINY", 0.0))
    for i in range(nb):
        if ptypes[i]:
            resolved_ptypes.append(ptypes[i])
        elif i == cb_idx:
            resolved_ptypes.append(CB_TYPE_NAME)
        elif i in tp_indices:
            resolved_ptypes.append(TP_TYPE_NAME)
        elif gmtiny > 0.0 and gmass_all[i] < gmtiny:
            resolved_ptypes.append(PL_TINY_TYPE_NAME)
        else:
            resolved_ptypes.append(PL_TYPE_NAME)

    origin_types = _extract_str_body_var(frame, "origin_type", default="Initial conditions")
    origin_times = _extract_1d_body_var(frame, "origin_time", default=t0)
    b_cols: list[tuple[str, Any]] = [
        ("id", pa.array(ids, type=pa.int32())),
        ("name", pa.array(names, type=pa.string())),
        ("particle_type", pa.array(resolved_ptypes, type=pa.string())),
        ("status", pa.array(["ACTIVE"] * nb, type=pa.string())),
        ("parent_id", pa.array(np.full(nb, -1, dtype=np.int32), type=pa.int32())),
        ("origin_collision_id", pa.array(np.zeros(nb, dtype=np.int32), type=pa.int32())),
        ("origin_type", pa.array(origin_types, type=pa.string())),
        ("origin_time", pa.array(origin_times.astype(np_ftype), type=ftype)),
        ("origin_rh", _pa_fixed_list_array(rh_all, ftype)),
        ("origin_vh", _pa_fixed_list_array(vh_all, ftype)),
        ("discard_collision_id", pa.array(np.zeros(nb, dtype=np.int32), type=pa.int32())),
        ("discard_body_id", pa.array(np.full(nb, -1, dtype=np.int32), type=pa.int32())),
        ("discard_time", pa.array(np.full(nb, np.finfo(np_ftype).max, dtype=np_ftype), type=ftype)),
        ("discard_rh", _pa_fixed_list_array(np.zeros((nb, 3), dtype=np.float64), ftype)),
        ("discard_vh", _pa_fixed_list_array(np.zeros((nb, 3), dtype=np.float64), ftype)),
    ]
    if lyark or lrad or ltp_phys or _params.radiation_effect(param, "FACET_RADIATION"):
        b_cols.extend(
            [
                ("albedo", pa.array(_extract_1d_body_var(frame, "albedo", 0.0).astype(np_ftype), type=ftype)),
                ("emissivity", pa.array(_extract_1d_body_var(frame, "emissivity", 0.0).astype(np_ftype), type=ftype)),
                ("rot_k", pa.array(_extract_1d_body_var(frame, "rot_k", 0.0).astype(np_ftype), type=ftype)),
                ("gamma", pa.array(_extract_1d_body_var(frame, "gamma", 0.0).astype(np_ftype), type=ftype)),
                (
                    "heat_capacity",
                    pa.array(_extract_1d_body_var(frame, "heat_capacity", 0.0).astype(np_ftype), type=ftype),
                ),
            ]
        )
    if ltides or any(field in frame for field in ("k2", "Q", "tidal_time_lag")):
        b_cols.extend(
            [
                ("k2", pa.array(_extract_1d_body_var(frame, "k2", 0.0).astype(np_ftype), type=ftype)),
                ("Q", pa.array(quality.astype(np_ftype), type=ftype)),
            ]
        )
    if ltides or "tidal_time_lag" in frame:
        b_cols.append(("tidal_time_lag", pa.array(tidal_lags, type=ftype)))
    if "byorp_accel" in frame:
        recoil = _extract_1d_body_var(frame, "byorp_accel")
        for index in np.flatnonzero(recoil):
            if index not in pl_indices or not np.all(np.isfinite(att_all[index])) or not np.any(att_all[index]):
                raise ValueError("byorp_accel requires a massive secondary with an attitude")
        b_cols.append(("byorp_accel", pa.array(recoil.astype(np_ftype), type=ftype)))
    b_cols.append(("luminosity", pa.array(_extract_1d_body_var(frame, "luminosity", 0.0).astype(np_ftype), type=ftype)))
    _write_arrow_stream(out_path / "bodies.arrows", pa.table(dict(b_cols)))

    # 6. Write optional c_lm.arrows, and pl_c_lm.arrows for the massive bodies whose fields act: those with an attitude
    if has_clm:
        _write_arrow_stream(out_path / "c_lm.arrows", pa.table(_c_lm_columns(central_gravity["c_lm"])))
    if lrigid:
        oriented = [
            (int(ids[index]), dormant_fields[str(ids[index])]["c_lm"])
            for index in pl_indices
            if np.all(np.isfinite(att_all[index]))
            and np.any(att_all[index] != 0.0)
            and "c_lm" in dormant_fields.get(str(ids[index]), {})
        ]
        if oriented:
            columns = [_c_lm_columns(coeff, body_id) for body_id, coeff in oriented]
            _write_arrow_stream(
                out_path / "pl_c_lm.arrows",
                pa.table({key: pa.concat_arrays([c[key] for c in columns]) for key in columns[0]}),
            )
    _write_figures_init_arrow(out_path, frame, ids, [cb_idx, *pl_indices], att_all if lrigid else None)

    # 7. Write optional Ringmoons ring_states.arrows & empty seed_states.arrows
    if is_ringmoons and ring_ds is not None:
        _write_ring_init_arrow(out_path, ring_ds, ftype, np_ftype, lyark_schach, t0)

    return


def _body_deformation(frame: xr.Dataset) -> np.ndarray:
    """The deformation of each body's figure ``(name, 6 (nmode + 1) + 6)`` in a frame, NaN for none."""
    deform = frame["deformation"]
    if "time" in deform.dims:
        deform = deform.isel(time=0)
    return np.asarray(deform.transpose("name", "deformation_component").values, dtype=np.float64)


def _write_figures_init_arrow(out_path: Path, frame: xr.Dataset, ids: np.ndarray, indices: Any, att_all: np.ndarray | None) -> None:
    """
    Write ``figures.arrows``: the response (#291) of each body with an attitude and relaxation modes (``k2_mode``,
    ``relaxation_time`` and ``friction_yield``), the central body (id 0) included, padded with NaN to the most modes of
    any. The frozen inertia
    tensor (xx, yy, zz, xy, xz, yz) is NaN where it is not given, so the solver works it out.
    """
    if "k2_mode" not in frame:
        if "core_inertia" in frame and np.any(np.nan_to_num(_extract_1d_body_var(frame, "core_inertia", default=0.0)) > 0):
            raise ValueError("A body has a core_inertia, but only a body whose figure responds can have a core")
        return

    def per_mode(var: str) -> np.ndarray:
        values = frame[var]
        if "time" in values.dims:
            values = values.isel(time=0)
        return np.asarray(values.transpose("name", "relaxation_mode").values, dtype=np.float64)

    k2_mode = per_mode("k2_mode")
    tau = per_mode("relaxation_time") if "relaxation_time" in frame else np.zeros_like(k2_mode)
    yields = per_mode("friction_yield") if "friction_yield" in frame else np.zeros_like(k2_mode)
    k2_elastic = _extract_1d_body_var(frame, "k2_elastic", default=0.0) if "k2_elastic" in frame else None
    core = _extract_1d_body_var(frame, "core_inertia", default=0.0) if "core_inertia" in frame else None
    friction = _extract_1d_body_var(frame, "core_friction", default=0.0) if "core_friction" in frame else None
    frozen = None
    if "frozen_inertia" in frame:
        values = frame["frozen_inertia"]
        if "time" in values.dims:
            values = values.isel(time=0)
        frozen = np.asarray(values.transpose("name", "inertia_row", "inertia_col").values, dtype=np.float64)
    rows = []
    for index in indices:
        modes = np.isfinite(k2_mode[index])
        has_core = core is not None and np.nan_to_num(core[index]) > 0
        if has_core and not modes.any():
            raise ValueError(f"Body {ids[index]} has a core_inertia, but only a body whose figure responds can have a core")
        if not modes.any():
            continue
        if att_all is None or not np.all(np.isfinite(att_all[index])):
            raise ValueError(f"Body {ids[index]} has a k2_fluid, but a figure responds only for a body with an attitude")
        t = frozen[index] if frozen is not None else np.full((3, 3), np.nan)
        rows.append(
            (
                int(ids[index]),
                0.0 if k2_elastic is None or not np.isfinite(k2_elastic[index]) else float(k2_elastic[index]),
                k2_mode[index][modes],
                np.nan_to_num(tau[index][modes]),
                [t[0, 0], t[1, 1], t[2, 2], t[0, 1], t[0, 2], t[1, 2]],
                0.0 if core is None else float(np.nan_to_num(core[index])),
                0.0 if friction is None else float(np.nan_to_num(friction[index])),
                np.nan_to_num(yields[index][modes]),
            )
        )
    if not rows:
        return
    body_id, ke_col, love, time, frozen_col, core_col, kc_col, yield_col = zip(*rows, strict=True)
    nmode = max(len(m) for m in love)

    def padded(values: tuple[np.ndarray, ...]) -> list[list[float]]:
        return [list(v) + [np.nan] * (nmode - len(v)) for v in values]

    _write_arrow_stream(
        out_path / "figures.arrows",
        pa.table(
            {
                "id": pa.array(body_id, type=pa.int32()),
                "k2_elastic": pa.array(ke_col, type=pa.float64()),
                "k2_mode": pa.array(padded(love), type=pa.list_(pa.float64(), nmode)),
                "relaxation_time": pa.array(padded(time), type=pa.list_(pa.float64(), nmode)),
                "frozen_inertia": pa.array(frozen_col, type=pa.list_(pa.float64(), 6)),
                "core_inertia": pa.array(core_col, type=pa.float64()),
                "core_friction": pa.array(kc_col, type=pa.float64()),
                "friction_yield": pa.array(padded(yield_col), type=pa.list_(pa.float64(), nmode)),
            }
        ),
    )


def _write_ring_init_arrow(
    out_path: Path,
    ring_ds: xr.Dataset,
    ftype: Any,
    np_ftype: Any,
    lyark_schach: bool,
    t0: float,
) -> None:
    """Write ``ring_states.arrows`` and empty ``seed_states.arrows`` into ``out_path``."""
    rf = ring_ds.isel(time=0) if "time" in ring_ds.dims else ring_ds
    nbins = rf.sizes["ringbin"]

    def _r1d(name: str, default: float = 0.0) -> np.ndarray:
        if name not in rf:
            return np.full((1, nbins), default, dtype=np.float64)
        arr = np.asarray(rf[name].values, dtype=np.float64).reshape(1, nbins)
        return np.where(np.isnan(arr), default, arr)

    def _rscalar(name: str, default: float = 0.0) -> float:
        if name not in rf:
            return default
        val = float(np.asarray(rf[name].values).ravel()[0])
        return default if np.isnan(val) else val

    r_cols: list[tuple[str, Any]] = [
        ("frame_id", pa.array([0], type=pa.int64())),
        ("time", pa.array([np_ftype(t0)], type=ftype)),
        ("r_inner", pa.array([np_ftype(_rscalar("r_inner", 0.0))], type=ftype)),
        ("r_outer", pa.array([np_ftype(_rscalar("r_outer", 0.0))], type=ftype)),
        ("r", _pa_fixed_list_array(_r1d("r"), ftype)),
        ("sigma", _pa_fixed_list_array(_r1d("sigma"), ftype)),
        ("r_p", _pa_fixed_list_array(_r1d("r_p"), ftype)),
        ("m_p", _pa_fixed_list_array(_r1d("m_p"), ftype)),
        ("tau", _pa_fixed_list_array(_r1d("tau"), ftype)),
        ("nu", _pa_fixed_list_array(_r1d("nu"), ftype)),
        ("Q_toomre", _pa_fixed_list_array(_r1d("Q"), ftype)),
        ("vrel_p", _pa_fixed_list_array(_r1d("vrel_p"), ftype)),
    ]
    if lyark_schach:
        r_cols.extend(
            [
                ("albedo", pa.array([np_ftype(_rscalar("albedo"))], type=ftype)),
                ("emissivity", pa.array([np_ftype(_rscalar("emissivity"))], type=ftype)),
                ("rot_k", pa.array([np_ftype(_rscalar("rot_k"))], type=ftype)),
                ("gamma", pa.array([np_ftype(_rscalar("gamma"))], type=ftype)),
            ]
        )
    _write_arrow_stream(out_path / "ring_states.arrows", pa.table(dict(r_cols)))

    seed_tbl = pa.table(
        {
            "id": pa.array([], type=pa.int32()),
            "status": pa.array([], type=pa.int32()),
            "a": pa.array([], type=ftype),
            "mass": pa.array([], type=ftype),
            "Gmass": pa.array([], type=ftype),
            "radius": pa.array([], type=ftype),
            "rhill": pa.array([], type=ftype),
            "density": pa.array([], type=ftype),
        }
    )
    _write_arrow_stream(out_path / "seed_states.arrows", seed_tbl)
