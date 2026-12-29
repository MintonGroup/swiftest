"""
Copyright 2025 - David Minton.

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
import datetime
import difflib
import fnmatch
import functools
import inspect
import os
import re
import shutil
import sys
import tempfile
import warnings
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any, Literal, Union

import awkward as ak
import numpy as np
import numpy.typing as npt
import xarray as xr
from scipy.spatial.transform import Rotation

from . import _compiled, _fsutil, _log, _params, _solver, _warn, constants, extensions, init_cond, io, legacy, tool, units
from .arrow_data import (
    BODY_GRAVITY_FILENAME,
    HAS_ARROW_STACK,
    SwiftestArrowStore,
    SwiftestEncounterLog,
    SwiftestLineage,
    is_arrow_dataset_dir,
    is_arrow_type,
    read_shape_streams,
    write_arrow_init_cond,
)
from .constants import IntegratorName
from .data import _held
from .migrate import MigrationReport, detect_legacy_simulation, migrate_simulation
from .orientation import attitude_from_rotation
from .physical_properties import get_physical_properties
from .rheology import RUBBLE_PILE_RHEOLOGIES, rubble_pile_modes

FloatLike = float | int | np.number


@contextlib.contextmanager
def _cwd(newdir: Path):
    olddir = Path.cwd()
    os.chdir(str(newdir))
    try:
        yield
    finally:
        os.chdir(str(olddir))


_UNIT_FACTOR_KEYS = ("MU2KG", "DU2M", "TU2S")
_KEEP = object()  # marks a unit name that set_unit_system leaves unchanged
_COLLISION_MODELS = ("MERGE", "BOUNCE", "FRAGGLE")
_COLLISION_GEOMETRIES = ("SPHERE", "ELLIPSOID", "SHAPE")
_FACET_SELF_INTERACTIONS = ("NONE", "SHADOW", "RECAPTURE", "HEATING")


def _parse_ephemeris_date(value: Any) -> str:
    """
    The epoch of the ephemerides as an ISO string in TDB: ``YYYY-MM-DD`` for a date (at 00:00 TDB, as JPL Horizons takes
    it), or ``YYYY-MM-DDTHH:MM:SS.ffffff`` with a time of day. ``value`` is "MBCL", "TODAY", a date, a date and time
    (``YYYY-MM-DD HH:MM[:SS[.fff]]``, with a space or a "T", in TDB), or an astropy ``Time`` in any time scale.
    ``ValueError`` for anything else.
    """
    from astropy.time import Time

    if isinstance(value, Time):
        if not value.isscalar:
            raise ValueError("ephemeris_date must be a single epoch, not an array of times")
        tdb = value.tdb
    elif not isinstance(value, str):
        raise TypeError("ephemeris_date must be a string or an astropy Time")
    elif value.strip().upper() == "MBCL":
        return constants.MINTON_BCL
    elif value.strip().upper() == "TODAY":
        return datetime.date.today().isoformat()
    else:
        text = value.strip()
        try:
            return datetime.date.fromisoformat(text).isoformat()
        except ValueError:
            pass
        invalid = ValueError(
            f"{value!r} is not a valid ephemeris date. Valid options are 'MBCL', 'TODAY', a date 'YYYY-MM-DD', a date and "
            "time 'YYYY-MM-DDTHH:MM:SS' (TDB), or an astropy Time"
        )
        if len(text) <= 10:
            raise invalid
        try:
            tdb = Time(text.replace(" ", "T", 1), format="isot", scale="tdb")
        except ValueError:
            raise invalid from None
    tdb.precision = 6
    iso = tdb.isot
    return iso[:10] if iso.endswith("T00:00:00.000000") else iso


def _as_list(value: Any) -> list:
    """
    One name or id (``str``, ``np.str_``, ``int`` or ``np.integer``) as a one-item list; anything else iterable as a list.
    A NumPy string is not split into its characters.
    """
    if isinstance(value, (str, bytes, int, np.integer, np.str_)):
        return [value]
    return list(value)


@functools.cache
def _setter_argument_names(function: Callable[..., Any]) -> frozenset[str]:
    names = inspect.signature(function).parameters
    return frozenset(n for n, p in names.items() if p.kind is p.POSITIONAL_OR_KEYWORD and n not in ("self", "verbose"))


def _setter_arguments(setter: Callable[..., Any]) -> frozenset[str]:
    """The named arguments of one of Simulation's grouped setters (a bound method)."""
    return _setter_argument_names(getattr(setter, "__func__", setter))


# Arguments of Simulation and set_parameter that have a new name, which an old name is refused with
_RENAMED_ARGUMENTS = {
    "facet_radiation": "mesh_radiation",
    "facet_self_interaction": "mesh_self_interaction",
    "facet_view_rays": "mesh_view_rays",
    "facet_mutual_heating": "mesh_mutual_heating",
    "minimum_fragment_gmass": "fragment_min_gmass",
    "minimum_fragment_mass": "fragment_min_mass",
    "nfrag_reduction": "fragment_reduction",
    "nfrag_max": "fragment_max",
    "nfrag_reference_gmass": "fragment_reference_gmass",
    "nfrag_reference_mass": "fragment_reference_mass",
    "yarkovsky_schach": "a setting of the Ringmoons extension, sim.ringmoons.set_parameter(yarkovsky_schach=...)",
}


def _reject_unknown_kwargs(function: str, kwargs: Mapping[str, Any], valid: Sequence[str]) -> None:
    """
    Raise ``TypeError`` for keyword arguments a method does not take, suggesting the closest valid name.
    """
    if not kwargs:
        return
    messages = []
    for key in kwargs:
        close = difflib.get_close_matches(key, list(valid), n=1)
        messages.append(f"{key!r}" + (f" (did you mean {close[0]!r}?)" if close else ""))
    raise TypeError(f"{function}() got unexpected keyword argument(s) {', '.join(messages)}")


def _frames_identical(a: xr.Dataset, b: xr.Dataset, name: str) -> bool:
    """Whether a variable of two output frames is the same bit for bit, body by body (by name)."""
    if (name in a) != (name in b):
        return False
    if name not in a:
        return True
    va, vb = xr.align(a[name], b[name], join="outer")
    return bool(np.array_equal(va.values, vb.values, equal_nan=True))


def _invalid_choice(name: str, value: Any, choices: Sequence[str]) -> str:
    """
    The message for a value outside its choices, with the closest choice when one is near.
    """
    message = f"{value!r} is not a valid {name}. Valid options are {', '.join(choices)}"
    if isinstance(value, str):
        close = difflib.get_close_matches(value.strip().upper(), [c.upper() for c in choices], n=1)
        if close:
            match = next(c for c in choices if c.upper() == close[0])
            message += f". Did you mean {match!r}?"
    return message


# Files a run writes beside its output store; clean() deletes them before a new run
_RUN_OUTPUT_NAMES = (
    "fraggle.log",
    "swiftest.log",
    "collisions.log",
    "collisions.nc",
    "encounters.nc",
    "ext_pert.restart.bin",  # written by older versions; restarts now read the child's own frames
)

# Leftovers of interrupted writes (see _fsutil.staging_dir_for and replace_dir) and of migrations
_LEFTOVER_PATTERNS = (".*.staging", ".*.old-*", ".*.tmp", ".*.migrating")


def _remove_simulation_products(simdir: Path, names: set[str], child_dirs: list[str]) -> list[str]:
    """
    Delete what Swiftest wrote in ``simdir`` and return the names of the entries that were kept.

    An entry is Swiftest's if its name is in ``names``, it is a ``param.*.in`` file, it is a leftover of an interrupted
    write, or it is a ``*.swiftest`` Arrow store (a directory holding ``metadata.json``). A directory named in
    ``child_dirs`` holds a child simulation and is cleaned the same way, then removed if empty.
    """
    for entry in list(simdir.iterdir()):
        name = entry.name
        if child_dirs and name == child_dirs[0] and entry.is_dir() and not entry.is_symlink():
            child_names = set(_RUN_OUTPUT_NAMES) | {
                "param.yaml",
                "param.in",
                "param.restart.in",
                "init_cond.swiftest",
                "data.swiftest",
            }
            if not _remove_simulation_products(entry, child_names, child_dirs[1:]):
                entry.rmdir()
            continue
        is_store = name.endswith(".swiftest") and entry.is_dir() and (entry / "metadata.json").is_file()
        if not (
            name in names
            or is_store
            or (fnmatch.fnmatch(name, "param.*.in") and not entry.is_dir())
            or any(fnmatch.fnmatch(name, pat) for pat in _LEFTOVER_PATTERNS)
        ):
            continue
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry)
        else:
            entry.unlink()
    return [entry.name for entry in simdir.iterdir()]


def _called_from_outside_package() -> bool:
    """True if the code that called the caller of this function is outside the swiftest package."""
    frame = inspect.currentframe()
    caller = frame.f_back.f_back if frame is not None and frame.f_back is not None else None
    if caller is None:
        return True
    module = str(caller.f_globals.get("__name__", ""))
    return module != "swiftest" and not module.startswith("swiftest.")


def _relaxation_modes(
    k2_fluid: npt.NDArray[np.float64] | None,
    k2_elastic: npt.NDArray[np.float64] | None,
    k2_mode: Any,
    relaxation_time: Any,
    nbodies: int | None,
    friction_yield: Any = None,
) -> tuple[Any, Any, Any, Any, int | None]:
    """
    The relaxation modes of the figures that respond (#291) from the arguments of ``add_body`` and ``modify_body``: the
    Love number, time and frictional yield of each, as ``(n, nmode)`` arrays, and the fluid Love number k2_elastic + sum
    of k2_mode. Without ``k2_mode``, ``relaxation_time`` and ``friction_yield`` have one value per body and ``k2_fluid``
    gives the one mode.
    """

    def per_mode(val: Any, label: str) -> npt.NDArray[np.float64]:
        val = np.array(val, dtype=np.float64, ndmin=1)
        if val.ndim == 1:
            val = val[np.newaxis]
        if val.ndim != 2:
            raise ValueError(f"{label} must have one value per mode, (nmode,) or (n, nmode), not shape {val.shape}")
        return val

    def check_count(n: int) -> int:
        if nbodies is not None and n != nbodies:
            raise ValueError(f"Mismatched array lengths. Got {n} when expecting {nbodies}")
        return n

    if k2_fluid is not None and np.any(np.isfinite(k2_fluid) & (k2_fluid <= 0)):
        raise ValueError("k2_fluid must be positive")
    if k2_elastic is not None and np.any(k2_elastic < 0):
        raise ValueError("k2_elastic must be nonnegative")
    elastic = 0.0 if k2_elastic is None else np.nan_to_num(k2_elastic)
    if k2_mode is None:
        if relaxation_time is not None:
            relaxation_time = np.array(relaxation_time, dtype=np.float64, ndmin=1)
            if relaxation_time.ndim != 1:
                raise ValueError(f"Expected one relaxation_time per body without k2_mode, not shape {relaxation_time.shape}")
            nbodies = check_count(len(relaxation_time))
            relaxation_time = relaxation_time[:, np.newaxis]
        if k2_fluid is not None:
            k2_mode = (k2_fluid - elastic)[:, np.newaxis]
            if np.any(k2_mode < 0):
                raise ValueError("k2_elastic must not exceed k2_fluid")
    else:
        k2_mode = per_mode(k2_mode, "k2_mode")
        relaxation_time = np.zeros_like(k2_mode) if relaxation_time is None else per_mode(relaxation_time, "relaxation_time")
        if relaxation_time.shape != k2_mode.shape:
            raise ValueError(f"relaxation_time {relaxation_time.shape} and k2_mode {k2_mode.shape} must match")
        nbodies = check_count(k2_mode.shape[0])
        if np.any(k2_mode < 0):
            raise ValueError("k2_mode must be nonnegative")
        relaxation_time = np.where(np.isnan(k2_mode), np.nan, relaxation_time)
        total = np.where(np.isnan(k2_mode).all(axis=1), np.nan, elastic + np.nansum(k2_mode, axis=1))
        if k2_fluid is not None and not np.allclose(k2_fluid, total, rtol=1e-12, atol=0, equal_nan=True):
            raise ValueError("k2_fluid must be k2_elastic plus the sum of k2_mode")
        k2_fluid = total
    if relaxation_time is not None and np.any(relaxation_time < 0):
        raise ValueError("relaxation_time must be nonnegative")
    if friction_yield is not None:
        if k2_mode is None:
            raise ValueError("friction_yield needs relaxation modes: k2_mode or k2_fluid")
        friction_yield = np.array(friction_yield, dtype=np.float64, ndmin=1)
        if friction_yield.ndim == 1 and k2_mode.shape[1] == 1 and friction_yield.shape[0] == k2_mode.shape[0]:
            friction_yield = friction_yield[:, np.newaxis]
        friction_yield = per_mode(friction_yield, "friction_yield")
        if friction_yield.shape != k2_mode.shape:
            raise ValueError(f"friction_yield {friction_yield.shape} and k2_mode {k2_mode.shape} must match")
        if np.any(friction_yield < 0):
            raise ValueError("friction_yield must be nonnegative")
        friction_yield = np.where(np.isnan(k2_mode), np.nan, np.nan_to_num(friction_yield))
        if relaxation_time is not None and np.any((friction_yield > 0) & (np.nan_to_num(relaxation_time) > 0)):
            raise ValueError("A mode that slips by friction (friction_yield > 0) has no relaxation_time")
    return k2_fluid, k2_mode, relaxation_time, friction_yield, nbodies


def _rubble_pile_arguments(
    rheology: str,
    radius: npt.NDArray[np.float64] | None,
    rot: npt.NDArray[np.float64] | None,
    q_over_k2: npt.NDArray[np.float64] | None,
    tidal_band: Any,
    du2m: float,
    nbodies: int | None,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64], int]:
    """
    The elastic Love number, and the Love numbers and times of the relaxation modes padded with NaN, of the bodies given
    a ``rheology`` preset (``swiftest.rheology.rubble_pile_modes``), from their radii (DU) and spins (deg / TU) or bands
    of forcing periods (TU).
    """
    if rheology not in RUBBLE_PILE_RHEOLOGIES:
        raise ValueError(f"rheology must be one of {', '.join(RUBBLE_PILE_RHEOLOGIES)}, not {rheology!r}")
    if radius is None:
        raise ValueError(f"The {rheology} rheology needs the radius of the body")
    n = len(radius)
    if nbodies is not None and n != nbodies:
        raise ValueError(f"Mismatched array lengths. Got {n} when expecting {nbodies}")
    if tidal_band is None:
        if rot is None:
            raise ValueError(f"The {rheology} rheology needs the spin of the body (rot) or a tidal_band")
        spin = np.linalg.norm(np.asarray(rot, dtype=np.float64).reshape(n, 3), axis=1)
        if np.any(~(spin > 0)):
            raise ValueError(f"The {rheology} rheology needs a spinning body (rot) or a tidal_band")
        band = np.column_stack([36.0 / spin, 3600.0 / spin])
    else:
        band = np.broadcast_to(np.asarray(tidal_band, dtype=np.float64), (n, 2))
    q_over_k2 = np.full(n, np.nan) if q_over_k2 is None else np.broadcast_to(q_over_k2, (n,))
    modes = [
        rubble_pile_modes(
            float(radius[i]) * du2m,
            float(band[i, 0]),
            float(band[i, 1]),
            q_over_k2=None if np.isnan(q_over_k2[i]) else float(q_over_k2[i]),
            excited=rheology == "rubble_pile_excited",
        )
        for i in range(n)
    ]
    nmode = max(len(m.k2_mode) for m in modes)
    k2_mode = np.full((n, nmode), np.nan)
    relaxation_time = np.full((n, nmode), np.nan)
    for i, m in enumerate(modes):
        k2_mode[i, : len(m.k2_mode)] = m.k2_mode
        relaxation_time[i, : len(m.k2_mode)] = m.relaxation_time
    return np.array([m.k2_elastic for m in modes]), k2_mode, relaxation_time, n


def _union_relaxation_modes(old: xr.Dataset, new: xr.Dataset) -> tuple[xr.Dataset, xr.Dataset]:
    """Both datasets with the same relaxation modes (``relaxation_mode``), NaN for those a body does not have."""
    if "relaxation_mode" not in old.dims or "relaxation_mode" not in new.dims:
        return old, new
    coords = {"relaxation_mode": np.union1d(old["relaxation_mode"], new["relaxation_mode"])}
    return old.reindex(coords), new.reindex(coords)


def _central_body_name(ds: xr.Dataset) -> str | None:
    """The name of the dataset's central body (particle type ``CB_TYPE_NAME``), or None if it has none."""
    if "particle_type" not in ds.variables or "name" not in ds.variables:
        return None
    pt = ds["particle_type"]
    if "time" in pt.dims:
        pt = pt.isel(time=0)
    is_cb = (pt == constants.CB_TYPE_NAME).compute()
    if pt.ndim != 1 or not is_cb.any():
        return None
    return str(ds["name"].isel({pt.dims[0]: is_cb}).values[0])


# Dimensional parameters for which a negative value is a flag (a check turned off, or MIN_GMFRAG taken from GMTINY), kept
# as it is when the unit system changes
_NEGATIVE_MEANS_UNSET = frozenset({"CHK_RMIN", "CHK_RMAX", "CHK_EJECT", "CHK_QMIN", "MIN_GMFRAG"})


def _default_param_file(simdir: Path) -> str:
    """The parameter file of ``simdir`` when none is named: ``param.yaml``, or an existing ``param.in`` without one."""
    if not (simdir / "param.yaml").is_file() and (simdir / "param.in").is_file():
        return "param.in"
    return "param.yaml"


def _is_yaml_name(name: os.PathLike | str) -> bool:
    return Path(name).suffix.lower() in (".yaml", ".yml")


class Simulation:
    """
    Defines the basic Swift/Swifter/Swiftest simulation object.

    """

    def __init__(
        self,
        simdir: os.PathLike | Path | str = "simdata",
        param_file: os.PathLike | Path | str | None = None,
        read_param: bool | None = None,
        read_data: bool = False,
        read_init_cond: bool | None = None,
        read_collisions: bool | None = None,
        read_encounters: bool | None = None,
        clean: bool = False,
        dask: bool = False,
        codename: Literal["Swiftest", "Swifter", "Swift"] = "Swiftest",
        integrator: IntegratorName | str | None = None,
        coarray: bool | None = None,
        verbose: bool = True,
        *,
        start_file: os.PathLike | str | None = None,
        units: str | None = None,
        cb_name: str = "Central Body",
        cb_radius: float | None = None,
        autosave: bool = False,
        extensions: Sequence[str] | Mapping[str, Mapping[str, Any]] | None = None,
        **kwargs: Any,
    ):
        """
        Set up a new simulation object with the given parameters.

        Parameters for a given Simulation object can be set a number of different ways, including via a parameter input
        file, arguments to Simulation, the general `set_parameter` method, or the specific setters for groups of
        similar parameters (e.g. set_init_cond_files, set_simulation_time, etc.). Each parameter has a default value
        that can be overridden by an argument to Simulation(). Some argument parameters have equivalent values that
        are passed to the Swiftest driver Fortran function via a parameter input file. When declaring a new
        Simulation object, parameters are chosen in the following way, from highest to lowest priority

        #. Arguments to Simulation()
        #. The parameter input file given by `param_file` under the following conditions

            - `read_param` is True, or is implied by one of the other `read_*` arguments.
            - The file given by `param_file` exists. The default file is `param.yaml` in the directory `simdir`.
            - The argument has an equivalent parameter or set of parameters in the parameter input file.

        #. Default values (see below)

        Parameters
        ----------
        simdir : str, path-like, or None, default "simdata"
            The directory where the simulation data will be stored.
        param_file : str, path-like, or None, optional
            The name of the parameter input file that will be passed to the integrator, relative to `simdir`. It is
            written when the simulation is saved or run. If not given, it is ``param.yaml``, unless `simdir` holds a
            ``param.in`` and no ``param.yaml``, when it is that ``param.in``: the classic parameter file of an older
            Swiftest, which Swiftest reads for two more releases (convert it with ``swiftest-migrate --param``) or the
            parameter file of a Swift or Swifter run.
        read_param : bool, optional
            If True, read the parameter file given by `param_file` if it exists (its values are overridden by the other
            arguments).
            If False, start from the defaults. If not given, an existing parameter file is still read, with a
            FutureWarning: a future release will read it only when `read_param` is True.
        read_data : bool, default False
            If True, read the output dataset (the parameter `BIN_OUT`, default "data.swiftest") if it exists, and warn if
            it doesn't. If True, then `read_param` will also be set to True.
        read_init_cond: bool, default None
            If True, read the initial conditions (the parameter `NC_IN`, default "init_cond.swiftest"), and raise
            FileNotFoundError if they don't exist. If None, then it will take the value of `read_data`, and missing
            initial conditions are skipped. If True, then `read_param` will also be set to True.
        read_collisions : bool, default None
            If True, read the collision history of the output dataset.
            If None, then it will take the value of `read_data`.
            If True, then `read_param` will also be set to True
        read_encounters : bool, default None
            If True, read the encounter history of the output dataset.
            If True, then `read_param` will also be set to True
            If None, then it will take the value of `read_data`.
        clean : bool, default False
            If True, then delete the `simdir` directory before initializing the simulation. If `read_param` is True, then this will
            be ignored.
        dask : bool, default False
            If true, will use Dask to lazily load data (useful for very large datasets).
        codename : {"Swiftest", "Swifter", "Swift"}, default "Swiftest"
            Format of the simulation in `simdir`. When `read_param` is True and `simdir` holds a Swift or Swifter run,
            the legacy format is detected automatically: its inputs (and, with `read_data`, its binary output) are
            loaded without modifying `simdir`, ready for inspection or for :meth:`~swiftest.Simulation.convert`.
            See also :meth:`~swiftest.Simulation.from_legacy`.
        integrator : str, optional
            The integrator to use (see :attr:`integrator` for the names). Defaults to "symba" for new simulations; for an
            existing or legacy simulation it defaults to the integrator recorded in (or inferred from) its files.
        coarray : bool, optional
            If true, will employ Coarrays on test particle structures to run in single program/multiple data parallel mode.
            In order to use this capability, Swiftest must be compiled for Coarray support. WHM, Helio, RMVS, and SyMBA
            (when massive-body close-encounter checks are disabled via ``plpl_encounter_check=False``, which
            ``coarray=True`` sets automatically) are compatible; Ringmoons, TU4, and IAS15 are not.
            Left out, an existing parameter file's setting is kept, and a new simulation does not use Coarrays.
        verbose : bool, default True
            If set to True, then more information is printed by Simulation methods as they are executed. Setting to
            False suppresses progress and informational messages; warnings and errors are reported either way.
        start_file : path-like, optional
            For a Swift run read with `read_param`: the Swift start file (``start.in`` or ``swift.in``), if it is not
            found automatically.
        units : str, optional
            For a Swift or Swifter run: the name of its unit system, if it is one of the named systems. Swift and
            Swifter are scale-free, so give this or `MU2KG`, `DU2M` and `TU2S` for the simulation to carry units.
        cb_name : str, default "Central Body"
            For a Swift or Swifter run: the name of the central body.
        cb_radius : float, optional
            For a Swift or Swifter run: the radius of the central body.
        autosave : bool, default False
            Deprecated: write the initial conditions and parameter file after every change to the bodies or units, as
            earlier versions did. Call :meth:`save` instead (:meth:`run` saves first).
        extensions : list of str or dict, optional
            Extensions (add-ons) to enable, by their registered names (:meth:`add_extension`): a list of names, as in
            ``["ringmoons"]``, or a dict of names to the parameters of each, as in
            ``{"ringmoons": {"nbins": 256}}``. Each is then reached as an attribute named for it (``sim.ringmoons``).
            Prototype for #216.
        **kwargs : Any
            Any valid keyword arguments accepted by :meth:`~swiftest.Simulation.set_parameter`, including
            `init_cond_file_name`, `output_file_name` and the other file settings.
        """
        self.verbose = verbose
        if autosave:
            _warn.warn(
                "Simulation(autosave=True) is deprecated: call sim.save() to write the initial conditions (sim.run() saves first)",
                DeprecationWarning,
            )
        self._autosave_enabled = bool(autosave)

        # Define some instance variables
        self._getter_column_width = 32
        self._param = {}
        self._param_file = None
        self._data = _held()
        self._init_cond = _held()
        self._ring = _held()
        self._encounters = _held()
        self._collisions = _held()
        self._arrow_store: SwiftestArrowStore | None = None
        self._legacy_tempdir: tempfile.TemporaryDirectory[str] | None = None
        self._legacy_param: dict[str, Any] | None = None
        self._legacy_init_frame: legacy.LegacyFrame | None = None
        self._MU_name = "MU"
        self._DU_name = "DU"
        self._TU_name = "TU"
        self._MU2KG = None
        self._KG2MU = None
        self._TU2S = None
        self._S2TU = None
        self._DU2M = None
        self._M2DU = None
        self._GU = None
        self._solar_system_targets: dict[str, str | int] = {}
        self._ephemeris_date = constants.MINTON_BCL
        self._codename = None
        self._integrator = None
        self._restart = False
        self._external_perturbers: Simulation | None = None
        self._awaiting_inner_host = False
        # The shapes of the bodies that have one (swiftest.shape.BodyShape), by id, for collision detection
        self.shapes: dict[int, Any] = {}
        # The extension objects made so far, by name (see add_extension); whether one is on is kept in the parameters
        self._extension_objs: dict[str, Any] = {}

        # The parameter file keys that users set, and their arguments of Simulation() and set_parameter(), from the
        # parameter schema. The `_param_to_argument` property adds those of registered integrators.
        self._builtin_param_to_argument = _params.schema().key_to_argument()

        # Define default parameters
        self.MU_name = "MSun"
        self.MU2KG = constants.MSun
        self.DU_name = "AU"
        self.DU2M = constants.AU2M
        self.TU_name = "y"
        self.TU2S = constants.YR2S
        self.param = _params.schema().param_defaults()
        self.param["CHK_RMIN"] = constants.RSun * self.M2DU

        self.codename = codename
        self._codename_explicit = codename != "Swiftest"
        # None means "not specified": SyMBA for new simulations, or whatever a legacy or existing run used
        self._integrator_explicit = integrator is not None
        if integrator is None:
            integrator = "symba"
        self.integrator = integrator
        self.simdir = simdir
        if param_file is None:
            param_file = _default_param_file(self.simdir)

        explicit_read_init_cond = bool(read_init_cond)
        if read_init_cond is None:
            read_init_cond = read_data

        if read_collisions is None:
            read_collisions = read_data

        if read_encounters is None:
            read_encounters = read_data

        if read_init_cond or read_data or read_collisions or read_encounters:
            read_param = True

        if read_param is None:
            # Deprecated: the parameter file was always read when it existed, whatever read_param said
            read_param = False
            if not clean and self.codename == "Swiftest" and (self.simdir / param_file).is_file():
                _warn.warn(
                    f"Reading the existing parameter file {self.simdir / param_file} because it exists. Pass "
                    "read_param=True to keep reading it, or read_param=False to start from the defaults; a future "
                    "release will read it only when read_param=True.",
                    FutureWarning,
                )
                read_param = True

        if clean and not read_param:
            self.clean(deep=True)

        # Auto-detect legacy Swift or Swifter directories before the parameter file is read
        legacy_start_file = start_file
        legacy_units = units
        legacy_cb_name = cb_name
        legacy_cb_radius = cb_radius
        legacy_info: legacy.LegacyCodeInfo | None = None
        if read_param and self.simdir.is_dir():
            legacy_info = legacy.detect_legacy_code(self.simdir, param_file=param_file, start_file=legacy_start_file)
            if not self._codename_explicit and legacy_info.codename in {"Swift", "Swifter"}:
                self.codename = legacy_info.codename
                if legacy_info.param_file is not None:
                    param_file = legacy_info.param_file.name

        self.param_file = param_file

        # coarray is named in the signature, so it is not in kwargs: pass it on like the other parameters. Left out (None),
        # it keeps the value of an existing parameter file, or the default, False
        if coarray is not None:
            kwargs["coarray"] = coarray

        # Parameters are set in reverse priority order. First the defaults, then values from a pre-existing input file,
        # then using the arguments passed via **kwargs.
        # --------------------------
        # Lowest Priority: Defaults:
        # --------------------------
        # The defaults come from the parameter schema (above); apply the default unit system (GU and the unit names) and
        # the rules that tie the parameters to the integrator.
        self._set_unit_system(verbose=False)
        self._apply_parameter_rules()

        # -----------------------------------------------------------------
        # Higher Priority: Values from a file (if requested and it exists)
        # -----------------------------------------------------------------

        # If the user asks to read in an old parameter file or output file, override any default parameters with values from the file
        # If the file doesn't exist, flag it for now so we know to create it

        if read_param:
            if self.codename in {"Swift", "Swifter"}:
                self._load_legacy_directory(
                    legacy_info=legacy_info,
                    read_data=read_data,
                    units=legacy_units,
                    cb_name=legacy_cb_name,
                    cb_radius=legacy_cb_radius,
                    integrator_override=integrator if self._integrator_explicit else None,
                    gmtiny_override=kwargs.get("gmtiny"),
                    MU2KG_override=kwargs.get("MU2KG"),
                    DU2M_override=kwargs.get("DU2M"),
                    TU2S_override=kwargs.get("TU2S"),
                    verbose=verbose,
                )
            elif (self.simdir / self.param_file).is_file():
                self.read_param(**kwargs)

        # -----------------------------------------------------------------
        # Highest Priority: Values from arguments passed to Simulation()
        # -----------------------------------------------------------------
        if len(kwargs) > 0:
            self.set_parameter(**kwargs)

        if self._uses_ringmoons:
            self._ring = _held()
            self.param["RING_FILE"] = self.ring_file.name

        if extensions is not None:
            if isinstance(extensions, str):
                extensions = [extensions]
            if isinstance(extensions, Mapping):
                for name, ext_kwargs in extensions.items():
                    self.add_extension(name, **dict(ext_kwargs or {}))
            else:
                for name in extensions:
                    self.add_extension(name)

        # Read in an old simulation file if requested (legacy Swift/Swifter already loaded above)
        if self.codename == "Swiftest":
            if read_init_cond:
                icpath = self.simdir / self.param["NC_IN"]
                if icpath.exists():
                    self.read_init_cond(dask=dask)
                elif explicit_read_init_cond:
                    raise FileNotFoundError(f"read_init_cond=True, but there are no initial conditions at {icpath}")

            if read_data:
                binpath = self.simdir / self.param["BIN_OUT"]
                if binpath.exists():
                    self.read_output_file(
                        dask=dask,
                        read_collisions=read_collisions,
                        read_encounters=read_encounters,
                    )
                else:
                    _warn.warn(f"read_data=True, but there is no output dataset at {binpath}: nothing was read")
            else:
                if read_encounters:
                    self._read_legacy_encounter_file(dask=dask, verbose=verbose)
                if read_collisions:
                    self._read_legacy_collision_file(dask=dask, verbose=verbose)
        return

    @classmethod
    def from_legacy(
        cls,
        source_dir: os.PathLike | str,
        output_dir: os.PathLike | str | None = None,
        *,
        codename: Literal["Swift", "Swifter"] | None = None,
        integrator: IntegratorName | str | None = None,
        param_file: os.PathLike | str = "param.in",
        start_file: os.PathLike | str | None = None,
        gmtiny: float | None = None,
        units: str | None = None,
        MU2KG: float | None = None,
        DU2M: float | None = None,
        TU2S: float | None = None,
        cb_name: str = "Central Body",
        cb_radius: float | None = None,
        convert_output: bool = True,
        out_param_file: str = "param.yaml",
        verbose: bool = True,
        **kwargs: Any,
    ) -> Simulation:
        """
        Convert a legacy Swift or Swifter simulation directory into a modern Swiftest Arrow IPC
        simulation and return a ready-to-use :class:`Simulation` instance.

        Parameters
        ----------
        source_dir : path-like or str
            Directory containing legacy Swift or Swifter input (and optionally output) files.
        output_dir : path-like or str, optional
            Destination directory for converted Swiftest files. Defaults to ``source_dir``.
        codename : {"Swift", "Swifter"}, optional
            Legacy code format; auto-detected when omitted.
        integrator : str, optional
            Target Swiftest integrator (see :attr:`integrator`); inferred from legacy flags when omitted.
        param_file : path-like or str, default "param.in"
            Legacy parameter filename inside ``source_dir``.
        start_file : path-like or str, optional
            Optional Swift start file (``start.in`` / ``swift.in``).
        gmtiny : float, optional
            Smallest self-gravitating ``G * mass`` for SyMBA runs.
        units : str, optional
            Unit system preset (``"MSun-AU-yr"``, ``"MSun-AU-day"``, ``"SI"``, ``"CGS"``). Without it (or all three
            factors) the run is imported scale-free (G = 1, numbers unchanged), with a warning that suggests units when
            the central body's ``G * M`` looks like the Sun's; attach units later with ``set_unit_system``.
        MU2KG, DU2M, TU2S : float, optional
            Explicit SI unit scale overrides.
        cb_name : str, default "Central Body"
            Central body name.
        cb_radius : float, optional
            Central body physical radius in simulation distance units.
        convert_output : bool, default True
            Migrate existing legacy binary outputs (``bin.dat`` / ``mass.bin.dat``) into
            ``data.swiftest`` (Arrow IPC) when present.
        out_param_file : str, default "param.yaml"
            Name of the converted Swiftest parameter file written into ``output_dir``.
        verbose : bool, default True
            Print conversion progress messages.
        **kwargs : Any
            Additional keyword arguments forwarded to :class:`Simulation`.

        Returns
        -------
        Simulation
            Native Swiftest ``Simulation`` pointing at ``output_dir`` with converted initial
            conditions (and migrated output frames when present) loaded.
        """
        result = legacy.convert_legacy_simulation(
            source_dir=source_dir,
            output_dir=output_dir,
            codename=codename,
            integrator=integrator,
            param_file=param_file,
            start_file=start_file,
            gmtiny=gmtiny,
            units=units,
            MU2KG=MU2KG,
            DU2M=DU2M,
            TU2S=TU2S,
            cb_name=cb_name,
            cb_radius=cb_radius,
            convert_output=convert_output,
            out_param_file=out_param_file,
            verbose=verbose,
        )
        has_data = result.data_dir is not None and result.data_dir.is_dir()
        return cls(
            simdir=result.output_dir,
            param_file=result.param_file.name,
            codename="Swiftest",
            integrator=result.integrator,  # type: ignore[arg-type]
            read_param=True,
            read_init_cond=True,
            read_data=has_data,
            verbose=verbose,
            **kwargs,
        )

    def _load_legacy_directory(
        self,
        *,
        legacy_info: legacy.LegacyCodeInfo | None = None,
        read_data: bool = False,
        units: str | None = None,
        cb_name: str = "Central Body",
        cb_radius: float | None = None,
        integrator_override: str | None = None,
        gmtiny_override: float | None = None,
        MU2KG_override: float | None = None,
        DU2M_override: float | None = None,
        TU2S_override: float | None = None,
        verbose: bool = True,
    ) -> None:
        """Load parameters, initial conditions, and optional binary outputs from a Swift or Swifter directory."""
        if self.codename not in {"Swift", "Swifter"}:
            raise ValueError(f"Legacy loading needs codename 'Swift' or 'Swifter', not {self.codename!r}")
        eff_code: Literal["Swift", "Swifter"] = self.codename  # type: ignore[assignment]
        pfile = self.simdir / self.param_file
        if not pfile.is_file():
            raise FileNotFoundError(f"Legacy parameter file {pfile} not found.")

        start_file = legacy_info.start_file if legacy_info is not None else None
        if eff_code == "Swift":
            leg_param = legacy.read_swift_param(pfile, startfile=start_file, simdir=self.simdir, verbose=verbose)
        else:
            leg_param = legacy.read_swifter_param(pfile, verbose=verbose)

        self._legacy_param = leg_param
        init_frame, detected_rhill = legacy.load_legacy_initial_conditions(
            self.simdir,
            codename=eff_code,
            legacy_param=leg_param,
            cb_radius=cb_radius,
        )
        self._legacy_init_frame = init_frame

        sw_param, eff_integrator, _ = legacy.build_swiftest_param_from_legacy(
            eff_code,
            leg_param,
            cb_gmass=init_frame.cb_gmass,
            integrator=integrator_override,
            gmtiny=gmtiny_override,
            units=units,
            MU2KG=MU2KG_override,
            DU2M=DU2M_override,
            TU2S=TU2S_override,
            rhill_present=detected_rhill,
        )
        self.integrator = eff_integrator
        self.param = sw_param
        self.MU2KG = sw_param["MU2KG"]
        self.DU2M = sw_param["DU2M"]
        self.TU2S = sw_param["TU2S"]

        # Stage Arrow IPC init_cond (and migrated output if requested) in a private scratch directory
        # so the source legacy directory is never modified until convert() is explicitly called.
        if self._legacy_tempdir is not None:
            self._legacy_tempdir.cleanup()
        self._legacy_tempdir = tempfile.TemporaryDirectory(prefix="swiftest_legacy_")
        stage_dir = Path(self._legacy_tempdir.name)
        ic_dir = legacy.write_legacy_frames_to_arrow(
            stage_dir / "init_cond.swiftest",
            [init_frame],
            param={**sw_param, "INTEGRATOR": eff_integrator},
            migrated_from=eff_code.lower(),
            cb_name=cb_name,
            out_type="ARROW_DOUBLE",
            out_form="XV",
        )
        with SwiftestArrowStore(ic_dir) as ic_store:
            self.init_cond = ic_store.to_xarray(kind="data")

        if read_data:
            self.read_output_file(verbose=verbose)
        return

    def _run_swiftest_driver(self, in_process: bool | None = None, **kwargs: Any) -> None:
        """
        Run the compiled solver on the simulation's parameter file, in the simulation directory.

        The solver runs as a separate process (see :mod:`swiftest._solver`) unless ``in_process`` is true, or unless
        ``in_process`` is None and the platform cannot start processes (Pyodide).
        """
        verbose = kwargs.pop("verbose", self.verbose)
        display_style = kwargs.pop("display_style", "progress" if verbose else "quiet")
        if in_process is None:
            in_process = sys.platform == "emscripten"

        if not in_process:
            _solver.run(self.integrator, self.simdir / self.param_file, self.simdir, display_style)
            return

        driver = _compiled.load().driver
        with _cwd(self.simdir):
            driver(self.integrator, str(self.simdir / self.param_file), display_style)
        return

    def run(self, dask: bool = False, *, in_process: bool | None = None, restart_from: int | None = None, **kwargs: Any) -> None:
        """
        Runs a Swiftest integration.

        Uses the parameters set by the `param` dictionary unless overridden by keyword arguments. Accepts any keyword arguments that can be passed to `set_parameter`.

        The solver runs as a separate process, in the simulation directory. Its progress is shown in the notebook or
        terminal when ``verbose`` is true, an interrupt (Ctrl-C, or a notebook's stop button) stops it, and a solver
        that stops on an error raises :class:`~swiftest.SolverError` with the end of its ``swiftest.log``, leaving the
        Python session running.

        Parameters
        ----------
        dask : bool, default False
            If true, will use Dask to lazily load data (useful for very large datasets)
        in_process : bool, optional
            Run the solver inside this Python process instead. A solver error then ends the Python session, and the
            solver's output goes to the process's own standard output, which a notebook does not show. The default
            (None) runs in-process only on platforms that cannot start processes (Pyodide).
        restart_from : int, optional
            Restart the run from this frame of its output (a negative index counts from the end, so -1 continues from
            the last frame), discarding the frames after it. The run continues exactly as it went from there, random
            draws included, unless parameters changed; raise ``tstop`` to take it further. A new ``dt`` starts the grid
            of steps afresh at the restart time, in the external perturber simulation too. Afterwards the simulation
            stays a restart (``restart=True``), so a later ``run()`` continues from the last frame. For old fixed-step Arrow
            output, run ``swiftest-migrate --upgrade`` on both datasets before changing the step.
        **kwargs : Any
            Any valid keyword arguments accepted by :meth:`~swiftest.Simulation.set_parameter`

        Returns
        -------
        None

        Raises
        ------
        SolverError
            The solver stopped with an error.
        FileNotFoundError
            The solver executable is missing from the installation.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if len(kwargs) > 0:
            self.set_parameter(verbose=verbose, _verbose_call_only=True, **kwargs)

        if self.codename != "Swiftest":
            raise NotImplementedError(
                f"This simulation holds {self.codename} data, which Swiftest cannot run directly. Convert it first with "
                "swiftest.convert_legacy_simulation."
            )

        restart_tstart = None
        if restart_from is not None:
            restart_tstart = self._restart_frame_time(restart_from)
            self.set_parameter(restart=True, verbose=False, _verbose_call_only=True)

        if self.is_scale_free:
            self._refuse_unit_physics_when_scale_free()

        if self._uses_ringmoons and not (
            self._acts_as_symba or (self.integrator == "ias15" and self.param.get("CHK_CLOSE", False))
        ):
            raise ValueError(
                "The Ringmoons extension needs an integrator that resolves collisions between massive bodies: SyMBA (or one "
                f"built on it), or IAS15 with close_encounter_check=True, not {self.integrator}"
            )

        # Seeds can only become SyMBA bodies when MIN_GMFRAG is positive
        if self._uses_ringmoons and self.param.get("RINGMOONS_CONVERSIONS") is True:
            min_gmfrag = self.param.get("MIN_GMFRAG", -1.0)
            if min_gmfrag < 0.0 and self.param.get("COLLISION_MODEL") == "FRAGGLE":
                min_gmfrag = self.param.get("GMTINY", 0.0)
            if min_gmfrag <= 0.0:
                raise ValueError(
                    "Ringmoons conversions need a positive fragment_min_gmass (MIN_GMFRAG, or GMTINY with "
                    "Fraggle) so that seeds can become SyMBA bodies. Set one, or sim.ringmoons.set_parameter(conversions=False)."
                )

        if self.param.get("YARKOVSKY_SCHACH", False) and self._has_ring and not self._has_eclipse_light_source():
            raise ValueError(
                "The Yarkovsky-Schach torque needs a light source other than the central body. Add the Sun with "
                "add_external_perturbers and add_solar_system_body('Sun') in the external perturber simulation (which "
                "gives it its luminosity), or give a body a luminosity with add_body or modify_body."
            )

        self._check_radiation_has_effect()
        if self._uses_facet_radiation(self.param) and not self.restart:
            frame = self._first_frame()
            targets = [i for i, shape in self.shapes.items() if shape.mesh is not None]
            for key in ("gamma", "albedo", "emissivity"):
                if key not in frame:
                    continue
                values = frame[key].where(frame.id.isin(targets)).values
                values = values[~np.isnan(values)]
                if not np.isfinite(values).all() or np.any(values < 0):
                    raise ValueError(f"Facet radiation requires finite, nonnegative {key}")
                if key != "gamma" and np.any(values > 1):
                    raise ValueError(f"Facet radiation requires {key} at most 1")
                if key == "emissivity" and np.any(values == 0):
                    raise ValueError("Facet radiation requires positive emissivity")

        if self.param.get("TIDES") and self.param.get("TIDE_PAIRS_FILE"):
            path = self.simdir / self.param["TIDE_PAIRS_FILE"]
            with path.open(encoding="ascii") as stream:
                if stream.readline().split()[:1] != [self.param["TIDE_MODEL"]]:
                    raise ValueError("TIDE_MODEL changed. Set the tidal pairs again using the new model.")
        if _params.radiation_effect(self.param, "BYORP_FILE"):
            if not self._has_light_source(include_central=False):
                raise ValueError("Tabulated BYORP needs a light source other than the primary")
            path = self.simdir / self.param["BYORP_FILE"]
            if not path.is_file():
                raise FileNotFoundError(f"BYORP table file does not exist at {path}")
            if not self.restart:
                with path.open(encoding="utf-8") as stream:
                    for _ in range(int(stream.readline())):
                        name, _, n = stream.readline().rsplit(maxsplit=2)
                        self._check_byorp_targets([name.strip('"')])
                        for _ in range(int(n)):
                            next(stream)

        if _params.radiation_effect(self.param, "YORP"):
            if not self.param["CHK_CLOSE"]:
                raise ValueError("YORP requires close_encounter_check to retain body radii")
            if not self.param["YORP_FILE"]:
                raise ValueError("YORP requires yorp_file")
            if not self._has_light_source():
                raise ValueError(
                    "YORP needs a light source: the torques are computed from every body with a luminosity. Add the "
                    "Sun with add_solar_system_body('Sun'), here or in the external perturber simulation, or give a "
                    "body a luminosity with add_body or modify_body."
                )
            table_path = self.simdir / self.param["YORP_FILE"]
            if not table_path.is_file():
                raise FileNotFoundError(f"YORP table file does not exist at {table_path}")

        self._resolve_step_size(verbose=verbose)

        # Load the whole chain before closing stores or replacing any output.
        levels = self._perturber_levels()

        if not self.restart:
            self.clean(verbose=verbose)
            for level in levels:
                level.clean(verbose=False)
            self.save(verbose=verbose)
        else:
            parent = self
            for level in levels:
                level._close_arrow_store()
                parent._sync_external_perturbers()
                level.write_param(verbose=False)
                parent = level

        # Write out the current parameter set before executing run. A restart from a frame names it by its time, for
        # this run only: with TSTART at T0, a restart continues from the last frame
        if restart_tstart is not None:
            self.param["TSTART"] = restart_tstart
        self.write_param(verbose=verbose, **kwargs)

        if self._has_ring and not self._uses_ringmoons:
            _warn.warn(f"The simulation has a ring, but the {self.integrator} integrator ignores it (Ringmoons is not active)")

        if abs(self.param["DT"]) > abs(self.param["TSTOP"] - self.param["TSTART"]):
            _warn.warn(
                f"dt ({self.param['DT']}) is longer than the run (tstop - tstart = {self.param['TSTOP'] - self.param['TSTART']})"
            )

        _log.info(
            f"Running a {self.codename} {self.integrator} run from tstart={self.param['TSTART']} {self.TU_name} to tstop={self.param['TSTOP']} {self.TU_name}",
            verbose,
        )

        # Release any open Arrow memory-mapped file handles before Fortran writes or truncates data.swiftest/
        self._close_arrow_store()

        try:
            self._run_swiftest_driver(in_process=in_process, verbose=verbose)
        finally:
            if restart_tstart is not None:
                self.param["TSTART"] = self.param["T0"]
                self.write_param(verbose=False)
        for level in reversed(levels):
            level.read_output_file(read_encounters=False, read_collisions=False, verbose=False)
        # The compiled solver consumes only the active central field. Retain the
        # other fields for a later Python reload or change of central body.
        gravity_input = self.simdir / self.param["NC_IN"] / BODY_GRAVITY_FILENAME
        gravity_output = self.simdir / self.param["BIN_OUT"] / BODY_GRAVITY_FILENAME
        if gravity_input.is_file() and gravity_output.parent.is_dir() and gravity_input != gravity_output:
            shutil.copyfile(gravity_input, gravity_output)

        _log.info("\nRun complete.", verbose)

        # Read in new data
        self.read_output_file(dask=dask, read_encounters=True, read_collisions=True, verbose=verbose)

        return

    def _check_radiation_has_effect(self) -> None:
        """Raise ValueError if radiation=True was asked for and none of its effects applies to the simulation."""
        if (
            self.param.get("RADIATION_ENABLED")
            and not any(self.param.get(key) for key in ("RADIATION", "YARKOVSKY", "YORP", "BYORP", "BYORP_FILE"))
            and not self._uses_facet_radiation(self.param)
        ):
            raise ValueError(
                "radiation=True has no effect to switch on: ask for poynting_robertson=True (radiation pressure and "
                "Poynting-Robertson drag, which radiation=True used to mean), yarkovsky=True or yorp=True, or give a lit body a "
                "mesh and an attitude (with mesh_radiation=True if it was switched off). Leave radiation "
                "unset to have it follow the switches of its effects."
            )

    def _refuse_unit_physics_when_scale_free(self) -> None:
        """Raise ValueError if a scale-free simulation turns on physics that needs physical units."""
        needs_units = [
            label
            for label, on in (
                ("general_relativity", self.param.get("GR", False)),
                ("tides", self.param.get("TIDES", False)),
                ("yarkovsky", _params.radiation_effect(self.param, "YARKOVSKY")),
                ("yorp", _params.radiation_effect(self.param, "YORP")),
                ("tabulated BYORP", _params.radiation_effect(self.param, "BYORP_FILE")),
                ("mesh_radiation", self._uses_facet_radiation(self.param)),
                ("poynting_robertson", _params.radiation_effect(self.param, "RADIATION")),
                ("collision_model='fraggle'", str(self.param.get("COLLISION_MODEL", "")).upper() == "FRAGGLE"),
                (f"integrator={self.integrator!r}", self._uses_ringmoons),
            )
            if on
        ]
        if not needs_units:
            return
        gm_cb = None
        cbname = _central_body_name(self.init_cond)
        if cbname is not None and "Gmass" in self.init_cond and "name" in self.init_cond["Gmass"].dims:
            gm = float(self.init_cond["Gmass"].sel(name=cbname).isel(time=0, missing_dims="ignore"))
            gm_cb = gm if np.isfinite(gm) else None
        suggestion = units.suggest_units(gm_cb) if gm_cb is not None else None
        hint = f" Its central body's G*M is near the Sun's in {suggestion} units." if suggestion else ""
        raise ValueError(
            f"This simulation is scale-free (G = 1, no physical units), but {', '.join(needs_units)} needs physical "
            f"units. Attach the units its numbers are in with set_unit_system(MU=..., DU=..., TU=...), or turn those "
            f"off.{hint}"
        )

    def _restart_frame_time(self, frame: int) -> float:
        """The time of the output frame a run restarts from (see :meth:`run`)."""
        if isinstance(frame, bool) or not isinstance(frame, (int, np.integer)):
            raise TypeError(f"restart_from must be the index of an output frame, not {frame!r}")
        store = self._arrow_store
        opened = None
        if store is None:
            path = self.simdir / str(self.param.get("BIN_OUT", "data.swiftest"))
            if not is_arrow_dataset_dir(path):
                raise ValueError(f"There is no output in {path} to restart from")
            store = opened = SwiftestArrowStore(path)
        try:
            nframes = store.nframes
            if not -nframes <= int(frame) < nframes:
                raise IndexError(f"Frame {frame} is out of range: the output has {nframes} frames")
            if int(frame) % nframes == 0:
                raise ValueError(
                    "Frame 0 is the start of the run: to run it again from there, use run() with restart=False, or "
                    "init_cond_from_frame(0)"
                )
            return store.frame_time(int(frame))
        finally:
            if opened is not None:
                opened.close()

    def _perturber_levels(self) -> list[Simulation]:
        """Return the successive child simulations, nearest first."""
        levels = []
        seen = {self.simdir.resolve()}
        parent = self
        while parent.param.get("EXT_PERT_DIR"):
            child = parent.external_perturbers
            if child is None:
                raise FileNotFoundError(f"No external perturber simulation in {parent.simdir / parent.param['EXT_PERT_DIR']}")
            if child.simdir.resolve() in seen:
                raise ValueError("External perturber directories form a cycle")
            seen.add(child.simdir.resolve())
            levels.append(child)
            parent = child
        return levels

    def _has_eclipse_light_source(self) -> bool:
        """An eclipse needs a luminous body other than this system's central body."""
        return self._has_light_source(include_central=False)

    def _has_light_source(self, include_central: bool = True) -> bool:
        """Check local light sources and the direct selection at each outer level."""
        parent = None
        for level in [self, *self._perturber_levels()]:
            if len(level.init_cond) and "luminosity" in level.init_cond:
                frame = level._first_frame()
                shines = np.asarray(frame.luminosity.values > 0.0)
                if parent is None:
                    if not include_central:
                        shines &= frame.particle_type.values != constants.CB_TYPE_NAME
                else:
                    direct = getattr(parent, "_external_perturbers_direct", None)
                    if direct is not None:
                        shines &= np.isin(frame.name.values, direct)
                    elif parent.param.get("EXT_PERT_DIRECT") is not None:
                        shines &= np.isin(frame.id.values, parent.param["EXT_PERT_DIRECT"])
                    shines &= frame.id.values != parent.param.get("EXT_PERT_HOST_ID")
                if np.any(shines):
                    return True
            parent = level
        return False

    def _first_frame(self) -> xr.Dataset:
        """The bodies of the initial conditions, without the time dimension."""
        ds = self.init_cond
        return ds.isel(time=0) if "time" in ds.dims else ds

    def suggest_dt(self, steps_per_orbit: int = 20) -> float:
        """
        Suggest a step size: the shortest orbital period of the bodies around the central body, divided by
        ``steps_per_orbit``.

        For an eccentric orbit the pericenter passage is faster than the average, by a factor of about
        :math:`(1 - e)^{-3/2}`; with 20 steps per orbit, a Mercury-like eccentricity of 0.2 still leaves about 30 steps
        per pericenter passage time.

        Parameters
        ----------
        steps_per_orbit : int, default 20
            Number of steps in the shortest orbital period.

        Returns
        -------
        float
            The suggested step size, in the simulation's time unit.

        Raises
        ------
        ValueError
            If there is no central body, or no body on a bound orbit around it.
        """
        from .constants import CB_TYPE_NAME

        ds = self._first_frame()
        if "particle_type" not in ds or CB_TYPE_NAME not in ds.particle_type:
            raise ValueError("suggest_dt needs a central body")
        lcb = (ds.particle_type == CB_TYPE_NAME).values
        GMcb = float(ds.Gmass.values[lcb][0])
        rh = ds.rh.values[~lcb]
        vh = ds.vh.values[~lcb]
        Gm = np.nan_to_num(ds.Gmass.values[~lcb]) if "Gmass" in ds else np.zeros(rh.shape[0])
        mu = GMcb + Gm
        r = np.linalg.norm(rh, axis=1)
        v2 = np.einsum("ij,ij->i", vh, vh)
        energy = 0.5 * v2 - mu / r
        bound = energy < 0
        if not np.any(bound):
            raise ValueError("suggest_dt needs at least one body on a bound orbit around the central body")
        a = -mu[bound] / (2 * energy[bound])
        period = 2 * np.pi * np.sqrt(a**3 / mu[bound])
        return float(period.min() / steps_per_orbit)

    def add_external_perturbers(
        self,
        name: str | list[str] | None = None,
        integrator: Literal["whm", "helio", "symba", "rmvs", "tu4", "ias15"] = "whm",
        host_name: str | None = None,
        host_rh: npt.ArrayLike | None = None,
        host_vh: npt.ArrayLike | None = None,
        step_multiplier: int | None = None,
        interpolation: Literal["hermite", "linear"] = "hermite",
        tstep_out: float | None = None,
        simdir: str = "external_perturbers",
        date: Any = None,
        direct: str | Sequence[str] | None = None,
        **kwargs: Any,
    ) -> Simulation:
        """
        Embed this simulation in a larger one that perturbs it: a one-way nested simulation.

        This simulation (a planet and its satellites, say) stays the main one, at its own short step. An ordinary
        Swiftest simulation of the bodies around it (the Sun and planets, say) runs alongside as a child, in its own
        directory inside ``simdir``, with this whole system as a single body, the *host*. The child takes one step for
        every ``step_multiplier`` (K) steps of this simulation, ahead of it, and its bodies exert a tidal acceleration on
        this system: the difference between their pull on each body and on the central body, computed without loss of
        precision for distant perturbers. Between the child's steps the perturbers' positions are interpolated with a
        cubic Hermite spline. This system does not act back on the child.

        Call this method again on the returned child to add another level. Each multiplier is relative to the
        immediately preceding level. Each level passes its direct perturbers inward. Run the innermost simulation once.

        The host is added to the child at the barycenter of this system, with its total mass. Its body-center state is
        taken from JPL Horizons, or the ``source`` passed to :meth:`add_solar_system_body` (``host_name``, by default the
        name of this simulation's central body), unless ``host_rh`` and ``host_vh`` are given. Both simulations must use the same coordinate axes (both ecliptic when the
        states come from Horizons, so this simulation must not be aligned to its central body's rotation).

        Parameters
        ----------
        name : str or list of str, optional
            Solar System bodies to add to the child from JPL Horizons (see :meth:`add_solar_system_body`). The most
            massive becomes the child's central body. Bodies can also be added to the returned child directly.
        integrator : {"whm", "helio", "symba", "rmvs", "tu4", "ias15"}, default "whm"
            Integrator of the child.
        host_name : str, optional
            Name of the host in the child. Defaults to the name of this simulation's central body.
        host_rh, host_vh : array-like of 3 floats, optional
            Position and velocity of this simulation's central body relative to the child's central body, in this
            simulation's units. If omitted, they are taken from JPL Horizons for ``host_name``.
        step_multiplier : int, optional
            Number of steps of this simulation per step of the child (K). If omitted, the child's step is about 1/20 of
            the shortest orbital period among its bodies, P_min: K = max(1, floor(P_min / (20 dt))).
        interpolation : {"hermite", "linear"}, default "hermite"
            Interpolation of the perturbers' positions between the child's steps. "linear" is for comparison only.
        tstep_out : float, optional
            Time between the child's output frames. Defaults to this simulation's output interval, rounded to whole
            steps of the child.
        simdir : str, default "external_perturbers"
            Directory of the child, inside this simulation's directory.
        date : str or astropy.time.Time, optional
            Epoch of the ephemerides (see :meth:`add_solar_system_body`). Defaults to this simulation's ephemeris date.
        direct : str or list of str, optional
            Names of the child's bodies that act on this system directly. The child integrates all its bodies, so the
            others still move the host (and with it this system), but they exert no tidal field here and turn no spins.
            The cost of each step of this simulation grows with the number of bodies that act directly, so a run whose
            direct perturbations come mostly from one body (the Sun, for a planet's satellites) is faster with only that
            one. A body that is not direct is also no light source for radiation or YORP. By default all act directly.
        **kwargs : Any
            Passed to :meth:`add_solar_system_body`.

        Returns
        -------
        Simulation
            The child simulation, also available as :attr:`external_perturbers`.
        """
        from .constants import CB_TYPE_NAME, TP_TYPE_NAME

        verbose = kwargs.pop("verbose", self.verbose)
        simdir = _fsutil.validate_relative_name(simdir, "simdir of the external perturbers")
        if simdir in self._simulation_product_names():
            raise ValueError(f"simdir of the external perturbers must not be one of this simulation's own files: {simdir!r}")
        ds = self._first_frame()
        if "particle_type" not in ds or CB_TYPE_NAME not in ds.particle_type:
            raise ValueError("Add the central body and its satellites before the external perturbers")
        if "DT" not in self.param or self.param["DT"] is None:
            dt = self.suggest_dt()
            if self.param.get("TSTOP") is not None and self.param["TSTOP"] < self.param.get("TSTART", self.param.get("T0", 0.0)):
                dt = -dt  # A tstop before tstart runs backward
            self.set_parameter(dt=dt, verbose=False, _verbose_call_only=True)
        dt = float(self.param["DT"])
        if host_name is None:
            host_name = str(ds.name.values[(ds.particle_type == CB_TYPE_NAME).values][0])
        if (host_rh is None) != (host_vh is None):
            raise ValueError("Give both host_rh and host_vh, or neither")
        if step_multiplier is not None and (int(step_multiplier) < 1 or int(step_multiplier) != step_multiplier):
            raise ValueError("step_multiplier must be an integer of at least 1")

        child = Simulation(
            simdir=self.simdir / simdir,
            read_param=False,
            integrator=integrator,
            MU2KG=self.MU2KG,
            DU2M=self.DU2M,
            TU2S=self.TU2S,
            MU_name=self.MU_name,
            DU_name=self.DU_name,
            TU_name=self.TU_name,
            t0=self.param["T0"],
            tstart=self.param["TSTART"],
            tstop=self.param.get("TSTOP", self.param["TSTART"] + dt),
            dt=dt,
            compute_conservation_values=self.param.get("ENERGY", False),
            verbose=False,
        )
        child.ephemeris_date = self.ephemeris_date if date is None else date
        child._awaiting_inner_host = True
        self._external_perturbers = child
        self._external_perturbers_tstep_out = tstep_out
        self._external_perturbers_host = {
            "name": host_name,
            "rh": None if host_rh is None else np.asarray(host_rh, dtype=np.float64),
            "vh": None if host_vh is None else np.asarray(host_vh, dtype=np.float64),
            "date": date,
            "kwargs": {**kwargs, "include_moons": False},
        }
        self.param["EXT_PERT_DIR"] = simdir
        self.param["EXT_PERT_INTEGRATOR"] = integrator.upper()
        self.param["EXT_PERT_INTERP"] = interpolation.upper()
        self.param.pop("EXT_PERT_HOST_ID", None)
        self.param.pop("EXT_PERT_NSUB", None)
        self._external_perturbers_nsub = None if step_multiplier is None else int(step_multiplier)
        self.param.pop("EXT_PERT_DIRECT", None)
        if direct is None:
            self._external_perturbers_direct = None
        else:
            self._external_perturbers_direct = [direct] if isinstance(direct, str) else [str(d) for d in direct]
            if len(self._external_perturbers_direct) == 0:
                raise ValueError("direct must name at least one body of the external perturber simulation")

        if name is not None:
            child.add_solar_system_body(name, date=date, verbose=verbose, **kwargs)
            # Include the inner host in this system's mass, barycenter and step before exporting it.
            if not self._awaiting_inner_host:
                self._add_external_perturber_host(verbose=verbose)
        return child

    def _add_external_perturber_host(self, verbose: bool = False) -> None:
        """
        Add this system to the child as a single body, the host, once the child has a central body of its own: at this
        system's barycenter, with its total mass. Then set the number of steps per step of the child, K, if it was not
        given.
        """
        from .constants import CB_TYPE_NAME, TP_TYPE_NAME

        child = self._external_perturbers
        host = getattr(self, "_external_perturbers_host", None)
        if child is None or host is None or self.param.get("EXT_PERT_HOST_ID") is not None:
            return
        cds = child._first_frame()
        if "particle_type" not in cds or CB_TYPE_NAME not in cds.particle_type:
            raise ValueError("Add the external perturbers' central body (and other bodies) before running")

        ds = self._first_frame()
        ptype = ds.particle_type.values
        lcb = ptype == CB_TYPE_NAME
        lmassive = ptype != TP_TYPE_NAME
        Gm = np.nan_to_num(ds.Gmass.values)
        GMtot = float(Gm[lmassive].sum())
        # Barycenter of this system relative to its central body
        rbary = (Gm[lmassive, None] * ds.rh.values[lmassive]).sum(axis=0) / GMtot
        vbary = (Gm[lmassive, None] * ds.vh.values[lmassive]).sum(axis=0) / GMtot

        name = host["name"]
        if host["rh"] is None:
            child.add_solar_system_body(name, date=host["date"], verbose=verbose, **host["kwargs"])
            cds = child._first_frame()
            host_rh = cds.rh.sel(name=name).values
            host_vh = cds.vh.sel(name=name).values
            child.modify_body(name=name, rh=host_rh + rbary, vh=host_vh + vbary, Gmass=GMtot, verbose=False)
        else:
            radius = float(ds.radius.values[lcb][0]) if "radius" in ds and np.isfinite(ds.radius.values[lcb][0]) else None
            child.add_body(name=name, rh=host["rh"] + rbary, vh=host["vh"] + vbary, Gmass=GMtot, radius=radius)
        cds = child._first_frame()
        self.param["EXT_PERT_HOST_ID"] = int(cds.id.sel(name=name).values)

        child._awaiting_inner_host = False
        nsub = self._external_perturbers_nsub
        if nsub is None:
            nsub = max(1, int(np.floor(child.suggest_dt() / abs(float(self.param["DT"])))))
        self.param["EXT_PERT_NSUB"] = nsub
        self._sync_external_perturbers()
        _log.info(
            f"External perturbers in {child.simdir}: {child.integrator}, dt = {child.param['DT']:.6g} "
            f"{self.TU_name} ({nsub} steps of this simulation)",
            verbose,
        )

    @property
    def external_perturbers(self) -> Simulation | None:
        """
        The external perturber (child) simulation added by :meth:`add_external_perturbers`, or None.

        For a simulation read from disk, the child is read from the directory named by ``EXT_PERT_DIR``.
        """
        if self._external_perturbers is None and self.param.get("EXT_PERT_DIR"):
            childdir = self.simdir / self.param["EXT_PERT_DIR"]
            if (childdir / "param.yaml").exists() or (childdir / "param.in").exists():
                child = Simulation(
                    simdir=childdir,
                    integrator=str(self.param.get("EXT_PERT_INTEGRATOR", "whm")).lower(),
                    read_param=True,
                    read_data=(childdir / "data.swiftest").exists(),
                    verbose=False,
                )
                # A child that has not run yet still has its initial conditions, which saving the parent writes again
                if not (childdir / "data.swiftest").exists() and (childdir / child.param["NC_IN"]).exists():
                    child.read_init_cond()
                self._external_perturbers = child
        return self._external_perturbers

    def _sync_external_perturbers(self) -> None:
        """
        Keep the child's times and step in step with this simulation's: the child starts when this one does, takes K of
        its steps per step, runs one step past its end (its states lead this simulation's), and writes frames at about
        this simulation's output interval.
        """
        child = self._external_perturbers
        if child is None or self.param.get("EXT_PERT_NSUB") is None:
            return
        nsub = int(self.param["EXT_PERT_NSUB"])
        dt = float(self.param["DT"]) * nsub
        tstop = float(self.param.get("TSTOP", self.param["TSTART"])) + dt
        tstep_out = getattr(self, "_external_perturbers_tstep_out", None)
        if tstep_out is None:
            tstep_out = float(self.param.get("ISTEP_OUT", 1)) * float(self.param["DT"])
        istep_out = max(1, int(round(abs(tstep_out / dt))))
        child.set_parameter(
            t0=self.param["T0"],
            tstart=self.param["TSTART"],
            tstop=tstop,
            dt=dt,
            istep_out=istep_out,
            dump_cadence=self.param.get("DUMP_CADENCE"),
            dump_interval=self.param.get("DUMP_INTERVAL", 60.0),
            compute_conservation_values=self.param.get("ENERGY", False),
            verbose=False,
        )

    def _write_external_perturbers(self, verbose: bool = False) -> None:
        """Save from the inside out so each host includes all finer systems."""
        child = self.external_perturbers
        if child is None:
            raise FileNotFoundError(f"No external perturber simulation in {self.simdir / self.param['EXT_PERT_DIR']}")
        if self.restart:
            return
        self._add_external_perturber_host(verbose=verbose)
        self._sync_external_perturbers()
        self._resolve_external_perturbers_direct()
        child.save(verbose=False)

    def _resolve_external_perturbers_direct(self) -> None:
        """
        Set EXT_PERT_DIRECT to the child's ids of the bodies named by ``direct`` in :meth:`add_external_perturbers`, once
        the child holds all its bodies.
        """
        names = getattr(self, "_external_perturbers_direct", None)
        if names is None:
            return
        child = self._external_perturbers
        cds = child._first_frame()
        known = [str(n) for n in cds.name.values]
        host = self._external_perturbers_host["name"] if getattr(self, "_external_perturbers_host", None) else None
        ids = []
        for name in names:
            if name not in known:
                raise ValueError(f"direct names {name!r}, which is not a body of the external perturber simulation")
            if name == host:
                raise ValueError(f"direct names the host, {name!r}, which stands for this system")
            ids.append(int(cds.id.sel(name=name).values))
        self.param["EXT_PERT_DIRECT"] = np.array(ids, np.int64)

    def _get_valid_arg_list(
        self,
        arg_list: str | Sequence[str] | None = None,
        valid_var: dict | None = None,
        extra: Sequence[str] = (),
    ) -> tuple[list[str], dict]:
        """
        Internal function for getters that extracts subset of arguments that is contained in the dictionary of valid argument/parameter variable pairs.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the Simulation argument. If none are supplied,
            then it will create the arg_list out of all keys in the valid_var dictionary.
        valid_var : valid_var: Dict
            A dictionary where the key is the argument name and the value is the equivalent key in the Simulation
            parameter dictionary (i.e. the left-hand column of a param.in file)
        extra : sequence of str, optional
            Other names the getter reports itself, such as instance variables. They are accepted but not returned here.

        Returns
        -------
        valid_arg : [str]
            The list of valid arguments that match the keys in valid_var
        param : dict
            A dictionary that is the subset of the Simulation parameter dictionary corresponding to the arguments listed
            in arg_list.
        """
        if valid_var is None:
            valid_var = {}
        if arg_list is None:
            valid_arg = list(valid_var.keys())
        else:
            names = [arg_list] if isinstance(arg_list, str) else list(arg_list)
            recognized = getattr(self, "_recognized_args", None)
            if recognized is not None:
                # get_parameter sends every name to every getter, and checks the names none of them knows
                recognized.update(k for k in names if k in valid_var or k in extra)
            else:
                unknown = [k for k in names if k not in valid_var and k not in extra]
                if unknown:
                    valid = ", ".join(sorted(set(valid_var) | set(extra)))
                    raise ValueError(f"Unknown parameter name(s): {', '.join(unknown)}. Valid names here: {valid}")
            valid_arg = [k for k in names if k in valid_var]

        # Extract the arg_list dictionary
        param = {valid_var[arg]: self.param[valid_var[arg]] for arg in valid_arg if valid_var[arg] in self.param}

        return valid_arg, param

    def _create_valid_var(self, valid_arg):
        """
        Internal function for getters that extracts subset of arguments that is contained in the dictionary of valid argument/parameter variable pairs.

        Parameters
        ----------
        valid_arg : List
            A list of argument values

        Returns
        -------
        Dict :
            A dictionary where each key is the argument name and the values are the corresponding parameter name
        """
        valid_var = {arg: key for key, arg in self._param_to_argument.items() if arg in valid_arg}

        return valid_var

    def _set_simulation_time(
        self,
        t0: float | None = None,
        tstart: float | None = None,
        tstop: float | None = None,
        dt: float | None = None,
        istep_out: int | None = None,
        tstep_out: float | None = None,
        nstep_out: int | None = None,
        dump_cadence: int | None = None,
        dump_interval: float | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Set the parameters that control how a simulation is run, such as start and stop time, step size, and the cadence of output to both the screen and to file. Returns a dictionary of the parameters that were set.

        Parameters
        ----------
        t0 : float, optional
            The reference time for the start of the simulation. Default is 0.0
        tstart : float, optional
            For a restart, the time of the output frame to restart from; left at t0, a restart continues from the last
            frame. For a new simulation, tstart will be set to t0 automatically.
        tstop : float, optional
            The stopping time for a simulation. A run goes forward in time to a `tstop` after `tstart`, with a positive
            `dt`, or backward to a `tstop` before it, with a negative `dt`.
        dt : float, optional
            The step size of the simulation. A negative step integrates backward in time, which the WHM, HELIO and TU4
            integrators can do for conservative forces (no tides, radiation, Yarkovsky, YORP, or test particle
            migration and damping).
        istep_out : int, optional
            The number of time steps between output saves to file. Only `istep_out` or `tstep_out` can be set.
            Parameter input file equivalent is `ISTEP_OUT`
        tstep_out : float, optional
            The time between outputs written to file. It is converted to the nearest whole number of steps,
            ``istep_out = round(|tstep_out / dt|)``, with a warning if it is not a whole number of steps.

            Only `istep_out` or `tstep_out` can be set.
            Parameter input file equivalent is None
        nstep_out : int, optional
            The total number of times that outputs are written to file. Passing this allows for a geometric progression of output steps:

                TSTART, f**0 * TSTEP_OUT, f**1 * TSTEP_OUT, f**2 * TSTEP_OUT, ..., f**(nstep_out-1) * TSTEP_OUT

            where `f` is a factor that can stretch (or shrink) the time between outputs. Setting::

                nstep_out = int((tstop - tstart) / tstep_out)

            is equivalent to the standard linear output (i.e. `f==1`) and is the same as not passing anything for this argument.
            Passing `nstep_out` requires passing either `istep_out` or `tstep_out` as well.
        dump_cadence : int, optional
            When the output frames, kept in memory as they are taken, are written to file: 1 writes each frame as it is
            taken, n > 1 every n frames, and 0 only at the end of the run. The frames are the same whichever is chosen.
            Unset (the default), Swiftest chooses: it writes them on the wall-clock interval `dump_interval`.
            Parameter input file equivalent is `DUMP_CADENCE`
        dump_interval : float, optional
            With `dump_cadence` unset, the wall time in seconds after which the buffered frames are written to file, or
            sooner if the buffer grows large: a run with cheap frames writes them in batches, and one whose frames take
            longer than this writes each as it is taken. Default is 60 s.
            Parameter input file equivalent is `DUMP_INTERVAL`
        **kwargs
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        time_dict : dict
           A dictionary containing the requested parameters
        """
        verbose = kwargs.pop("verbose", self.verbose)
        if all(v is None for v in (t0, tstart, tstop, dt, istep_out, tstep_out, nstep_out, dump_cadence, dump_interval)):
            return {}
        if istep_out is not None and tstep_out is not None:
            raise ValueError("Give istep_out or tstep_out, not both")
        if istep_out is not None:
            # An explicit istep_out replaces a tstep_out waiting for the step size
            self._pending_tstep_out = None
        elif tstep_out is None and dt is not None and getattr(self, "_pending_tstep_out", None) is not None:
            # A tstep_out given before the step size was known applies now that it is
            tstep_out = self._pending_tstep_out

        update_list = []

        if t0 is None:
            t0 = self.param.get("T0")
            if t0 is None:
                t0 = 0.0
        else:
            update_list.append("t0")

        if tstart is None:
            tstart = self.param.get("TSTART")
            if tstart is None:
                tstart = t0
        else:
            update_list.append("tstart")

        if tstop is None:
            tstop = self.param.get("TSTOP")
        else:
            update_list.append("tstop")

        if dt is None:
            dt = self.param.get("DT")
        else:
            if not np.isfinite(dt) or dt == 0:
                raise ValueError(f"dt must be a nonzero number, not {dt}")
            update_list.append("dt")
        # The sign of dt is the direction of time: a run goes from tstart toward tstop
        if tstop is not None and dt is not None and (tstop - tstart) * dt < 0:
            raise ValueError(
                f"tstop ({tstop}) is {'before' if tstop < tstart else 'after'} tstart ({tstart}), but dt ({dt}) runs the "
                f"other way: a backward run needs a negative dt, and a forward run a positive one"
            )

        if istep_out is not None:
            if int(istep_out) != istep_out or istep_out < 1:
                raise ValueError(f"istep_out must be a positive whole number of steps, not {istep_out}")
            update_list.append("istep_out")
        elif tstep_out is not None:
            if not np.isfinite(tstep_out) or tstep_out == 0:
                raise ValueError(f"tstep_out must be a nonzero number, not {tstep_out}")
            update_list.append("istep_out")
            if tstop is not None and tstop != tstart and abs(tstep_out) > abs(tstop - tstart):
                _warn.warn(f"tstep_out ({tstep_out}) is longer than the run ({tstop - tstart}); using tstop - tstart")
                tstep_out = tstop - tstart
        else:
            istep_out = self.param.get("ISTEP_OUT")

        if tstep_out is not None and dt is not None:
            istep_out = self._steps_per_output(tstep_out, dt)
            self._pending_tstep_out = None
        elif tstep_out is not None:
            # Resolved when the step size is known (run() can choose one with suggest_dt)
            self._pending_tstep_out = tstep_out

        if nstep_out is not None:
            if istep_out is None and tstep_out is None:
                raise ValueError("nstep_out requires istep_out or tstep_out as well")
            if int(nstep_out) != nstep_out or nstep_out < 1:
                raise ValueError(f"nstep_out must be a positive whole number, not {nstep_out}")
            update_list.append("nstep_out")

        if dump_cadence is not None:
            if int(dump_cadence) != dump_cadence or dump_cadence < 0:
                raise ValueError(f"dump_cadence must be a whole number >= 0, not {dump_cadence}")
            update_list.append("dump_cadence")

        if dump_interval is None:
            dump_interval = self.param.get("DUMP_INTERVAL", 60.0)
        else:
            if not np.isfinite(dump_interval) or dump_interval < 0:
                raise ValueError(f"dump_interval must be a number of seconds >= 0, not {dump_interval}")
            update_list.append("dump_interval")

        # Everything is valid: store it
        self.param["T0"] = t0
        self.param["TSTART"] = tstart
        if tstop is not None:
            self.param["TSTOP"] = tstop
        if dt is not None:
            self.param["DT"] = dt
        if istep_out is not None:
            self.param["ISTEP_OUT"] = int(istep_out)
        if nstep_out is not None:
            self.param["NSTEP_OUT"] = int(nstep_out)
        if dump_cadence is not None:
            self.param["DUMP_CADENCE"] = int(dump_cadence)
        self.param["DUMP_INTERVAL"] = float(dump_interval)

        time_dict = self.get_simulation_time(update_list, verbose=verbose)

        return time_dict

    def _resolve_step_size(self, verbose: bool | None = None) -> None:
        """
        Choose the step size if none was set, and turn a tstep_out given before it was known into istep_out.

        Parameters
        ----------
        verbose : bool, optional
            Report the step size chosen. Defaults to the simulation's verbosity.
        """
        if "DT" not in self.param or self.param["DT"] is None:
            dt = self.suggest_dt()
            if self.param.get("TSTOP") is not None and self.param["TSTOP"] < self.param.get("TSTART", self.param.get("T0", 0.0)):
                dt = -dt  # A tstop before tstart runs backward
            _log.info(f"No step size was set: using dt = {dt:.6g} {self.TU_name}, 1/20 of the shortest orbital period", verbose)
            self.set_parameter(dt=dt, verbose=False, _verbose_call_only=True)
        if getattr(self, "_pending_tstep_out", None) is not None:
            self.set_parameter(tstep_out=self._pending_tstep_out, verbose=False, _verbose_call_only=True)

    @staticmethod
    def _steps_per_output(tstep_out: float, dt: float) -> int:
        """
        The whole number of steps closest to ``|tstep_out / dt|`` (the signs do not matter: a backward run has a negative
        dt).

        Raises ``ValueError`` if that is less than one step, and warns when ``tstep_out`` is not a whole number of steps,
        stating the interval used.
        """
        ratio = abs(tstep_out / dt)
        istep_out = round(ratio)
        if istep_out < 1:
            raise ValueError(f"tstep_out ({tstep_out}) is shorter than the step size dt ({dt})")
        if abs(ratio - istep_out) > 1e-9 * ratio:
            _warn.warn(
                f"tstep_out ({tstep_out}) is not a whole number of steps of {dt}; output every {istep_out} steps ({istep_out * dt})"
            )
        return istep_out

    def get_simulation_time(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current simulation time parameters.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the names of the simulation time parameters to extract.
            Default is all of:
            ["t0", "tstart", "tstop", "dt", "istep_out", "tstep_out", "dump_cadence", "dump_interval"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        time_dict : dict
           A dictionary containing the requested parameters
        """
        valid_arg = [
            "t0",
            "tstart",
            "tstop",
            "dt",
            "istep_out",
            "tstep_out",
            "nstep_out",
            "dump_cadence",
            "dump_interval",
        ]
        valid_var = self._create_valid_var(valid_arg)
        verbose = kwargs.pop("verbose", self.verbose)

        units = {
            "t0": self.TU_name,
            "tstart": self.TU_name,
            "tstop": self.TU_name,
            "dt": self.TU_name,
            "tstep_out": self.TU_name,
            "istep_out": "",
            "nstep_out": "",
            "dump_cadence": "",
            "dump_interval": "s",
        }

        tstep_out = None
        if (arg_list is None or "tstep_out" in arg_list or "istep_out" in arg_list) and (
            "ISTEP_OUT" in self.param and "DT" in self.param
        ):
            istep_out = self.param["ISTEP_OUT"]
            dt = self.param["DT"]
            tstep_out = istep_out * dt

        valid_arg, time_dict = self._get_valid_arg_list(arg_list, valid_var, extra=["tstep_out"])

        if verbose:
            for arg in valid_arg:
                key = valid_var[arg]
                if key in time_dict:
                    print(f"{arg:<{self._getter_column_width}} {time_dict[key]} {units[arg]}")
                else:
                    print(f"{arg:<{self._getter_column_width}} NOT SET")
            if tstep_out is not None:
                print(f"{'tstep_out':<{self._getter_column_width}} {tstep_out} {units['tstep_out']}")

        return time_dict

    def set_parameter(self, **kwargs: Any) -> dict[str, Any]:
        """
        Set any of the run parameters. Only the parameters given change.

        Each argument is validated and converted by the group of parameters it belongs to, the unit system first, and
        then the rules that tie the parameters to each other and to the integrator are applied (for example, SyMBA
        always tracks rotation). The :ref:`parameter reference <parameter-reference>` lists every parameter file key
        with its argument, default and units.

        Parameters
        ----------
        **kwargs : dict
            See list of valid parameters and their defaults below
        param_file : str, path-like, or file-like, default None
            Name of the parameter input file that will be passed to the integrator.
            If passed, then the file will be read in and the parameters set from them, but can be overriden by any explicit arguments
        codename : {"Swiftest", "Swifter", "Swift"}, default "Swiftest"
            Name of the n-body code that will be used.
            Parameter input file equivalent is None
        integrator : str, default "symba"
            Name of the n-body integrator that will be used when executing a run (see :attr:`integrator`).
            Parameter input file equivalent is None
        t0 : float, default 0.0
            The reference time for the start of the simulation. Defaults is 0.0.
            Parameter input file equivalent is `T0`
        tstart : float, default 0.0
            For a restart, the time of the output frame to restart from; left at t0, a restart continues from the last
            frame. For a new simulation, tstart will be set to t0 automatically.
            Parameter input file equivalent is `TSTART`
        tstop : float, optional
            The stopping time for a simulation. `tstop` must not be less than `tstart`.
            Parameter input file equivalent is `TSTOP`
        dt : float, optional
            The step size of the simulation. `dt` must be less than or equal to `tstop-tstart`.
            Parameter input file equivalent is `DT`
        istep_out : int, optional
            The number of time steps between output saves to file. Only `istep_out` or `tstep_out` can be set.
            Parameter input file equivalent is `ISTEP_OUT`
        tstep_out : float, optional
            The approximate time between when outputs are written to file.
            Passing this computes::

                istep_out = floor(tstep_out / dt)

            Only `istep_out` or `tstep_out` can be set. `tstep_out` must be less than `tstop`.
            Parameter input file equivalent is None
        nstep_out : int, optional
            The total number of times that outputs are written to file. Passing this allows for a geometric progression of output
            steps::

                TSTART, f**0 * TSTEP_OUT, f**1 * TSTEP_OUT, f**2 * TSTEP_OUT, ..., f ** (nstep_out - 1) * TSTEP_OUT

            where `f` is a factor that can stretch (or shrink) the time between outputs.  Setting::

                nstep_out = int((tstop - tstart) / tstep_out)

            is equivalent to the standard linear output (i.e. `f==1`) and is the same as not passing anything for this argument.
            Passing `nstep_out` requires passing either `istep_out` or `tstep_out` as well.
        dump_cadence : int, optional
            When the output frames, kept in memory as they are taken, are written to file: 1 writes each frame as it is
            taken, n > 1 every n frames, and 0 only at the end of the run. The frames are the same whichever is chosen.
            Unset (the default), Swiftest chooses: it writes them on the wall-clock interval `dump_interval`.
            Parameter input file equivalent is `DUMP_CADENCE`
        dump_interval : float, optional
            With `dump_cadence` unset, the wall time in seconds after which the buffered frames are written to file, or
            sooner if the buffer grows large: a run with cheap frames writes them in batches, and one whose frames take
            longer than this writes each as it is taken. Default is 60 s.
            Parameter input file equivalent is `DUMP_INTERVAL`
        init_cond_file_type : {"ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "ASCII"}, optional
            The file type containing initial conditions for the simulation. See :meth:`set_init_cond_files`.
            Parameter input file equivalent is `IN_TYPE`
        init_cond_file_name : str, path-like, or dict, optional
            Name of the input initial condition file, relative to the simulation directory, or for "ASCII" a dictionary
            with "CB" (Swiftest only), "PL" and "TP" file names. The defaults are "init_cond.swiftest" for the Arrow types
            and cb.in, pl.in and tp.in for ASCII. See :meth:`set_init_cond_files`.
            Parameter input file equivalent is `NC_IN`, `CB_IN`, `PL_IN`, `TP_IN`
        init_cond_format : {"EL", "XV"}, default "XV"
            Indicates whether the input initial conditions are given as orbital elements or cartesian position and
            velocity vectors.
            If `codename` is "Swift" or "Swifter", EL initial conditions are converted to XV.
            Parameter input file equivalent is `IN_FORM`
        output_file_type : {"ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "REAL4", "REAL8", "XDR4", "XDR8"}, optional
            The file type for the outputs of the simulation: "ARROW" (the default, same as "ARROW_DOUBLE") or
            "ARROW_FLOAT" for Swiftest; "REAL4", "REAL8", "XDR4" or "XDR8" for Swifter; "REAL4" for Swift.
            Parameter input file equivalent is `OUT_TYPE`
        output_file_name : str or path-like, optional
            Name of the output file, relative to the simulation directory. The default is "data.swiftest" for the Arrow
            types and "bin.dat" for the others.
            Parameter input file equivalent is `BIN_OUT`
        output_format : {"XV", "XVEL", "EL"}, default "XV"
            Specifies the format for the data saved to the output file: cartesian position and velocity vectors ("XV"),
            both those and orbital elements ("XVEL"), or orbital elements only ("EL").
            Parameter input file equivalent is `OUT_FORM`
        simdir : PathLike, optional
            Directory where simulation data will be stored, including the parameter file, initial conditions file, output file
        MU : str, optional
           The mass unit system to use. Case-insensitive valid options are

           * "Msun"   - Solar mass
           * "Mearth" - Earth mass
           * "kg"     - kilograms
           * "g","gm" - grams

        DU : str, optional
            The distance unit system to use. Case-insensitive valid options are

            * "AU"     - Astronomical Unit
            * "Rearth" - Earth radius
            * "km"     - kilometer
            * "m"      - meter
            * "cm"     - centimeter

        TU : str, optional
            The time unit system to use. Case-insensitive valid options are

            * "y","YR","year","years"      - Year
            * "d","day","days"             - Julian day
            * "s","sec","seconds","second" - second

            Parameter input file equivalent is None
        MU2KG : float, optional
            The conversion factor to multiply by the mass unit that would convert it to kilogram.
            Setting this overrides MU
            Parameter input file equivalent is `MU2KG`
        DU2M : float, optional
            The conversion factor to multiply by the distance unit that would convert it to meter.
            Setting this overrides DU
            Parameter input file equivalent is `DU2M`
        TU2S : float, optional
            The conversion factor to multiply by the time unit that would convert it to seconds.
            Setting this overrides TU
            Parameter input file equivalent is `TU2S`
        MU_name : str, optional
            The name of the mass unit. When setting one of the standard units via `MU` a name will be
            automatically set for the unit, so this argument will override the automatic name.
            Parameter input file equivalent is None
        DU_name : str, optional
            The name of the distance unit. When setting one of the standard units via `DU` a name will be
            automatically set for the unit, so this argument will override the automatic name.
            Parameter input file equivalent is None
        TU_name : str, optional
            The name of the time unit. When setting one of the standard units via `TU` a name will be
            automatically set for the unit, so this argument will override the automatic name.
            Parameter input file equivalent is None
        rmin : float, default value is the radius of the central body in the unit system defined by the unit input arguments.
            Minimum distance of the simulation
            Parameter input file equivalent are `CHK_QMIN`, `CHK_RMIN`, `CHK_QMIN_RANGE[0]`
        rmax : float, optional
            Maximum distance of the simulation (CHK_RMAX, CHK_QMIN_RANGE[1]). By default there is none: bodies are not
            discarded for their distance.
            Parameter input file equivalent are `CHK_RMAX`, `CHK_QMIN_RANGE[1]`
        qmin_coord : str, {"HELIO", "BARY"}, default "HELIO"
            coordinate frame to use for checking the minimum periapsis distance
            Parameter input file equivalent is `CHK_QMIN_COORD`
        qmin : float, optional
            Bodies whose pericenter falls below this are discarded. Follows `rmin` unless set.
            Parameter input file equivalent is `CHK_QMIN`
        qmin_range : pair of float, optional
            The semimajor axes between which the pericenter check applies. Follows `rmin` and `rmax` unless set.
            Parameter input file equivalent is `CHK_QMIN_RANGE`
        eject : float, optional
            Unbound bodies farther than this are discarded. Follows `rmax` unless set.
            Parameter input file equivalent is `CHK_EJECT`
        mtiny : float, optional
            The minimum mass of fully interacting bodies. Bodies below this mass interact with the larger bodies,
            but not each other (SyMBA only). Only mtiny or gmtiny is accepted, not both.
            Parameter input file equivalent is None
        gmtiny : float, optional
            The minimum G*mass of fully interacting bodies. Bodies below this mass interact with the larger bodies,
            but not each other (SyMBA only). Only mtiny or gmtiny is accepted, not both.
            Parameter input file equivalent is `GMTINY`
        composition : str, optional
            For integrator="tu", choose PEFRL (default) or FOREST_RUTH. YAML key algorithms.composition.
        ias15_epsilon : float, optional
            Accuracy of the adaptive sub-steps of IAS15 (Pham, Rein & Spiegel 2024). The default is 1e-9. Zero takes fixed
            sub-steps the length of the step, `dt` (IAS15 only).
            Parameter input file equivalent is `IAS15_EPSILON`
        close_encounter_check : bool, default True
            Check for close encounters between bodies. If set to True, then the radii of massive bodies must be included
            in initial conditions. IAS15 then finds collisions between bodies after each of its adaptive sub-steps.
            Parameter input file equivalent is `CHK_CLOSE`
        encounter_save : {"NONE","TRAJECTORY","CLOSEST", "BOTH"}, default "NONE"
            Indicate if and how encounter data should be saved. If set to "TRAJECTORY", the position and velocity vectors
            of all bodies undergoing close encounters are saved at each intermediate step to the encounter files.
            If set to "CLOSEST", the position  and velocities at the point of closest approach between pairs of bodies are
            computed and stored to the encounter files. If set to "BOTH", then this stores the values that would be computed
            in "TRAJECTORY" and "CLOSEST". If set to "NONE" no trajectory information is saved.
            WARNING - Enabling this feature could lead to very large files.
        general_relativity : bool, default True
            Include the post-Newtonian correction in acceleration calculations.
            Parameter input file equivalent is "GR"
        collision_model : {"MERGE","BOUNCE","FRAGGLE"}, default "FRAGGLE"
            This is used to set the collision/fragmentation model.
            This argument only applies to the Swiftest integrators that find collisions between bodies (SyMBA, Ringmoons
            and IAS15) and will be ignored otherwise.
            Parameter input file equivalent is "COLLISION_MODEL"
        collision_geometry : {"SPHERE","ELLIPSOID","SHAPE"}, default "SPHERE"
            What stands in for a body when collisions are found: its radius, its ellipsoid or its shape model. A body
            without the one asked for falls back to its ellipsoid, then to its radius.
            Parameter input file equivalent is "COLLISION_GEOMETRY"
        shape_gravity_inner : float, default 1.5
            For a massive body whose shape gives its gravity (``shape_gravity`` in ``add_body``): inside this many times
            the radius of the sphere about its centre of mass that holds its mesh, its field is that of a uniform body
            filling the mesh. Must be above 1. Parameter input file equivalent is `SHAPE_GRAVITY_INNER`
        shape_gravity_outer : float, default 2.0
            Beyond this many times that radius the field is the body's spherical harmonics; the two are blended
            in between, conserving energy. Must be above ``shape_gravity_inner``. Parameter input file equivalent is
            `SHAPE_GRAVITY_OUTER`
        fragment_min_gmass : float, optional
            If fragmentation is turned on, this sets the mimimum G*mass of a collisional fragment that can be generated if a
            fragmentation model is enabled. Ignored otherwise.
            Only set one of fragment_min_gmass or fragment_min_mass
            Parameter input file equivalent is None
        fragment_min_mass : float, optional
            If fragmentation is turned on, this sets the mimimum mass of a collisional fragment that can be generated. if a
            fragmentation model is enabled. Ignored otherwise. If not set, Fraggle uses GMTINY.
            Only set one of fragment_min_gmass or fragment_min_mass
            Parameter input file equivalent is `MIN_GMFRAG`
        fragment_reduction : float, optional
            If fragmentation is turned on, this is a reduction factor used to limit the number of fragments generated in a collision.
            For instance, if the SFD of the collision would generated 300 fragments above the `fragment_min_mass`, then a value
            of `fragment_reduction = 30.0` would reduce it to 10.
            Currently only used by the Fraggle collision model.
        coefficient_of_restitution : float, optional
            Ratio of the speed at which two bodies separate to the speed at which they approach, along the line joining
            their centers, when the bounce collision model bounces them (or when Fraggle bounces bodies whose debris would
            be smaller than the minimum fragment mass). A value of 1.0 (the default) is an elastic bounce, and 0.0 removes
            all of the approach speed. Must be between 0 and 1. Parameter input file equivalent is
            `COEFFICIENT_OF_RESTITUTION`
        bounce_mass_ratio : float, optional
            If Fraggle is the collision model, a disruption in which the smaller body has less than this fraction of the
            larger body's mass is resolved as a bounce instead of producing fragments. The bodies keep their masses, and the
            bounce removes the energy the disruption would have lost, as far as a bounce can. This keeps cratering-scale
            impacts, such as small bodies striking a planet, from adding fragments to the run. Must be between 0 and 1. The
            default of 0 turns it off. Parameter input file equivalent is `BOUNCE_MASS_RATIO`
        fragment_reference_mass : float, optional
            If Fraggle is the collision model and this is set, the number of fragments a collision makes grows as the cube
            root of the mass of its debris (the mass outside the largest remnant, and outside the runner of a hit and run):
            ``nfrag = fragment_max * (debris mass / fragment_reference_mass)**(1/3)``, from 5 up to ``fragment_max``. Debris of
            this mass or more makes ``fragment_max`` fragments. Large collisions then make many more fragments than small
            ones, which keeps the number of bodies in a long run under control. ``fragment_reduction`` is not used, and no
            fragment is lighter than the minimum fragment mass. The default of 0 keeps the logarithmic rule set by
            ``fragment_reduction``. Only set one of fragment_reference_mass or fragment_reference_gmass. Parameter input file
            equivalent is `NFRAG_REF_GMASS`
        fragment_reference_gmass : float, optional
            G*mass version of ``fragment_reference_mass``.
        fragment_max : int, optional
            The number of fragments made by a collision whose debris has the mass ``fragment_reference_mass``, and the most
            any collision makes. Used only when ``fragment_reference_mass`` is set. Default 100. Parameter input file
            equivalent is `NFRAG_MAX`
        rotation : bool, default True
            Track body rotation and apply orbit-averaged gravitational spin precession to spinning,
            nonspherical massive bodies on bound orbits. Supply radii, spin vectors, and moments of inertia.
            SyMBA and Ringmoons always track rotation because collisions exchange orbital and spin angular momentum, and
            so does IAS15 when it checks for collisions (close_encounter_check=True).
            See :ref:`gravitational-spin-precession`.
            Parameter input file equivalent is `ROTATION`
        compute_conservation_values : bool, default True
            Turns on the computation of energy, angular momentum, and mass conservation and reports the values
            every output step of a running simulation. Always on for the SyMBA family. The energy ledger is written
            only when it is on.
            Parameter input file equivalent is `ENERGY`
        extra_force : bool, default False
            Turns on user-defined force function.
            Parameter input file equivalent is `EXTRA_FORCE`
        big_discard : bool, default False
            Includes big bodies when performing a discard (Swifter only)
            Parameter input file equivalent is `BIG_DISCARD`
        rhill_present : bool, default False
            Include the Hill's radius with the input files .
            Parameter input file equivalent is `RHILL_PRESENT`
        restart : bool, default False
            If true, will restart an old run from its output, from the frame at `tstart` or, with `tstart` at `t0`,
            from the last frame. The file given by `output_file_name` must exist before the run can
            execute. If false, will start a new run. If the file given by `output_file_name` exists, it will be replaced
            when the run is executed.
            Parameter input file equivalent is `OUT_STAT`
        interaction_loops : {"TRIANGULAR","FLAT"}, default "TRIANGULAR"
            *Swiftest Experimental feature*
            Specifies which algorithm to use for the computation of body-body gravitational forces.

            * "TRIANGULAR" - Upper-triangular double-loops.
            * "FLAT" - Body-body interation pairs are flattened into a 1-D array.

            Parameter input file equivalent is `INTERACTION_LOOPS`
        encounter_check_loops : {"TRIANGULAR","SORTSWEEP"}, default "SORTSWEEP"
            Specifies which algorithm to use for checking whether bodies are in a close encounter state.

            * "TRIANGULAR" - Brute-force upper-triangular double-loops testing every pair.
            * "SORTSWEEP" - Orbital-motion broad-phase that combines exact step-safe radial Sort & Sweep
              (with inline 3D step-AABB filtering) for massive-body pairs and a two-tier Opik [q, Q]
              Verlet-skin separation + radial sweep for planet-planetesimal and planet-test-particle pairs.
              Produces results bit-for-bit identical to "TRIANGULAR" with zero false negatives.

            Parameter input file equivalent is `ENCOUNTER_CHECK`
        dask : bool, default False
            Use Dask to lazily load data (useful for very large datasets)
        coarray : bool, default False
            If true, will employ Coarrays on test particle structures to run in single program/multiple data parallel mode.
            In order to use this capability, Swiftest must be compiled for Coarray support. WHM, Helio, RMVS, and SyMBA
            (when massive-body close-encounter checks are disabled via ``plpl_encounter_check=False``, which
            ``coarray=True`` sets automatically) are compatible; Ringmoons, TU4, and IAS15 are not.
        verbose : bool, optional
            Print the values set by this call. Defaults to ``sim.verbose``. Passing it also sets ``sim.verbose``, with a
            ``FutureWarning``: in a future release it will apply to this call only. Warnings are issued either way.
        seed : ArrayLike of int, optional
            Seed for the random number generator. If not set, then a random seed is generated.
            Parameter input file equivalent is `SEED`

        Returns
        -------
        param : dict
            A dictionary of all Simulation parameters that changed
        """
        simdir = kwargs.pop("simdir", None)
        if simdir is not None:
            self.simdir = simdir
        param_file = kwargs.pop("param_file", None)
        if param_file is not None:
            self.param_file = param_file

        verbose = kwargs.get("verbose", self.verbose)
        if not kwargs.pop("_verbose_call_only", False) and "verbose" in kwargs and verbose != self.verbose:
            # Deprecated: verbose will apply to this call only, as it does in the other methods
            _warn.warn(
                "set_parameter(verbose=...) changes sim.verbose for every later call. In a future release it will apply "
                "to this call only; set sim.verbose to change it for good.",
                FutureWarning,
            )
            self.verbose = verbose

        builtin_args = list(self._builtin_param_to_argument.values()) + [a.argument for a in _params.schema().arguments]
        valid_args = builtin_args

        moved = [f"{name} is now {_RENAMED_ARGUMENTS[name]}" for name in kwargs if name in _RENAMED_ARGUMENTS]
        if moved:
            raise TypeError(f"Renamed argument(s): {'; '.join(moved)}")
        unrecognized = {k: v for k, v in kwargs.items() if k not in valid_args}
        if unrecognized:
            # Deprecated: unknown arguments will raise TypeError, as in an ordinary call
            try:
                _reject_unknown_kwargs("set_parameter", unrecognized, valid_args)
            except TypeError as exc:
                _warn.warn(f"{exc}. They are ignored; a future release will raise TypeError.", FutureWarning)

        # Each argument goes to the one group of parameters it belongs to, units first, since the other groups convert
        # with them. A group none of whose arguments is given is not called.
        param_dict = {}
        for setter in self._parameter_setters():
            own = {k: v for k, v in kwargs.items() if k in _setter_arguments(setter)}
            if own and setter != self._set_unit_system:
                # An astropy Quantity is converted to the simulation's units, which are set by now
                own = self._parameters_from_quantities(own)
            if own:
                param_dict.update(setter(verbose=verbose, **own))
        self._apply_parameter_rules()

        # Non-returning setters
        if "ephemeris_date" in kwargs:
            self.ephemeris_date = kwargs["ephemeris_date"]

        # self.save(verbose=self.verbose)

        return param_dict

    def _unit_system(self) -> units.UnitSystem:
        return units.UnitSystem(**{key: self.param[key] for key in _UNIT_FACTOR_KEYS})

    def _annotate_units(self, ds: xr.Dataset) -> xr.Dataset:
        """Record the simulation's units on a dataset it hands out, in place (see :func:`units.annotate`)."""
        if all(self.param.get(key) is not None for key in _UNIT_FACTOR_KEYS):
            names = (
                getattr(self, "MU_name", None) or "MU",
                getattr(self, "DU_name", None) or "DU",
                getattr(self, "TU_name", None) or "TU",
            )
            units.annotate(ds, self._unit_system(), names)
        return ds

    def _parameters_from_quantities(self, arguments: dict[str, Any]) -> dict[str, Any]:
        """The arguments of set_parameter with each astropy Quantity converted to the simulation's units."""
        if not any(units.is_quantity(value) for value in arguments.values()):
            return arguments
        schema = _params.schema()
        argument_units = {a.argument: a.units for a in schema.arguments if a.units is not None}
        out = {}
        for name, value in arguments.items():
            parameter = schema.by_argument.get(name)
            expression = parameter.units if parameter is not None and parameter.units else argument_units.get(name, "1")
            out[name] = units.from_quantity(value, expression, self._unit_system(), name)
        return out

    def _luminosity_from_surface_flux(self, arguments: dict[str, Any]) -> None:
        """
        Replace ``surface_flux`` in the arguments of add_body or modify_body, in place, by the luminosity it gives, 4 pi
        R**2 times it, with the radius given with it or, for modify_body, the bodies' radius in :attr:`init_cond`.
        """
        flux = arguments.pop("surface_flux", None)
        if flux is None:
            return
        if arguments.get("luminosity") is not None:
            raise ValueError("Pass luminosity or surface_flux, not both")
        radius = arguments.get("radius")
        if radius is None and "radius" in self.init_cond and arguments.get("name") is not None:
            names = np.atleast_1d(arguments["name"])
            if all(n in self.init_cond.name.values for n in names):
                radius = self.init_cond["radius"].isel(time=0).sel(name=names).values
        radius = None if radius is None else np.asarray(radius, dtype=np.float64)
        if radius is None or np.any(~np.isfinite(radius) | (radius <= 0)):
            raise ValueError("surface_flux needs the body's radius: pass radius, or set it first")
        luminosity = 4 * np.pi * radius**2 * np.asarray(flux, dtype=np.float64)
        arguments["luminosity"] = luminosity.item() if luminosity.size == 1 else luminosity.ravel()

    def _body_arguments_from_quantities(self, arguments: dict[str, Any]) -> dict[str, Any]:
        """The arguments of add_body or modify_body with each astropy Quantity converted to the simulation's units."""
        if not any(units.is_quantity(value) for value in arguments.values()):
            return arguments
        system = self._unit_system()
        return {
            name: units.from_quantity(value, units.BODY_ARGUMENT_UNITS.get(name, "1"), system, name)
            for name, value in arguments.items()
        }

    def _parameter_setters(self) -> tuple[Callable[..., dict[str, Any]], ...]:
        """The setters of the groups of parameters, in the order :meth:`set_parameter` calls them."""
        return (
            self._set_unit_system,
            self._set_integrator,
            self._set_simulation_time,
            self._set_init_cond_files,
            self._set_output_files,
            self._set_distance_range,
            self._set_feature,
        )

    def _apply_parameter_rules(self) -> None:
        """
        Make the parameters consistent with each other and with the integrator, after any of them changes.

        The integrators that resolve collisions only by merging use MERGE. YORP, the Yarkovsky effects, Fraggle and an
        IAS15 that checks for collisions need rotation, and so do SyMBA and Ringmoons, which also always compute the
        conservation values. Ringmoons always applies tides.
        """
        if self.codename != "Swiftest" or not self.param:
            return
        param = self.param
        if (
            self._acts_as_symba
            and param.get("COARRAY", False)
            and (getattr(self, "_integrator_explicit", True) or not getattr(self, "_reading_param_file", False))
        ):
            param["CHK_PLPL"] = False
        if not self._resolves_collisions:
            param["COLLISION_MODEL"] = "MERGE"
        needs_rotation = (
            _params.radiation_effect(param, "YORP")
            or _params.radiation_effect(param, "YARKOVSKY")
            or (self._uses_ringmoons and param.get("YARKOVSKY_SCHACH", False))
            or param.get("COLLISION_MODEL") == "FRAGGLE"
            or self._symba_plpl_active
            or (self.integrator == "ias15" and param.get("CHK_CLOSE", False))
        )
        if needs_rotation:
            param["ROTATION"] = True
        if self._in_symba_family and self.param.get("CHK_PLPL", True):
            param["ENERGY"] = True
        if self._uses_ringmoons:
            param["TIDES"] = True

    def _deprecated_setter(self, name: str, kwargs: dict[str, Any]) -> dict[str, Any]:
        """A grouped setter's call, made through set_parameter with a deprecation warning."""
        _warn.warn(f"{name}() is deprecated: use set_parameter(), which takes the same arguments", DeprecationWarning)
        setter = getattr(self, f"_{name}")
        own = {k: v for k, v in kwargs.items() if k in _setter_arguments(setter) or k == "verbose"}
        return self.set_parameter(_verbose_call_only=True, **own)

    def set_simulation_time(self, **kwargs: Any) -> dict[str, Any]:
        """Deprecated: use :meth:`set_parameter` with ``t0``, ``tstart``, ``tstop``, ``dt``, ``istep_out``, ``tstep_out``, ``nstep_out``, ``dump_cadence`` or ``dump_interval``."""
        return self._deprecated_setter("set_simulation_time", kwargs)

    def set_integrator(self, **kwargs: Any) -> dict[str, Any]:
        """Deprecated: use :meth:`set_parameter` with ``codename``, ``integrator``, ``mtiny``, ``gmtiny`` or ``ias15_epsilon``."""
        return self._deprecated_setter("set_integrator", kwargs)

    def set_feature(self, **kwargs: Any) -> dict[str, Any]:
        """Deprecated: use :meth:`set_parameter`, which takes the same arguments."""
        return self._deprecated_setter("set_feature", kwargs)

    def set_init_cond_files(self, **kwargs: Any) -> dict[str, Any]:
        """Deprecated: use :meth:`set_parameter` with ``init_cond_file_type``, ``init_cond_file_name`` or ``init_cond_format``."""
        return self._deprecated_setter("set_init_cond_files", kwargs)

    def set_output_files(self, **kwargs: Any) -> dict[str, Any]:
        """Deprecated: use :meth:`set_parameter` with ``output_file_type``, ``output_file_name``, ``output_format`` or ``restart``."""
        return self._deprecated_setter("set_output_files", kwargs)

    def set_distance_range(self, **kwargs: Any) -> dict[str, Any]:
        """Deprecated: use :meth:`set_parameter` with ``rmin``, ``rmax``, ``qmin``, ``qmin_range``, ``qmin_coord`` or ``eject``."""
        return self._deprecated_setter("set_distance_range", kwargs)

    def set_unit_system(
        self,
        MU: str | Any | None = None,
        DU: str | Any | None = None,
        TU: str | Any | None = None,
        MU2KG: float | None = None,
        DU2M: float | None = None,
        TU2S: float | None = None,
        MU_name: str | None = None,
        DU_name: str | None = None,
        TU_name: str | None = None,
        recompute_unit_values: bool = True,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Set the unit system: the units of mass, distance and time. See :meth:`_set_unit_system` for the arguments.

        The units can be changed only before bodies are added; :meth:`rescale_units` converts a simulation with bodies.
        """
        result = self._set_unit_system(
            MU=MU,
            DU=DU,
            TU=TU,
            MU2KG=MU2KG,
            DU2M=DU2M,
            TU2S=TU2S,
            MU_name=MU_name,
            DU_name=DU_name,
            TU_name=TU_name,
            recompute_unit_values=recompute_unit_values,
            **kwargs,
        )
        self._apply_parameter_rules()
        return result

    def get_parameter(self, **kwargs: Any) -> dict[str, Any]:
        """
        Setter for all possible parameters. Calls each of the specialized setters using keyword arguments.

        Parameters
        ----------
        **kwargs : Any
            Any of the arguments defined in Simulation. If none provided, it returns all arguments.

        Returns
        -------
        param : dict
            A dictionary of all Simulation parameters requested
        """
        # Getters returning parameter dictionary values
        names = kwargs.get("arg_list")
        if isinstance(names, str):
            names = [names]
        if names is not None:
            kwargs["arg_list"] = names = list(names)
        param_dict = {}
        self._recognized_args: set[str] | None = set()
        try:
            param_dict.update(self.get_unit_system(**kwargs))
            param_dict.update(self.get_integrator(**kwargs))
            param_dict.update(self.get_simulation_time(**kwargs))
            param_dict.update(self.get_init_cond_files(**kwargs))
            param_dict.update(self.get_output_files(**kwargs))
            param_dict.update(self.get_distance_range(**kwargs))
            param_dict.update(self.get_feature(**kwargs))
            recognized = self._recognized_args
        finally:
            self._recognized_args = None
        if names is not None:
            unknown = [a for a in names if a not in recognized and a != "ephemeris_date"]
            if unknown:
                raise ValueError(f"Unknown parameter name(s): {', '.join(unknown)}")

        if names is None or "ephemeris_date" in names:
            self.get_ephemeris_date(verbose=kwargs.get("verbose", self.verbose))

        return param_dict

    def _set_integrator(
        self,
        codename: None | Literal["Swiftest", "Swifter", "Swift"] = None,
        integrator: IntegratorName | str | None = None,
        mtiny: float | None = None,
        gmtiny: float | None = None,
        composition: str | None = None,
        ias15_epsilon: float | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Sets the integrator to be used when running a simulation. Returns a dictionary of the parameters that were set.

        Parameters
        ----------
        codename : {"swiftest", "swifter", "swift"}, optional
            The name of the code to use. Case-insensitive valid options are swiftest, swifter, and swift. Currently only swiftest is
            is supported for excuting runs with the run() method.
        integrator : str, optional
            Name of the n-body integrator that will be used when executing a run (see :attr:`integrator`).
        mtiny : float, optional
            The minimum mass of fully interacting bodies. Bodies below this mass interact with the larger bodies,
            but not each other (SyMBA only). Only mtiny or gmtiny is accepted, not both.
        gmtiny : float, optional
            The minimum G*mass of fully interacting bodies. Bodies below this mass interact with the larger bodies,
            but not each other (SyMBA only). Only mtiny or gmtiny is accepted, not both.
        composition : str, optional
            For integrator="tu", choose PEFRL (default) or FOREST_RUTH. YAML key algorithms.composition.
        ias15_epsilon : float, optional
            Accuracy of the adaptive sub-steps of IAS15 (Pham, Rein & Spiegel 2024). The Fortran default is 1e-9. Zero
            takes fixed sub-steps the length of the step, `dt` (IAS15 only).
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        integrator_dict: dict
            A dictionary containing the subset of the parameter dictonary that was updated by this setter

        """
        verbose = kwargs.pop("verbose", self.verbose)
        update_list = []

        if codename is not None:
            self.codename = codename
            self.param["! VERSION"] = f"{self.codename} input file"
            update_list.append("codename")
            if self.codename == "Swifter":
                J2 = self.param.pop("J2", 0.0)
                J4 = self.param.pop("J4", 0.0)
                self.param = io.swiftest2swifter_param(self.param, J2, J4)

        if integrator is not None:
            self.integrator = integrator

        if mtiny is not None or gmtiny is not None:
            if mtiny is not None and gmtiny is not None:
                raise ValueError("Give either mtiny or gmtiny, not both")
            if not self._in_symba_family and not getattr(self, "_reading_param_file", False):
                _warn.warn(f"mtiny and gmtiny are only used by SyMBA, not by {self.integrator}")

            if gmtiny is not None:
                self.param["GMTINY"] = gmtiny
                update_list.append("gmtiny")
            elif mtiny is not None:
                self.param["GMTINY"] = self.GU * mtiny
                update_list.append("gmtiny")

        if composition is not None:
            if self.integrator != "tu4":
                raise ValueError("composition requires integrator='tu'")
            choices = _params.schema().by_argument["composition"].choices
            if not isinstance(composition, str) or composition.upper() not in choices:
                raise ValueError(_invalid_choice("composition", composition, list(choices)))
            self.param["COMPOSITION"] = composition.upper()
            update_list.append("composition")

        if ias15_epsilon is not None:
            if ias15_epsilon < 0.0:
                raise ValueError("ias15_epsilon must not be negative")
            if self.integrator != "ias15" and not getattr(self, "_reading_param_file", False):
                _warn.warn(f"ias15_epsilon is only used by IAS15, not by {self.integrator}")
            self.param["IAS15_EPSILON"] = float(ias15_epsilon)
            update_list.append("ias15_epsilon")

        integrator_dict = self.get_integrator(update_list, verbose=verbose)

        return integrator_dict

    def get_integrator(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current values of the distance range parameters.

        If the verbose option is set in the Simulation object, then it will also print the values.

        Parameters
        ----------
        arg_list: str | List[str], optional
            A single string or list of strings containing the names of the features to extract. Default is all of:
            ["integrator"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        integrator_dict : dict
            The subset of the dictionary containing the code name if codename is selected
        """
        verbose = kwargs.pop("verbose", self.verbose)

        valid_arg = ["gmtiny", "composition", "ias15_epsilon"]
        valid_var = self._create_valid_var(valid_arg)

        valid_instance_vars = {
            "codename": self.codename,
            "integrator": self.integrator,
            "param_file": str(self.param_file),
        }

        if getattr(self, "integrator", None) is None or getattr(self, "codename", None) is None:
            return {}  # only while __init__ is still setting them

        if not bool(kwargs) and arg_list is None:
            arg_list = list(valid_instance_vars.keys())
            arg_list.extend([a for a in valid_var if a not in valid_instance_vars])

        valid_arg, integrator_dict = self._get_valid_arg_list(arg_list, valid_var, extra=[*valid_instance_vars, "mtiny"])

        if verbose:
            for arg in arg_list:
                if arg in valid_instance_vars:
                    print(f"{arg:<{self._getter_column_width}} {valid_instance_vars[arg]}")
            for arg in valid_arg:
                key = valid_var[arg]
                if key in integrator_dict:
                    if arg == "gmtiny":
                        if self._in_symba_family:
                            print(f"{arg:<{self._getter_column_width}} {integrator_dict[key]} {self.DU_name}^3 / {self.TU_name}^2 ")
                            print(f"{'mtiny':<{self._getter_column_width}} {integrator_dict[key] / self.GU} {self.MU_name}")
                    else:
                        print(f"{arg:<{self._getter_column_width}} {integrator_dict[key]}")
                else:
                    print(f"{arg:<{self._getter_column_width}} NOT SET")

        return integrator_dict

    def set_tidal_pairs(self, pairs: dict[tuple[str, str], float] | None) -> None:
        """Select directed equilibrium tides by (responding body, tide raiser).

        Values are positive time lags in simulation time units for CONSTANT_TIME_LAG or
        positive Q for CONSTANT_Q. The first body supplies k2. Include both directions
        for both bodies to dissipate. Unlisted equilibrium interactions are disabled.
        Passing None restores the body-based defaults. A rheological figure always
        responds to the full tidal field independently of this selection.
        """
        if pairs is None:
            self.param["TIDE_PAIRS_FILE"] = ""
            return
        if not pairs:
            raise ValueError("Provide at least one directed pair or None")
        if not self.param.get("ROTATION") or not self.param.get("CHK_CLOSE"):
            raise ValueError("Tidal pairs need rotation and close_encounter_check")
        frame = self._first_frame()
        model = self.param["TIDE_MODEL"]
        lines = [f"{model} {len(pairs)}"]
        for names, value in pairs.items():
            if not isinstance(names, tuple) or len(names) != 2 or names[0] == names[1]:
                raise ValueError("Give two distinct names as (responding body, tide raiser)")
            ids = []
            for name in names:
                if name not in frame.name.values:
                    raise ValueError(f"Unknown tidal body {name!r}")
                body = frame.sel(name=name)
                if not float(body.Gmass) > 0:
                    raise ValueError(f"Tidal pairs require massive bodies, got {name}")
                ids.append(int(body.id))
            source = frame.sel(name=names[0])
            if "k2_mode" in source and np.isfinite(source.k2_mode.values).any():
                raise ValueError(f"{names[0]} already has a responding figure")
            if "k2" not in source or not float(source.k2) > 0:
                raise ValueError(f"{names[0]} needs a positive k2")
            number = float(value)
            if model == "CONSTANT_TIME_LAG":
                number *= float(self.param["TU2S"])
            if not np.isfinite(number) or number <= 0:
                raise ValueError("Pair lag or Q must be positive and finite")
            lines.append(f"{ids[0]} {ids[1]} {number:.17g}")
        self.simdir.mkdir(parents=True, exist_ok=True)
        path = self.simdir / "tide_pairs.python.in"
        path.write_text("\n".join(lines) + "\n", encoding="ascii")
        self.param["TIDE_PAIRS_FILE"] = path.name
        self.set_parameter(tides=True)

    def set_yorp_tables(
        self,
        tables: Mapping[str, npt.ArrayLike],
        *,
        efficiency: float | Mapping[str, float] = 1.0,
        enabled: bool = True,
    ) -> Path:
        """
        Configure tabulated YORP torques for named massive bodies.

        Parameters
        ----------
        tables : mapping of str to array-like
            Each body name maps to an array with columns for obliquity in degrees and the dimensionless axial and
            obliquity torque coefficients: the torques in units of :math:`F R^3 / c`, where :math:`F` is the flux of a
            light source averaged over the orbit, :math:`R` the body's radius and :math:`c` the speed of light. The
            torques come from every body with a luminosity, and the body's polar moment of inertia turns them into
            angular accelerations (see :ref:`tabulated-yorp`). :func:`swiftest.tool.yorp_torque_coefficients` converts
            published angular accelerations of a reference body into coefficients. Each table must have at least two
            rows with strictly increasing obliquities from 0 to 180 degrees.
        efficiency : float or mapping of str to float, optional
            Nonnegative torque multiplier. A scalar applies to every table.
            A mapping can override individual bodies, with a default of 1 for
            omitted bodies.
        enabled : bool, optional
            Enable YORP after writing the tables. Default is True.

        Returns
        -------
        pathlib.Path
            Path to the generated table file in the simulation directory.

        Notes
        -----
        This replaces the generated ``yorp.python.in`` file and selects it for the
        current simulation. Keep it alongside the parameters when restarting.
        Use ``set_feature(yorp=False)`` to disable the torque while retaining the
        tables or ``set_feature(yorp=True, yorp_file=...)`` to use an external file.
        """
        path = self._write_recoil_tables("YORP", tables, efficiency)
        self.set_parameter(yorp=enabled, yorp_file=path.name, verbose=False, _verbose_call_only=True)
        return path

    def set_shape_recoil(
        self,
        names: str | Sequence[str],
        *,
        yorp: bool = True,
        byorp: bool = False,
        angles: npt.ArrayLike | None = None,
        nphase: int = 72,
        efficiency: float | Mapping[str, float] = 1.0,
    ) -> None:
        """
        Compute and select YORP and/or BYORP tables from the named bodies' stored triangle meshes.

        Call after adding the bodies with shape=. Each selected effect replaces its complete generated table file.
        Unselected effects are unchanged. Regenerate after changing a shape. The mesh must be in its principal
        frame (the default for shape= without a gravity field). Angle nodes are in degrees. The default
        efficiency uses unit normal recoil as in Ćuk & Burns (2005). Pass 2/3 for Lambertian reradiation.
        """
        if not (yorp or byorp):
            raise ValueError("Select yorp or byorp")
        frame = self._first_frame()
        spin, orbit = {}, {}
        if isinstance(names, str):
            names = [names]
        for name in names:
            if "name" not in frame or name not in frame.name.values:
                raise ValueError(f"Unknown recoil body {name!r}")
            body = frame.sel(name=name)
            if body.id.item() == 0 or not body.Gmass.item() > 0:
                raise ValueError("Shape recoil requires an orbiting massive body")
            shape = self.shapes.get(int(body.id.item()))
            if shape is None or shape.mesh is None:
                raise ValueError(f"{name} needs a triangle mesh supplied with shape=")
            mesh = shape.mesh
            tensor = mesh.inertia
            if not np.allclose(tensor, np.diag(np.linalg.eigvalsh(tensor)), atol=1e-9 * np.linalg.norm(tensor)):
                raise ValueError(f"{name} needs a principal-axis mesh with moments ordered A <= B <= C")
            y, b = mesh.recoil_tables(angles, nphase=nphase)
            # The reference radius in the simulation can differ from the equal-volume radius of the mesh.
            ratio = mesh.radius * mesh.unit.to(self._distance_unit()) / float(body.radius.item())
            y[:, 1:] *= ratio**3
            b[:, 1:] *= ratio**2
            spin[name], orbit[name] = y, b
        if byorp:
            self.set_byorp_tables(orbit, efficiency=efficiency)
        if yorp:
            self.set_yorp_tables(spin, efficiency=efficiency)

    def set_byorp_tables(
        self, tables: Mapping[str, npt.ArrayLike] | None, *, efficiency: float | Mapping[str, float] = 1.0
    ) -> Path | None:
        """
        Select dimensionless BYORP tables for massive secondaries with an attitude.

        Rows give inclination in degrees, transverse and inclination coefficients. See
        :meth:`swiftest.shape.ShapeModel.recoil_tables`. A luminous body other than the primary is required
        at run time. Keep byorp.python.in with the restart. Pass None to disable the tables.
        """
        if tables is None:
            self.param["BYORP_FILE"] = ""
            self._edited(verbose=False)
            return None
        self._check_byorp_targets(tables)
        path = self._write_recoil_tables("BYORP", tables, efficiency)
        self.param["BYORP_FILE"] = path.name
        self.param["BYORP"] = True
        return path

    def _check_byorp_targets(self, names) -> None:
        frame = self._first_frame()
        for name in names:
            if "name" not in frame or name not in frame.name.values:
                raise ValueError(f"Unknown BYORP body {name!r}")
            body = frame.sel(name=name)
            if (
                body.id.item() == 0
                or not body.Gmass.item() > 0
                or "radius" not in body
                or not body.radius.item() > 0
                or "attitude" not in body
                or not np.isfinite(body.attitude.values).all()
            ):
                raise ValueError(f"BYORP table for {name} requires a massive secondary with radius and attitude")
            if "byorp_accel" in body and body.byorp_accel.fillna(0).item() != 0:
                raise ValueError(f"Clear byorp_accel on {name} before using a BYORP table")

    def _write_recoil_tables(self, kind, tables, efficiency) -> Path:
        if not tables:
            raise ValueError(f"Supply at least one {kind} table")
        if isinstance(efficiency, Mapping) and efficiency.keys() - tables.keys():
            raise ValueError(f"{kind} efficiency names must also appear in tables")

        validated = {}
        for name, rows in tables.items():
            if (
                not isinstance(name, str)
                or not name
                or name != name.strip()
                or any(not char.isprintable() or char == '"' for char in name)
            ):
                raise ValueError(f"{kind} table names must match body names and contain no double quotes")
            table = np.asarray(rows, dtype=np.float64)
            if table.ndim != 2 or table.shape[1] != 3 or table.shape[0] < 2 or not np.isfinite(table).all():
                raise ValueError(f"{kind} table for {name} must have at least two finite rows with three columns")
            angles = table[:, 0]
            if angles[0] != 0 or angles[-1] != 180 or np.any(np.diff(angles) <= 0):
                raise ValueError(f"{kind} angles for {name} must increase strictly from 0 to 180 degrees")
            multiplier = float(efficiency.get(name, 1.0) if isinstance(efficiency, Mapping) else efficiency)
            if not np.isfinite(multiplier) or multiplier < 0:
                raise ValueError(f"{kind} efficiency for {name} must be finite and nonnegative")
            validated[name] = (multiplier, table)

        self.simdir.mkdir(parents=True, exist_ok=True)
        path = self.simdir / f"{kind.lower()}.python.in"
        with tempfile.TemporaryDirectory(dir=self.simdir) as temp_dir:
            temp_path = Path(temp_dir) / path.name
            with temp_path.open("w", encoding="utf-8") as out:
                out.write(f"{len(validated)}\n")
                for name, (multiplier, table) in validated.items():
                    out.write(f'"{name}" {multiplier:.17g} {len(table)}\n')
                    np.savetxt(out, table, fmt="%.17g")
            temp_path.replace(path)

        return path

    def _set_feature(
        self,
        close_encounter_check: bool | None = None,
        plpl_encounter_check: bool | None = None,
        general_relativity: bool | None = None,
        collision_model: Literal["MERGE", "BOUNCE", "FRAGGLE"] | None = None,
        collision_geometry: Literal["SPHERE", "ELLIPSOID", "SHAPE"] | None = None,
        shape_gravity_inner: float | None = None,
        shape_gravity_outer: float | None = None,
        fragment_min_gmass: float | None = None,
        fragment_min_mass: float | None = None,
        fragment_reduction: float | None = None,
        coefficient_of_restitution: float | None = None,
        bounce_mass_ratio: float | None = None,
        fragment_reference_mass: float | None = None,
        fragment_reference_gmass: float | None = None,
        fragment_max: int | None = None,
        rotation: bool | None = None,
        compute_conservation_values: bool | None = None,
        extra_force: bool | None = None,
        big_discard: bool | None = None,
        rhill_present: bool | None = None,
        yarkovsky: bool | None = None,
        mesh_radiation: bool | None = None,
        mesh_self_interaction: Literal["NONE", "SHADOW", "RECAPTURE", "HEATING"] | None = None,
        mesh_view_rays: int | None = None,
        mesh_mutual_heating: bool | None = None,
        radiation: bool | None = None,
        poynting_robertson: bool | None = None,
        radiation_shadow_min_radius: float | None = None,
        tp_damping_tau_e: float | None = None,
        tp_damping_tau_i: float | None = None,
        tp_damping_nbin: int | None = None,
        tp_damping_rmin: float | None = None,
        tp_damping_rmax: float | None = None,
        tp_damping_plane_steps: int | None = None,
        tides: bool | None = None,
        tide_model: Literal["CONSTANT_TIME_LAG", "CONSTANT_Q"] | None = None,
        interaction_loops: Literal["TRIANGULAR", "FLAT"] | None = None,
        encounter_check_loops: Literal["TRIANGULAR", "SORTSWEEP"] | None = None,
        encounter_save: Literal["NONE", "TRAJECTORY", "CLOSEST", "BOTH"] | None = None,
        coarray: bool | None = None,
        simdir: str | os.PathLike = None,
        seed: int | list[int] | npt.NDArray[np.int_] | None = None,
        yarkovsky_model: Literal["VOKROUHLICKY", "VERAS"] | None = None,
        yarkovsky_rho_cp: float | None = None,
        yarkovsky_nlayer: int | None = None,
        yorp: bool | None = None,
        yorp_file: str | os.PathLike | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Turns on or off various features of a simulation.

        Parameters
        ----------
        close_encounter_check : bool, optional
            Check for close encounters between bodies. If set to True, then the radii of massive bodies must be included
            in initial conditions. IAS15 then finds collisions between bodies after each of its adaptive sub-steps.
        plpl_encounter_check : bool, optional
            Check for close encounters and collisions between massive bodies in SyMBA (default True). Disable for
            test-particle-only encounter runs; required False when ``coarray=True`` with SyMBA.
        encounter_save : {"NONE","TRAJECTORY","CLOSEST","BOTH"}, default "NONE"
            Indicate if and how encounter data should be saved. If set to "TRAJECTORY", the position and velocity vectors
            of all bodies undergoing close encounter are saved at each intermediate step to the encounter files.
            If set to "CLOSEST", the position  and velocities at the point of closest approach between pairs of bodies are
            computed and stored to the encounter files. If set to "BOTH", then this stores the values that would be computed
            in "TRAJECTORY" and "CLOSEST". If set to "NONE" no trajectory information is saved.
            WARNING - Enabling this feature could lead to very large files.
        general_relativity : bool, optional
            Include the post-Newtonian correction in acceleration calculations.
        collision_model : {"MERGE","BOUNCE","FRAGGLE"}, default "FRAGGLE"
            This is used to set the collision/fragmentation model. This argument only applies to the Swiftest integrators
            that find collisions between bodies (SyMBA, Ringmoons and IAS15). It will be ignored otherwise. Parameter input
            file equivalent is `COLLISION_MODEL`
        collision_geometry : {"SPHERE","ELLIPSOID","SHAPE"}, default "SPHERE"
            What stands in for a body when collisions are found. ``"SPHERE"`` uses each body's radius. ``"ELLIPSOID"``
            uses the body's ellipsoid (``semi_axes`` in ``add_body``) and ``"SHAPE"`` its shape model (``shape`` in
            ``add_body``); a body without the one asked for falls back to its ellipsoid, then to its radius.
            Parameter input file equivalent is `COLLISION_GEOMETRY`
        shape_gravity_inner : float, default 1.5
            For a massive body whose shape gives its gravity (``shape_gravity`` in ``add_body``): inside this many times
            the radius of the sphere about its centre of mass that holds its mesh, its field is that of a uniform body
            filling the mesh. Must be above 1. Parameter input file equivalent is `SHAPE_GRAVITY_INNER`
        shape_gravity_outer : float, default 2.0
            Beyond this many times that radius the field is the body's spherical harmonics; the two are blended
            in between, conserving energy. Must be above ``shape_gravity_inner``. Parameter input file equivalent is
            `SHAPE_GRAVITY_OUTER`
        fragment_min_gmass : float, optional
            If fragmentation is turned on, this sets the mimimum G*mass of a collisional fragment that can be generated if a
            fragmentation model is enabled. Ignored otherwise.
            Only set one of fragment_min_gmass or fragment_min_mass
            Parameter input file equivalent is None
        fragment_min_mass : float, optional
            If fragmentation is turned on, this sets the mimimum mass of a collisional fragment that can be generated. if a
            fragmentation model is enabled. Ignored otherwise. If not set, Fraggle uses GMTINY.
            Only set one of fragment_min_gmass or fragment_min_mass
            Parameter input file equivalent is `MIN_GMFRAG`
        fragment_reduction : float, optional
            If fragmentation is turned on, this is a reduction factor used to limit the number of fragments generated in a collision.
            For instance, if the SFD of the collision would generated 300 fragments above the `fragment_min_mass`, then a value
            of `fragment_reduction = 30.0` would reduce it to 10.
            Currently only used by the Fraggle collision model.
        coefficient_of_restitution : float, optional
            Ratio of the speed at which two bodies separate to the speed at which they approach, along the line joining
            their centers, when the bounce collision model bounces them (or when Fraggle bounces bodies whose debris would
            be smaller than the minimum fragment mass). A value of 1.0 (the default) is an elastic bounce, and 0.0 removes
            all of the approach speed. Must be between 0 and 1. Parameter input file equivalent is
            `COEFFICIENT_OF_RESTITUTION`
        bounce_mass_ratio : float, optional
            If Fraggle is the collision model, a disruption in which the smaller body has less than this fraction of the
            larger body's mass is resolved as a bounce instead of producing fragments. The bodies keep their masses, and the
            bounce removes the energy the disruption would have lost, as far as a bounce can. This keeps cratering-scale
            impacts, such as small bodies striking a planet, from adding fragments to the run. Must be between 0 and 1. The
            default of 0 turns it off. Parameter input file equivalent is `BOUNCE_MASS_RATIO`
        fragment_reference_mass : float, optional
            If Fraggle is the collision model and this is set, the number of fragments a collision makes grows as the cube
            root of the mass of its debris (the mass outside the largest remnant, and outside the runner of a hit and run):
            ``nfrag = fragment_max * (debris mass / fragment_reference_mass)**(1/3)``, from 5 up to ``fragment_max``. Debris of
            this mass or more makes ``fragment_max`` fragments. Large collisions then make many more fragments than small
            ones, which keeps the number of bodies in a long run under control. ``fragment_reduction`` is not used, and no
            fragment is lighter than the minimum fragment mass. The default of 0 keeps the logarithmic rule set by
            ``fragment_reduction``. Only set one of fragment_reference_mass or fragment_reference_gmass. Parameter input file
            equivalent is `NFRAG_REF_GMASS`
        fragment_reference_gmass : float, optional
            G*mass version of ``fragment_reference_mass``.
        fragment_max : int, optional
            The number of fragments made by a collision whose debris has the mass ``fragment_reference_mass``, and the most
            any collision makes. Used only when ``fragment_reference_mass`` is set. Default 100. Parameter input file
            equivalent is `NFRAG_MAX`
        rotation : bool, optional
            Track body rotation and apply orbit-averaged gravitational spin precession to spinning,
            nonspherical massive bodies on bound orbits. Supply radii, spin vectors, and moments of inertia.
            SyMBA and Ringmoons always track rotation because collisions exchange orbital and spin angular momentum, and
            so does IAS15 when it checks for collisions (close_encounter_check=True).
            See :ref:`gravitational-spin-precession`.
        compute_conservation_values : bool, optional
            Turns on the computation of energy, angular momentum, and mass conservation and reports the values
            every output step of a running simulation.
        extra_force : bool, optional
            Turns on user-defined force function.
        big_discard : bool, optional
            Includes big bodies when performing a discard (Swifter only)
        rhill_present : bool, optional
            Include the Hill's radius with the input files.
        interaction_loops : {"TRIANGULAR","FLAT"}, default "TRIANGULAR"
            *Swiftest Experimental feature*
            Specifies which algorithm to use for the computation of body-body gravitational forces.

            * "TRIANGULAR" : Upper-triangular double-loops .
            * "FLAT" : Body-body interation pairs are flattened into a 1-D array.

        encounter_check_loops : {"TRIANGULAR","SORTSWEEP"}, default "SORTSWEEP"
            Specifies which algorithm to use for checking whether bodies are in a close encounter state.

            * "TRIANGULAR" : Brute-force upper-triangular double-loops testing every pair.
            * "SORTSWEEP" : Orbital-motion broad-phase combining exact step-safe radial Sort & Sweep
              (with inline 3D step-AABB filtering) for massive-body pairs and a two-tier Opik [q, Q]
              Verlet-skin separation + radial sweep for planet-planetesimal and planet-test-particle pairs.
              Produces results bit-for-bit identical to "TRIANGULAR" with zero false negatives.

        coarray : bool, default False
            If true, will employ Coarrays on test particle structures to run in single program/multiple data parallel mode.
            In order to use this capability, Swiftest must be compiled for Coarray support. Compatible with RMVS, WHM, Helio,
            and SyMBA (when ``plpl_encounter_check=False``, which ``coarray=True`` sets automatically).
        tides : bool, optional
            Enable tidal dissipation with any integrator. Tides require ``rotation=True`` and
            ``close_encounter_check=True`` when using a dissipating body.
        tide_model : {"CONSTANT_TIME_LAG", "CONSTANT_Q"}, optional
            Select the constant-time-lag model (default) or the orbit-averaged
            constant-Q model. Use set_tidal_pairs to select a bound binary anywhere in the system.
            Supply per-body ``tidal_time_lag`` or ``Q``, respectively, along with ``k2``.
        yarkovsky : bool, optional
            Enable thermal recoil on rotating massive bodies and on test particles that have a radius and density
            (default False). The light comes from every body with a luminosity, at least one of which is required.
        yarkovsky_model : {"VOKROUHLICKY", "VERAS"}, optional
            Select the linear finite-sphere model (default) or the original Veras rotation model.
            This option alone does not enable the force. Only VERAS requires rot_k.
        yarkovsky_rho_cp : float, optional
            Deprecated: give each body a ``heat_capacity`` instead. The volumetric heat capacity in J/(m³ K) of the
            bodies without one, for VOKROUHLICKY. Defaults to 1.02e6.
        yarkovsky_nlayer : int, optional
            The number of radial layers of the thermal state each body carries for VOKROUHLICKY (default 32, at least
            2). The layers start a fraction of the diurnal skin depth thick at the surface and thicken toward the
            centre; 32 resolve the phase of the seasonal temperature wave to about 0.3%, 64 to about 0.1%. The cost of
            the Yarkovsky force grows in proportion. A restart must keep the number its run started with.
        mesh_radiation : bool, optional
            Automatically resolve illumination and recoil on rotating triangle meshes with a light source (default True).
            Explicit YORP or BYORP prescriptions select the averaged models instead.
        mesh_self_interaction : {"NONE", "SHADOW", "RECAPTURE", "HEATING"}, optional
            What the facets of one mesh do to each other's light, each choice adding to the one before: nothing, block
            the sunlight, take back the momentum of the scattered and thermal light that they catch, or also absorb,
            scatter and re-emit it (the default). The first three are for comparison: they leave out energy or momentum
            that a concave body does exchange.
        mesh_view_rays : int, optional
            Rays traced from each facet, once at the start of a run, to find which other facets it sees (default 256).
        mesh_mutual_heating : bool, optional
            Also light each mesh with what every other mesh scatters and radiates toward it, taken as a distant source
            (default False).
        radiation : bool, optional
            The master switch of the effects of radiation: `poynting_robertson`, `yarkovsky`, `yorp`, tabulated BYORP and
            `mesh_radiation`. False turns all of them off, whatever their own switches say. Unset, radiation is on if any
            of them is. True does not switch on an effect: a run in which none applies raises ``ValueError``.
        poynting_robertson : bool, optional
            Apply radiation pressure and Poynting-Robertson drag from every body with a luminosity, dimmed by the shadows
            of the bodies in the way. It acts on the massive bodies and on test particles that have a radius and density.
            At least one body must have a luminosity.
        radiation_shadow_min_radius : float, optional
            Smallest radius (in DU) of a massive body that casts a shadow for the radiation forces. The default, 0, lets
            every massive body with a radius cast one; a larger value keeps the shadow search short in runs with many
            small massive bodies. The central body always casts one.
        tp_damping_tau_e : float, optional
            E-folding time (in TU) of the random part of the test particles' eccentricities, an approximation of
            collisional damping in a ring: each test particle's eccentricity vector relaxes toward the mean of its
            annulus, so a shared (forced) eccentricity is kept. 0, the default, turns it off.
        tp_damping_tau_i : float, optional
            E-folding time (in TU) of the test particles' inclination to the mean plane of their annulus under the drag
            ``-2 (v . n) n / tau_i``, where ``n`` is the plane's normal: the direction of the summed angular momenta of
            the annulus's test particles. 0, the default, turns it off.
        tp_damping_nbin : int, optional
            Number of annuli, of equal width in distance from the central body between `tp_damping_rmin` and
            `tp_damping_rmax`, each with its own mean plane. The default is 1. More than 1 needs `tp_damping_rmax`.
        tp_damping_rmin : float, optional
            Inner edge (in DU) of the innermost annulus. Test particles closer to the central body are not damped. The
            default is 0.
        tp_damping_rmax : float, optional
            Outer edge (in DU) of the outermost annulus. Test particles at or beyond it are not damped. The default, 0,
            sets no outer edge, with a single annulus.
        tp_damping_plane_steps : int, optional
            Steps between updates of the annuli's mean planes and eccentricity vectors, which are also updated after
            every output frame. The default is 100.
        yorp : bool, optional
            Enable tabulated secular YORP torques for the bodies listed in yorp_file.
        yorp_file : str or PathLike, optional
            Path to the YORP tables. Relative paths are interpreted from the simulation directory.
        simdir : PathLike, optional
            Directory where simulation data will be stored, including the parameter file, initial conditions file, output file,
            dump files, and log files.
        seed : ArrayLike of int, optional
            Seed for the random number generator. If not set, then a random seed is generated.
            Parameter input file equivalent is `SEED`
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        feature_dict : dict
            A dictionary containing the requested features.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if "spin_precession" in kwargs:
            _warn.warn("Use rotation to control gravitational spin precession. spin_precession is ignored.", FutureWarning)

        update_list = []
        if close_encounter_check is not None:
            self.param["CHK_CLOSE"] = close_encounter_check
            update_list.append("close_encounter_check")

        if self.codename == "Swiftest":
            if coarray is not None:
                self.param["COARRAY"] = coarray
                update_list.append("coarray")

            if plpl_encounter_check is not None:
                self.param["CHK_PLPL"] = plpl_encounter_check
                update_list.append("plpl_encounter_check")

            if (
                self._acts_as_symba
                and self.param.get("COARRAY", False)
                and (getattr(self, "_integrator_explicit", True) or not getattr(self, "_reading_param_file", False))
            ):
                if plpl_encounter_check is True:
                    raise ValueError("SyMBA with coarray=True requires plpl_encounter_check=False")
                self.param["CHK_PLPL"] = False
                if "plpl_encounter_check" not in update_list:
                    update_list.append("plpl_encounter_check")

            if self._uses_ringmoons and self.param.get("CHK_PLPL", True) is False:
                raise ValueError("The Ringmoons extension requires plpl_encounter_check=True")

        if rhill_present is not None:
            self.param["RHILL_PRESENT"] = rhill_present
            update_list.append("rhill_present")

        if extra_force is not None:
            self.param["EXTRA_FORCE"] = extra_force
            update_list.append("extra_force")

        if big_discard is not None:
            if self.codename != "Swifter":
                self.param["BIG_DISCARD"] = False
            else:
                self.param["BIG_DISCARD"] = big_discard
                update_list.append("big_discard")

        if simdir is not None:
            self.simdir = simdir

        if self.codename == "Swiftest":
            if general_relativity is not None:
                self.param["GR"] = general_relativity
                update_list.append("general_relativity")

            if collision_model is not None:
                collision_model = self._choice("collision_model", collision_model, _COLLISION_MODELS)
                if collision_model != "MERGE" and not self._resolves_collisions:
                    if not getattr(self, "_reading_param_file", False):
                        _warn.warn(
                            f"The {self.integrator} integrator merges every collision; only SyMBA, its variants, and IAS15 can "
                            f"use collision_model={collision_model}. Using MERGE."
                        )
                    collision_model = "MERGE"
                self.param["COLLISION_MODEL"] = collision_model
                update_list.append("collision_model")

            if collision_geometry is not None:
                self.param["COLLISION_GEOMETRY"] = self._choice("collision_geometry", collision_geometry, _COLLISION_GEOMETRIES)
                update_list.append("collision_geometry")

            if shape_gravity_inner is not None or shape_gravity_outer is not None:
                inner = float(
                    shape_gravity_inner if shape_gravity_inner is not None else self.param.get("SHAPE_GRAVITY_INNER", 1.5)
                )
                outer = float(
                    shape_gravity_outer if shape_gravity_outer is not None else self.param.get("SHAPE_GRAVITY_OUTER", 2.0)
                )
                if not (inner > 1.0 and outer > inner):
                    raise ValueError(
                        f"shape_gravity_inner must be above 1 and shape_gravity_outer above it, not {inner} and {outer}"
                    )
                if shape_gravity_inner is not None:
                    self.param["SHAPE_GRAVITY_INNER"] = inner
                    update_list.append("shape_gravity_inner")
                if shape_gravity_outer is not None:
                    self.param["SHAPE_GRAVITY_OUTER"] = outer
                    update_list.append("shape_gravity_outer")

            if fragment_min_gmass is not None and fragment_min_mass is not None:
                raise ValueError("Give either fragment_min_mass or fragment_min_gmass, not both")
            if fragment_min_mass is not None:
                fragment_min_gmass = float(fragment_min_mass) * self.GU
            if fragment_min_gmass is not None:
                fragment_min_gmass = float(fragment_min_gmass)
                if not np.isfinite(fragment_min_gmass):
                    raise ValueError("The minimum fragment mass must be finite")
                if fragment_min_gmass < 0.0:
                    fragment_min_gmass = -1.0  # Fraggle uses GMTINY
                self.param["MIN_GMFRAG"] = fragment_min_gmass
                update_list.append("fragment_min_gmass")

            if fragment_reduction is not None:
                self.param["NFRAG_REDUCTION"] = fragment_reduction
                update_list.append("fragment_reduction")

            if coefficient_of_restitution is not None:
                coefficient_of_restitution = float(coefficient_of_restitution)
                if not 0.0 <= coefficient_of_restitution <= 1.0:
                    raise ValueError("coefficient_of_restitution must be between 0 and 1")
                self.param["COEFFICIENT_OF_RESTITUTION"] = coefficient_of_restitution
                update_list.append("coefficient_of_restitution")

            if bounce_mass_ratio is not None:
                bounce_mass_ratio = float(bounce_mass_ratio)
                if not 0.0 <= bounce_mass_ratio <= 1.0:
                    raise ValueError("bounce_mass_ratio must be between 0 and 1")
                self.param["BOUNCE_MASS_RATIO"] = bounce_mass_ratio
                update_list.append("bounce_mass_ratio")

            if fragment_reference_mass is not None and fragment_reference_gmass is not None:
                raise ValueError("Only set one of fragment_reference_mass or fragment_reference_gmass")
            if fragment_reference_mass is not None:
                fragment_reference_gmass = float(fragment_reference_mass) * self.GU
            if fragment_reference_gmass is not None:
                fragment_reference_gmass = float(fragment_reference_gmass)
                if fragment_reference_gmass < 0.0:
                    raise ValueError("fragment_reference_mass must not be negative")
                self.param["NFRAG_REF_GMASS"] = fragment_reference_gmass
                update_list.append("fragment_reference_gmass")

            if fragment_max is not None:
                if int(fragment_max) != fragment_max or fragment_max < 1:
                    raise ValueError("fragment_max must be a positive integer")
                self.param["NFRAG_MAX"] = int(fragment_max)
                update_list.append("fragment_max")

            if yorp_file is not None:
                path = os.fsdecode(yorp_file)
                if any(char.isspace() or char == "!" for char in path):
                    raise ValueError("yorp_file must be a path without whitespace or '!'")
                self.param["YORP_FILE"] = path
                update_list.append("yorp_file")

            if yorp is not None:
                self.param["YORP"] = yorp
                update_list.append("yorp")

            if yarkovsky_model is not None:
                self.param["YARKOVSKY_MODEL"] = self._choice("yarkovsky_model", yarkovsky_model, ("VOKROUHLICKY", "VERAS"))
                update_list.append("yarkovsky_model")

            if yarkovsky_rho_cp is not None:
                if not getattr(self, "_reading_param_file", False):
                    _warn.warn(
                        "yarkovsky_rho_cp is deprecated: give each body its own heat_capacity (add_body or "
                        "modify_body), which with the body's density sets its volumetric heat capacity",
                        FutureWarning,
                    )
                rho_cp = float(yarkovsky_rho_cp)
                if not np.isfinite(rho_cp) or rho_cp <= 0:
                    raise ValueError("yarkovsky_rho_cp must be finite and positive")
                self.param["YARKOVSKY_RHO_CP"] = rho_cp
                update_list.append("yarkovsky_rho_cp")

            if yarkovsky_nlayer is not None:
                if int(yarkovsky_nlayer) != yarkovsky_nlayer or yarkovsky_nlayer < 2:
                    raise ValueError("yarkovsky_nlayer must be a whole number of at least 2")
                self.param["YARKOVSKY_NLAYER"] = int(yarkovsky_nlayer)
                update_list.append("yarkovsky_nlayer")

            if yarkovsky is not None:
                self.param["YARKOVSKY"] = yarkovsky
                update_list.append("yarkovsky")

            if mesh_radiation is not None:
                self.param["FACET_RADIATION"] = bool(mesh_radiation)
                update_list.append("mesh_radiation")

            if mesh_self_interaction is not None:
                self.param["FACET_SELF_INTERACTION"] = self._choice(
                    "mesh_self_interaction", mesh_self_interaction, _FACET_SELF_INTERACTIONS
                )
                update_list.append("mesh_self_interaction")

            if mesh_view_rays is not None:
                if int(mesh_view_rays) != mesh_view_rays or mesh_view_rays < 1:
                    raise ValueError("mesh_view_rays must be a whole number of at least 1")
                self.param["FACET_VIEW_RAYS"] = int(mesh_view_rays)
                update_list.append("mesh_view_rays")

            if mesh_mutual_heating is not None:
                self.param["FACET_MUTUAL_HEATING"] = bool(mesh_mutual_heating)
                update_list.append("mesh_mutual_heating")

            if radiation is not None:
                self.param["RADIATION_ENABLED"] = bool(radiation)
                update_list.append("radiation")
            elif self.param.get("RADIATION_ENABLED") is False and any((poynting_robertson, yarkovsky, yorp, mesh_radiation)):
                _warn.warn("radiation=False keeps every effect of radiation off: set radiation=True to use this one")

            if poynting_robertson is not None:
                self.param["RADIATION"] = bool(poynting_robertson)
                update_list.append("poynting_robertson")

            if radiation_shadow_min_radius is not None:
                rmin_shadow = float(radiation_shadow_min_radius)
                if not np.isfinite(rmin_shadow) or rmin_shadow < 0:
                    raise ValueError("radiation_shadow_min_radius must be finite and not negative")
                self.param["RADIATION_SHADOW_MIN_RADIUS"] = rmin_shadow
                update_list.append("radiation_shadow_min_radius")

            for arg, key, value in (
                ("tp_damping_tau_e", "TP_DAMPING_TAU_E", tp_damping_tau_e),
                ("tp_damping_tau_i", "TP_DAMPING_TAU_I", tp_damping_tau_i),
                ("tp_damping_rmin", "TP_DAMPING_RMIN", tp_damping_rmin),
                ("tp_damping_rmax", "TP_DAMPING_RMAX", tp_damping_rmax),
            ):
                if value is not None:
                    value = float(value)
                    if not np.isfinite(value) or value < 0:
                        raise ValueError(f"{arg} must be finite and not negative")
                    self.param[key] = value
                    update_list.append(arg)
            for arg, key, value in (
                ("tp_damping_nbin", "TP_DAMPING_NBIN", tp_damping_nbin),
                ("tp_damping_plane_steps", "TP_DAMPING_PLANE_STEPS", tp_damping_plane_steps),
            ):
                if value is not None:
                    if int(value) != value or value < 1:
                        raise ValueError(f"{arg} must be a whole number of at least 1")
                    self.param[key] = int(value)
                    update_list.append(arg)
            damp_rmin = self.param.get("TP_DAMPING_RMIN", 0.0)
            damp_rmax = self.param.get("TP_DAMPING_RMAX", 0.0)
            if damp_rmax > 0 and damp_rmax <= damp_rmin:
                raise ValueError("tp_damping_rmax must be larger than tp_damping_rmin")
            if self.param.get("TP_DAMPING_NBIN", 1) > 1 and damp_rmax == 0:
                raise ValueError("tp_damping_nbin above 1 needs tp_damping_rmax")

            if rotation is not None:
                if self._symba_plpl_active:
                    if not rotation and not getattr(self, "_reading_param_file", False):
                        _warn.warn("SyMBA always tracks rotation: rotation=False is ignored")
                    self.param["ROTATION"] = True
                elif self.integrator == "ias15" and self.param.get("CHK_CLOSE", False):
                    if not rotation and not getattr(self, "_reading_param_file", False):
                        _warn.warn(
                            "IAS15 tracks rotation when it checks for collisions (close_encounter_check=True): "
                            "rotation=False is ignored"
                        )
                    self.param["ROTATION"] = True
                else:
                    self.param["ROTATION"] = rotation
                update_list.append("rotation")

            if compute_conservation_values is not None:
                if self._symba_plpl_active:
                    if not compute_conservation_values and not getattr(self, "_reading_param_file", False):
                        _warn.warn(
                            "Energy, angular momentum, and mass conservation values are computed by default for SyMBA. This option is ignored"
                        )
                    self.param["ENERGY"] = True
                else:
                    self.param["ENERGY"] = compute_conservation_values
                update_list.append("compute_conservation_values")

            if interaction_loops is not None:
                self.param["INTERACTION_LOOPS"] = self._choice("interaction_loops", interaction_loops, ["TRIANGULAR", "FLAT"])
                update_list.append("interaction_loops")

            if encounter_check_loops is not None:
                self.param["ENCOUNTER_CHECK"] = self._choice(
                    "encounter_check_loops", encounter_check_loops, ["SORTSWEEP", "TRIANGULAR"]
                )
                update_list.append("encounter_check_loops")

            if encounter_save is not None:
                self.param["ENCOUNTER_SAVE"] = self._choice(
                    "encounter_save", encounter_save, ["NONE", "TRAJECTORY", "CLOSEST", "BOTH"]
                )
                update_list.append("encounter_save")

            if tide_model is not None:
                self.param["TIDE_MODEL"] = self._choice("tide_model", tide_model, ("CONSTANT_TIME_LAG", "CONSTANT_Q"))
                update_list.append("tide_model")

            if tides is not None:
                self.param["TIDES"] = tides
                update_list.append("tides")

            if seed is not None and self.codename == "Swiftest":
                if isinstance(seed, (int, np.integer)):
                    seed = [seed]
                seed = np.array(seed, dtype=np.int64)
                self.param["SEED"] = seed
                update_list.append("seed")

        feature_dict = self.get_feature(update_list, verbose=verbose)
        return feature_dict

    def get_feature(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current value of the feature boolean values.

        If the verbose option is set in the Simulation object, then it will also print the values.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the names of the features to extract. Default is all of:
            ["close_encounter_check", "general_relativity", "collision_model", "rotation", "compute_conservation_values"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        feature_dict : dict
           A dictionary containing the requested features.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        valid_arg = [
            "close_encounter_check",
            "plpl_encounter_check",
            "collision_model",
            "collision_geometry",
            "shape_gravity_inner",
            "shape_gravity_outer",
            "encounter_save",
            "fragment_min_gmass",
            "fragment_reduction",
            "coefficient_of_restitution",
            "bounce_mass_ratio",
            "fragment_reference_gmass",
            "fragment_max",
            "rotation",
            "general_relativity",
            "compute_conservation_values",
            "rhill_present",
            "extra_force",
            "big_discard",
            "interaction_loops",
            "encounter_check_loops",
            "coarray",
            "seed",
            "tides",
            "tide_model",
            "yorp",
            "yorp_file",
            "yarkovsky",
            "yarkovsky_model",
            "yarkovsky_rho_cp",
            "yarkovsky_nlayer",
            "mesh_radiation",
            "mesh_self_interaction",
            "mesh_view_rays",
            "mesh_mutual_heating",
            "radiation",
            "poynting_robertson",
            "radiation_shadow_min_radius",
            "tp_damping_tau_e",
            "tp_damping_tau_i",
            "tp_damping_nbin",
            "tp_damping_rmin",
            "tp_damping_rmax",
            "tp_damping_plane_steps",
        ]

        valid_var = self._create_valid_var(valid_arg)

        valid_arg, feature_dict = self._get_valid_arg_list(arg_list, valid_var)

        if verbose:
            for arg in valid_arg:
                key = valid_var[arg]
                if key in feature_dict:
                    if arg == "fragment_min_gmass":
                        print(f"{arg:<{self._getter_column_width}} {feature_dict[key]} {self.DU_name}^3 / {self.TU_name}^2 ")
                        print(
                            f"{'fragment_min_mass':<{self._getter_column_width}} {feature_dict[key] / self.GU} {self.MU_name}"
                        )
                    else:
                        print(f"{arg:<{self._getter_column_width}} {feature_dict[key]}")
                else:
                    print(f"{arg:<{self._getter_column_width}} NOT SET")

        return feature_dict

    def _set_init_cond_files(
        self,
        init_cond_file_type: Literal["ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "ASCII"] | None = None,
        init_cond_file_name: str | os.PathLike | dict[str, str] | dict[str, os.PathLike] | None = None,
        init_cond_format: Literal["EL", "XV"] | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Sets the initial condition file parameters in the parameters dictionary.

        Parameters
        ----------
        init_cond_file_type : {"ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "ASCII"}, optional
            The file type containing initial conditions for the simulation

            * ARROW, ARROW_DOUBLE: A single initial conditions dataset directory in Arrow format, in double precision
            * ARROW_FLOAT: The same in single precision
            * ASCII : Three initial conditions files in ASCII format. The individual files define the central body,
              massive body, and test particle initial conditions. Swift and Swifter read only this type.

        init_cond_file_name : str, path-like, or dict, optional
            Name of the input initial condition file or files, relative to the simulation directory. For the Arrow
            types this is a single name. If `init_cond_file_type="ASCII"` then this must be a dictionary where::

                init_cond_file_name = {
                    "CB" : *path to central body initial conditions file* (Swiftest only),
                    "PL" : *path to massive body initial conditions file*,
                    "TP" : *path to test particle initial conditions file*
                    }

            If no file name is provided, names already set are kept, and otherwise these defaults are used:

            * Arrow types: `init_cond_file_name = "init_cond.swiftest"`
            * ASCII: `init_cond_file_name = {"CB" : "cb.in", "PL" : "pl.in", "TP" : "tp.in"}`

        init_cond_format : {"EL", "XV"}
            Indicates whether the input initial conditions are given as orbital elements or cartesian position and
            velocity vectors.
            If `codename` is "Swift" or "Swifter", EL initial conditions are converted to XV.
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        init_cond_file_dict : dict
           A dictionary containing the requested parameters

        Raises
        ------
        ValueError
            For a type or format outside the choices above, a non-ASCII type for Swift or Swifter, or file names that do
            not match the type.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        update_list = []
        if init_cond_file_name is not None:
            update_list.append("init_cond_file_name")
        if init_cond_file_type is not None:
            update_list.append("init_cond_file_type")
        if init_cond_format is not None:
            update_list.append("init_cond_format")

        if len(update_list) == 0:
            return {}

        reading = getattr(self, "_reading_param_file", False)
        swiftest_code = self.codename.title() == "Swiftest"
        init_cond_keys = ["CB", "PL", "TP"] if swiftest_code else ["PL", "TP"]

        if init_cond_format is not None:
            init_cond_format = self._choice("init_cond_format", init_cond_format, ("EL", "XV"))
        else:
            init_cond_format = self.param.get("IN_FORM", "XV")

        explicit_type = init_cond_file_type is not None
        if explicit_type:
            file_type = str(init_cond_file_type).strip().upper()
            if file_type in {"NETCDF_DOUBLE", "NETCDF_FLOAT"}:
                if not reading:
                    raise ValueError(
                        f"init_cond_file_type='{init_cond_file_type}' has been retired in Swiftest. "
                        "Use 'ARROW', 'ARROW_DOUBLE', 'ARROW_FLOAT', or 'ASCII' (or run `swiftest-migrate` to convert "
                        "legacy .nc runs)."
                    )
            else:
                file_type = self._choice("init_cond_file_type", file_type, ("ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "ASCII"))
        else:
            file_type = self.param.get("IN_TYPE", "ARROW" if swiftest_code else "ASCII")

        if not swiftest_code:
            if file_type != "ASCII":
                if explicit_type and not reading:
                    raise ValueError(f"{self.codename} reads only ASCII initial conditions, not {file_type}")
                file_type = "ASCII"
            if init_cond_format != "XV":
                _warn.warn(f"{self.codename} reads only XV initial conditions: EL elements are converted to XV")
                init_cond_format = "XV"

        if file_type == "ASCII":
            if init_cond_file_name is None:
                names = {key: self.param.get(f"{key}_IN") or f"{key.lower()}.in" for key in init_cond_keys}
            elif not isinstance(init_cond_file_name, Mapping) or not all(key in init_cond_file_name for key in init_cond_keys):
                keys = ", ".join(f'"{key}"' for key in init_cond_keys)
                raise ValueError(f"For ASCII initial conditions, init_cond_file_name must be a dictionary with the keys {keys}")
            else:
                names = {
                    key: _fsutil.validate_relative_name(init_cond_file_name[key], f"init_cond_file_name[{key!r}]")
                    for key in init_cond_keys
                }
        else:
            if init_cond_file_name is None:
                names = {"NC": self.param.get("NC_IN") or "init_cond.swiftest"}
            elif isinstance(init_cond_file_name, Mapping):
                raise ValueError("init_cond_file_name must be a single name for Arrow initial conditions, not a dictionary")
            else:
                names = {"NC": _fsutil.validate_relative_name(init_cond_file_name, "init_cond_file_name")}

        # Everything is valid: store it
        self.param["IN_FORM"] = init_cond_format
        self.param["IN_TYPE"] = file_type
        for key, name in names.items():
            self.param[f"{key}_IN"] = name

        init_cond_file_dict = self.get_init_cond_files(update_list, verbose=verbose)

        return init_cond_file_dict

    def get_init_cond_files(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current initial condition file parameters.

        If the verbose option is set in the Simulation object, then it will also print the values.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the names of the simulation time parameters to extract.
            Default is all of:
            ["init_cond_file_type", "init_cond_file_name", "init_cond_format"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        init_cond_file_dict : dict
           A dictionary containing the requested parameters
        """
        verbose = kwargs.pop("verbose", self.verbose)

        valid_arg = [
            "init_cond_file_type",
            "init_cond_format",
            "init_cond_file_name",
            "init_cond_file_name['CB']",
            "init_cond_file_name['PL']",
            "init_cond_file_name['TP']",
        ]
        valid_var = self._create_valid_var(valid_arg)

        three_file_args = [
            "init_cond_file_name['CB']",
            "init_cond_file_name['PL']",
            "init_cond_file_name['TP']",
        ]

        if self.codename == "Swifter":
            three_file_args.remove("init_cond_file_name['CB']")
            valid_var.pop("init_cond_file_name['CB']", None)

        # We have to figure out which initial conditions file model we are using (1 vs. 3 files)
        if arg_list is None:
            valid_arg = list(valid_var.keys())
        elif isinstance(arg_list, str):
            valid_arg = [arg_list]
        else:
            valid_arg = list(arg_list)

        # Figure out which input file model we need to use
        if "init_cond_file_name" in valid_arg:
            if self.param["IN_TYPE"] == "ASCII":
                valid_arg.remove("init_cond_file_name")
                for key in three_file_args:
                    if key not in valid_arg:
                        valid_arg.append(key)
            else:
                for key in three_file_args:
                    if key in valid_arg:
                        valid_arg.remove(key)

        valid_arg, init_cond_file_dict = self._get_valid_arg_list(valid_arg, valid_var)

        if verbose:
            for arg in valid_arg:
                key = valid_var[arg]
                print(f"{arg:<{self._getter_column_width}} {init_cond_file_dict[key]}")

        return init_cond_file_dict

    def _set_output_files(
        self,
        output_file_type: Literal["ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "REAL4", "REAL8", "XDR4", "XDR8"] | None = None,
        output_file_name: os.PathLike | str | None = None,
        output_format: Literal["XV", "XVEL", "EL"] | None = None,
        restart: bool | None = None,
        simdir: os.PathLike | str | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Sets the output file parameters in the parameter dictionary.

        Parameters
        ----------
        output_file_type : {"ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "REAL4", "REAL8", "XDR4", "XDR8"}, optional
            The file type for the outputs of the simulation. Compatible file types depend on the `codename` argument.

            * Swiftest: "ARROW" (same as "ARROW_DOUBLE") or "ARROW_FLOAT".
            * Swifter: "REAL4", "REAL8", "XDR4" or "XDR8".
            * Swift: "REAL4".

        output_file_name : str or path-like, optional
            Name of the output file, relative to the simulation directory. If not supplied, a name already set is kept;
            otherwise the default is "data.swiftest" for the Arrow types and "bin.dat" for the others.
        output_format : {"XV", "XVEL", "EL"}, optional
            Specifies the format for the data saved to the output file. If "XV" then cartesian position and velocity
            vectors for all bodies are stored. If "XVEL" then the orbital elements are also stored, and if "EL" only the
            orbital elements. Swift and Swifter write only "XV".
        restart : bool, optional
            Indicates whether this is a restart of an old run or a new run.
        simdir : PathLike, optional
            Deprecated: set the simulation directory with ``Simulation(simdir=...)`` or ``sim.simdir``.
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        output_file_dict : dict
           A dictionary containing the requested parameters

        Raises
        ------
        ValueError
            For a type or format the code does not write.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if simdir is not None:
            _warn.warn(
                "set_output_files(simdir=...) is deprecated; use Simulation(simdir=...) or set sim.simdir",
                DeprecationWarning,
            )
            self.simdir = simdir

        update_list = []
        if output_file_type is not None:
            update_list.append("output_file_type")
        if output_file_name is not None:
            update_list.append("output_file_name")
        if output_format is not None:
            update_list.append("output_format")
        if restart is not None:
            update_list.append("restart")
        if len(update_list) == 0:
            return {}

        reading = getattr(self, "_reading_param_file", False)
        compatible = {
            "Swiftest": ("ARROW", "ARROW_DOUBLE", "ARROW_FLOAT"),
            "Swifter": ("REAL4", "REAL8", "XDR4", "XDR8"),
            "Swift": ("REAL4",),
        }[self.codename]
        default_type = {"Swiftest": "ARROW", "Swifter": "REAL8", "Swift": "REAL4"}[self.codename]

        old_type = self.param.get("OUT_TYPE")
        if output_file_type is not None:
            file_type = str(output_file_type).strip().upper()
            if self.codename == "Swiftest" and file_type in {"NETCDF_DOUBLE", "NETCDF_FLOAT"}:
                if not reading:
                    raise ValueError(
                        f"output_file_type='{output_file_type}' has been retired in Swiftest. "
                        "Use 'ARROW', 'ARROW_DOUBLE', or 'ARROW_FLOAT' (or run `swiftest-migrate` to convert legacy .nc runs)."
                    )
            elif file_type not in compatible:
                raise ValueError(f"{self.codename} writes output_file_type {', '.join(compatible)}, not {output_file_type!r}")
        else:
            file_type = old_type if old_type in compatible else default_type

        def default_name(kind: str | None) -> str:
            return "data.swiftest" if kind is not None and is_arrow_type(kind) else "bin.dat"

        if output_file_name is not None:
            out_name = _fsutil.validate_relative_name(output_file_name, "output_file_name")
        else:
            out_name = self.param.get("BIN_OUT")
            if out_name is None or (out_name == default_name(old_type) and default_name(old_type) != default_name(file_type)):
                # Unset, or still the old type's default name: use the new type's default. Keep a name of the user's.
                out_name = default_name(file_type)

        out_format = None
        if output_format is not None:
            formats = ("XV", "XVEL", "EL") if self.codename == "Swiftest" else ("XV",)
            out_format = str(output_format).strip().upper()
            if out_format not in formats:
                if reading and self.codename != "Swiftest":
                    out_format = "XV"
                else:
                    raise ValueError(f"{self.codename} writes output_format {', '.join(formats)}, not {output_format!r}")

        # Everything is valid: store it
        if restart is not None:
            self.restart = restart
        self.param["OUT_TYPE"] = file_type
        self.param["BIN_OUT"] = out_name
        if out_format is not None:
            self.param["OUT_FORM"] = out_format
        self.param["OUT_STAT"] = "APPEND" if self.restart else "REPLACE"

        output_file_dict = self.get_output_files(update_list, verbose=verbose)

        return output_file_dict

    def get_output_files(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current output file parameters.

        If the verbose option is set in the Simulation object, then it will also print the values.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the names of the simulation time parameters to extract.
            Default is all of:
            ["output_file_type", "output_file_name", "output_format"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        output_file_dict : dict
           A dictionary containing the requested parameters

        """
        verbose = kwargs.pop("verbose", self.verbose)

        valid_arg = [
            "output_file_type",
            "output_file_name",
            "output_format",
            "restart",
        ]

        valid_var = self._create_valid_var(valid_arg)

        valid_arg, output_file_dict = self._get_valid_arg_list(arg_list, valid_var, extra=["simdir"])

        if verbose:
            for arg in valid_arg:
                key = valid_var[arg]
                print(f"{arg:<{self._getter_column_width}} {output_file_dict[key]}")

        return output_file_dict

    def _set_unit_system(
        self,
        MU: str | None = None,
        DU: str | None = None,
        TU: str | None = None,
        MU2KG: float | None = None,
        DU2M: float | None = None,
        TU2S: float | None = None,
        MU_name: str | None = None,
        DU_name: str | None = None,
        TU_name: str | None = None,
        recompute_unit_values: bool = True,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Set the simulation's mass, distance and time units.

        Each unit can be given by name (``MU``, ``DU``, ``TU``) or as its conversion factor to SI (``MU2KG``, ``DU2M``,
        ``TU2S``), but not both for the same unit. Names are parsed by :mod:`astropy.units`, so any astropy mass,
        distance or time unit works (``"Msun"``, ``"Mjup"``, ``"au"``, ``"km"``, ``"day"``, ``"Myr"``...), as do
        astropy units and Quantities (``u.km``, ``1000 * u.km``) and Swiftest's traditional spellings, which are
        case-insensitive (``"MSun"``, ``"MEarth"``, ``"AU"``, ``"REarth"``, ``"YR"``, ``"JD"``...). The default system is
        MSun-AU-y.

        The units are fixed once bodies have been added: changing them then raises, because the stored values would be
        read in the new units. Use :meth:`rescale_units` to convert a simulation to new units. The exception is a
        scale-free simulation (:attr:`is_scale_free`), such as an imported Swift or Swifter run: setting all three
        units attaches them, and its numbers, unchanged, are read in those units from then on.

        Parameters
        ----------
        MU : str, astropy unit or Quantity, optional
            The mass unit.
        DU : str, astropy unit or Quantity, optional
            The distance unit.
        TU : str, astropy unit or Quantity, optional
            The time unit.
        MU2KG : float, optional
            The mass unit in kilograms.
        DU2M : float, optional
            The distance unit in meters.
        TU2S : float, optional
            The time unit in seconds.
        MU_name : str, optional
            Display name of the mass unit. By default the unit's own name, or "MU" when only ``MU2KG`` is given.
        DU_name : str, optional
            Display name of the distance unit. By default the unit's own name, or "DU" when only ``DU2M`` is given.
        TU_name : str, optional
            Display name of the time unit. By default the unit's own name, or "TU" when only ``TU2S`` is given.
        recompute_unit_values : bool, default True
            Convert the unit-bearing parameters (``TSTART``, ``TSTOP``, ``DT``, ``CHK_RMIN``, ``GMTINY``...) to the new
            units. If False, their numbers are kept and read in the new units.
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        unit_dict : dict
           A dictionary containing the requested unit conversion parameters

        Raises
        ------
        ValueError
            If a unit is not recognized, a unit is given both by name and by factor, or the units would change after
            bodies have been added.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        resolved = self._resolve_unit_arguments(MU, DU, TU, MU2KG, DU2M, TU2S, MU_name, DU_name, TU_name)
        update_list = [unit for unit, (factor, _) in zip(("MU", "DU", "TU"), resolved.values(), strict=True) if factor is not None]
        old = {key: self.param.get(key) for key in _UNIT_FACTOR_KEYS}
        new = {key: (factor if factor is not None else old[key]) for key, (factor, _) in resolved.items()}
        changed = any(old[key] is not None and new[key] != old[key] for key in _UNIT_FACTOR_KEYS)
        attaching = changed and self.is_scale_free
        if attaching:
            # A scale-free simulation (such as an imported Swift or Swifter run) gets units: its numbers are read in
            # them, unchanged, and so are the parameters'
            if not all(factor is not None for factor, _ in resolved.values()):
                raise ValueError("A scale-free simulation needs all three units at once: give MU, DU and TU")
            recompute_unit_values = False
        elif changed and self._has_bodies():
            raise ValueError(
                "The unit system cannot be changed after bodies have been added: the stored values would be read in the "
                "new units. Set the units before adding bodies, or call rescale_units(...) to convert every stored "
                "value to new units."
            )

        self._apply_unit_system(resolved)
        if recompute_unit_values and changed:
            old_units = units.UnitSystem(**{key: (old[key] if old[key] is not None else new[key]) for key in _UNIT_FACTOR_KEYS})
            self._update_param_units(old_units, units.UnitSystem(**new))

        unit_dict = self.get_unit_system(update_list, verbose=verbose)

        return unit_dict

    @staticmethod
    def _resolve_unit_arguments(MU, DU, TU, MU2KG, DU2M, TU2S, MU_name, DU_name, TU_name) -> dict[str, tuple[Any, Any]]:
        """
        Turn the unit arguments into ``{factor_key: (factor or None, display name)}``.

        A display name of ``_KEEP`` means the name is left as it is. Raises ``ValueError`` for an unknown unit name, or
        when both a name and a factor are given for the same unit.
        """
        resolved = {}
        for kind, key, unit, factor, name, label in (
            ("mass", "MU2KG", MU, MU2KG, MU_name, "MU"),
            ("distance", "DU2M", DU, DU2M, DU_name, "DU"),
            ("time", "TU2S", TU, TU2S, TU_name, "TU"),
        ):
            if unit is not None and factor is not None:
                raise ValueError(f"Give either {label} or {key}, not both")
            if factor is not None:
                if not np.isfinite(factor) or factor <= 0:
                    raise ValueError(f"{key} must be a positive, finite number, not {factor!r}")
                resolved[key] = (factor, name)
            elif unit is not None:
                display, factor = units.parse_unit(kind, unit)
                resolved[key] = (factor, name if name is not None else display)
            else:
                resolved[key] = (None, name if name is not None else _KEEP)
        return resolved

    def _apply_unit_system(self, resolved: dict[str, tuple[Any, Any]]) -> None:
        """Store resolved unit factors and names (see :meth:`_resolve_unit_arguments`)."""
        for key, kind, name_attr in (
            ("MU2KG", "mass", "MU_name"),
            ("DU2M", "distance", "DU_name"),
            ("TU2S", "time", "TU_name"),
        ):
            factor, name = resolved[key]
            if factor is not None and name is None:
                current = getattr(self, f"_{key}", None)
                if current is not None and factor == current:
                    name = _KEEP  # the same unit passed again (set_parameter re-passes the factors): keep its name
                else:
                    name = units.name_for_factor(kind, factor)
            if factor is not None:
                self.param[key] = factor
                setattr(self, key, factor)  # the setter also stores the inverse, without rounding the factor
            if name is not _KEEP:
                setattr(self, name_attr, name)
        if units.is_scale_free(*(self.param.get(key) for key in _UNIT_FACTOR_KEYS)):
            for name_attr in ("MU_name", "DU_name", "TU_name"):
                if resolved[{"MU_name": "MU2KG", "DU_name": "DU2M", "TU_name": "TU2S"}[name_attr]][1] in (None, _KEEP):
                    setattr(self, name_attr, units.SCALE_FREE_NAME)
        # The names are saved with the run (MU_NAME, DU_NAME, TU_NAME), so that a name of the user's own, which no
        # factor implies, is read back; the placeholders MU, DU and TU of an unnamed unit are not saved
        for name_attr, key, placeholder in (
            ("MU_name", "MU_NAME", "MU"),
            ("DU_name", "DU_NAME", "DU"),
            ("TU_name", "TU_NAME", "TU"),
        ):
            name = getattr(self, name_attr, None)
            if name and name != placeholder:
                self.param[key] = name
            else:
                self.param.pop(key, None)
        DU_name = getattr(self, "DU_name", None)
        TU_name = getattr(self, "TU_name", None)
        self.VU_name = f"{DU_name or 'distance unit'}/{TU_name or 'time unit'}"
        if all(key in self.param for key in _UNIT_FACTOR_KEYS):
            self.GU = constants.GC * self.param["TU2S"] ** 2 * self.param["MU2KG"] / self.param["DU2M"] ** 3

    @property
    def is_scale_free(self) -> bool:
        """
        True for a simulation without physical units, as a Swift or Swifter run imported without ``units`` is: G = 1,
        and the units are ``"scaled"``. Physics that needs units refuses to run until :meth:`set_unit_system` attaches
        them.
        """
        return units.is_scale_free(*(self.param.get(key) for key in _UNIT_FACTOR_KEYS))

    def _has_bodies(self) -> bool:
        """True if any body has been added to (or read into) the simulation."""
        for attr in ("_init_cond", "_data"):
            ds = getattr(self, attr, None)
            if ds is not None and "name" in ds.dims and ds.sizes["name"] > 0:
                return True
        return False

    def _has_output(self) -> bool:
        """True if the simulation holds output from a run: an Arrow store, or a legacy NetCDF dataset read in."""
        return getattr(self, "_arrow_store", None) is not None or len(getattr(self, "_data", ())) > 0

    def rescale_units(
        self,
        MU: str | None = None,
        DU: str | None = None,
        TU: str | None = None,
        MU2KG: float | None = None,
        DU2M: float | None = None,
        TU2S: float | None = None,
        MU_name: str | None = None,
        DU_name: str | None = None,
        TU_name: str | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Convert the whole simulation, bodies and parameters, to a new unit system.

        Every stored quantity with units is multiplied by its conversion factor and the initial conditions are saved
        again. This rewrites the stored floating-point values, so it can lose precision in the last bits; to look at
        the data in other units without changing them, convert a copy instead. Units not given are kept.

        Parameters
        ----------
        MU, DU, TU : str, optional
            The new mass, distance and time units by name, as for :meth:`set_unit_system`.
        MU2KG, DU2M, TU2S : float, optional
            The new units as conversion factors to SI. Give either the name or the factor of a unit, not both.
        MU_name, DU_name, TU_name : str, optional
            Display names for the new units.
        **kwargs : Any
            ``verbose`` is accepted.

        Returns
        -------
        dict
            The new unit system, as from :meth:`get_unit_system`.

        Raises
        ------
        ValueError
            If the simulation already holds output from a run, or a body variable has no known units.
        NotImplementedError
            For a simulation with a Ringmoons ring.
        """
        verbose = kwargs.pop("verbose", self.verbose)
        if not all(self.param.get(key) is not None for key in _UNIT_FACTOR_KEYS):
            raise ValueError("The simulation has no unit system to rescale from; use set_unit_system")
        resolved = self._resolve_unit_arguments(MU, DU, TU, MU2KG, DU2M, TU2S, MU_name, DU_name, TU_name)
        old = units.UnitSystem(**{key: self.param[key] for key in _UNIT_FACTOR_KEYS})
        new = units.UnitSystem(
            **{key: (factor if factor is not None else self.param[key]) for key, (factor, _) in resolved.items()}
        )
        if self._uses_ringmoons and "ringbin" in getattr(self, "_ring", _held()).dims:
            raise NotImplementedError("rescale_units does not support simulations with a Ringmoons ring yet")
        if self._has_output():
            raise ValueError(
                "The simulation holds output from a run, which rescale_units would not rewrite. Rescale before running."
            )

        init_cond = units.convert_dataset(self.init_cond, old, new)
        if new != old:
            warnings.warn(
                "rescale_units rewrote every stored value with units; the last bits of precision may change.",
                stacklevel=2,
            )
        self.init_cond = init_cond
        self._apply_unit_system(resolved)
        self._update_param_units(old, new)
        if self._has_bodies():
            self._edited(verbose=False)
        return self.get_unit_system(verbose=verbose)

    def get_unit_system(self, arg_list: str | list[str] | None = None, **kwargs) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current simulation unit system.

        If the verbose option is set in the Simulation object, then it will also print the values.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the names of the simulation unit system
            Default is all of ["MU", "DU", "TU"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        unit_dict : dict
           A dictionary containing the requested unit conversion parameters

        """
        verbose = kwargs.pop("verbose", self.verbose)

        valid_var = {"MU": "MU2KG", "DU": "DU2M", "TU": "TU2S", "MU_name": "MU_NAME", "DU_name": "DU_NAME", "TU_name": "TU_NAME"}

        if getattr(self, "MU_name", None) is None:
            MU_name = "mass unit"
        else:
            MU_name = self.MU_name
        if getattr(self, "DU_name", None) is None:
            DU_name = "distance unit"
        else:
            DU_name = self.DU_name
        if getattr(self, "TU_name", None) is None:
            TU_name = "time unit"
        else:
            TU_name = self.TU_name

        units1 = {"MU": MU_name, "DU": DU_name, "TU": TU_name}
        units2 = {
            "MU": f"kg / {MU_name}",
            "DU": f"m / {DU_name}",
            "TU": f"s / {TU_name}",
        }

        if arg_list is None:
            arg_list = ["MU", "DU", "TU"]  # the factors; a unit's name is returned only when asked for
        valid_arg, unit_dict = self._get_valid_arg_list(arg_list, valid_var)

        if verbose:
            for arg in valid_arg:
                key = valid_var[arg]
                if arg not in units1:  # a unit's name
                    print(f"{arg:<{self._getter_column_width}} {unit_dict.get(key, 'NOT SET')}")
                    continue
                col_width = str(int(self._getter_column_width) - 4)
                print(f"{arg}: {units1[arg]:<{col_width}} {unit_dict[key]} {units2[arg]}")

        return unit_dict

    def _update_param_units(self, old: units.UnitSystem, new: units.UnitSystem) -> None:
        """
        Convert the parameters that carry units from the unit system ``old`` to ``new``.

        Each parameter's units come from :data:`swiftest.units.PARAM_UNITS`.
        """
        for key, expression in units.PARAM_UNITS.items():
            value = self.param.get(key)
            if value is None:
                continue
            factor = old.factor_to(expression, new)
            if key == "CHK_QMIN_RANGE":  # two values in one string; a negative one means "not set"
                values = [float(v) for v in str(value).split()]
                self.param[key] = " ".join(str(v * factor if v > 0.0 else v) for v in values)
            elif key in _NEGATIVE_MEANS_UNSET and value < 0.0:
                continue  # a check turned off, or a value derived from another (MIN_GMFRAG from GMTINY)
            else:
                self.param[key] = value * factor
        return

    def _set_distance_range(
        self,
        rmin: float | None = None,
        rmax: float | None = None,
        qmin_coord: Literal["HELIO", "BARY"] | None = None,
        qmin: float | None = None,
        qmin_range: Sequence[float] | None = None,
        eject: float | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Sets the minimum and maximum distances of the simulation.

        Parameters
        ----------
        rmin : float
            Minimum distance of the simulation (CHK_RMIN). CHK_QMIN and CHK_QMIN_RANGE[0] follow it unless they have
            been set to values of their own.
        rmax : float
            Maximum distance of the simulation (CHK_RMAX). CHK_EJECT and CHK_QMIN_RANGE[1] follow it unless they
            have been set to values of their own.
        qmin_coord : str, {"HELIO", "BARY"}
            coordinate frame to use for CHK_QMIN
        qmin : float, optional
            Bodies whose pericenter falls below this are discarded (CHK_QMIN).
        qmin_range : pair of float, optional
            The semimajor axes between which the pericenter check applies (CHK_QMIN_RANGE).
        eject : float, optional
            Unbound bodies farther than this are discarded (CHK_EJECT).
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            set_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        range_dict : dict
           A dictionary containing the requested parameters.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if all(v is None for v in (rmin, rmax, qmin_coord, qmin, qmin_range, eject)):
            return {}
        if qmin_range is not None:
            if isinstance(qmin_range, str):
                qmin_range = qmin_range.split()
            qmin_range = [float(v) for v in qmin_range]
            if len(qmin_range) != 2:
                raise ValueError(f"qmin_range must be two semimajor axes, not {qmin_range}")
        for label, value in (("qmin", qmin), ("eject", eject)):
            if value is not None and not np.isfinite(float(value)):
                raise ValueError(f"{label} must be finite, not {value}")

        if qmin_coord is not None:
            qmin_coord = self._choice("qmin_coord", qmin_coord, ("HELIO", "BARY"))
        new_rmin = float(rmin) if rmin is not None else float(self.param.get("CHK_RMIN", -1.0))
        new_rmax = float(rmax) if rmax is not None else float(self.param.get("CHK_RMAX", np.inf))
        if not np.isfinite(new_rmax) and rmax is not None:
            raise ValueError(f"rmax must be finite, not {rmax}")
        if new_rmin >= 0.0 and new_rmax >= 0.0 and new_rmin >= new_rmax:
            # A negative rmin means "the central body radius" to the solver, and a negative rmax no limit
            raise ValueError(f"rmin ({new_rmin}) must be less than rmax ({new_rmax})")

        update_list = []
        CHK_QMIN_RANGE = self.param.get("CHK_QMIN_RANGE")
        if CHK_QMIN_RANGE is None:
            CHK_QMIN_RANGE = [-1, -1]
        else:
            CHK_QMIN_RANGE = CHK_QMIN_RANGE.split()

        # CHK_QMIN and the lower CHK_QMIN_RANGE bound follow rmin, and CHK_EJECT and the upper bound follow rmax, but
        # only while they still track them (unset, or equal to the previous rmin/rmax). A parameter file that sets
        # them to their own values (e.g. one converted from Swift or Swifter) must keep those values when it is read.
        def _tracks(value: Any, previous: Any, unset_below_zero: bool = False) -> bool:
            if value is None:
                return True
            try:
                v = float(value)
            except (TypeError, ValueError):
                return True
            if unset_below_zero and v < 0.0:
                return True
            return previous is not None and np.isclose(v, float(previous), rtol=1e-12, atol=0.0)

        if rmin is not None:
            old_rmin = self.param.get("CHK_RMIN")
            if _tracks(self.param.get("CHK_QMIN"), old_rmin):
                self.param["CHK_QMIN"] = rmin
            if _tracks(CHK_QMIN_RANGE[0], old_rmin, unset_below_zero=True):
                CHK_QMIN_RANGE[0] = rmin
            self.param["CHK_RMIN"] = rmin
            update_list.append("rmin")
        if rmax is not None:
            old_rmax = self.param.get("CHK_RMAX")
            if _tracks(self.param.get("CHK_EJECT"), old_rmax):
                self.param["CHK_EJECT"] = rmax
            if _tracks(CHK_QMIN_RANGE[1], old_rmax, unset_below_zero=True):
                CHK_QMIN_RANGE[1] = rmax
            self.param["CHK_RMAX"] = rmax
            update_list.append("rmax")
        if qmin_coord is not None:
            self.param["CHK_QMIN_COORD"] = qmin_coord
            update_list.append("qmin_coord")
        # Given explicitly, these win over the values that follow rmin and rmax
        if qmin is not None:
            self.param["CHK_QMIN"] = float(qmin)
            update_list.append("qmin")
        if qmin_range is not None:
            CHK_QMIN_RANGE = qmin_range
            update_list.append("qmin_range")
        if eject is not None:
            self.param["CHK_EJECT"] = float(eject)
            update_list.append("eject")

        self.param["CHK_QMIN_RANGE"] = f"{CHK_QMIN_RANGE[0]} {CHK_QMIN_RANGE[1]}"

        range_dict = self.get_distance_range(update_list, verbose=verbose)

        return range_dict

    def get_distance_range(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> dict[str, Any]:
        """
        Returns a subset of the parameter dictionary containing the current values of the distance range parameters.

        If the verbose option is set in the Simulation object, then it will also print the values.

        Parameters
        ----------
        arg_list : str | List[str], optional
            A single string or list of strings containing the names of the features to extract. Default is all of ["rmin", "rmax"]
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        range_dict : dict
           A dictionary containing the requested parameters.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        valid_var = {
            "rmin": "CHK_RMIN",
            "rmax": "CHK_RMAX",
            "qmin_coord": "CHK_QMIN_COORD",
            "qmin": "CHK_QMIN",
            "qmin_range": "CHK_QMIN_RANGE",
            "eject": "CHK_EJECT",
        }

        if isinstance(arg_list, str):
            arg_list = [arg_list]
        if arg_list is not None:
            arg_list = list(arg_list)  # never extend the caller's list
            if "qminR" in arg_list:
                _warn.warn("The name qminR is deprecated; use qmin_range", DeprecationWarning)
                arg_list = ["qmin_range" if a == "qminR" else a for a in arg_list]
            if "rmin" in arg_list:
                arg_list.append("qmin")
            if "rmax" in arg_list:
                arg_list.append("eject")
            if "rmax" in arg_list or "rmin" in arg_list:
                arg_list.append("qmin_range")
            arg_list = list(dict.fromkeys(arg_list))

        valid_arg, range_dict = self._get_valid_arg_list(arg_list, valid_var)

        if verbose:
            for arg in valid_arg:
                key = valid_var[arg]
                if key not in range_dict:
                    continue
                unit = "" if arg == "qmin_coord" else f" {self.DU_name}"
                print(f"{arg:<{self._getter_column_width}} {range_dict[key]}{unit}")

        return range_dict

    def add_solar_system_body(
        self,
        name: str | list[str] | None = None,
        ephemeris_id: str | int | list[str | int] | None = None,
        date: Any = None,
        align_to_central_body_rotation: bool = False,
        *,
        include_moons: bool = True,
        gravity_model: Literal["j2j4", "shtools"] = "j2j4",
        horizons_physical_fallback: bool | None = None,
        source: Literal["horizons", "spice"] = "horizons",
        kernels: str | os.PathLike | Sequence[str | os.PathLike] | None = None,
        body_frame: str | Mapping[str, str] | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Add Solar System bodies, with their states and physical properties from Swiftest's catalogue, JPL Horizons, or
        SPICE kernels.

        At the default date (MBCL) the bodies in the catalogue need no network: their states are stored with it. Any other
        date, or a body outside the catalogue, gets its state from JPL Horizons, which needs ``swiftest[horizons]``.
        With ``source="spice"`` the states come instead from SPICE kernels, such as a particular JPL Development
        Ephemeris, which needs ``swiftest[spice]``. Physical properties come only from the catalogue; a body outside it
        is added as a test particle unless its mass is set afterwards.

        Parameters
        ----------
        name : str or sequence of str, optional
            Body names and labels for the initial conditions. Supply ``name``,
            ``ephemeris_id``, or both.
        ephemeris_id : str, int, or sequence of str or int, optional
            Horizons target identifiers. Supply one per name when passing both.
            With ``name`` omitted, Swiftest uses the resolved target's name.
            For a cataloged planet and its system barycenter, ``include_moons``
            selects the state and GM even when a numeric ID is supplied.
        date : str or astropy.time.Time, optional
            Epoch of the ephemerides: "MBCL", "TODAY", a date (YYYY-MM-DD, at 00:00 TDB), a date and time
            (YYYY-MM-DDTHH:MM:SS, in TDB), or an astropy ``Time`` in any time scale, such as
            ``Time("2025-01-01", scale="utc")``. Defaults to ``ephemeris_date``.
        align_to_central_body_rotation : bool, default False
            Align the Cartesian coordinates to the central body's spin pole when
            rotation is enabled.
        include_moons : bool, default True
            With ``True``, an orbiting body with a cataloged system uses the system
            barycenter and combined GM. If a secular satellite model is available,
            Swiftest initializes effective equatorial moments for use when
            ``rotation=True``. With ``False``, use the individual body-center
            state, GM, and physical figure. A body chosen as central during
            initialization uses its individual state, GM, and figure in either mode.
        gravity_model : {"j2j4", "shtools"}, default "j2j4"
            Store catalog zonals as J2 R² and J4 R⁴ or as equivalent normalized spherical harmonics.
        horizons_physical_fallback : bool, optional
            Retired and ignored, with a warning: physical properties come only from the catalogue.
        source : {"horizons", "spice"}, default "horizons"
            Where the states come from. "horizons" uses the catalogue at its epoch (MBCL) and JPL Horizons otherwise,
            in the current JPL Development Ephemeris that Horizons serves. "spice" reads them from ``kernels``, where a
            body is found by its catalogue NAIF ID, or else by its name or ``ephemeris_id`` as SPICE knows it.
        kernels : str, path-like, or sequence of them, optional
            The SPICE kernels for ``source="spice"``. Each is a local path, a URL, or the bare file name of one of
            NAIF's generic kernels (such as ``"de421.bsp"``), downloaded once into astropy's cache (see
            :func:`swiftest.spice.kernel_path`).
        body_frame : str or dict of str, optional
            With ``source="spice"``, the SPICE frame fixed to a body, from which its attitude and instantaneous spin
            are taken (librations included): one frame name when one body is added, or a mapping from body names to
            frames, such as ``{"Moon": "MOON_PA"}``. Bodies not in the mapping keep the catalogue's mean spin and no
            attitude. The kernels must include the frame's definition and orientation data.
        **kwargs : Any
            Additional keyword arguments to pass to the query method (i.e. astroquery.Horizons)

        Returns
        -------
        None
            Updates the simulation's initial conditions.

        Raises
        ------
        ValueError
            If neither name nor ephemeris_id is given, if date is not "MBCL",
            "TODAY" or YYYY-MM-DD, if a cataloged system overlaps an explicitly
            added primary or moon, or if body-center initialization requires an
            individual GM and ephemeris that the catalog does not provide.
            Bodies that are already present or not found are skipped with a
            warning. Also if ``kernels`` or ``body_frame`` are given without
            ``source="spice"``, or ``body_frame`` with
            ``align_to_central_body_rotation``.

        Notes
        -----
        The averaged torques represent the modern satellite configuration.
        For an explicit Earth–Moon model, add both bodies with
        ``include_moons=False``. See :ref:`averaged-satellite-torques`.
        """
        from .constants import CB_TYPE_NAME

        verbose = kwargs.pop("verbose", self.verbose)
        init_cond._retired_fallback(horizons_physical_fallback)

        if name is None and ephemeris_id is None:
            raise ValueError("add_solar_system_body needs a name or an ephemeris_id")
        if name is not None:
            name = _as_list(name)

        if ephemeris_id is not None:
            ephemeris_id = _as_list(ephemeris_id)
            if name is None:
                name = [None] * len(ephemeris_id)
            elif len(ephemeris_id) != len(name):
                raise ValueError(
                    f"The length of ephemeris_id ({len(ephemeris_id)}) does not match the length of name ({len(name)})"
                )
        else:
            ephemeris_id = [None] * len(name)

        if self.ephemeris_date is None:
            self.ephemeris_date = constants.MINTON_BCL

        date = self.ephemeris_date if date is None else _parse_ephemeris_date(date)

        if source != "spice" and (kernels is not None or body_frame is not None):
            raise ValueError("kernels and body_frame are for source='spice'")
        if body_frame is not None and align_to_central_body_rotation:
            raise ValueError("body_frame gives attitudes in ecliptic axes; it cannot be combined with align_to_central_body_rotation")
        if isinstance(body_frame, str):
            if len(name) != 1:
                raise ValueError("Give body_frame as a mapping from body names to SPICE frames when adding several bodies")
            body_frame = {str(name[0] if name[0] is not None else ephemeris_id[0]): body_frame}
        frames: Mapping[str, str] = body_frame or {}

        # Sun is the default central body
        cbname = _central_body_name(self.init_cond) or "Sun"

        # Keep each label paired with its Horizons target when skipping duplicates.
        requested = list(zip(name, ephemeris_id, strict=True))
        if "name" in self.init_cond:
            existing = set(self.init_cond.name.values)
            duplicates = [str(label) for label, _ in requested if label in existing]
            requested = [(label, target) for label, target in requested if label not in existing]
            if duplicates:
                _warn.warn(f"The following names are already in use and will not be added: {', '.join(duplicates)}")

        if requested:
            labels = ", ".join(str(label if label is not None else target) for label, target in requested)
            _log.info(f"Adding solar system bodies: {labels}", verbose)
        central_target = self._solar_system_targets.get(cbname, cbname)

        def fetch(label, target, use_system):
            return init_cond.get_solar_system_body(
                name=label,
                ephemerides_start_date=date,
                ephemeris_id=target,
                central_body_name=central_target,
                verbose=verbose,
                gravity_model=gravity_model,
                include_moons=use_system,
                source=source,
                kernels=kernels,
                body_frame=frames.get(str(label if label is not None else target)),
                **kwargs,
            )

        body_list = []
        with contextlib.ExitStack() as stack:
            if source == "spice":
                from . import spice

                stack.enter_context(spice.loaded(kernels))  # once for all the bodies
            for n, target in requested:
                body = fetch(n, target, include_moons)
                if body is None:
                    _warn.warn(f"{n if n is not None else target} was not found in the ephemerides and is not added")
                    continue
                if "name" in self.init_cond and body["name"] in self.init_cond.name.values:
                    _warn.warn(f"A body named {body['name']} is already in the simulation and is not added again")
                    continue
                body_list.append(body)

        if not body_list:
            _warn.warn("No solar system bodies were added")
            return

        # A prospective central body must use its individual mass and ephemeris.
        candidate_index = max(range(len(body_list)), key=lambda i: body_list[i]["Gmass"] or 0.0)
        candidate = body_list[candidate_index]
        candidate_properties = get_physical_properties(candidate["ephemeris_id"])
        old_gm = 0.0
        if "Gmass" in self.init_cond and self.init_cond.Gmass.size:
            old_gm = self.init_cond.Gmass.isel(time=0).max().item() * self.S2TU**2 / self.M2DU**3
        if candidate_properties is not None and candidate_properties.gm_is_system:
            primary = get_physical_properties(candidate_properties.primary_id)
            if primary is None and candidate["Gmass"] > old_gm:
                raise ValueError(f"The catalog has no body-center ephemeris and GM for central body {candidate['name']}.")
            if primary is not None and (primary.gm or 0.0) > old_gm:
                center = fetch(candidate["name"], primary.id, False)
                if center is None:
                    raise ValueError(f"Could not initialize {candidate['name']} at its body center")
                body_list[candidate_index] = center
            elif candidate["Gmass"] > old_gm:
                raise ValueError(
                    "An unresolved satellite system would become central by its combined mass. "
                    "Add the primary with include_moons=False to choose its body center."
                )

        targets = {body["name"]: body["ephemeris_id"] for body in body_list}
        # Combining a system with one of its moons would count that moon twice.
        active_targets = set(targets.values())
        if "name" in self.init_cond:
            active_targets.update(
                self._solar_system_targets[n] for n in self.init_cond.name.values if n in self._solar_system_targets
            )
        for target in active_targets:
            system = get_physical_properties(target)
            if system is None or not system.gm_is_system:
                continue
            satellites = {str(moon[0]) for moon in system.satellite_orbits}
            if system.id == "3":
                satellites.add("301")
            if satellites & active_targets or system.primary_id in active_targets:
                raise ValueError(f"{system.name} overlaps an explicitly added body. Use include_moons=False for its primary.")

        vec2xr_kwargs = {}
        for body in body_list:
            for key, value in body.items():
                if key != "ephemeris_id":
                    vec2xr_kwargs.setdefault(key, []).append(value)
        if "luminosity" in vec2xr_kwargs:  # given only for bodies that shine
            vec2xr_kwargs["luminosity"] = [np.nan if body.get("luminosity") is None else body["luminosity"] for body in body_list]

        if "c_lm" in vec2xr_kwargs:
            missing = np.full_like(vec2xr_kwargs["c_lm"][0], np.nan)
            vec2xr_kwargs["c_lm"] = np.stack([body.get("c_lm", missing) for body in body_list])
        if "attitude" in vec2xr_kwargs:  # given only for bodies with a body_frame
            vec2xr_kwargs["attitude"] = [body.get("attitude", np.full(4, np.nan)) for body in body_list]

        scalar_floats = ["Gmass", "mass", "radius", "rhill", "j2rp2", "j4rp4", "luminosity"]
        vector_floats = ["rh", "vh", "Ip", "rot", "attitude"]

        si = units.UnitSystem(1.0, 1.0, 1.0)
        sim_units = units.UnitSystem(self.MU2KG, self.DU2M, self.TU2S)
        for k, v in vec2xr_kwargs.items():
            if k in scalar_floats:
                vec2xr_kwargs[k] = np.array(v, dtype=np.float64)
                if all(np.isnan(vec2xr_kwargs[k])):
                    vec2xr_kwargs[k] = None
            elif k in vector_floats:
                vec2xr_kwargs[k] = np.vstack(v)
                vec2xr_kwargs[k] = vec2xr_kwargs[k].astype(np.float64)
                if np.all(np.isnan(vec2xr_kwargs[k])):
                    vec2xr_kwargs[k] = None
            else:
                vec2xr_kwargs[k] = np.array(v)
            # The catalogue and Horizons give SI values; Ip and c_lm are dimensionless (units.DIMENSIONLESS_DATA)
            if vec2xr_kwargs[k] is not None and k in units.DATA_UNITS:
                vec2xr_kwargs[k] *= si.factor_to(units.DATA_UNITS[k], sim_units)
            if k == "luminosity" and vec2xr_kwargs[k] is not None:
                vec2xr_kwargs[k] = np.nan_to_num(vec2xr_kwargs[k], nan=0.0)  # bodies that do not shine

        vec2xr_kwargs["time"] = np.array([self.param["TSTART"]])

        # Create a Dataset containing the new bodies
        dsnew = self._vec2xr(**vec2xr_kwargs)
        dsnew, cbname, GMcb = self._place_new_bodies(dsnew)

        if (
            align_to_central_body_rotation and cbname not in dsnew["name"]
        ):  # If a new central body is being added, then the rotation occurs after the two datasets are merged
            rot = init_cond.get_solar_system_body_mass_rotation(central_target, ephemerides_start_date=date, verbose=verbose)["rot"]
            if rot is not None and not np.isnan(rot).any():
                rot *= self.param["TU2S"]
                dsnew = dsnew.swiftest.rotate(pole=rot)

        dsnew = dsnew.swiftest.xv2el(GMcb)

        dsnew = self._combine_and_fix_dsnew(dsnew, align_to_central_body_rotation, verbose=verbose, **kwargs)
        self._edited(verbose=verbose)

        self._solar_system_targets.update(targets)
        return

    def get_ephemeris_date(self, arg_list: str | list[str] | None = None, **kwargs: Any) -> str | None:
        """
        Return the date used to obtain ephemerides, and print it if verbose.

        Parameters
        ----------
        arg_list : str | List[str], optional
            Accepted for consistency with the other getters: the only name is "ephemeris_date".
        **kwargs : Any
            A dictionary of additional keyword argument. This allows this method to be called by the more general
            get_parameter method, which takes all possible Simulation parameters as arguments, so these are ignored.

        Returns
        -------
        ephemeris_date : str or None
            The ISO-formatted date (YYYY-MM-DD), or None if it is not set
        """
        verbose = kwargs.pop("verbose", self.verbose)
        names = [arg_list] if isinstance(arg_list, str) else list(arg_list or [])
        unknown = [n for n in names if n != "ephemeris_date"]
        if unknown:
            raise ValueError(f"Unknown parameter name(s): {', '.join(unknown)}. Valid names here: ephemeris_date")
        date = getattr(self, "_ephemeris_date", None)
        if verbose:
            print(f"{'ephemeris_date':<{self._getter_column_width}} {date if date is not None else 'NOT SET'}")
        return date

    @staticmethod
    def _f2capm(e: npt.NDArray[np.float64], f: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """Convert true anomaly ``f`` (degrees) and eccentricity ``e`` to mean anomaly ``capm`` (degrees)."""
        tiny = 4.0e-15
        e_arr = np.asarray(e, dtype=np.float64)
        f_rad = np.deg2rad(np.asarray(f, dtype=np.float64))
        capm_rad = np.empty_like(f_rad, dtype=np.float64)

        for idx in np.ndindex(f_rad.shape):
            ei = float(e_arr[idx])
            fi = float(f_rad[idx])
            if ei < 0.0:
                ei = 0.0
            if abs(ei - 1.0) <= tiny:
                # Parabolic orbit (Barker's equation): wrap f into (-pi, pi)
                f_wrap = (fi + np.pi) % (2.0 * np.pi) - np.pi
                if abs(abs(f_wrap) - np.pi) <= tiny:
                    raise ValueError("True anomaly f = 180 deg is undefined for a parabolic orbit (e = 1).")
                t = np.tan(0.5 * f_wrap)
                capm_rad[idx] = t * (1.0 + t * t / 3.0)
            elif ei < 1.0:
                # Elliptic orbit
                cape = np.arctan2(np.sqrt(1.0 - ei * ei) * np.sin(fi), ei + np.cos(fi))
                if cape < 0.0:
                    cape += 2.0 * np.pi
                capm_rad[idx] = cape - ei * np.sin(cape)
            else:
                # Hyperbolic orbit: require 1 + e * cos(f) > 0 (within asymptotes)
                if 1.0 + ei * np.cos(fi) <= tiny:
                    raise ValueError(
                        f"True anomaly f={np.rad2deg(fi):.6g} deg is outside the asymptote bounds for hyperbolic orbit (e={ei})."
                    )
                tanh_capf = np.sqrt(ei * ei - 1.0) * np.sin(fi) / (ei + np.cos(fi))
                capf = np.arctanh(tanh_capf)
                capm_rad[idx] = ei * np.sinh(capf) - capf

        return np.rad2deg(capm_rad)

    def _validate_body_arguments(
        self,
        name: str | list[str] | npt.NDArray[np.str_] | None = None,
        id: int | list[int] | npt.NDArray[np.int_] | None = None,
        a: float | list[float] | npt.NDArray[np.float64] | None = None,
        e: float | list[float] | npt.NDArray[np.float64] | None = None,
        inc: float | list[float] | npt.NDArray[np.float64] | None = None,
        capom: float | list[float] | npt.NDArray[np.float64] | None = None,
        omega: float | list[float] | npt.NDArray[np.float64] | None = None,
        capm: float | list[float] | npt.NDArray[np.float64] | None = None,
        f: float | list[float] | npt.NDArray[np.float64] | None = None,
        rh: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        vh: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        mass: float | list[float] | npt.NDArray[np.float64] | None = None,
        Gmass: float | list[float] | npt.NDArray[np.float64] | None = None,
        radius: float | list[float] | npt.NDArray[np.float64] | None = None,
        rhill: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        Ip: list[float] | npt.NDArray[np.float64] | None = None,
        attitude: list[float] | npt.NDArray[np.float64] | Rotation | None = None,
        rotphase: float | list[float] | npt.NDArray[np.float64] | None = None,
        j2rp2: float | list[float] | npt.NDArray[np.float64] | None = None,
        j4rp4: float | list[float] | npt.NDArray[np.float64] | None = None,
        c_lm: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        albedo: float | list[float] | npt.NDArray[np.float64] | None = None,
        emissivity: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot_k: float | list[float] | npt.NDArray[np.float64] | None = None,
        gamma: float | list[float] | npt.NDArray[np.float64] | None = None,
        heat_capacity: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        Q: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_time_lag: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_fluid: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_elastic: float | list[float] | npt.NDArray[np.float64] | None = None,
        relaxation_time: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_mode: list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        friction_yield: float | list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        rheology: str | None = None,
        q_over_k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_band: list[float] | npt.NDArray[np.float64] | None = None,
        core_inertia: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_friction: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        frozen_inertia: list[float] | npt.NDArray[np.float64] | None = None,
        luminosity: float | list[float] | npt.NDArray[np.float64] | None = None,
        byorp_accel: float | list[float] | npt.NDArray[np.float64] | None = None,
        density: float | list[float] | npt.NDArray[np.float64] | None = None,
        tau_a: float | list[float] | npt.NDArray[np.float64] | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Validates and formats the input the add_body and modify_body methods.

        Parameters
        ----------
        name : str or array-like of str, optional
            Name or names of Bodies.
        id : int or array-like of int, optional
            ID or IDs of Bodies.
        a : float or array-like of float, optional
            semimajor axis for param['IN_FORM'] == "EL"
        e : float or array-like of float, optional
            eccentricity  for param['IN_FORM'] == "EL"
        inc : float or array-like of float, optional
            inclination for param['IN_FORM'] == "EL"
        capom : float or array-like of float, optional
            longitude of ascending node for param['IN_FORM'] == "EL"
        omega : float or array-like of float, optional
            argument of periapsis for param['IN_FORM'] == "EL"
        capm : float or array-like of float, optional
            mean anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``f``)
        f : float or array-like of float, optional
            true anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``capm``)
        rh : (n,3) array-like of float, optional
            Position vector array.
        vh : (n,3) array-like of float, optional
            Velocity vector array.
        mass : float or array-like of float, optional
            mass values if these are massive bodies (only one of mass or Gmass can be passed)
        Gmass : float or array-like of float, optional
            G*mass values if these are massive bodies (only one of mass or Gmass can be passed)
        radius : float or array-like of float, optional
            Radius values. A test particle given a radius carries physical properties (radius, density, the thermal
            properties and spin) for the non-gravitational forces; a radius of zero makes it a point. Its radius
            never gives it mass, gravity or collisions.
        density : float or array-like of float, optional
            Bulk density in MU / DU**3. Test particles with a positive radius need one. A massive body's density is
            otherwise the one its mass and radius imply.
        tau_a : float or array-like of float, optional
            Migration timescale of a test particle in TU: the e-folding time of its semimajor axis under the drag
            ``-v / (2 tau_a)``, relative to the central body. Positive moves it inward, negative outward; zero or NaN
            leaves it alone. Averaged over an orbit, the drag leaves the eccentricity unchanged, and it never tilts the
            orbit. Test particles only.
        rhill : float or array-like of float, optional
            Hill's radius values if these are massive bodies
        rot : (3) or (n,3) array-like of float, optional
            Rotation rate vectors if these are massive bodies with rotation enabled.
        Ip : (3) or (n,3) array-like of float, optional
            Principal axes moments of inertia vectors if these are massive bodies with rotation enabled.
        rotphase : float, optional
            rotation phase angle in degrees if these are massive bodies with rotation enabled
        j2rp2 : float, optional
            Non-normalized J2 values (e.g. J2*R**2, where R is the body radius) for a massive body (applied only while it is central)
        j4rp4 : float, optional
            Non-normalized J4 values (e.g. J4*R**4, where R is the body radius) for a massive body (applied only while it is central)
        c_lm : (2,l_max+1,l_max+1) array-like of float, optional
            Spherical harmonics coefficients for a massive body, 4-pi normalized as from pyshtools, with the body's radius as
            the reference radius, in its body frame. They apply while it is central, and to a massive body with an attitude
            at any time, whose field then pulls on the other bodies and is torqued by them.
        align_to_central_body_rotation : bool, default False
            If True, the cartesian coordinates will be aligned to the rotation pole of the central body. This is only valid for when
            rotation is enabled.
        albedo : float or array-like of float, optional
            Albedo values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        emissivity : float or array-like of float, optional
            Emissivity values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        rot_k : float or array-like of float, optional
            Rotational efficiency for the VERAS Yarkovsky model. Ignored by VOKROUHLICKY.
        gamma : float or array-like of float, optional
            Thermal inertia sqrt(K rho C) of the surface, for the Yarkovsky force and the Yarkovsky-Schach torque, in system
            units (MU / TU**(5/2); the kelvin is left out). An astropy Quantity in J m^-2 K^-1 s^-1/2 is converted.
        heat_capacity : float or array-like of float, optional
            Specific heat capacity C of the body, for the thermal state of the Yarkovsky force, in system units
            (DU**2 / TU**2; the kelvin is left out). An astropy Quantity in J kg^-1 K^-1 is converted. With the body's
            bulk density it sets the volumetric heat capacity rho C, and with ``gamma`` the conductivity
            K = gamma**2 / (rho C). A body without one takes the simulation's ``yarkovsky_rho_cp`` (deprecated).
        k2 : float or array-like of float, optional
            Tidal love number k2
        Q : float or array-like of float, optional
            Tidal quality factor for the constant-Q model. Use zero to disable
            dissipation in this body.
        tidal_time_lag : float or array-like of float, optional
            Constant tidal time lag in simulation time units. A positive lag enables
            dissipation in this massive body when using tides and rotation.
        k2_fluid : float or array-like of float, optional
            Fluid (secular) Love number of a body with an attitude, the central body included, which makes its figure
            respond to its spin and to the tides of the other massive bodies as a Maxwell body (Correia et al. 2014): its
            inertia tensor is a frozen part plus a part that relaxes, with ``relaxation_time``, toward the hydrostatic
            shape. A body with one is left out of the constant-time-lag tides. A central body that responds carries its
            field as ``c_lm`` (its ``j2rp2`` and ``j4rp4`` become one), whose degree-2 terms follow its figure. For a
            uniform fluid body k2_fluid = 1.5. With ``k2_mode`` it is their sum with ``k2_elastic``, and need not be given.
        k2_elastic : float or array-like of float, optional
            Elastic Love number of such a body, the part of the response that is instantaneous, with
            0 <= k2_elastic <= k2_fluid. Default 0.
        relaxation_time : float or array-like of float, optional
            Maxwell relaxation time of such a body, in simulation time units. Zero makes it a fluid. Default 0. With
            ``k2_mode``, the time of each of its relaxation modes: ``(nmode,)`` for one body or ``(n, nmode)``.
        k2_mode : array-like of float, optional
            The Love number of each relaxation mode of a body whose figure responds, ``(nmode,)`` for one body or
            ``(n, nmode)`` (NaN pads a body with fewer), with its time in ``relaxation_time``. The Love number of the body
            is then k(s) = k2_elastic + sum of k2_mode / (1 + s relaxation_time), the form of any linear viscoelastic
            body, such as the layered Maxwell models of Gevorgyan, Matsuyama & Ragazzo (2023, MNRAS 523, 1822). One mode
            is the Maxwell body of ``k2_fluid`` and ``relaxation_time``.
        friction_yield : float or array-like of float, optional
            The yield of each mode of ``k2_mode`` that slips by friction instead of relaxing, ``(nmode,)`` for one body
            or ``(n, nmode)``, zero for a mode that relaxes; such a mode has no ``relaxation_time``. It is a spring in
            series with a slider (a Jenkins element): it holds while its share ``k2_mode / k2_fluid`` of the equilibrium
            figure departs from it by less than its yield, a size of the inertia tensor per mass times radius squared
            (Frobenius norm), and slides with it beyond that. The energy it takes does not depend on the frequency of the
            tide, and grows with its amplitude, as the granular friction in a rubble pile (Nimmo & Matsuyama 2019, Icarus
            321, 715); modes with a spread of yields make an Iwan model. A tide that sweeps less than the yield, such as
            a small libration, is not damped by it. Such a mode starts at the mean tide.
        rheology : str, optional
            A preset for the response of a body whose figure responds, in place of ``k2_elastic``, ``k2_mode`` and
            ``relaxation_time`` (``swiftest.rheology.rubble_pile_modes``). ``"rubble_pile"`` has the elastic Love number
            k2 = 1e-5 (R / 1 km) of Goldreich & Sari (2009, ApJ 691, 54) and the Q / k2 = 3e5 (R / 1 km) of binary
            asteroids (Nimmo & Matsuyama 2019, Eq. 8), flat over ``tidal_band``; ``"rubble_pile_excited"`` has the
            Q / k2 = 50 of a secondary in an excited spin state (Burnett et al. 2026, arXiv 2410.09266). It needs the
            body's ``radius``, and its ``rot`` unless ``tidal_band`` is given.
        q_over_k2 : float or array-like of float, optional
            Q / k2 of a ``rheology`` preset in place of its own.
        tidal_band : (2) or (n,2) array-like of float, optional
            The shortest and longest forcing periods over which a ``rheology`` preset has a flat Q, in simulation time
            units. Default from 0.1 to 10 times the spin period.
        core_inertia : float or array-like of float, optional
            Moment of inertia of a spherical fluid core of a body with an attitude whose figure responds, the central body
            included, per mass times radius squared. The core turns on its own inside the mantle, which alone rotates as a rigid body with the moments
            ``Ip`` less this, and the two are coupled by friction at their boundary (Ragazzo et al. 2022, CeMDA 134, 10).
            Default 0, no core.
        core_friction : float or array-like of float, optional
            Friction coefficient k_c of the core-mantle boundary per mass times radius squared, in inverse simulation time
            units: the torque on the core is k_c (w_mantle - w_core). Lunar laser ranging gives the Moon's as K / C times
            its C / (M R^2) (Williams et al. 2001, JGR 106, 27933). Default 0.
        core_rot : (3) or (n,3) array-like of float, optional
            Angular velocity of the core in the inertial frame, in degrees per simulation time unit. By default it starts
            turning with the mantle.
        frozen_inertia : (3,3) or (n,3,3) array-like of float, optional
            Frozen (fossil) part of the inertia tensor of such a body, per mass times radius squared, in its body frame.
            By default it is worked out at the start as the observed tensor (from ``Ip`` and ``c_lm``) less its
            response in the steady state of its spin and orbit, which for a body in synchronous rotation such as the Moon
            holds the mean tide in its frame. NaN leaves it so.
        byorp_accel : float or array-like of float, optional
            Signed, illumination-averaged BYORP acceleration (DU / TU**2) along the secondary's body-frame +y axis.
            A nonzero value requires a massive satellite with an attitude. Zero disables the force.
        luminosity : float or array-like of float, optional
            Luminosity of a massive body or the central body, in system units (MU DU**2 / TU**3). A body with a
            positive luminosity is a light source for the radiation forces, which take its position and radius from the
            simulation: for example the Sun, for the Yarkovsky-Schach torque on a planet's ring. Default 0.

        Returns
        -------
        arguments : dict
            The validated values (1-D or (n, 3) float arrays, copies of the inputs) by argument name, with ``nbodies``
            and the unrecognized keyword arguments under ``kwargs``.

        Raises
        ------
        ValueError
            For inconsistent lengths or combinations, and for values out of range: negative ``e``, ``mass``, ``Gmass``,
            ``radius`` or ``rhill``; ``inc`` outside 0 to 180 degrees; a non-positive ``a`` on a bound orbit.
        """

        # convert all inputs to numpy arrays
        def input_to_array(val, t, n=None):
            if t == "f":
                t = np.float64
            elif t == "i":
                t = np.int64
            elif t == "s":
                t = str

            if val is None:
                return None, n
            try:
                # A copy, so that later steps never change the caller's array, and at least 1-D
                val = np.array(val, dtype=t, ndmin=1)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{val} cannot be converted to a numpy array") from exc
            if val.ndim != 1:
                raise ValueError(f"Expected one value per body, got an array of shape {val.shape}")

            if n is None:
                return val, len(val)
            else:
                if n != len(val):
                    raise ValueError(f"Mismatched array lengths. Got {len(val)} when expecting {n}")
                return val, n

        def input_to_array_3d(val, n=None):
            if val is None:
                return None, n
            else:
                try:
                    val = np.array(val, dtype=np.float64)
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"{val} cannot be converted to a numpy array") from exc
                if n is None:
                    ndims = len(val.shape)
                    if ndims > 2 or ndims == 0:
                        raise ValueError(f"Argument must be an (n,3) or (3,) array. This one is {val.shape}")
                    else:
                        if val.shape[-1] != 3:
                            raise ValueError(f"Argument must be a 3-dimensional vector. This one has {val.shape[0]}!")
                        if val.size == 3:
                            n = 1
                        else:
                            n = val.shape[0]
                if n == 1:
                    if val.shape != (1, 3) and val.shape != (3,):
                        raise ValueError(f"Argument is an incorrect shape. Expected {(n, 3)} or {(3, 1)}. Got {val.shape} instead")
                    elif val.shape == (3,):
                        val = np.expand_dims(val, axis=0)
                elif val.shape != (n, 3) and val.shape != (3, n):
                    raise ValueError(f"Argument is an incorrect shape. Expected {(n, 3)} or {(3, n)}. Got {val.shape} instead")
                elif val.shape != (n, 3):  # (3, n): the documented (n, 3) layout wins when n == 3
                    val = val.T

            return val, n

        def input_to_clm_array(val, n):
            if val is None:
                return None, n
            val = np.asarray(val, dtype=float)
            if val.ndim not in (3, 4) or val.shape[-3] != 2 or val.shape[-2] != val.shape[-1]:
                raise ValueError("c_lm must have shape (2, lmax+1, lmax+1) or (nbody, 2, lmax+1, lmax+1)")
            if val.ndim == 4:
                if n is not None and val.shape[0] != n:
                    raise ValueError("c_lm must have one coefficient array per body")
                n = val.shape[0]
            return val, n

        nbodies = None
        name, nbodies = input_to_array(name, "s", nbodies)
        id, nbodies = input_to_array(id, "i", nbodies)
        a, nbodies = input_to_array(a, "f", nbodies)
        e, nbodies = input_to_array(e, "f", nbodies)
        inc, nbodies = input_to_array(inc, "f", nbodies)
        capom, nbodies = input_to_array(capom, "f", nbodies)
        omega, nbodies = input_to_array(omega, "f", nbodies)
        capm, nbodies = input_to_array(capm, "f", nbodies)
        f, nbodies = input_to_array(f, "f", nbodies)
        mass, nbodies = input_to_array(mass, "f", nbodies)
        Gmass, nbodies = input_to_array(Gmass, "f", nbodies)
        rhill, nbodies = input_to_array(rhill, "f", nbodies)
        radius, nbodies = input_to_array(radius, "f", nbodies)
        density, nbodies = input_to_array(density, "f", nbodies)
        tau_a, nbodies = input_to_array(tau_a, "f", nbodies)

        rh, nbodies = input_to_array_3d(rh, nbodies)
        vh, nbodies = input_to_array_3d(vh, nbodies)
        rot, nbodies = input_to_array_3d(rot, nbodies)
        core_rot, nbodies = input_to_array_3d(core_rot, nbodies)
        core_inertia, nbodies = input_to_array(core_inertia, "f", nbodies)
        core_friction, nbodies = input_to_array(core_friction, "f", nbodies)
        if core_inertia is not None and np.any(core_inertia < 0):
            raise ValueError("core_inertia must be nonnegative")
        if core_friction is not None and np.any(core_friction < 0):
            raise ValueError("core_friction must be nonnegative")
        Ip, nbodies = input_to_array_3d(Ip, nbodies)
        rotphase, nbodies = input_to_array(rotphase, "f", nbodies)
        if attitude is not None:
            if isinstance(attitude, Rotation):
                attitude = attitude_from_rotation(attitude)
            attitude = np.array(attitude, dtype=np.float64)
            if attitude.shape == (4,):
                attitude = attitude[np.newaxis, :]
            if attitude.ndim != 2 or attitude.shape[1] != 4:
                raise ValueError(f"attitude must be a (4,) or (n, 4) quaternion array, not {attitude.shape}")
            if nbodies is not None and attitude.shape[0] != nbodies:
                raise ValueError(f"Mismatched array lengths. Got {attitude.shape[0]} attitudes when expecting {nbodies}")
            nbodies = attitude.shape[0]
            given = np.all(np.isfinite(attitude), axis=1)
            norms = np.linalg.norm(np.where(given[:, np.newaxis], attitude, 1.0), axis=1)
            if np.any(given & (norms == 0.0)):
                raise ValueError("An attitude quaternion must not be zero")
            attitude = np.where(given[:, np.newaxis], attitude / norms[:, np.newaxis], np.nan)

        j2rp2, nbodies = input_to_array(j2rp2, "f", nbodies)
        j4rp4, nbodies = input_to_array(j4rp4, "f", nbodies)
        c_lm, nbodies = input_to_clm_array(c_lm, nbodies)

        albedo, nbodies = input_to_array(albedo, "f", nbodies)
        emissivity, nbodies = input_to_array(emissivity, "f", nbodies)
        rot_k, nbodies = input_to_array(rot_k, "f", nbodies)
        gamma, nbodies = input_to_array(gamma, "f", nbodies)
        heat_capacity, nbodies = input_to_array(heat_capacity, "f", nbodies)
        if heat_capacity is not None and np.any(~np.isfinite(heat_capacity) | (heat_capacity < 0)):
            raise ValueError("heat_capacity must be finite and nonnegative")
        k2, nbodies = input_to_array(k2, "f", nbodies)
        Q, nbodies = input_to_array(Q, "f", nbodies)
        tidal_time_lag, nbodies = input_to_array(tidal_time_lag, "f", nbodies)
        if tidal_time_lag is not None and np.any(~np.isfinite(tidal_time_lag) | (tidal_time_lag < 0)):
            raise ValueError("tidal_time_lag must be finite and nonnegative")
        k2_fluid, nbodies = input_to_array(k2_fluid, "f", nbodies)
        k2_elastic, nbodies = input_to_array(k2_elastic, "f", nbodies)
        if rheology is not None:
            if any(v is not None for v in (k2_fluid, k2_elastic, k2_mode, relaxation_time)):
                raise ValueError("A rheology preset replaces k2_fluid, k2_elastic, k2_mode and relaxation_time")
            q_over_k2, nbodies = input_to_array(q_over_k2, "f", nbodies)
            k2_elastic, k2_mode, relaxation_time, nbodies = _rubble_pile_arguments(
                rheology, radius, rot, q_over_k2, tidal_band, self.DU2M, nbodies
            )
        elif q_over_k2 is not None or tidal_band is not None:
            raise ValueError("q_over_k2 and tidal_band go with a rheology preset")
        k2_fluid, k2_mode, relaxation_time, friction_yield, nbodies = _relaxation_modes(
            k2_fluid, k2_elastic, k2_mode, relaxation_time, nbodies, friction_yield
        )
        if frozen_inertia is not None:
            frozen_inertia = np.array(frozen_inertia, dtype=np.float64)
            if frozen_inertia.shape == (3, 3):
                frozen_inertia = frozen_inertia[np.newaxis]
            if frozen_inertia.ndim != 3 or frozen_inertia.shape[1:] != (3, 3):
                raise ValueError(f"frozen_inertia must be a (3, 3) or (n, 3, 3) array, not {frozen_inertia.shape}")
            if nbodies is not None and frozen_inertia.shape[0] != nbodies:
                raise ValueError(f"Mismatched array lengths. Got {frozen_inertia.shape[0]} frozen_inertia when expecting {nbodies}")
            nbodies = frozen_inertia.shape[0]
            if not np.allclose(frozen_inertia, np.swapaxes(frozen_inertia, 1, 2), equal_nan=True):
                raise ValueError("frozen_inertia must be symmetric")
        byorp_accel, nbodies = input_to_array(byorp_accel, "f", nbodies)
        if byorp_accel is not None and not np.all(np.isfinite(byorp_accel)):
            raise ValueError("byorp_accel must be finite")
        luminosity, nbodies = input_to_array(luminosity, "f", nbodies)
        if luminosity is not None and np.any(~np.isfinite(luminosity) | (luminosity < 0)):
            raise ValueError("luminosity must be finite and nonnegative")

        if mass is not None and Gmass is not None:
            raise ValueError("Cannot use mass and Gmass inputs simultaneously!")

        if capm is not None and f is not None:
            raise ValueError("Only one of mean anomaly (capm) or true anomaly (f) may be passed, but not both.")

        if (rh is not None or vh is not None) and (
            a is not None
            or e is not None
            or inc is not None
            or capom is not None
            or omega is not None
            or capm is not None
            or f is not None
        ):
            raise ValueError("Only cartesian values or orbital elements may be passed, but not both.")

        if (j2rp2 is not None or j4rp4 is not None) and c_lm is not None:
            raise ValueError("Cannot use J2/J4 and c_lm inputs simultaneously!")

        def _check(values: npt.NDArray | None, label: str, ok: Callable[[npt.NDArray], npt.NDArray]) -> None:
            if values is not None and np.any(~ok(values) & ~np.isnan(values)):
                raise ValueError(f"{label}: got {values[~ok(values) & ~np.isnan(values)]}")

        _check(e, "Eccentricity e must not be negative", lambda v: v >= 0.0)
        _check(inc, "Inclination inc must be between 0 and 180 degrees", lambda v: (v >= 0.0) & (v <= 180.0))
        _check(mass, "mass must not be negative (0 or NaN makes a test particle)", lambda v: v >= 0.0)
        _check(Gmass, "Gmass must not be negative (0 or NaN makes a test particle)", lambda v: v >= 0.0)
        _check(radius, "radius must not be negative", lambda v: v >= 0.0)
        _check(density, "density must be positive", lambda v: v > 0.0)
        if tau_a is not None and np.any(np.isinf(tau_a)):
            raise ValueError("tau_a must be finite (0 or NaN for no migration)")
        _check(rhill, "rhill must not be negative", lambda v: v >= 0.0)
        if a is not None:
            if e is not None:
                bound = e < 1.0
                if np.any(bound & (a <= 0.0)):
                    raise ValueError(f"A bound orbit (e < 1) needs a positive semimajor axis a: got {a[bound & (a <= 0.0)]}")
            # Unbound orbits may give a with either sign: Swiftest stores its magnitude
            a = np.abs(a)

        return {
            "name": name,
            "id": id,
            "a": a,
            "e": e,
            "inc": inc,
            "capom": capom,
            "omega": omega,
            "capm": capm,
            "f": f,
            "rh": rh,
            "vh": vh,
            "mass": mass,
            "Gmass": Gmass,
            "radius": radius,
            "density": density,
            "tau_a": tau_a,
            "rhill": rhill,
            "rot": rot,
            "Ip": Ip,
            "attitude": attitude,
            "rotphase": rotphase,
            "j2rp2": j2rp2,
            "j4rp4": j4rp4,
            "c_lm": c_lm,
            "albedo": albedo,
            "emissivity": emissivity,
            "rot_k": rot_k,
            "gamma": gamma,
            "heat_capacity": heat_capacity,
            "k2": k2,
            "Q": Q,
            "tidal_time_lag": tidal_time_lag,
            "k2_fluid": k2_fluid,
            "k2_elastic": k2_elastic,
            "relaxation_time": relaxation_time,
            "k2_mode": k2_mode,
            "friction_yield": friction_yield,
            "core_inertia": core_inertia,
            "core_friction": core_friction,
            "core_rot": core_rot,
            "frozen_inertia": frozen_inertia,
            "luminosity": luminosity,
            "byorp_accel": byorp_accel,
            "nbodies": nbodies,
            "kwargs": kwargs,
        }

    def add_body(
        self,
        name: str | list[str] | npt.NDArray[np.str_] | None = None,
        a: float | list[float] | npt.NDArray[np.float64] | None = None,
        e: float | list[float] | npt.NDArray[np.float64] | None = None,
        inc: float | list[float] | npt.NDArray[np.float64] | None = None,
        capom: float | list[float] | npt.NDArray[np.float64] | None = None,
        omega: float | list[float] | npt.NDArray[np.float64] | None = None,
        capm: float | list[float] | npt.NDArray[np.float64] | None = None,
        f: float | list[float] | npt.NDArray[np.float64] | None = None,
        rh: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        vh: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        mass: float | list[float] | npt.NDArray[np.float64] | None = None,
        Gmass: float | list[float] | npt.NDArray[np.float64] | None = None,
        radius: float | list[float] | npt.NDArray[np.float64] | None = None,
        rhill: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        Ip: list[float] | npt.NDArray[np.float64] | None = None,
        attitude: list[float] | npt.NDArray[np.float64] | Rotation | None = None,
        rotphase: float | list[float] | npt.NDArray[np.float64] | None = None,
        j2rp2: float | list[float] | npt.NDArray[np.float64] | None = None,
        j4rp4: float | list[float] | npt.NDArray[np.float64] | None = None,
        c_lm: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        align_to_central_body_rotation: bool = False,
        albedo: float | list[float] | npt.NDArray[np.float64] | None = None,
        emissivity: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot_k: float | list[float] | npt.NDArray[np.float64] | None = None,
        gamma: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        Q: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_time_lag: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_fluid: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_elastic: float | list[float] | npt.NDArray[np.float64] | None = None,
        relaxation_time: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_mode: list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        friction_yield: float | list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        rheology: str | None = None,
        q_over_k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_band: list[float] | npt.NDArray[np.float64] | None = None,
        core_inertia: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_friction: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        frozen_inertia: list[float] | npt.NDArray[np.float64] | None = None,
        luminosity: float | list[float] | npt.NDArray[np.float64] | None = None,
        byorp_accel: float | list[float] | npt.NDArray[np.float64] | None = None,
        *,
        obliquity: npt.ArrayLike | None = None,
        precession_angle: npt.ArrayLike | None = None,
        rotation_period: npt.ArrayLike | None = None,
        density: float | list[float] | npt.NDArray[np.float64] | None = None,
        tau_a: float | list[float] | npt.NDArray[np.float64] | None = None,
        surface_flux: float | list[float] | npt.NDArray[np.float64] | None = None,
        heat_capacity: float | list[float] | npt.NDArray[np.float64] | None = None,
        shape: Any = None,
        semi_axes: list[float] | npt.NDArray[np.float64] | None = None,
        ellipsoid_fit: Literal["inertia", "bounding"] = "inertia",
        shape_lmax: int = 0,
        shape_gravity: bool = False,
        **kwargs: Any,
    ) -> None:
        """
        Adds a body (test particle or massive body) to the internal Dataset given a set of either orbital elements or cartesian state vectors.

        If orbital elements are passed, cartesian state vectors are computed and vice versa, using the currently-assigned central body, so cannot both be passed. Input all angles in degrees and dimensional quantities in the unit system defined in the current Simulation instance.

        This method will update the data attribute with the new body or bodies added to the existing Dataset.

        Parameters
        ----------
        name : str or array-like of str, optional
            Name or names of Bodies. If none passed, name will be "Body{id}"
        a : float or array-like of float, optional
            semimajor axis for param['IN_FORM'] == "EL"
        e : float or array-like of float, optional
            eccentricity  for param['IN_FORM'] == "EL"
        inc : float or array-like of float, optional
            inclination for param['IN_FORM'] == "EL"
        capom : float or array-like of float, optional
            longitude of ascending node for param['IN_FORM'] == "EL"
        omega : float or array-like of float, optional
            argument of periapsis for param['IN_FORM'] == "EL"
        capm : float or array-like of float, optional
            mean anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``f``)
        f : float or array-like of float, optional
            true anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``capm``)
        rh : (n,3) array-like of float, optional
            Position vector array.
        vh : (n,3) array-like of float, optional
            Velocity vector array.
        mass : float or array-like of float, optional
            mass values if these are massive bodies (only one of mass or Gmass can be passed)
        Gmass : float or array-like of float, optional
            G*mass values if these are massive bodies (only one of mass or Gmass can be passed)
        radius : float or array-like of float, optional
            Radius values. A test particle given a radius carries physical properties (radius, density, the thermal
            properties and spin) for the non-gravitational forces; a radius of zero makes it a point. Its radius
            never gives it mass, gravity or collisions.
        density : float or array-like of float, optional
            Bulk density in MU / DU**3. Test particles with a positive radius need one. A massive body given a mass and
            a density but no radius gets the radius they imply; its density is otherwise the one its mass and radius
            imply.
        tau_a : float or array-like of float, optional
            Migration timescale of a test particle in TU: the e-folding time of its semimajor axis under the drag
            ``-v / (2 tau_a)``, relative to the central body. Positive moves it inward, negative outward; zero or NaN
            leaves it alone. Averaged over an orbit, the drag leaves the eccentricity unchanged, and it never tilts the
            orbit. Test particles only.
        rhill : float or array-like of float, optional
            Hill's radius values if these are massive bodies
        rot : (3) or (n,3) array-like of float, optional
            Rotation rate vectors in degrees per simulation time unit if these are massive bodies with rotation
            enabled. When rotation is enabled and neither rot nor the spin elements are given, massive bodies start
            with zero spin.
        obliquity : float or array-like of float, optional
            Angle between the spin axis and the osculating orbit normal in degrees, in [0, 180].
        precession_angle : float or array-like of float, optional
            Angle of the projected spin axis in the orbital plane, in degrees from the ascending node
            toward the direction of orbital motion. Coplanar orbits use the simulation's positive x axis.
        rotation_period : float or array-like of float, optional
            Positive rotation period in simulation time units. Spin elements apply to orbiting massive
            bodies and cannot be combined with rot. Scalars apply to every selected body.
            Required when specifying obliquity or precession_angle. Omitted angles default to zero.
        Ip : (3) or (n,3) array-like of float, optional
            Principal moments of inertia, normalized by mass times radius squared, if these are massive bodies with
            rotation enabled. Defaults to (0.4, 0.4, 0.4), a uniform-density sphere.
        attitude : (4) or (n,4) array-like of float, or scipy.spatial.transform.Rotation, optional
            Attitude of a massive body as a unit quaternion (q0, q1, q2, q3) that takes vectors in the body's frame to
            the inertial frame. A body given one rotates as a free rigid body, so it can precess freely and tumble,
            instead of about a fixed principal axis; ``rot`` is then its angular velocity in the inertial frame. Its
            figure has gravity: it pulls on the other bodies, which torque it in return. Without a field the body frame is
            its principal frame (the axes of ``Ip``). With one (``c_lm``, or ``j2rp2`` and ``j4rp4`` for a central body)
            the field is given in the body frame, and its degree-2 terms set the inertia tensor: they give the principal
            frame and the differences of the principal moments, and the largest moment of ``Ip`` (the polar moment
            C / (M R^2) of a body in principal-axis rotation) is kept. The quaternion is normalized. NaN leaves a body without an attitude.
            A :class:`scipy.spatial.transform.Rotation` (one, or a stack of n) from the body frame to the inertial frame
            is converted to the quaternion; SciPy's own order is scalar last.
            Requires rotation.
        rotphase : float, optional
            Rotation phase angle in degrees if these are massive bodies with rotation enabled. Defaults to zero.
        j2rp2 : float, optional
            Non-normalized J2 values (e.g. J2*R**2, where R is the body radius) for a massive body (applied only while it is central)
        j4rp4 : float, optional
            Non-normalized J4 values (e.g. J4*R**4, where R is the body radius) for a massive body (applied only while it is central)
        c_lm : (2,l_max+1,l_max+1) array-like of float, optional
            Spherical harmonics coefficients for a massive body, 4-pi normalized as from pyshtools, with the body's radius as
            the reference radius, in its body frame. They apply while it is central, and to a massive body with an attitude
            at any time, whose field then pulls on the other bodies and is torqued by them.
        align_to_central_body_rotation : bool, default False
            If True, the cartesian coordinates will be aligned to the rotation pole of the central body. This is only valid for when
            rotation is enabled.
        albedo : float or array-like of float, optional
            Albedo values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        emissivity : float or array-like of float, optional
            Emissivity values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        rot_k : float or array-like of float, optional
            Rotational efficiency for the VERAS Yarkovsky model. Ignored by VOKROUHLICKY.
        gamma : float or array-like of float, optional
            Thermal inertia sqrt(K rho C) of the surface, for the Yarkovsky force and the Yarkovsky-Schach torque, in system
            units (MU / TU**(5/2); the kelvin is left out). An astropy Quantity in J m^-2 K^-1 s^-1/2 is converted.
        k2 : float or array-like of float, optional
            Tidal love number k2
        Q : float or array-like of float, optional
            Tidal quality factor for the constant-Q model. Use zero to disable
            dissipation in this body.
        tidal_time_lag : float or array-like of float, optional
            Constant tidal time lag in simulation time units. A positive lag enables
            dissipation in this massive body when using tides and rotation.
        k2_fluid : float or array-like of float, optional
            Fluid (secular) Love number of a body with an attitude, the central body included, which makes its figure
            respond to its spin and to the tides of the other massive bodies as a Maxwell body (Correia et al. 2014): its
            inertia tensor is a frozen part plus a part that relaxes, with ``relaxation_time``, toward the hydrostatic
            shape. A body with one is left out of the constant-time-lag tides. A central body that responds carries its
            field as ``c_lm`` (its ``j2rp2`` and ``j4rp4`` become one), whose degree-2 terms follow its figure. For a
            uniform fluid body k2_fluid = 1.5. With ``k2_mode`` it is their sum with ``k2_elastic``, and need not be given.
        k2_elastic : float or array-like of float, optional
            Elastic Love number of such a body, the part of the response that is instantaneous, with
            0 <= k2_elastic <= k2_fluid. Default 0.
        relaxation_time : float or array-like of float, optional
            Maxwell relaxation time of such a body, in simulation time units. Zero makes it a fluid. Default 0. With
            ``k2_mode``, the time of each of its relaxation modes: ``(nmode,)`` for one body or ``(n, nmode)``.
        k2_mode : array-like of float, optional
            The Love number of each relaxation mode of a body whose figure responds, ``(nmode,)`` for one body or
            ``(n, nmode)`` (NaN pads a body with fewer), with its time in ``relaxation_time``. The Love number of the body
            is then k(s) = k2_elastic + sum of k2_mode / (1 + s relaxation_time), the form of any linear viscoelastic
            body, such as the layered Maxwell models of Gevorgyan, Matsuyama & Ragazzo (2023, MNRAS 523, 1822). One mode
            is the Maxwell body of ``k2_fluid`` and ``relaxation_time``.
        friction_yield : float or array-like of float, optional
            The yield of each mode of ``k2_mode`` that slips by friction instead of relaxing, ``(nmode,)`` for one body
            or ``(n, nmode)``, zero for a mode that relaxes; such a mode has no ``relaxation_time``. It is a spring in
            series with a slider (a Jenkins element): it holds while its share ``k2_mode / k2_fluid`` of the equilibrium
            figure departs from it by less than its yield, a size of the inertia tensor per mass times radius squared
            (Frobenius norm), and slides with it beyond that. The energy it takes does not depend on the frequency of the
            tide, and grows with its amplitude, as the granular friction in a rubble pile (Nimmo & Matsuyama 2019, Icarus
            321, 715); modes with a spread of yields make an Iwan model. A tide that sweeps less than the yield, such as
            a small libration, is not damped by it. Such a mode starts at the mean tide.
        rheology : str, optional
            A preset for the response of a body whose figure responds, in place of ``k2_elastic``, ``k2_mode`` and
            ``relaxation_time`` (``swiftest.rheology.rubble_pile_modes``). ``"rubble_pile"`` has the elastic Love number
            k2 = 1e-5 (R / 1 km) of Goldreich & Sari (2009, ApJ 691, 54) and the Q / k2 = 3e5 (R / 1 km) of binary
            asteroids (Nimmo & Matsuyama 2019, Eq. 8), flat over ``tidal_band``; ``"rubble_pile_excited"`` has the
            Q / k2 = 50 of a secondary in an excited spin state (Burnett et al. 2026, arXiv 2410.09266). It needs the
            body's ``radius``, and its ``rot`` unless ``tidal_band`` is given.
        q_over_k2 : float or array-like of float, optional
            Q / k2 of a ``rheology`` preset in place of its own.
        tidal_band : (2) or (n,2) array-like of float, optional
            The shortest and longest forcing periods over which a ``rheology`` preset has a flat Q, in simulation time
            units. Default from 0.1 to 10 times the spin period.
        core_inertia : float or array-like of float, optional
            Moment of inertia of a spherical fluid core of a body with an attitude whose figure responds, the central body
            included, per mass times radius squared. The core turns on its own inside the mantle, which alone rotates as a rigid body with the moments
            ``Ip`` less this, and the two are coupled by friction at their boundary (Ragazzo et al. 2022, CeMDA 134, 10).
            Default 0, no core.
        core_friction : float or array-like of float, optional
            Friction coefficient k_c of the core-mantle boundary per mass times radius squared, in inverse simulation time
            units: the torque on the core is k_c (w_mantle - w_core). Lunar laser ranging gives the Moon's as K / C times
            its C / (M R^2) (Williams et al. 2001, JGR 106, 27933). Default 0.
        core_rot : (3) or (n,3) array-like of float, optional
            Angular velocity of the core in the inertial frame, in degrees per simulation time unit. By default it starts
            turning with the mantle.
        frozen_inertia : (3,3) or (n,3,3) array-like of float, optional
            Frozen (fossil) part of the inertia tensor of such a body, per mass times radius squared, in its body frame.
            By default it is worked out at the start as the observed tensor (from ``Ip`` and ``c_lm``) less its
            response in the steady state of its spin and orbit, which for a body in synchronous rotation such as the Moon
            holds the mean tide in its frame. NaN leaves it so.
        byorp_accel : float or array-like of float, optional
            Signed, illumination-averaged BYORP acceleration (DU / TU**2) along the secondary's body-frame +y axis.
            A nonzero value requires a massive satellite with an attitude. Zero disables the force.
        luminosity : float or array-like of float, optional
            Luminosity of a massive body or the central body, in system units (MU DU**2 / TU**3). A body with a
            positive luminosity is a light source for the radiation forces, which take its position and radius from the
            simulation: for example the Sun, for the Yarkovsky-Schach torque on a planet's ring. Default 0.
        surface_flux : float or array-like of float, optional
            Power the body emits per unit area of its surface, in system units (MU / TU**3), as an alternative to
            ``luminosity``, which it sets to 4 pi R**2 times this from the body's radius (given here or already set).
            For example a planet's infrared light, ``surface_flux=4.41 * u.W / u.m**2``.
        heat_capacity : float or array-like of float, optional
            Specific heat capacity C of the body, for the thermal state of the Yarkovsky force, in system units
            (DU**2 / TU**2; the kelvin is left out). An astropy Quantity in J kg^-1 K^-1 is converted. With the body's
            bulk density it sets the volumetric heat capacity rho C, and with ``gamma`` the conductivity
            K = gamma**2 / (rho C). A body without one takes the simulation's ``yarkovsky_rho_cp`` (deprecated).
        shape : ShapeModel, str or Path, optional
            The shape model of one massive body or the central body (see :mod:`swiftest.shape`), or a file
            :func:`swiftest.shape.load_shape` reads, in km. It stands in for the body in collision detection when
            ``collision_geometry`` is ``"SHAPE"``, and gives the body what is not passed: its ``radius`` (that of the
            sphere of the shape's volume), its ``mass`` from ``density``, its ``Ip``, its ellipsoid (``"ELLIPSOID"``),
            an identity ``attitude`` when ``rotation`` is on, and with ``shape_lmax`` its ``c_lm``. The body frame is the
            shape's principal frame (axes of increasing moment), into which the mesh is turned, unless
            ``shape_lmax >= 2``, when it is the model's own frame; an ``attitude`` given is that of the model's frame.
            With rotation and a light source, a mesh also receives photon forces and torques by default.
            A body with a shape needs ``mass``, ``Gmass`` or ``density``. Kept in :attr:`shapes`.
        semi_axes : (3,) array-like of float, optional
            Semi-axes of an ellipsoid (DU, or an astropy Quantity) along the axes of the body frame, which stands in for
            the body in collision detection when ``collision_geometry`` is ``"ELLIPSOID"`` (or ``"SHAPE"`` for a body
            without a shape). Given with ``shape``, it replaces the ellipsoid fitted to the shape. Without one, it gives
            the body what ``shape`` would.
        ellipsoid_fit : {"inertia", "bounding"}, default "inertia"
            The ellipsoid fitted to ``shape``: the equal-volume ellipsoid of the same principal moments, or the smallest
            one about the centre of mass along the principal axes that holds the whole shape.
        shape_lmax : int, default 0
            Largest degree of the spherical harmonic gravity field worked out from ``shape`` for a uniform density (0:
            none). A field changes the body's gravity, which then acts while it has an attitude.
        shape_gravity : bool, default False
            The massive body's ``shape`` gives its gravity near it: inside ``shape_gravity_inner`` times the radius of
            the sphere about its centre of mass that holds the mesh, the field of a uniform body filling the mesh (exact
            on and near the surface, where spherical harmonics diverge); beyond ``shape_gravity_outer`` times that
            radius, its spherical harmonics (``c_lm``, from ``shape_lmax``, which defaults to 16 here); blended in
            between, conserving energy. Requires ``rotation``. With a figure that responds
            (``k2_fluid``), the mesh is its observed shape and the near field adds the degree-2 field of the change of
            its figure. It costs about 20 ns per face for each body inside the outer radius at each evaluation (bodies
            are taken eight at a time), so a mesh of a few thousand faces is best.

        Returns
        -------
        None
            The bodies are added to (or changed in) :attr:`init_cond`.
        """
        from .constants import CB_TYPE_NAME

        verbose = kwargs.pop("verbose", self.verbose)
        _reject_unknown_kwargs("add_body", kwargs, list(inspect.signature(self.add_body).parameters))

        # This allows us to re-use the same validation function for both add_body and modify_body
        arguments = locals().copy()
        arguments.pop("self")
        arguments = self._body_arguments_from_quantities(arguments)
        body_shape = self._shape_arguments(arguments)
        self._luminosity_from_surface_flux(arguments)
        spin_elements = {key: arguments.pop(key) for key in tool._SPIN_ELEMENT_NAMES}
        set_spin = any(value is not None for value in spin_elements.values())
        if set_spin and rot is not None:
            raise ValueError("Pass rot or spin elements, not both")
        arguments = self._validate_body_arguments(**arguments)
        name = arguments["name"]
        a = arguments["a"]
        e = arguments["e"]
        inc = arguments["inc"]
        capom = arguments["capom"]
        omega = arguments["omega"]
        capm = arguments["capm"]
        f = arguments["f"]
        rh = arguments["rh"]
        vh = arguments["vh"]
        mass = arguments["mass"]
        Gmass = arguments["Gmass"]
        radius = arguments["radius"]
        density = arguments["density"]
        tau_a = arguments["tau_a"]
        rhill = arguments["rhill"]
        rot = arguments["rot"]
        Ip = arguments["Ip"]
        attitude = arguments["attitude"]
        rotphase = arguments["rotphase"]
        j2rp2 = arguments["j2rp2"]
        j4rp4 = arguments["j4rp4"]
        c_lm = arguments["c_lm"]
        nbodies = arguments["nbodies"]
        albedo = arguments["albedo"]
        emissivity = arguments["emissivity"]
        rot_k = arguments["rot_k"]
        gamma = arguments["gamma"]
        heat_capacity = arguments["heat_capacity"]
        k2 = arguments["k2"]
        tidal_time_lag = arguments["tidal_time_lag"]
        k2_fluid = arguments["k2_fluid"]
        k2_elastic = arguments["k2_elastic"]
        relaxation_time = arguments["relaxation_time"]
        k2_mode = arguments["k2_mode"]
        core_inertia = arguments["core_inertia"]
        core_friction = arguments["core_friction"]
        core_rot = arguments["core_rot"]
        frozen_inertia = arguments["frozen_inertia"]
        luminosity = arguments["luminosity"]
        byorp_accel = arguments["byorp_accel"]
        Q = arguments["Q"]

        # Adding new bodies imposes additional constraints on arguments that are not present when modifying existing bodies
        if rh is not None and vh is None:
            raise ValueError("If rh is passed, vh must also be passed")
        if vh is not None and rh is None:
            raise ValueError("If vh is passed, rh must also be passed")
        if rh is None:
            if a is None:
                raise ValueError("Orbital element input requires at least a value for a (semimajor axis)")
            if e is None:
                e = np.zeros_like(a)
            if inc is None:
                inc = np.zeros_like(a)
            if capom is None:
                capom = np.zeros_like(a)
            if omega is None:
                omega = np.zeros_like(a)
            if f is not None:
                capm = self._f2capm(e, f)
            elif capm is None:
                capm = np.zeros_like(a)

        if Gmass is not None:
            mass = Gmass / self.GU
        elif mass is not None:
            Gmass = mass * self.GU  # derive only the form that was not given, so the given one is kept exactly
        if radius is None and density is not None and mass is not None:
            radius = np.cbrt(3.0 * mass / (4.0 * np.pi * density))  # a massive body's mass and density give its radius
        if self.param["CHK_CLOSE"] and Gmass is not None and radius is None:
            raise ValueError("Massive bodies need a radius when close_encounter_check is on: pass radius")
        if tau_a is not None and Gmass is not None:
            migrating = np.isfinite(tau_a) & (np.nan_to_num(tau_a) != 0.0)
            if np.any(migrating & (np.nan_to_num(np.broadcast_to(Gmass, migrating.shape)) > 0.0)):
                raise ValueError("tau_a is for test particles: a massive body cannot be given a migration timescale")

        # Unnamed bodies get placeholder names here and are named Body{id} once their ids are known
        default_named = name is None or len(name) == 0
        if default_named:
            name = np.array([f"_unnamed_{i}" for i in range(nbodies)])

        # A test particle without a radius is a point, which the Yarkovsky force skips, and the first body added is the
        # central body, which it does not act on
        is_central = nbodies == 1 and ("name" not in self.init_cond or self.init_cond.sizes.get("name", 0) == 0)
        if (
            _params.radiation_effect(self.param, "YARKOVSKY")
            and not (Gmass is None and radius is None)
            and not is_central
            and not (body_shape is not None and body_shape.mesh is not None and self.param.get("FACET_RADIATION"))
        ):
            if albedo is None:
                raise ValueError("Yarkovsky effect modeling requires albedo values for all bodies")
            if emissivity is None:
                raise ValueError("Yarkovsky effect modeling requires emissivity values for all bodies")
            if self.param["YARKOVSKY_MODEL"] == "VERAS" and rot_k is None:
                raise ValueError("The Veras Yarkovsky model requires rot_k values for all bodies")
            if gamma is None:
                raise ValueError("Yarkovsky effect modeling requires thermal inertia (gamma) values for all bodies")

        time = [self.param["TSTART"]]

        if "name" in self.init_cond:
            bad_names = [str(n) for n in name if n in self.init_cond.name.values]
            if bad_names:
                # Dropping them from name alone would pair the remaining names with the wrong values
                raise ValueError(f"These names are already in use: {', '.join(bad_names)}. Use modify_body to change those bodies.")
        if len(name) == 0:
            raise ValueError("add_body needs at least one body")
        _log.info(f"Adding {len(name)} unnamed bodies" if default_named else f"Adding bodies: {', '.join(name)}", verbose)
        dsnew = self._vec2xr(
            name=name,
            a=a,
            e=e,
            inc=inc,
            capom=capom,
            omega=omega,
            capm=capm,
            Gmass=Gmass,
            mass=mass,
            radius=radius,
            density=density,
            tau_a=tau_a,
            rhill=rhill,
            Ip=Ip,
            attitude=attitude,
            rh=rh,
            vh=vh,
            rot=rot,
            j2rp2=j2rp2,
            j4rp4=j4rp4,
            c_lm=c_lm,
            rotphase=rotphase,
            time=time,
            albedo=albedo,
            emissivity=emissivity,
            rot_k=rot_k,
            gamma=gamma,
            heat_capacity=heat_capacity,
            k2=k2,
            tidal_time_lag=tidal_time_lag,
            k2_fluid=k2_fluid,
            k2_elastic=k2_elastic,
            relaxation_time=relaxation_time,
            k2_mode=k2_mode,
            friction_yield=arguments["friction_yield"],
            core_inertia=core_inertia,
            core_friction=core_friction,
            core_rot=core_rot,
            frozen_inertia=frozen_inertia,
            Q=Q,
            luminosity=luminosity,
            byorp_accel=byorp_accel,
        )

        ids_before = set(np.ravel(self.init_cond["id"].values).tolist()) if "id" in self.init_cond else set()
        dsnew, _, GMcb = self._place_new_bodies(dsnew, default_named=default_named)
        new_ids = [int(i) for i in np.ravel(dsnew["id"].values)]
        if 0 in new_ids and 0 in ids_before and 0 in self.shapes:
            # A new central body displaces the old one, which takes the id after the largest in use, with its shape.
            self.shapes[max(ids_before) + 1] = self.shapes.pop(0)
        if body_shape is not None:
            # Known before the central body fixes rmin from it (_combine_and_fix_dsnew)
            self.shapes[new_ids[0]] = body_shape

        if rh is None or vh is None:
            dsnew = dsnew.swiftest.el2xv(GMcb)
        if a is None:
            dsnew = dsnew.swiftest.xv2el(GMcb)

        if set_spin:
            self._apply_spin_elements(dsnew, **spin_elements)

        dsnew = self._combine_and_fix_dsnew(dsnew, align_to_central_body_rotation, verbose=verbose, **kwargs)
        self._edited(verbose=verbose)

        return

    def add_ring(self, mass_distribution: dict, **kwargs: Any) -> None:
        """
        Fill the Ringmoons grid with the ring's initial surface mass density.

        The grid and the particles are settings of the Ringmoons extension (:meth:`swiftest.ringmoons.RingmoonsExtension.set_parameter`:
        ``nbins``, ``r_inner``, ``r_outer``, ``particle_radius``, ``particle_density``, and the thermal properties for
        the Yarkovsky-Schach torque); this sets only the ring's state at the start of the run.

        Parameters
        ----------
        mass_distribution: dict
            The surface mass density of the ring, with its kind under the key "type":

            - "powerlaw": ``sigma0 * (r / R_planet)**alpha``, from the planet's surface out to "edge" (default: the
              fluid Roche limit, so that the ring starts with no material where satellites form). Keys "sigma0",
              "alpha", and optionally "edge".
            - "gaussian": ``sigma0 * exp(-(r - mu)**2 / (2 dev**2))`` outside the planet. Keys "sigma0", "mu", "dev".
            - "arbitrary": Key "sigma", the surface mass density of each bin. Without ``nbins`` in the settings, its
              length sets it.

            The bins are evenly spaced in ``sqrt(r)``, the radial variable of the Bath & Pringle model that Ringmoons
            is built on: bin ``i`` of ``n`` is centred at
            ``r_i = (sqrt(r_inner) + (i + 1/2) (sqrt(r_outer) - sqrt(r_inner)) / n)**2``. Values may be astropy
            Quantities (surface densities in MU / DU**2, distances in DU).
        **kwargs: Any
            ``verbose``.

        Raises
        ------
        ValueError
            If Ringmoons is not enabled, the simulation has no central body, a setting the ring needs is missing, the
            distribution type is unknown or a key is missing, or the grid is empty or inverted.
        TypeError
            For the arguments that are now Ringmoons settings (``r_p``, ``m_p``, ``albedo``, ...).

        Notes
        -----
        Edges of the grid that are not set are resolved here (0.99 times the central body's radius and 1.2 times the
        fluid Roche limit) and stored in the settings, so the parameter file says where the ring was put.
        """
        verbose = kwargs.pop("verbose", self.verbose)
        settings_now = {
            "r_p": "particle_radius",
            "m_p": "particle_density",
            "albedo": "albedo",
            "emissivity": "emissivity",
            "rot_k": "rot_k",
            "gamma": "gamma",
        }
        moved = [k for k in kwargs if k in settings_now]
        if moved:
            hint = ", ".join(f"{k} -> {settings_now[k]}" for k in moved)
            raise TypeError(
                f"add_ring no longer takes {', '.join(moved)}: the particles are Ringmoons settings. Use "
                f"sim.ringmoons.set_parameter ({hint}; m_p is now given as a density)."
            )
        retired = [k for k in kwargs if k in ("obliquity", "a_pl", "Y_21", "delta")]
        if retired:
            raise TypeError(
                f"add_ring no longer takes {', '.join(retired)}: the Yarkovsky-Schach torque takes the planet's obliquity "
                "and distance from the Sun, and the shadow, from the simulation itself. Give the Sun a luminosity in an "
                "external perturber simulation (add_external_perturbers; add_solar_system_body('Sun') sets it), and set "
                "the central body's spin axis."
            )
        if kwargs:
            raise TypeError(f"add_ring got unexpected argument(s) {', '.join(kwargs)}")

        if not self._uses_ringmoons:
            raise ValueError('add_ring needs the Ringmoons extension: sim.add_extension("ringmoons") first')
        if len(self.init_cond) == 0 or "Gmass" not in self.init_cond:
            raise ValueError("Simulation must have a central body to add a ring.")

        in_dist = [k for k in ("nbins", "r_inner", "r_outer") if k in mass_distribution]
        if in_dist:
            raise ValueError(
                f"mass_distribution no longer takes {', '.join(in_dist)}: the grid is set by "
                "sim.ringmoons.set_parameter (a power law's outer cutoff is the key 'edge')"
            )
        if "r" in mass_distribution:
            raise ValueError(
                "mass_distribution cannot give bin radii: the Ringmoons grid is evenly spaced in sqrt(r) between "
                "r_inner and r_outer"
            )
        dist_type = mass_distribution.get("type")
        required = {
            "powerlaw": ("alpha", "sigma0"),
            "gaussian": ("sigma0", "mu", "dev"),
            "arbitrary": ("sigma",),
        }
        if dist_type not in required:
            raise ValueError(_invalid_choice("mass_distribution['type']", dist_type, list(required)))
        missing = [key for key in required[dist_type] if key not in mass_distribution]
        if missing:
            raise ValueError(f"A {dist_type} mass_distribution needs the key(s) {', '.join(missing)}")
        system = self._unit_system()
        dist_units = {"sigma0": "MU / DU**2", "sigma": "MU / DU**2", "mu": "DU", "dev": "DU", "edge": "DU"}
        dist = {k: units.from_quantity(v, dist_units.get(k, "1"), system, k) for k, v in mass_distribution.items()}

        param = self.param
        if dist_type == "arbitrary":
            sigma = np.asarray(dist["sigma"], dtype=np.float64)
            if "RINGMOONS_NBINS" not in param:
                param["RINGMOONS_NBINS"] = int(sigma.size)
            elif sigma.size != param["RINGMOONS_NBINS"]:
                raise ValueError(f"sigma has {sigma.size} values, but the ring has nbins = {param['RINGMOONS_NBINS']} bins")
        needed = {"nbins": "RINGMOONS_NBINS", "particle_radius": "RINGMOONS_PARTICLE_RADIUS"}
        needed["particle_density"] = "RINGMOONS_PARTICLE_DENSITY"
        missing = [name for name, key in needed.items() if param.get(key) is None]
        if missing:
            raise ValueError(f"The ring needs the Ringmoons setting(s) {', '.join(missing)}: sim.ringmoons.set_parameter(...)")
        nbins = int(param["RINGMOONS_NBINS"])
        r_p = float(param["RINGMOONS_PARTICLE_RADIUS"])
        rho_p = float(param["RINGMOONS_PARTICLE_DENSITY"])
        m_p = rho_p * 4.0 / 3.0 * np.pi * r_p**3

        r_planet = self.init_cond.isel(name=0).radius.item()
        m_planet = self.init_cond.isel(name=0).mass.item()
        rho_planet = m_planet / (4.0 / 3.0 * np.pi * r_planet**3)
        frl = 2.456 * r_planet * (rho_planet / rho_p) ** (1.0 / 3.0)
        param.setdefault("RINGMOONS_R_INNER", 0.99 * r_planet)
        param.setdefault("RINGMOONS_R_OUTER", 1.2 * frl)
        r_inner = float(param["RINGMOONS_R_INNER"])
        r_outer = float(param["RINGMOONS_R_OUTER"])
        if nbins < 1 or not 0.0 < r_inner < r_outer:
            raise ValueError(f"A ring needs at least one bin and 0 < r_inner < r_outer (got {nbins}, {r_inner}, {r_outer})")

        # Bin centres evenly spaced in x = 2 sqrt(r), the variable of the Bath & Pringle model behind Ringmoons
        delta_x = (2 * np.sqrt(r_outer) - 2 * np.sqrt(r_inner)) / nbins
        r = (0.5 * (2 * np.sqrt(r_inner) + delta_x * (np.arange(nbins) + 0.5))) ** 2

        if dist_type == "powerlaw":
            edge = float(dist.get("edge", frl))
            inside = (r > r_planet) & (r <= edge)
            sigma = np.where(inside, dist["sigma0"] * (r / r_planet) ** dist["alpha"], 0.0)
        elif dist_type == "gaussian":
            sigma = np.where(r > r_planet, dist["sigma0"] * np.exp(-((r - dist["mu"]) ** 2) / (2 * dist["dev"] ** 2)), 0.0)

        time = np.array([param["TSTART"]])
        data: dict[str, Any] = {
            "r": (["time", "ringbin"], [r]),
            "sigma": (["time", "ringbin"], [sigma]),
            "r_p": (["time", "ringbin"], [np.full_like(sigma, r_p)]),
            "m_p": (["time", "ringbin"], [np.full_like(sigma, m_p)]),
            "r_inner": ([], r_inner),
            "r_outer": ([], r_outer),
        }
        if param.get("YARKOVSKY_SCHACH"):
            thermal = {"albedo": "RINGMOONS_ALBEDO", "emissivity": "RINGMOONS_EMISSIVITY", "rot_k": "RINGMOONS_ROT_K"}
            thermal["gamma"] = "RINGMOONS_GAMMA"
            missing = [name for name, key in thermal.items() if param.get(key) is None]
            if missing:
                raise ValueError(
                    "The Yarkovsky-Schach torque needs the Ringmoons setting(s) "
                    f"{', '.join(missing)}: sim.ringmoons.set_parameter(...)"
                )
            data.update({name: ([], np.float64(param[key])) for name, key in thermal.items()})
        dsnew = xr.Dataset(data, coords={"time": time, "ringbin": np.arange(nbins)})

        if param["OUT_TYPE"] in {"NETCDF_DOUBLE", "ARROW", "ARROW_DOUBLE"}:
            dsnew = io.fix_types(dsnew, ftype=np.float64)
        elif param["OUT_TYPE"] in {"NETCDF_FLOAT", "ARROW_FLOAT"}:
            dsnew = io.fix_types(dsnew, ftype=np.float32)

        self.ring = dsnew
        _log.info(f"Added a 1D eulerian ring with {nbins} bins to the simulation.", verbose)

        return

    def calc_Yarkovsky_direction_matrix_Y_21(
        self,
        nbins: int,
        rmag: npt.ArrayLike,
        albedo: float,
        emissivity: float,
        gamma: float,
        source_distance: float | None = None,
        luminosity: float | None = None,
    ) -> npt.NDArray[np.float64]:
        """
        The (2, 1) element of the Yarkovsky direction matrix for ring particles, ``Y_21 = -sin(zeta)``, as the solver
        computes it at each step.

        ``zeta`` is the thermal lag angle of Veras et al. (2015) and Ferich et al. (2022) for a particle heated once per
        orbit around the planet, at ``source_distance`` from the light source, for particles with no spin on prograde
        orbits. It is computed by the compiled solver (``swiftest.core.radiation_seasonal_lag``).

        Parameters
        ----------
        nbins : int
            Number of ring bins (kept for compatibility; the length of ``rmag`` sets the result's length)
        rmag : array-like of float
            Distance of each bin from the planet, in simulation distance units (DU)
        albedo : float
            Bond albedo of the ring particles
        emissivity : float
            Emissivity of the ring particles
        gamma : float
            Thermal inertia of the ring particles, in simulation units (MU / TU**(5/2))
        source_distance : float
            Distance of the planet from the light source, in DU. Required.
        luminosity : float
            Luminosity of the source in simulation units (MU DU**2 / TU**3). Required.

        Returns
        -------
        Y_21 : ndarray of float
            One value per bin, between -1 and 0

        Raises
        ------
        ValueError
            If ``source_distance`` or ``luminosity`` is not given.
        """
        if luminosity is None:
            raise ValueError(
                "Y_21 depends on the luminosity of the light source: pass luminosity in simulation units (the solver "
                "takes it from the luminous bodies of the simulation)"
            )
        if source_distance is None:
            raise ValueError(
                "Y_21 depends on the distance from the light source: pass source_distance (the solver takes it from the "
                "simulation at each step)"
            )
        si = units.UnitSystem(1.0, 1.0, 1.0)
        sim_units = units.UnitSystem(self.MU2KG, self.DU2M, self.TU2S)
        sigma = constants.SB_SIGMA * si.factor_to("MU / TU**3", sim_units)  # W m**-2 K**-4, with K kept as is
        r = np.atleast_1d(np.asarray(rmag, dtype=np.float64))
        gm = float(self._first_frame()["Gmass"].isel(name=0).values)
        period = 2.0 * np.pi * np.sqrt(r**3 / gm)
        zeta = _compiled.load().radiation_seasonal_lag(
            float(luminosity), float(sigma), float(emissivity), float(gamma), float(albedo), period, float(source_distance)
        )
        return -np.sin(zeta)

    def _central_body_radius(self) -> float:
        """The central body's radius, in DU."""
        frame = self.init_cond.isel(name=0)
        if "time" in frame.dims:
            frame = frame.isel(time=0)
        return float(np.asarray(frame.radius.values))

    def calc_planet_shadow_width(self, r: npt.ArrayLike, obliquity: float) -> npt.NDArray[np.float64]:
        """
        The angular width of the planet's shadow seen from a ring particle, as used by the eclipse (Yarkovsky-Schach)
        force, averaged over the planet's orbit around the Sun.

        A particle at distance ``r`` in the planet's equatorial plane sees the shadow subtend ``delta``, with
        ``sin(delta/2) = sqrt((rho**2 - sin(beta)**2) / (1 - sin(beta)**2))``, where ``rho = R / r`` and ``beta`` is the
        Sun's declination over the ring plane, ``sin(beta) = sin(obliquity) sin(lambda)`` at solar longitude
        ``lambda``. Where ``sin(beta) > rho`` the particle is not shadowed. The eclipse torque is linear in
        ``sin(delta/2)``, so it is that quantity which is averaged over a circular orbit (uniform ``lambda``), by
        Gauss-Legendre quadrature, and the width returned is ``2 asin`` of the average.

        Parameters
        ----------
        r : array-like of float
            Distance of each ring bin from the planet, in simulation distance units (DU)
        obliquity : float
            The planet's obliquity, in radians

        Returns
        -------
        delta : ndarray of float
            Orbit-averaged shadow width of each bin, in degrees. Bins inside the planet get 0, and a bin at the planet's
            surface 180.

        Notes
        -----
        The solver does not use this average: it takes the shadow at each step from the planet's spin axis and the
        position of each light source, with the source as a disk. This year average, for a point source on a circular
        orbit, is for checks and plots, and is computed by the compiled solver
        (``swiftest.core.radiation_shadow_orbit_average``). Bins inside ``r = R / sin(obliquity)`` are shadowed for the
        whole orbit; bins outside it only near the equinoxes, so their average falls off as
        ``rho**2 / (2 sin(obliquity))`` far from the planet.

        This is the shadow's geometry alone. The torque also carries the projection of the source direction onto the
        ring plane, ``cos(beta)`` (``sin(theta_0)`` of Vokrouhlicky et al. 2007, Eq. 51), which the solver applies at
        each step (``swiftest.core.radiation_eclipse_factor``).
        """
        radius = float(self._central_body_radius())
        r = np.asarray(r, dtype=np.float64)
        inside = r < radius
        rho = np.where(inside, 1.0, radius / np.where(inside, radius, r))
        sin_half = _compiled.load().radiation_shadow_orbit_average(rho, np.sin(abs(float(obliquity))))
        return np.rad2deg(np.where(inside, 0.0, 2.0 * np.arcsin(np.clip(sin_half, 0.0, 1.0))))

    def _vec2xr(
        self,
        name: str | npt.ArrayLike,
        id: int | npt.ArrayLike | None = None,
        a: float | npt.ArrayLike | None = None,
        e: float | npt.ArrayLike | None = None,
        inc: float | npt.ArrayLike | None = None,
        capom: float | npt.ArrayLike | None = None,
        omega: float | npt.ArrayLike | None = None,
        capm: float | npt.ArrayLike | None = None,
        rh: npt.ArrayLike | None = None,
        vh: npt.ArrayLike | None = None,
        Gmass: float | npt.ArrayLike | None = None,
        mass: float | npt.ArrayLike | None = None,
        radius: float | npt.ArrayLike | None = None,
        rhill: float | npt.ArrayLike | None = None,
        rot: npt.ArrayLike | None = None,
        rotphase: float | None = None,
        Ip: npt.ArrayLike | None = None,
        attitude: npt.ArrayLike | None = None,
        j2rp2: float | npt.ArrayLike | None = None,
        j4rp4: float | npt.ArrayLike | None = None,
        c_lm: npt.ArrayLike | None = None,
        time: npt.ArrayLike | None = None,
        albedo: float | list[float] | npt.NDArray[np.float64] | None = None,
        emissivity: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot_k: float | list[float] | npt.NDArray[np.float64] | None = None,
        gamma: float | list[float] | npt.NDArray[np.float64] | None = None,
        heat_capacity: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        Q: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_time_lag: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_fluid: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_elastic: float | list[float] | npt.NDArray[np.float64] | None = None,
        relaxation_time: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_mode: list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        friction_yield: float | list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        core_inertia: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_friction: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        frozen_inertia: list[float] | npt.NDArray[np.float64] | None = None,
        luminosity: float | list[float] | npt.NDArray[np.float64] | None = None,
        byorp_accel: float | list[float] | npt.NDArray[np.float64] | None = None,
        density: float | list[float] | npt.NDArray[np.float64] | None = None,
        tau_a: float | list[float] | npt.NDArray[np.float64] | None = None,
        **kwargs: Any,
    ) -> xr.Dataset:
        """
        Converts and stores the variables of all bodies in an xarray dataset.

        Parameters
        ----------
        param : dict
            Swiftest simulation parameters.
        name : str or array-like of str
            Name or names of bodies. Bodies are indexed by name, so these must be unique
        id : int or array-like of int, optional
            Unique id values.
        a : float or array-like of float, optional
            semimajor axis for param['IN_FORM'] == "EL"
        e : float or array-like of float, optional
            eccentricity  for param['IN_FORM'] == "EL"
        inc : float or array-like of float, optional
            inclination for param['IN_FORM'] == "EL"
        capom : float or array-like of float, optional
            longitude of periapsis for param['IN_FORM'] == "EL"
        omega : float or array-like of float, optional
            argument of periapsis for param['IN_FORM'] == "EL"
        capm : float or array-like of float, optional
            mean anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``f``)
        f : float or array-like of float, optional
            true anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``capm``)
        rh : (n,3) array-like of float, optional
            Position vector array.
        vh : (n,3) array-like of float, optional
            Velocity vector array.
        Gmass : float or array-like of float, optional
            G*mass values if these are massive bodies. If mass is passed, but Gmass is not, then Gmass is calculated from mass.
        mass : float or array-like of float, optional
            Mass values if these are massive bodies. If Gmass is passed, then mass is calculated from Gmass, regardless of whether mass is passed.
        radius : float or array-like of float, optional
            Radius values. A test particle given a radius carries physical properties (radius, density, the thermal
            properties and spin) for the non-gravitational forces; a radius of zero makes it a point. Its radius
            never gives it mass, gravity or collisions.
        density : float or array-like of float, optional
            Bulk density in MU / DU**3. Test particles with a positive radius need one. A massive body's density is
            otherwise the one its mass and radius imply.
        tau_a : float or array-like of float, optional
            Migration timescale of a test particle in TU: the e-folding time of its semimajor axis under the drag
            ``-v / (2 tau_a)``, relative to the central body. Positive moves it inward, negative outward; zero or NaN
            leaves it alone. Averaged over an orbit, the drag leaves the eccentricity unchanged, and it never tilts the
            orbit. Test particles only.
        rhill : float or array-like of float, optional
            Hill's radius values if these are massive bodies
        rot:  (n,3) array-like of float, optional
            Rotation rate vectors if these are massive bodies with rotation enabled in deg/TU
        rotphase : float
            rotational phase angle of the central body in degrees
        Ip: (n,3) array-like of flaot, optional
            Principal axes moments of inertia vectors if these are massive bodies with rotation enabled. This can be used
            instead of passing Ip1, Ip2, and Ip3 separately
        j2rp2 : float or array-like of float, optional
            J_2R^2 value for the body
        j4rp4 : float or array-like of float, optional
            J_4R^4 value for the body
        c_lm : (2, lmax + 1, lmax + 1) array of floats, optional
            Spherical Harmonics coefficients; lmax = max spherical harmonics order
        albedo : float or array-like of float, optional
            Albedo values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        emissivity : float or array-like of float, optional
            Emissivity values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        rot_k : float or array-like of float, optional
            Rotational efficiency for the VERAS Yarkovsky model. Ignored by VOKROUHLICKY.
        gamma : float or array-like of float, optional
            Thermal inertia sqrt(K rho C) of the surface, for the Yarkovsky force and the Yarkovsky-Schach torque, in system
            units (MU / TU**(5/2); the kelvin is left out). An astropy Quantity in J m^-2 K^-1 s^-1/2 is converted.
        heat_capacity : float or array-like of float, optional
            Specific heat capacity C of the body, for the thermal state of the Yarkovsky force, in system units
            (DU**2 / TU**2; the kelvin is left out). An astropy Quantity in J kg^-1 K^-1 is converted. With the body's
            bulk density it sets the volumetric heat capacity rho C, and with ``gamma`` the conductivity
            K = gamma**2 / (rho C). A body without one takes the simulation's ``yarkovsky_rho_cp`` (deprecated).
        k2 : float or array-like of float, optional
            Tidal love number k2
        Q : float or array-like of float, optional
            Tidal quality factor for the constant-Q model. Use zero to disable
            dissipation in this body.
        tidal_time_lag : float or array-like of float, optional
            Constant tidal time lag in simulation time units. A positive lag enables
            dissipation in this massive body when using tides and rotation.
        k2_fluid : float or array-like of float, optional
            Fluid (secular) Love number of a body with an attitude, the central body included, which makes its figure
            respond to its spin and to the tides of the other massive bodies as a Maxwell body (Correia et al. 2014): its
            inertia tensor is a frozen part plus a part that relaxes, with ``relaxation_time``, toward the hydrostatic
            shape. A body with one is left out of the constant-time-lag tides. A central body that responds carries its
            field as ``c_lm`` (its ``j2rp2`` and ``j4rp4`` become one), whose degree-2 terms follow its figure. For a
            uniform fluid body k2_fluid = 1.5. With ``k2_mode`` it is their sum with ``k2_elastic``, and need not be given.
        k2_elastic : float or array-like of float, optional
            Elastic Love number of such a body, the part of the response that is instantaneous, with
            0 <= k2_elastic <= k2_fluid. Default 0.
        relaxation_time : float or array-like of float, optional
            Maxwell relaxation time of such a body, in simulation time units. Zero makes it a fluid. Default 0. With
            ``k2_mode``, the time of each of its relaxation modes: ``(nmode,)`` for one body or ``(n, nmode)``.
        k2_mode : array-like of float, optional
            The Love number of each relaxation mode of a body whose figure responds, ``(nmode,)`` for one body or
            ``(n, nmode)`` (NaN pads a body with fewer), with its time in ``relaxation_time``. The Love number of the body
            is then k(s) = k2_elastic + sum of k2_mode / (1 + s relaxation_time), the form of any linear viscoelastic
            body, such as the layered Maxwell models of Gevorgyan, Matsuyama & Ragazzo (2023, MNRAS 523, 1822). One mode
            is the Maxwell body of ``k2_fluid`` and ``relaxation_time``.
        friction_yield : float or array-like of float, optional
            The yield of each mode of ``k2_mode`` that slips by friction instead of relaxing, ``(nmode,)`` for one body
            or ``(n, nmode)``, zero for a mode that relaxes; such a mode has no ``relaxation_time``. It is a spring in
            series with a slider (a Jenkins element): it holds while its share ``k2_mode / k2_fluid`` of the equilibrium
            figure departs from it by less than its yield, a size of the inertia tensor per mass times radius squared
            (Frobenius norm), and slides with it beyond that. The energy it takes does not depend on the frequency of the
            tide, and grows with its amplitude, as the granular friction in a rubble pile (Nimmo & Matsuyama 2019, Icarus
            321, 715); modes with a spread of yields make an Iwan model. A tide that sweeps less than the yield, such as
            a small libration, is not damped by it. Such a mode starts at the mean tide.
        core_inertia : float or array-like of float, optional
            Moment of inertia of a spherical fluid core of a body with an attitude whose figure responds, the central body
            included, per mass times radius squared. The core turns on its own inside the mantle, which alone rotates as a rigid body with the moments
            ``Ip`` less this, and the two are coupled by friction at their boundary (Ragazzo et al. 2022, CeMDA 134, 10).
            Default 0, no core.
        core_friction : float or array-like of float, optional
            Friction coefficient k_c of the core-mantle boundary per mass times radius squared, in inverse simulation time
            units: the torque on the core is k_c (w_mantle - w_core). Lunar laser ranging gives the Moon's as K / C times
            its C / (M R^2) (Williams et al. 2001, JGR 106, 27933). Default 0.
        core_rot : (3) or (n,3) array-like of float, optional
            Angular velocity of the core in the inertial frame, in degrees per simulation time unit. By default it starts
            turning with the mantle.
        frozen_inertia : (3,3) or (n,3,3) array-like of float, optional
            Frozen (fossil) part of the inertia tensor of such a body, per mass times radius squared, in its body frame.
            By default it is worked out at the start as the observed tensor (from ``Ip`` and ``c_lm``) less its
            response in the steady state of its spin and orbit, which for a body in synchronous rotation such as the Moon
            holds the mean tide in its frame. NaN leaves it so.
        byorp_accel : float or array-like of float, optional
            Signed, illumination-averaged BYORP acceleration (DU / TU**2) along the secondary's body-frame +y axis.
            A nonzero value requires a massive satellite with an attitude. Zero disables the force.
        luminosity : float or array-like of float, optional
            Luminosity of a massive body or the central body, in system units (MU DU**2 / TU**3). A body with a
            positive luminosity is a light source for the radiation forces, which take its position and radius from the
            simulation: for example the Sun, for the Yarkovsky-Schach torque on a planet's ring. Default 0.
        time : array of floats
            Time at start of simulation
        **kwargs : Any
            Additional keyword arguments. These are ignored.

        Returns
        -------
        ds : xr.Dataset
            Dataset containing the variables of all bodies passed in kwargs
        """
        # Validate the inputs
        if name is None or len(name) == 0:
            raise ValueError("Name must be passed")

        if isinstance(name, str):
            nbody = 1
        else:
            nbody = len(name)

        scalar_dims = ["name"]
        vector_dims = ["name", "space"]
        space_coords = np.array(["x", "y", "z"])

        vector_vars = ["rh", "vh", "Ip", "rot", "core_rot"]
        scalar_vars = [
            "id",
            "a",
            "e",
            "inc",
            "capom",
            "omega",
            "capm",
            "mass",
            "Gmass",
            "radius",
            "density",
            "tau_a",
            "rhill",
            "j2rp2",
            "j4rp4",
            "rotphase",
            "albedo",
            "emissivity",
            "rot_k",
            "gamma",
            "heat_capacity",
            "k2",
            "tidal_time_lag",
            "k2_fluid",
            "k2_elastic",
            "core_inertia",
            "core_friction",
            "Q",
            "luminosity",
            "byorp_accel",
        ]
        sph_vars = ["c_lm"]
        time_vars = [
            "status",
            "rh",
            "vh",
            "Ip",
            "rot",
            "core_rot",
            "a",
            "e",
            "inc",
            "capom",
            "omega",
            "capm",
            "mass",
            "Gmass",
            "radius",
            "density",
            "tau_a",
            "rhill",
            "j2rp2",
            "j4rp4",
            "rotphase",
            "c_lm",
            "attitude",
        ]

        if "ROTATION" in self.param and self.param["ROTATION"]:
            if rot is None and Gmass is not None:
                rot = np.zeros((nbody, 3))
            if Ip is None and Gmass is not None:
                Ip = np.full((nbody, 3), 0.4)
            if rotphase is None and Gmass is not None:
                rotphase = np.zeros(nbody)

        if time is None:
            if "time" in self.init_cond:
                time = self.init_cond["time"].values[-1:]
            else:
                time = np.array([0.0])

        if Gmass is not None:
            Gmass[np.isnan(Gmass)] = 0.0
            mass = Gmass / self.GU
        elif mass is not None:
            mass[np.isnan(mass)] = 0.0
            Gmass = mass * self.GU
        else:
            mass = np.zeros(nbody)
            Gmass = np.zeros(nbody)

        valid_vars = vector_vars + scalar_vars + sph_vars + ["time", "id"]

        input_vars = {k: v for k, v in locals().items() if k in valid_vars and v is not None}

        data_vars = {k: (scalar_dims, v) for k, v in input_vars.items() if k in scalar_vars}
        data_vars.update({k: (vector_dims, v) for k, v in input_vars.items() if k in vector_vars})
        ds = xr.Dataset(
            data_vars=data_vars,
            coords={
                "name": (["name"], name),
                "space": (["space"], space_coords),
            },
        )
        if attitude is not None:
            ds["attitude"] = xr.DataArray(
                np.asarray(attitude, dtype=np.float64),
                dims=["name", "quaternion"],
                coords={"name": name, "quaternion": ["q0", "q1", "q2", "q3"]},
            )
        for var, values in (("k2_mode", k2_mode), ("relaxation_time", relaxation_time), ("friction_yield", friction_yield)):
            if values is not None:
                values = np.asarray(values, dtype=np.float64).reshape(len(name), -1)
                ds[var] = xr.DataArray(
                    values,
                    dims=["name", "relaxation_mode"],
                    coords={"name": name, "relaxation_mode": np.arange(values.shape[1])},
                )
        if frozen_inertia is not None:
            ds["frozen_inertia"] = xr.DataArray(
                np.asarray(frozen_inertia, dtype=np.float64),
                dims=["name", "inertia_row", "inertia_col"],
                coords={"name": name, "inertia_row": ["x", "y", "z"], "inertia_col": ["x", "y", "z"]},
            )
        if c_lm is not None:
            coeff = np.asarray(c_lm, dtype=float)
            if coeff.ndim == 3:
                coeff = np.broadcast_to(coeff, (nbody, *coeff.shape))
            if coeff.ndim != 4 or coeff.shape[:2] != (nbody, 2) or coeff.shape[2] != coeff.shape[3]:
                raise ValueError("c_lm must have shape (2, lmax+1, lmax+1) or (nbody, 2, lmax+1, lmax+1)")
            ds["c_lm"] = xr.DataArray(
                coeff,
                dims=["name", "sign", "l", "m"],
                coords={"name": name, "sign": [1, -1], "l": np.arange(coeff.shape[2]), "m": np.arange(coeff.shape[3])},
            )

        time_vars = [v for v in time_vars if v in ds]
        for v in time_vars:
            ds[v] = ds[v].expand_dims(dim={"time": 1}, axis=0).assign_coords({"time": time})

        return ds

    def _attribute_central_gravity(self) -> None:
        """Associate scalar gravity fields from older datasets with their central body."""
        if "id" not in self.init_cond:
            return
        for key in ("j2rp2", "j4rp4", "c_lm"):
            if key in self.init_cond and not {"name", "id"} & set(self.init_cond[key].dims):
                self.init_cond[key] = self.init_cond[key].where(self.init_cond["id"] == 0)

    def _place_new_bodies(self, ds: xr.Dataset, default_named: bool = False) -> tuple[xr.Dataset, str, xr.DataArray]:
        """
        Give new bodies their ids, particle types and, if asked, default names: the one place that does so.

        The most massive body of the old and new bodies together is the central body, with id 0. New bodies take the
        ids after the largest id in use. When a new body displaces the central body, the old central body takes the id
        the new one would have had (and, if it was named ``Body0``, is renamed to match its new id). New bodies without
        names are named ``Body{id}`` from their final ids.

        Parameters
        ----------
        ds : xr.Dataset
            The new bodies, indexed by name.
        default_named : bool, default False
            Name the new bodies ``Body{id}``.

        Returns
        -------
        ds : xr.Dataset
            The new bodies with ids, particle types and names.
        cbname : str
            The name of the central body, which is old or new.
        GMcb : xr.DataArray
            The central body's G*mass.

        Raises
        ------
        ValueError
            If there is no central body, or a default name is already in use.
        """
        self._attribute_central_gravity()
        # Make sure neither the old nor the new Dataset is indexed by id, as these will shift
        if "id" in ds.dims:
            ds = ds.swap_dims({"id": "name"})
        if "id" in self.init_cond.dims:
            self.init_cond = self.init_cond.swap_dims({"id": "name"})

        have_old = "id" in self.init_cond and self.init_cond.id.sizes["name"] > 0
        nnew = ds.sizes["name"]
        first_id = int(self.init_cond.id.max()) + 1 if have_old else 1  # 0 is kept for the central body

        def heaviest(d: xr.Dataset) -> tuple[int, float] | None:
            if "Gmass" not in d or d.sizes["name"] == 0:
                return None
            gm = np.nan_to_num(d["Gmass"].isel(time=0).values, nan=0.0)
            i = int(np.argmax(gm))
            return i, float(gm[i])

        new_big = heaviest(ds)
        old_big = heaviest(self.init_cond) if have_old else None
        if new_big is None and old_big is None:
            raise ValueError("No central body found in either the old or new Dataset")

        ids = np.arange(first_id, first_id + nnew, dtype=int)
        cb_is_new = new_big is not None and (old_big is None or new_big[1] > old_big[1])
        if new_big is not None and cb_is_new:
            displaced_id = ids[new_big[0]]
            if old_big is None:
                # The first bodies: the central body takes 0 and the rest follow in order
                ids = np.where(ids > displaced_id, ids - 1, ids)
            else:
                old_names = self.init_cond["name"].values
                old_cb = str(old_names[old_big[0]])
                self.init_cond["id"].loc[{"name": old_cb}] = displaced_id
                if old_cb == "Body0":
                    renamed = f"Body{displaced_id}"
                    self.init_cond = self.init_cond.assign_coords(name=[renamed if str(n) == old_cb else str(n) for n in old_names])
                    _log.info(f"The central body Body0 is now {renamed}: a heavier body becomes the central body", self.verbose)
            ids[new_big[0]] = 0
        ds["id"] = xr.DataArray(ids, dims="name")

        if default_named:
            names = [f"Body{i}" for i in ids]
            if "name" in self.init_cond:
                taken = sorted(set(names) & {str(n) for n in self.init_cond.name.values})
                if taken:
                    raise ValueError(f"These names are already in use: {', '.join(taken)}. Pass name to add_body.")
            ds = ds.assign_coords(name=names)

        ds = self._set_particle_type(ds)
        if cb_is_new and "particle_type" in self.init_cond:
            self.init_cond = self._set_particle_type(self.init_cond)  # the old central body is no longer central

        cb_ds = ds if cb_is_new else self.init_cond
        cbname = str(cb_ds["name"].values[int(np.argmax(cb_ds["id"].values == 0))])
        return ds, cbname, cb_ds["Gmass"].sel(name=cbname)

    def _set_particle_type(self, ds: xr.Dataset) -> xr.Dataset:
        """
        Sets the particle type based on the values of Gmass.

        Parameters
        ----------
        ds : xr.Dataset
            Dataset to evaluate

        Returns
        -------
        ds : xr.Dataset
            Dataset with updated particle type values.
        """
        from .constants import (
            CB_TYPE_NAME,
            PL_TINY_TYPE_NAME,
            PL_TYPE_NAME,
            TP_TYPE_NAME,
        )

        if "Gmass" in ds:
            Gmass = ds.isel(time=0).Gmass
            ds["particle_type"] = xr.where(
                ds["id"] == 0,
                CB_TYPE_NAME,
                xr.where(np.isnan(Gmass) | (Gmass == 0.0), TP_TYPE_NAME, PL_TYPE_NAME),
            )
            if self._in_symba_family and "GMTINY" in self.param and self.param["GMTINY"] is not None:
                ds["particle_type"] = xr.where(
                    (ds["particle_type"] == PL_TYPE_NAME) & (Gmass < self.param["GMTINY"]),
                    PL_TINY_TYPE_NAME,
                    ds["particle_type"],
                )
        else:
            ds["particle_type"] = xr.full_like(ds["name"], TP_TYPE_NAME, dtype="<U32")
        return ds

    def _get_nvals(self, ds: xr.Dataset) -> xr.Dataset:
        """
        Computes the values of ntp, npl, and nplm.

        Parameters
        ----------
        ds : xr.Dataset
            Dataset to evaluate

        Returns
        -------
        ds : xr.Dataset
            Dataset with updated values of ntp, npl, and nplm values.
        """
        if "name" in ds.dims:
            count_dim = "name"
        elif "id" in ds.dims:
            count_dim = "id"
        else:
            raise ValueError("The dataset has neither a name nor an id dimension")

        if "particle_type" not in ds:
            ds = self._set_particle_type(ds)

        if "Gmass" in ds:
            Gmass = ds.Gmass
            ds["ntp"] = Gmass.where((ds.id != 0) & (~np.isnan(Gmass) & (Gmass == 0.0))).count(dim=[count_dim])
            ds["npl"] = Gmass.where((ds.id != 0) & (~np.isnan(Gmass) & (Gmass > 0.0))).count(dim=[count_dim])
            if self._in_symba_family and "GMTINY" in self.param and self.param["GMTINY"] is not None:
                ds["nplm"] = Gmass.where((ds.id != 0) & (~np.isnan(Gmass) & (Gmass >= self.param["GMTINY"]))).count(dim=[count_dim])
        else:
            ds["ntp"] = ds.id.where(ds.id != 0).count(dim=[count_dim])
            ds["npl"] = xr.zeros_like(ds["ntp"])
            if self._in_symba_family and "GMTINY" in self.param and self.param["GMTINY"] is not None:
                ds["nplm"] = xr.zeros_like(ds["ntp"])
        return ds

    def _get_valid_body_list(
        self,
        name: str | list[str] | npt.NDArray[np.str_] | None = None,
        id: int | list[int] | npt.NDArray[np.int_] | None = None,
    ):
        """
        Returns a list of valid body names in the dataset given the input name or id.

        Parameters
        ----------
        name : str or array-like of str, optional
            Name or names of bodies to select
        id : int or array-like of int, optional
            Id value or values of bodies to select

        Returns
        -------
        name : list of str
            List of valid body names

        Raises
        ------
        KeyError
            If a name or id is not in the simulation.
        """
        if name is None and id is None:
            raise ValueError("You must pass either name or id as arguments")
        if name is not None and id is not None:
            raise ValueError("You must pass only name or id as arguments, but not both")

        existing_names = self.init_cond.name.values.tolist() if "name" in self.init_cond.dims else []
        if name is not None:
            name = [str(n) for n in _as_list(name)]
            missing = [n for n in name if n not in existing_names]
            if missing:
                raise KeyError(f"No bodies named {', '.join(missing)} in the simulation")
        else:
            id = [int(i) for i in _as_list(id)]
            existing_ids = self.init_cond.id.values.tolist() if existing_names else []
            id_to_name = dict(zip(existing_ids, existing_names, strict=True))
            missing_ids = [str(i) for i in id if i not in id_to_name]
            if missing_ids:
                raise KeyError(f"No bodies with id {', '.join(missing_ids)} in the simulation")
            name = [id_to_name[i] for i in id]

        return name

    def remove_body(
        self,
        name: str | list[str] | npt.NDArray[np.str_] | None = None,
        id: int | list[int] | npt.NDArray[np.int_] | None = None,
    ):
        """
        Removes a body (test particle or massive body) from the internal Dataset.

        This method will update `data` and `init_cond` attributes with the body or bodies removed.

        Only `name` or `id` may be passed, but not both.

        Parameters
        ----------
        name : str or array-like of str, optional
            Name or names of bodies to remove.
        id : int or array-like of int, optional
            Id value or values of bodies to removed.

        Returns
        -------
        None

        Raises
        ------
        KeyError
            If a name or id is not in the simulation. Nothing is removed.
        """
        names = self._get_valid_body_list(name=name, id=id)
        keepnames = [n for n in self.init_cond.name.values if n not in names]
        if len(keepnames) == 0:
            _warn.warn("remove_body removed every body from the simulation")

        removing_central_body = np.any(self.init_cond.id.sel(name=names) == 0)
        for body_id in np.ravel(self.init_cond.id.sel(name=names).values):
            self.shapes.pop(int(body_id), None)
        self._attribute_central_gravity()
        self.init_cond = self.init_cond.sel(name=keepnames)
        if removing_central_body and "Gmass" in self.init_cond and np.any(self.init_cond.Gmass.isel(time=0) > 0):
            self._set_central_body()

        self.init_cond = self._get_nvals(self.init_cond)

        return

    def modify_body(
        self,
        name: str | list[str] | npt.NDArray[np.str_] | None = None,
        id: int | list[int] | npt.NDArray[np.int_] | None = None,
        new_id: int | list[int] | npt.NDArray[np.int_] | None = None,
        a: float | list[float] | npt.NDArray[np.float64] | None = None,
        e: float | list[float] | npt.NDArray[np.float64] | None = None,
        inc: float | list[float] | npt.NDArray[np.float64] | None = None,
        capom: float | list[float] | npt.NDArray[np.float64] | None = None,
        omega: float | list[float] | npt.NDArray[np.float64] | None = None,
        capm: float | list[float] | npt.NDArray[np.float64] | None = None,
        f: float | list[float] | npt.NDArray[np.float64] | None = None,
        rh: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        vh: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        mass: float | list[float] | npt.NDArray[np.float64] | None = None,
        Gmass: float | list[float] | npt.NDArray[np.float64] | None = None,
        radius: float | list[float] | npt.NDArray[np.float64] | None = None,
        rhill: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        Ip: list[float] | npt.NDArray[np.float64] | None = None,
        attitude: list[float] | npt.NDArray[np.float64] | Rotation | None = None,
        rotphase: float | list[float] | npt.NDArray[np.float64] | None = None,
        j2rp2: float | list[float] | npt.NDArray[np.float64] | None = None,
        j4rp4: float | list[float] | npt.NDArray[np.float64] | None = None,
        c_lm: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        albedo: float | list[float] | npt.NDArray[np.float64] | None = None,
        emissivity: float | list[float] | npt.NDArray[np.float64] | None = None,
        rot_k: float | list[float] | npt.NDArray[np.float64] | None = None,
        gamma: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        Q: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_time_lag: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_fluid: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_elastic: float | list[float] | npt.NDArray[np.float64] | None = None,
        relaxation_time: float | list[float] | npt.NDArray[np.float64] | None = None,
        k2_mode: list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        friction_yield: float | list[float] | list[list[float]] | npt.NDArray[np.float64] | None = None,
        rheology: str | None = None,
        q_over_k2: float | list[float] | npt.NDArray[np.float64] | None = None,
        tidal_band: list[float] | npt.NDArray[np.float64] | None = None,
        core_inertia: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_friction: float | list[float] | npt.NDArray[np.float64] | None = None,
        core_rot: list[float] | list[npt.NDArray[np.float64]] | npt.NDArray[np.float64] | None = None,
        frozen_inertia: list[float] | npt.NDArray[np.float64] | None = None,
        luminosity: float | list[float] | npt.NDArray[np.float64] | None = None,
        byorp_accel: float | list[float] | npt.NDArray[np.float64] | None = None,
        align_to_central_body_rotation: bool = False,
        framenum: int | None = None,
        *,
        obliquity: npt.ArrayLike | None = None,
        precession_angle: npt.ArrayLike | None = None,
        rotation_period: npt.ArrayLike | None = None,
        density: float | list[float] | npt.NDArray[np.float64] | None = None,
        tau_a: float | list[float] | npt.NDArray[np.float64] | None = None,
        surface_flux: float | list[float] | npt.NDArray[np.float64] | None = None,
        heat_capacity: float | list[float] | npt.NDArray[np.float64] | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Modifies an existing body in the internal Dataset given a new value of either the orbital elements or cartesian state vectors, or the physical property of the body (mass, radius, etc).

        Input all angles in degrees and dimensions in the units defined in the current Simulation instance. Currently, this will only modify the last entry of the body in the time dimension.  This method will update the data attribute with the modified body or bodies added to the existing Dataset.

        Parameters
        ----------
        name : str or array-like of str, optional
            Name or names of bodies to modify.
        id : int or array-like of int, optional
            Id value or values of bodies to modify. Only one of name or id may be passed, but not both.
        a : float or array-like of float, optional
            semimajor axis for param['IN_FORM'] == "EL"
        e : float or array-like of float, optional
            eccentricity  for param['IN_FORM'] == "EL"
        inc : float or array-like of float, optional
            inclination for param['IN_FORM'] == "EL"
        capom : float or array-like of float, optional
            longitude of ascending node for param['IN_FORM'] == "EL"
        omega : float or array-like of float, optional
            argument of periapsis for param['IN_FORM'] == "EL"
        capm : float or array-like of float, optional
            mean anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``f``)
        f : float or array-like of float, optional
            true anomaly in degrees for param['IN_FORM'] == "EL" (mutually exclusive with ``capm``)
        rh : (n,3) array-like of float, optional
            Position vector array.
        vh : (n,3) array-like of float, optional
            Velocity vector array.
        mass : float or array-like of float, optional
            mass values if these are massive bodies (only one of mass or Gmass can be passed)
        Gmass : float or array-like of float, optional
            G*mass values if these are massive bodies (only one of mass or Gmass can be passed)
        radius : float or array-like of float, optional
            Radius values. A test particle given a radius carries physical properties (radius, density, the thermal
            properties and spin) for the non-gravitational forces; a radius of zero makes it a point. Its radius
            never gives it mass, gravity or collisions.
        density : float or array-like of float, optional
            Bulk density in MU / DU**3. Test particles with a positive radius need one. A massive body's density is
            otherwise the one its mass and radius imply.
        tau_a : float or array-like of float, optional
            Migration timescale of a test particle in TU: the e-folding time of its semimajor axis under the drag
            ``-v / (2 tau_a)``, relative to the central body. Positive moves it inward, negative outward; zero or NaN
            leaves it alone. Averaged over an orbit, the drag leaves the eccentricity unchanged, and it never tilts the
            orbit. Test particles only.
        rhill : float or array-like of float, optional
            Hill's radius values if these are massive bodies
        rot : (3) or (n,3) array-like of float, optional
            Rotation rate vectors if these are massive bodies with rotation enabled.
        obliquity : float or array-like of float, optional
            Angle between the spin axis and the osculating orbit normal in degrees, in [0, 180].
        precession_angle : float or array-like of float, optional
            Angle of the projected spin axis in the orbital plane, in degrees from the ascending node
            toward the direction of orbital motion. Coplanar orbits use the simulation's positive x axis.
        rotation_period : float or array-like of float, optional
            Positive rotation period in simulation time units. Spin elements apply to orbiting massive
            bodies and cannot be combined with rot. Scalars apply to every selected body.
            Omitted elements retain their current values in the updated orbital plane. A body without
            spin requires a rotation period, and undefined angles default to zero when omitted.
        Ip : (3) or (n,3) array-like of float, optional
            Principal axes moments of inertia vectors if these are massive bodies with rotation enabled.
        attitude : (4) or (n,4) array-like of float, or scipy.spatial.transform.Rotation, optional
            Attitude quaternion (q0, q1, q2, q3) from the body frame to the inertial frame. A body with one
            rotates as a free rigid body (see :meth:`add_body`); NaN removes it.
        rotphase : float, optional
            rotation phase angle in degrees if these are massive bodies with rotation enabled
        j2rp2 : float, optional
            Non-normalized J2 values (e.g. J2*R**2, where R is the body radius) for a massive body (applied only while it is central)
        j4rp4 : float, optional
            Non-normalized J4 values (e.g. J4*R**4, where R is the body radius) for a massive body (applied only while it is central)
        c_lm : (2,l_max+1,l_max+1) array-like of float, optional
            Spherical harmonics coefficients for a massive body, 4-pi normalized as from pyshtools, with the body's radius as
            the reference radius, in its body frame. They apply while it is central, and to a massive body with an attitude
            at any time, whose field then pulls on the other bodies and is torqued by them.
        albedo : float or array-like of float, optional
            Albedo values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        emissivity : float or array-like of float, optional
            Emissivity values if these are massive bodies and the radiation (Yarkovsky, PR, YS, Rad Pressure) effects are being modeled.
        rot_k : float or array-like of float, optional
            Rotational efficiency for the VERAS Yarkovsky model. Ignored by VOKROUHLICKY.
        gamma : float or array-like of float, optional
            Thermal inertia sqrt(K rho C) of the surface, for the Yarkovsky force and the Yarkovsky-Schach torque, in system
            units (MU / TU**(5/2); the kelvin is left out). An astropy Quantity in J m^-2 K^-1 s^-1/2 is converted.
        k2 : float or array-like of float, optional
            Tidal love number k2
        Q : float or array-like of float, optional
            Tidal quality factor for the constant-Q model. Use zero to disable
            dissipation in this body.
        tidal_time_lag : float or array-like of float, optional
            Constant tidal time lag in simulation time units. Set to zero to turn
            off dissipation in this body.
        k2_fluid : float or array-like of float, optional
            Fluid (secular) Love number of a body with an attitude, the central body included, which makes its figure
            respond to its spin and to the tides of the other massive bodies as a Maxwell body (Correia et al. 2014): its
            inertia tensor is a frozen part plus a part that relaxes, with ``relaxation_time``, toward the hydrostatic
            shape. A body with one is left out of the constant-time-lag tides. A central body that responds carries its
            field as ``c_lm`` (its ``j2rp2`` and ``j4rp4`` become one), whose degree-2 terms follow its figure. For a
            uniform fluid body k2_fluid = 1.5. With ``k2_mode`` it is their sum with ``k2_elastic``, and need not be given.
        k2_elastic : float or array-like of float, optional
            Elastic Love number of such a body, the part of the response that is instantaneous, with
            0 <= k2_elastic <= k2_fluid. Default 0.
        relaxation_time : float or array-like of float, optional
            Maxwell relaxation time of such a body, in simulation time units. Zero makes it a fluid. Default 0. With
            ``k2_mode``, the time of each of its relaxation modes: ``(nmode,)`` for one body or ``(n, nmode)``.
        k2_mode : array-like of float, optional
            The Love number of each relaxation mode of a body whose figure responds, ``(nmode,)`` for one body or
            ``(n, nmode)`` (NaN pads a body with fewer), with its time in ``relaxation_time``. The Love number of the body
            is then k(s) = k2_elastic + sum of k2_mode / (1 + s relaxation_time), the form of any linear viscoelastic
            body, such as the layered Maxwell models of Gevorgyan, Matsuyama & Ragazzo (2023, MNRAS 523, 1822). One mode
            is the Maxwell body of ``k2_fluid`` and ``relaxation_time``.
        friction_yield : float or array-like of float, optional
            The yield of each mode of ``k2_mode`` that slips by friction instead of relaxing, ``(nmode,)`` for one body
            or ``(n, nmode)``, zero for a mode that relaxes; such a mode has no ``relaxation_time``. It is a spring in
            series with a slider (a Jenkins element): it holds while its share ``k2_mode / k2_fluid`` of the equilibrium
            figure departs from it by less than its yield, a size of the inertia tensor per mass times radius squared
            (Frobenius norm), and slides with it beyond that. The energy it takes does not depend on the frequency of the
            tide, and grows with its amplitude, as the granular friction in a rubble pile (Nimmo & Matsuyama 2019, Icarus
            321, 715); modes with a spread of yields make an Iwan model. A tide that sweeps less than the yield, such as
            a small libration, is not damped by it. Such a mode starts at the mean tide.
        rheology : str, optional
            A preset for the response of a body whose figure responds, in place of ``k2_elastic``, ``k2_mode`` and
            ``relaxation_time`` (``swiftest.rheology.rubble_pile_modes``). ``"rubble_pile"`` has the elastic Love number
            k2 = 1e-5 (R / 1 km) of Goldreich & Sari (2009, ApJ 691, 54) and the Q / k2 = 3e5 (R / 1 km) of binary
            asteroids (Nimmo & Matsuyama 2019, Eq. 8), flat over ``tidal_band``; ``"rubble_pile_excited"`` has the
            Q / k2 = 50 of a secondary in an excited spin state (Burnett et al. 2026, arXiv 2410.09266). It needs the
            body's ``radius``, and its ``rot`` unless ``tidal_band`` is given.
        q_over_k2 : float or array-like of float, optional
            Q / k2 of a ``rheology`` preset in place of its own.
        tidal_band : (2) or (n,2) array-like of float, optional
            The shortest and longest forcing periods over which a ``rheology`` preset has a flat Q, in simulation time
            units. Default from 0.1 to 10 times the spin period.
        core_inertia : float or array-like of float, optional
            Moment of inertia of a spherical fluid core of a body with an attitude whose figure responds, the central body
            included, per mass times radius squared. The core turns on its own inside the mantle, which alone rotates as a rigid body with the moments
            ``Ip`` less this, and the two are coupled by friction at their boundary (Ragazzo et al. 2022, CeMDA 134, 10).
            Default 0, no core.
        core_friction : float or array-like of float, optional
            Friction coefficient k_c of the core-mantle boundary per mass times radius squared, in inverse simulation time
            units: the torque on the core is k_c (w_mantle - w_core). Lunar laser ranging gives the Moon's as K / C times
            its C / (M R^2) (Williams et al. 2001, JGR 106, 27933). Default 0.
        core_rot : (3) or (n,3) array-like of float, optional
            Angular velocity of the core in the inertial frame, in degrees per simulation time unit. By default it starts
            turning with the mantle.
        frozen_inertia : (3,3) or (n,3,3) array-like of float, optional
            Frozen (fossil) part of the inertia tensor of such a body, per mass times radius squared, in its body frame.
            By default it is worked out at the start as the observed tensor (from ``Ip`` and ``c_lm``) less its
            response in the steady state of its spin and orbit, which for a body in synchronous rotation such as the Moon
            holds the mean tide in its frame. NaN leaves it so.
        byorp_accel : float or array-like of float, optional
            Signed, illumination-averaged BYORP acceleration (DU / TU**2) along the secondary's body-frame +y axis.
            A nonzero value requires a massive satellite with an attitude. Zero disables the force.
        luminosity : float or array-like of float, optional
            Luminosity of a massive body or the central body, in system units (MU DU**2 / TU**3). A body with a
            positive luminosity is a light source for the radiation forces, which take its position and radius from the
            simulation: for example the Sun, for the Yarkovsky-Schach torque on a planet's ring. Default 0.
        surface_flux : float or array-like of float, optional
            Power the body emits per unit area of its surface, in system units (MU / TU**3), as an alternative to
            ``luminosity``, which it sets to 4 pi R**2 times this from the body's radius (given here or already set).
            For example a planet's infrared light, ``surface_flux=4.41 * u.W / u.m**2``.
        heat_capacity : float or array-like of float, optional
            Specific heat capacity C of the body, for the thermal state of the Yarkovsky force, in system units
            (DU**2 / TU**2; the kelvin is left out). An astropy Quantity in J kg^-1 K^-1 is converted. With the body's
            bulk density it sets the volumetric heat capacity rho C, and with ``gamma`` the conductivity
            K = gamma**2 / (rho C). A body without one takes the simulation's ``yarkovsky_rho_cp`` (deprecated).
        align_to_central_body_rotation : bool, default False
            If True, the cartesian coordinates will be aligned to the rotation pole of the central body. This is only valid for when
            rotation is enabled.
        framenum : int, optional
            Deprecated and ignored: the bodies are changed in :attr:`init_cond`, which has one frame. To change a body
            at an output frame, call :meth:`init_cond_from_frame` first.

        Returns
        -------
        None
            The bodies are added to (or changed in) :attr:`init_cond`.
        """
        from .constants import CB_TYPE_NAME

        verbose = kwargs.pop("verbose", self.verbose)
        _reject_unknown_kwargs("modify_body", kwargs, list(inspect.signature(self.modify_body).parameters))
        if framenum is not None:
            _warn.warn(
                "modify_body(framenum=...) is deprecated and ignored: it changes init_cond, which has one frame. Call "
                "init_cond_from_frame(framenum) first to change a body at an output frame.",
                DeprecationWarning,
            )
        framenum = -1

        # This allows us to re-use the same validation function for both add_body and modify_body
        arguments = locals().copy()
        arguments.pop("self")
        arguments = self._body_arguments_from_quantities(arguments)
        self._luminosity_from_surface_flux(arguments)
        spin_elements = {key: arguments.pop(key) for key in tool._SPIN_ELEMENT_NAMES}
        set_spin = any(value is not None for value in spin_elements.values())
        if set_spin and rot is not None:
            raise ValueError("Pass rot or spin elements, not both")
        raw_new_id = arguments.pop("new_id")
        arguments = self._validate_body_arguments(**arguments)
        name = arguments["name"]
        id = arguments["id"]

        # If both name and id are supplied without new_id, treat name as the selector and id as the new id value(s).
        if name is not None and id is not None and raw_new_id is None:
            _warn.warn(
                "modify_body(name=..., id=...) changing the id is deprecated; pass new_id=... instead",
                DeprecationWarning,
            )
            new_id_arr = np.asarray(id, dtype=np.int64)
            selector_id = None
        else:
            selector_id = id
            if raw_new_id is not None:
                new_id_arr = np.atleast_1d(np.asarray(raw_new_id, dtype=np.int64))
            else:
                new_id_arr = None

        modnames = self._get_valid_body_list(name=name, id=selector_id)
        if modnames is None or len(modnames) == 0:
            return
        name_str = ", ".join(modnames)
        _log.info(f"Modifying bodies: {name_str}", verbose)
        self._attribute_central_gravity()
        dsnew = self.init_cond.sel(name=modnames).isel(time=[framenum])

        if new_id_arr is not None:
            if len(new_id_arr) != len(modnames):
                raise ValueError(
                    f"Length of new_id ({len(new_id_arr)}) must match number of bodies being modified ({len(modnames)})."
                )
            if np.any(new_id_arr < 0):
                raise ValueError("Body id values must be non-negative integers.")
            if len(np.unique(new_id_arr)) != len(new_id_arr):
                raise ValueError("Duplicate id values are not allowed in modify_body.")

            cb_names = set()
            if "particle_type" in self.init_cond:
                pt0 = (
                    self.init_cond["particle_type"].isel(time=0)
                    if "time" in self.init_cond["particle_type"].dims
                    else self.init_cond["particle_type"]
                )
                cb_names = {str(n) for n in self.init_cond["name"].isel({pt0.dims[0]: pt0 == CB_TYPE_NAME}).values}
            for bname, nid in zip(modnames, new_id_arr.tolist(), strict=True):
                if bname in cb_names and nid != 0:
                    raise ValueError(f"Cannot change the central body '{bname}' id away from 0.")
                if bname not in cb_names and nid == 0:
                    raise ValueError(f"Cannot assign id=0 to non-central body '{bname}'.")

            modname_set = set(modnames)
            unchanged_ids = {
                int(existing_id)
                for existing_name, existing_id in zip(
                    self.init_cond.name.values.tolist(), self.init_cond.id.values.tolist(), strict=True
                )
                if existing_name not in modname_set
            }
            collisions = sorted(set(new_id_arr.tolist()) & unchanged_ids)
            if collisions:
                raise ValueError(f"Cannot assign id(s) {collisions}: already in use by other bodies in the simulation.")

        arguments["name"] = np.array(modnames)
        arguments["id"] = new_id_arr
        arguments["time"] = dsnew.time.values

        if arguments["f"] is not None:
            e_eff = arguments["e"] if arguments["e"] is not None else dsnew["e"].isel(time=0).values
            arguments["capm"] = self._f2capm(e_eff, arguments["f"])

        if arguments["c_lm"] is not None:
            if "j2rp2" in dsnew:
                dsnew["j2rp2"] = xr.full_like(dsnew["j2rp2"], np.nan)
            if "j4rp4" in dsnew:
                dsnew["j4rp4"] = xr.full_like(dsnew["j4rp4"], np.nan)
        if (arguments["j2rp2"] is not None or arguments["j4rp4"] is not None) and "c_lm" in dsnew:
            dsnew["c_lm"] = xr.full_like(dsnew["c_lm"], np.nan)

        dsmod = self._vec2xr(**arguments)
        if "Gmass" in dsnew and arguments["Gmass"] is None and arguments["mass"] is None:
            dsmod["Gmass"] = dsnew["Gmass"]
            dsmod["mass"] = dsnew["mass"]
        # _vec2xr gives a massive body a default spin, moments and rotational phase when rotation is on: keep the
        # body's own where they were not given (a change of mass alone would otherwise stop its spin)
        for var in ("rot", "Ip", "rotphase"):
            if arguments.get(var) is None and var in dsmod and var in dsnew:
                dsmod = dsmod.drop_vars(var)
        if "c_lm" in dsmod and "c_lm" in dsnew:
            coords = {dim: np.union1d(dsnew[dim], dsmod[dim]) for dim in ("l", "m")}
            dsnew = dsnew.reindex(coords)
        dsnew, dsmod = _union_relaxation_modes(dsnew, dsmod)
        dsnew.update(dsmod)
        if _params.radiation_effect(self.param, "YARKOVSKY"):
            self._check_yarkovsky_properties(dsnew)
        if arguments["mass"] is not None or arguments["Gmass"] is not None:
            dsnew = self._set_particle_type(dsnew)
            if (
                "particle_type" in self.init_cond
                and CB_TYPE_NAME in self.init_cond["particle_type"]
                and CB_TYPE_NAME in dsnew["particle_type"]
            ):
                self.init_cond = self._set_particle_type(
                    self.init_cond
                )  # Make sure we update the original dataset if there is going to be a central body change

            if (cbname := _central_body_name(dsnew)) is not None:
                GMcb = dsnew["Gmass"].sel(name=cbname).isel(time=framenum)
            elif (cbname := _central_body_name(self.init_cond)) is not None:
                GMcb = self.init_cond["Gmass"].sel(name=cbname).isel(time=framenum)
            else:
                raise ValueError("No central body found in either the old or new Dataset")
        else:
            cbname = _central_body_name(self.init_cond)
            GMcb = self.init_cond["Gmass"].sel(name=cbname).isel(time=framenum)

        if any(arguments[var] is not None for var in ["rh", "vh"]):
            dsnew = dsnew.swiftest.xv2el(GMcb)
        if any(arguments[var] is not None for var in ["a", "e", "inc", "capom", "omega", "capm", "f"]):
            dsnew = dsnew.swiftest.el2xv(GMcb)
        if any(arguments[var] is not None for var in ["mass", "Gmass"]):
            dsnew = dsnew.swiftest.xv2el(GMcb)

        if set_spin:
            self._apply_spin_elements(dsnew, **spin_elements)

        dsnew = self._combine_and_fix_dsnew(dsnew, align_to_central_body_rotation, verbose=verbose, **kwargs)
        self._edited(verbose=verbose)

        return

    def _check_yarkovsky_properties(self, ds: xr.Dataset) -> None:
        """
        Raise ``ValueError`` if a body other than the central body lacks a value the Yarkovsky model needs, after an
        update has been merged with the values the bodies already had. Test particles need them only when they have a
        radius: a test particle without one is a point, which the force skips.
        """
        required = {"albedo": "albedo", "emissivity": "emissivity", "gamma": "thermal inertia (gamma)"}
        if self.param.get("YARKOVSKY_MODEL") == "VERAS":
            required["rot_k"] = "rot_k"
        if "particle_type" in ds:
            orbiting = ds["particle_type"] != constants.CB_TYPE_NAME
        else:
            orbiting = ds["id"] != 0 if "id" in ds else xr.ones_like(ds["name"], dtype=bool)
        if "Gmass" in ds:
            massive = ds["Gmass"].fillna(0.0) > 0
            sized = ds["radius"].fillna(0.0) > 0 if "radius" in ds else xr.zeros_like(massive)
            orbiting = orbiting & (massive | sized)
        if self.param.get("FACET_RADIATION") and not (self.param.get("BYORP") or self.param.get("YORP")) and "id" in ds:
            resolved = [i for i, shape in self.shapes.items() if shape.mesh is not None]
            orbiting = orbiting & ~ds.id.isin(resolved)
        if not bool(orbiting.any()):
            return
        for var, label in required.items():
            values = ds.get(var)
            if values is None or bool(values.where(orbiting).isnull().where(orbiting, False).any()):
                raise ValueError(f"Yarkovsky effect modeling requires {label} values for all bodies")

    def _apply_spin_elements(
        self,
        frame: xr.Dataset,
        *,
        obliquity: npt.ArrayLike | None,
        precession_angle: npt.ArrayLike | None,
        rotation_period: npt.ArrayLike | None,
    ) -> None:
        """Set the spin vector of a selected frame using its osculating orbital plane."""
        if bool((frame["particle_type"] == constants.CB_TYPE_NAME).any()) or not bool((frame["Gmass"] > 0).all()):
            raise ValueError("Spin elements require orbiting massive bodies")
        r = frame["rh"].isel(time=0).transpose("name", "space")
        v = frame["vh"].isel(time=0).transpose("name", "space")
        h = np.cross(r.values, v.values)
        length = np.linalg.norm(h, axis=-1)
        if np.any(~np.isfinite(length) | (length <= 0)):
            raise ValueError("Spin elements require an orbit with a defined normal")

        if "rot" in frame:
            previous = frame["rot"].isel(time=0).transpose("name", "space").values
        else:
            previous = np.zeros_like(h)
        tilt, angle, period = tool._spin_elements(h, previous)
        values = []
        for name, supplied, default in (
            ("obliquity", obliquity, np.nan_to_num(tilt)),
            ("precession_angle", precession_angle, np.nan_to_num(angle)),
            ("rotation_period", rotation_period, period),
        ):
            try:
                value = np.broadcast_to(np.asarray(supplied if supplied is not None else default, dtype=float), length.shape)
            except ValueError as exc:
                raise ValueError(f"{name} must be a scalar or have one value per body") from exc
            if not np.isfinite(value).all():
                if name == "rotation_period" and supplied is None:
                    raise ValueError("Supply rotation_period for a body without spin")
                raise ValueError(f"{name} must be finite")
            values.append(value)
        tilt, angle, period = values
        if np.any((tilt < 0) | (tilt > 180)):
            raise ValueError("obliquity must be between 0 and 180 degrees")
        if np.any(period <= 0):
            raise ValueError("rotation_period must be positive")

        if np.any(period < 360 / np.finfo(float).max):
            raise ValueError("rotation_period is too small to represent the spin rate")
        rot = tool._rotation_from_spin_elements(h, tilt, angle, period)
        frame["rot"] = r.copy(data=rot).expand_dims(time=frame.time)
        if "Ip" not in frame:
            frame["Ip"] = xr.full_like(frame["rot"], 0.4)
        else:
            frame["Ip"] = frame["Ip"].fillna(0.4)
        if not self.param.get("ROTATION", False):
            _warn.warn("Spin elements need rotation: rotation is now on")
        self.param["ROTATION"] = True

    def _combine_and_fix_dsnew(
        self,
        dsnew: xr.Dataset,
        align_to_central_body_rotation: bool = False,
        **kwargs: Any,
    ) -> xr.Dataset:
        """
        Combines the new Dataset with the old one. Also computes the values of ntp and npl and sets the proper types.

        Parameters
        ----------
        dsnew : xr.Dataset
            Dataset with new bodies
        align_to_central_body_rotation : bool, default False
            If True, the cartesian coordinates will be aligned to the rotation pole of the central body. This is only valid for when
            rotation is enabled.

        Returns
        -------
        dsnew : xr.Dataset
            Updated Dataset with ntp, npl values and types fixed.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if "id" not in self.init_cond.dims and len(np.unique(dsnew["name"])) != len(dsnew["name"]):
            _warn.warn(
                "Non-unique names detected for bodies. The Dataset will be dimensioned by integer id instead of name. "
                "Consider using unique names instead."
            )
        dsnew["status"] = xr.zeros_like(dsnew["id"]).expand_dims(dim={"time": dsnew.time.values}, axis=0)

        if "name" in self.init_cond.coords and "name" in dsnew.coords:
            names_new = dsnew.coords["name"].to_numpy()
            names_old = self.init_cond.coords["name"].to_numpy() if "name" in self.init_cond.coords else np.array([])
            overlap = np.intersect1d(names_new, names_old)

            if overlap.size == 0:  # No overlapping names, so we can concat
                # newdata = xr.concat([self.init_cond, dsnew], dim="name", data_vars="all", coords="all", join="outer")q
                self.init_cond = xr.merge([self.init_cond, dsnew], compat="no_conflicts", join="outer")
            else:  # Modify the values corresponding to the overlapping names.
                if "c_lm" in dsnew and "c_lm" in self.init_cond:
                    coords = {dim: np.union1d(self.init_cond[dim], dsnew[dim]) for dim in ("l", "m")}
                    self.init_cond = self.init_cond.reindex(coords)
                    dsnew = dsnew.reindex(coords)
                self.init_cond, dsnew = _union_relaxation_modes(self.init_cond, dsnew)

                times = [t for t in dsnew.coords["time"].values if t in self.init_cond.coords["time"].values]
                if times:
                    for var in dsnew.data_vars:
                        if "name" not in dsnew[var].dims:
                            continue
                        if var not in self.init_cond:
                            self.init_cond[var] = dsnew[var]
                            continue
                        if "name" not in self.init_cond[var].dims:
                            self.init_cond[var] = (
                                self.init_cond[var].expand_dims(dim={"name": self.init_cond.name.values}, axis=1).copy(deep=True)
                            )
                        # One assignment per variable for all overlapping bodies (and frames)
                        target_sel: dict[str, Any] = {"name": overlap}
                        source = dsnew[var].sel(name=overlap)
                        if "time" in self.init_cond[var].dims:
                            target_sel["time"] = times
                            source = source.sel(time=times)
                        elif "time" in source.dims:
                            source = source.sel(time=times[-1])
                        target = self.init_cond[var].loc[target_sel]
                        self.init_cond[var].loc[target_sel] = source.transpose(*target.dims).values
        else:
            # If `name` is not a coord in either dataset, fall back to a safe outer-merge.
            self.init_cond = xr.merge([self.init_cond, dsnew], compat="no_conflicts", join="outer")

        cb_in_dsnew = "particle_type" in dsnew and constants.CB_TYPE_NAME in dsnew["particle_type"]
        self._set_central_body(align_to_central_body_rotation, cb_in_dsnew=cb_in_dsnew, verbose=verbose)
        dsnew = self._get_nvals(dsnew)
        self.init_cond = self._get_nvals(self.init_cond)
        self.init_cond = self.init_cond.sortby("id")
        self.init_cond = io.reorder_dims(self.init_cond)

        if self.param["OUT_TYPE"] in {"NETCDF_DOUBLE", "ARROW", "ARROW_DOUBLE"}:
            dsnew = io.fix_types(dsnew, ftype=np.float64)
            self.init_cond = io.fix_types(self.init_cond, ftype=np.float64)
        elif self.param["OUT_TYPE"] in {"NETCDF_FLOAT", "ARROW_FLOAT"}:
            dsnew = io.fix_types(dsnew, ftype=np.float32)
            self.init_cond = io.fix_types(self.init_cond, ftype=np.float32)

        return dsnew

    def read_param(
        self,
        param_file: os.PathLike | str | None = None,
        codename: Literal["Swiftest", "Swifter", "Swift"] | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Reads in an input parameter file and stores the values in the param dictionary.

        Parameters
        ----------
        param_file : str or path-like, default is the value of the Simulation object's internal `param_file`.
            File name of the input parameter file
        codename : {"Swiftest", "Swifter", "Swift"}, default is the value of the Simulation object's internal `codename` instance variable
            Type of parameter file, either "Swift", "Swifter", or "Swiftest"

        Returns
        -------
        None

        Raises
        ------
        FileNotFoundError
            If the parameter file does not exist.
        ValueError
            For a code name other than those above.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if param_file is None:
            param_file = self.simdir / self.param_file
        if codename is None:
            codename = self.codename

        if not Path(param_file).exists():
            raise FileNotFoundError(f"Parameter file {param_file} not found.")

        if codename == "Swiftest":
            # A unit's name comes from the file or from its factor, never from the units this object had before
            base = {key: value for key, value in self.param.items() if key not in ("MU_NAME", "DU_NAME", "TU_NAME", "COMPOSITION")}
            if _is_yaml_name(param_file):
                self.param = io.read_yaml_param(param_file, base, verbose=verbose)
            else:
                self._warn_classic_param_file(param_file)
                self.param = io.read_swiftest_param(param_file, base, verbose=verbose)
        elif codename == "Swifter":
            self.param = io.read_swifter_param(param_file, verbose=verbose)
        elif codename == "Swift":
            self.param = io.read_swift_param(param_file, verbose=verbose)
        else:
            raise ValueError(_invalid_choice("code name", codename, ["Swiftest", "Swifter", "Swift"]))

        # The explicit Python selection takes precedence, as on the command line.
        saved_integrator = self.param.pop("INTEGRATOR", None)
        if saved_integrator and extensions.normalize_integrator_name(saved_integrator) in ("ringmoons", "ringmoons-symba"):
            # Files written before the Ringmoons extension name the integrator ringmoons (SyMBA with a ring) or
            # ringmoons-symba (and conversions between seeds and bodies). A setting the file gives itself wins, and
            # self.param already holds this object's defaults, so the file is read again on its own to tell.
            conversions = extensions.normalize_integrator_name(saved_integrator) == "ringmoons-symba"
            _warn.warn(
                f"The integrator name {saved_integrator!r} in {param_file} was removed: this file is read as "
                f"integrator='symba' with the Ringmoons extension (conversions={conversions}). Saving the simulation "
                "writes it that way.",
                DeprecationWarning,
            )
            read = io.read_yaml_param if _is_yaml_name(param_file) else io.read_swiftest_param
            given = read(param_file, {}, verbose=False)
            for key, value in (("RINGMOONS", True), ("RINGMOONS_CONVERSIONS", conversions)):
                if key not in given:
                    self.param[key] = value
            saved_integrator = "symba"
        if saved_integrator and not self._integrator_explicit:
            if "COMPOSITION" in self.param and extensions.normalize_integrator_name(saved_integrator) != "tu4":
                raise ValueError("composition requires integrator='tu'")
            self.integrator = saved_integrator
        if self.integrator == "tu4":
            self.param.setdefault("COMPOSITION", "PEFRL")

        # Set all the Simulation parameters based on values retrieved from the parameter file
        param_to_argument = self._param_to_argument
        kwargs = {param_to_argument[key]: value for key, value in self.param.items() if key in param_to_argument}
        if "restart" not in kwargs and "OUT_STAT" in self.param:  # older files say APPEND instead of RESTART
            kwargs["restart"] = str(self.param["OUT_STAT"]).strip().upper() == "APPEND"
        if codename == "Swiftest" and str(self.param.get("IN_TYPE", "")).upper() == "ASCII":
            ascii_files = {kind: self.param[f"{kind}_IN"] for kind in ("CB", "PL", "TP") if self.param.get(f"{kind}_IN")}
            if ascii_files:
                kwargs["init_cond_file_name"] = ascii_files
        self._reading_param_file = True
        try:
            self.set_parameter(**kwargs)
        finally:
            self._reading_param_file = False
        # The enabled extensions give their own parameters, read as text, their types
        for ext in self.extensions.values():
            ext.load_parameters()

        return

    def read_init_cond(
        self,
        init_cond_file_name: os.PathLike | str | None = None,
        init_cond_file_type: Literal["ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "ASCII"] | None = None,
        init_cond_format: Literal["EL", "XV"] | None = None,
        dask: bool = False,
        **kwargs: Any,
    ) -> None:
        """
        Reads in a set of initial conditions from file and stores them as the init_cond instance variable.

        Parameters
        ----------
        init_cond_file_name : str or path-like, optional
            The initial conditions dataset, relative to the simulation directory unless absolute. Defaults to the
            parameter `NC_IN`.
        init_cond_file_type : {"ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", "ASCII"}, optional
            The file type. Defaults to the parameter `IN_TYPE`. Only the Arrow types can be read in Python.
        init_cond_format : {"EL", "XV"}, optional
            Used only for retired NetCDF files: an Arrow dataset records its own format.
        dask : bool, default False
            Used only for retired NetCDF files: Arrow datasets are memory mapped.

        Returns
        -------
        None

        Raises
        ------
        FileNotFoundError
            If the initial conditions file does not exist.
        NotImplementedError
            For ASCII initial conditions.

        Warns
        -----
        DeprecationWarning
            For retired NetCDF initial conditions, which are still read. Convert them with ``swiftest-migrate``.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if init_cond_file_name is None:
            init_cond_file_name = self.param["NC_IN"]
        init_cond_file = Path(init_cond_file_name)
        if not init_cond_file.is_absolute():
            init_cond_file = self.simdir / init_cond_file
        if init_cond_file_type is None:
            init_cond_file_type = self.param["IN_TYPE"]
        file_type = str(init_cond_file_type).strip().upper()
        if file_type == "ASCII":
            raise NotImplementedError("Reading ASCII initial conditions in Python is not supported")
        if not init_cond_file.exists():
            raise FileNotFoundError(f"Initial conditions file {init_cond_file} not found.")
        if "NETCDF" in file_type:
            _warn.warn(
                f"NetCDF initial conditions ({init_cond_file_type}) are retired and will not be readable in a future "
                "release. Convert the run with sim.migrate() or `swiftest-migrate`.",
                DeprecationWarning,
            )
            self._read_legacy_init_cond(init_cond_file, file_type, init_cond_format, dask=dask, verbose=verbose)
            return
        if not (is_arrow_type(file_type) or is_arrow_dataset_dir(init_cond_file)):
            raise ValueError(_invalid_choice("init_cond_file_type", init_cond_file_type, ["ARROW", "ARROW_DOUBLE", "ARROW_FLOAT"]))
        _log.info("Reading initial conditions file as .init_cond", verbose)
        with SwiftestArrowStore(init_cond_file) as store:
            self.init_cond = store.to_xarray(kind="data")
            if store.ring is not None:
                self.ring = store.ring
        self.shapes = read_shape_streams(init_cond_file, self._distance_unit)

        return

    def _read_init_cond_quietly(self, dask: bool, verbose: bool) -> None:
        """read_init_cond for a run already reported as legacy: NetCDF is read without a second warning."""
        file_type = str(self.param["IN_TYPE"]).strip().upper()
        if "NETCDF" not in file_type:
            self.read_init_cond(dask=dask, verbose=verbose)
            return
        init_cond_file = self.simdir / self.param["NC_IN"]
        if not init_cond_file.exists():
            raise FileNotFoundError(f"Initial conditions file {init_cond_file} not found.")
        self._read_legacy_init_cond(init_cond_file, file_type, None, dask=dask, verbose=verbose)

    def _read_legacy_init_cond(
        self, init_cond_file: Path, file_type: str, init_cond_format: str | None, dask: bool, verbose: bool
    ) -> None:
        """Read retired NetCDF initial conditions into init_cond, for runs that still have to be migrated."""
        param_tmp = self.param.copy()
        param_tmp["BIN_OUT"] = init_cond_file
        param_tmp["IN_TYPE"] = file_type
        param_tmp["IN_FORM"] = init_cond_format if init_cond_format is not None else self.param["IN_FORM"]
        self.init_cond = io.swiftest2xr(param_tmp, verbose=verbose, dask=dask)
        self.init_cond.load()

    def _uses_facet_radiation(self, param: dict) -> bool:
        """Resolve the automatic choice after the mesh and any outer sources are known."""
        return bool(
            _params.radiation_effect(param, "FACET_RADIATION", True)
            and param.get("RIGID_ROTATION")
            and not (param.get("BYORP") or param.get("YORP"))
            and any(shape.mesh is not None for shape in self.shapes.values())
            and (self.restart or self._has_light_source())
        )

    def write_param(
        self,
        codename: Literal["Swiftest", "Swifter", "Swift"] | None = None,
        param_file: str | os.PathLike | None = None,
        param: dict | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Writes to a param.in file and determines whether the output format needs to be converted between Swift/Swifter/Swiftest.

        Parameters
        ----------
        codename : {"Swiftest", "Swifter", "Swift"}, optional
            Alternative name of the n-body code that the parameter file will be formatted for. Defaults to current instance
            variable codename
        param_file : str or path-like, optional
            Alternative file name of the input parameter file. Defaults to current instance variable self.param_file
        param : Dict, optional
            An alternative parameter dictionary to write out. Defaults to the current instance variable self.param
        **kwargs : Any
            Accepts ``verbose`` for this call only. Other keyword arguments are ignored.

        Returns
        -------
        None

        Raises
        ------
        ValueError
            For a code name other than those above.
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if codename is None:
            codename = self.codename
        if codename not in ("Swiftest", "Swifter", "Swift"):
            raise ValueError(_invalid_choice("code name", codename, ["Swiftest", "Swifter", "Swift"]))
        if param_file is None:
            param_file = self.param_file
        if codename != "Swiftest" and _is_yaml_name(param_file):
            # Swift and Swifter read only the classic form
            param_file = Path(param_file).with_suffix(".in")
        # A copy: writing a file never changes the simulation's parameters or the caller's dictionary
        param = dict(self.param if param is None else param)
        if param.get("RADIATION_ENABLED") is not False:  # else the master switch turns the meshes off, and their own is kept
            param["FACET_RADIATION"] = self._uses_facet_radiation(param)

        _log.info(f"Writing parameter inputs to file {str(self.simdir / param_file)}", verbose)
        param["! VERSION"] = f"{codename} input file"

        self.simdir.mkdir(parents=True, exist_ok=True)
        # Check to see if the parameter type matches the output type. If not, we need to convert
        if codename == "Swifter" or codename == "Swiftest":
            if param["IN_TYPE"] == "ASCII":
                param.pop("NC_IN", None)
            else:
                param.pop("CB_IN", None)
                param.pop("PL_IN", None)
                param.pop("TP_IN", None)
            if codename == "Swiftest" and _is_yaml_name(param_file):
                param["INTEGRATOR"] = "TU" if self.integrator == "tu4" else self.integrator.upper()
                io.write_yaml_param(param, self.simdir / param_file)
            else:
                if codename == "Swiftest":
                    self._warn_classic_param_file(self.simdir / param_file)
                io.write_labeled_param(param, self.simdir / param_file)
        else:
            io.write_swift_param(param, self.simdir / param_file)

        return

    def _warn_classic_param_file(self, param_file: os.PathLike | str) -> None:
        """Warn, once per simulation, that a Swiftest parameter file in the classic ``param.in`` form is deprecated."""
        if getattr(self, "_warned_classic_param", False):
            return
        if re.fullmatch(r"param\.(restart|\d+)\.in", Path(param_file).name):
            # The solver's own restart files, which retire with the run state's move into the output
            return
        self._warned_classic_param = True
        _warn.warn(
            f"The classic parameter file {param_file} is deprecated: Swiftest reads and writes it for two more "
            "releases. Convert it to param.yaml with `swiftest-migrate --param`, or pass param_file='param.yaml'.",
            FutureWarning,
        )

    def convert(
        self,
        param_file: str | None = None,
        newcodename: str = "Swiftest",
        plname: str = "pl.swiftest.in",
        tpname: str = "tp.swiftest.in",
        cbname: str = "cb.swiftest.in",
        conversion_questions: dict | None = None,
        dask: bool = False,
        output_dir: os.PathLike | str | None = None,
        convert_output: bool = True,
        *,
        integrator: str | None = None,
        gmtiny: float | None = None,
        units: str | None = None,
        MU2KG: float | None = None,
        DU2M: float | None = None,
        TU2S: float | None = None,
        cb_name: str | None = None,
        cb_radius: float | None = None,
        **kwargs: Any,
    ) -> dict[str, Any]:
        """
        Converts simulation input files (and optionally binary outputs) from Swift or Swifter into Swiftest, or from Swift
        into Swifter.

        When converting to ``"Swiftest"``, migrates inputs into Arrow IPC (``init_cond.swiftest``),
        migrates any existing binary output into ``data.swiftest`` when ``convert_output=True``,
        writes the Swiftest ``param.yaml``, and switches this ``Simulation`` instance to ``codename="Swiftest"``
        so it is immediately ready to inspect or run.

        Parameters
        ----------
        param_file : str, optional
            Name of the parameter file to write: ``param.yaml`` for Swiftest and ``param.in`` for Swifter if not given.
        newcodename : {"Swiftest", "Swifter"}, default "Swiftest"
            The code to convert to.
        plname, tpname : str, optional
            Massive body and test particle file names for a Swift to Swifter conversion.
        cbname : str, optional
            Unused.
        conversion_questions : dict, optional
            Overrides for a Swift to Swifter conversion (see :func:`swiftest.io.swift2swifter`). Its keys ``UNITS``,
            ``MU2KG``, ``DU2M``, ``TU2S``, ``CNAME`` and ``CBRAD`` are deprecated for a conversion to Swiftest: pass the
            keyword arguments below.
        dask : bool, default False
            Accepted for compatibility.
        output_dir : path-like, optional
            Directory for the converted Swiftest run. Defaults to the simulation directory.
        convert_output : bool, default True
            Also convert existing binary output to Swiftest.
        integrator : str, optional
            Integrator of the converted Swiftest run. Defaults to the current integrator.
        gmtiny : float, optional
            GMTINY of the converted run. Defaults to the parameter ``GMTINY``.
        units : str, optional
            Name of the unit system of the legacy run, if it is one of the named systems.
        MU2KG, DU2M, TU2S : float, optional
            Unit conversion factors of the legacy run. Swift and Swifter are scale-free, so give either ``units`` or
            these factors if the converted run should carry units.
        cb_name : str, optional
            Name of the central body. Defaults to "Central Body".
        cb_radius : float, optional
            Radius of the central body.
        **kwargs : Any
            Accepts ``verbose`` for this call only.

        Returns
        -------
        param : dict
            A copy of the parameters of the converted simulation.

        Raises
        ------
        ValueError
            For a code name other than "Swiftest", "Swifter" or "Swift", or if the simulation already uses
            ``newcodename``.
        NotImplementedError
            For a conversion other than Swift or Swifter to Swiftest, or Swift to Swifter.
        TypeError
            For an unknown keyword argument.
        """
        if param_file is None:
            param_file = "param.yaml" if newcodename == "Swiftest" else "param.in"
        verbose = kwargs.pop("verbose", self.verbose)
        _reject_unknown_kwargs("convert", kwargs, list(inspect.signature(self.convert).parameters))
        conversion_questions = dict(conversion_questions) if conversion_questions is not None else {}
        if newcodename not in {"Swift", "Swifter", "Swiftest"}:
            raise ValueError(_invalid_choice("code name", newcodename, ["Swiftest", "Swifter", "Swift"]))
        if self.codename == newcodename:
            raise ValueError(f"This simulation is already in {newcodename} format")

        if self.codename in {"Swift", "Swifter"} and newcodename == "Swiftest":
            explicit = {
                "UNITS": ("units", units),
                "MU2KG": ("MU2KG", MU2KG),
                "DU2M": ("DU2M", DU2M),
                "TU2S": ("TU2S", TU2S),
                "CNAME": ("cb_name", cb_name),
                "CBRAD": ("cb_radius", cb_radius),
            }
            resolved = {}
            for key, (argument, value) in explicit.items():
                if key in conversion_questions:
                    _warn.warn(
                        f"conversion_questions[{key!r}] is deprecated: pass convert({argument}=...)",
                        DeprecationWarning,
                    )
                    if value is None:
                        value = conversion_questions[key]
                resolved[argument] = value
            result = legacy.convert_legacy_simulation(
                source_dir=self.simdir,
                output_dir=output_dir if output_dir is not None else self.simdir,
                codename=self.codename,  # type: ignore[arg-type]
                integrator=integrator if integrator is not None else self.integrator,
                param_file=self.param_file,
                gmtiny=gmtiny if gmtiny is not None else self.param.get("GMTINY"),
                units=resolved["units"],
                MU2KG=resolved["MU2KG"],
                DU2M=resolved["DU2M"],
                TU2S=resolved["TU2S"],
                cb_name=resolved["cb_name"] if resolved["cb_name"] is not None else "Central Body",
                cb_radius=resolved["cb_radius"],
                convert_output=convert_output,
                out_param_file=param_file,
                verbose=verbose,
            )
            self.codename = "Swiftest"
            self.integrator = result.integrator
            self.simdir = result.output_dir
            self.param_file = result.param_file.name
            self.param = result.param
            self.MU2KG = result.param["MU2KG"]
            self.DU2M = result.param["DU2M"]
            self.TU2S = result.param["TU2S"]
            self.read_init_cond(dask=dask, verbose=verbose)
            if result.data_dir is not None and result.data_dir.is_dir():
                self.read_output_file(dask=dask, verbose=verbose)
            return dict(self.param)

        if self.codename == "Swift" and newcodename == "Swifter":
            leg_param = self._legacy_param if self._legacy_param is not None else self.param
            self.param = io.swift2swifter(leg_param, plname, tpname, conversion_questions, simdir=self.simdir)
            self.codename = "Swifter"
            self.write_param(codename="Swifter", param_file=param_file, verbose=verbose)
            return dict(self.param)

        raise NotImplementedError(f"Conversion from {self.codename} to {newcodename} is not supported")

    def read_output_file(
        self,
        read_init_cond: bool = True,
        read_encounters: bool = True,
        read_collisions: bool = True,
        dask: bool = False,
        **kwargs: Any,
    ) -> None:
        """
        Read the output of a run (and, by default, its initial conditions) from the simulation directory.

        Parameters
        ----------
        read_init_cond : bool, default True
            Read in an initial conditions file along with the output file. Default is True
        dask : bool, default False
            Use Dask to lazily load data (useful for very large datasets)

        Returns
        -------
        None
            The output is read with :attr:`frames` or :meth:`to_xarray`.
        """
        verbose = kwargs.pop("verbose", self.verbose)
        # Make a temporary copy of the parameter dictionary so we can supply the absolute path of the binary file
        # This is done to handle cases where the method is called from a different working directory than the simulation
        # results

        param_tmp = self.param.copy()
        param_tmp["BIN_OUT"] = self.simdir / self.param["BIN_OUT"]
        datafilefound = param_tmp["BIN_OUT"].exists()
        if self.codename == "Swiftest":
            is_arrow_out = datafilefound and (
                is_arrow_type(self.param.get("OUT_TYPE")) or is_arrow_dataset_dir(param_tmp["BIN_OUT"])
            )
            if is_arrow_out:
                if dask:
                    _warn.warn("dask has no effect on Arrow output, which is already read lazily")
                self._close_arrow_store()
                self._arrow_store = SwiftestArrowStore(param_tmp["BIN_OUT"])
                if not self.shapes:
                    self.shapes = read_shape_streams(param_tmp["BIN_OUT"], self._distance_unit)
                if not getattr(self, "_integrator_explicit", True):
                    # Python writes its own integrator names here, the Fortran writer its long ones ("Wisdom-Holman
                    # Method", "RINGMOONS_SyMBA", ...)
                    meta_integ = str(self._arrow_store.metadata.get("integrator", "")).strip().lower()
                    meta_integ = extensions.python_integrator_name(meta_integ) or meta_integ
                    if meta_integ in constants.INTEGRATOR_NAMES:
                        self.integrator = meta_integ
                        if meta_integ == "tu4" and not (self.simdir / self.param_file).exists():
                            self.param["GR"] = self._arrow_store.metadata.get("lgr", False)
                            self.set_parameter(composition=self._arrow_store.metadata.get("composition", "PEFRL"))
                self._data = _held()
                self._collisions = _held()
                self._encounters = _held()
                if read_init_cond:
                    try:
                        self.read_init_cond(dask=dask, verbose=verbose)
                    except FileNotFoundError as e:
                        _warn.warn(f"{e} Using the first output frame as the initial conditions.")
                        self.init_cond = self._output_frame(0)
                        self._scrub_init_cond()
                if self._arrow_store.ring is not None:
                    self._ring = _held(self._arrow_store.ring)
                _log.info("Finished reading Swiftest dataset files.", verbose)
                return

            if datafilefound:
                self._close_arrow_store()
                if HAS_ARROW_STACK and str(self.param.get("OUT_TYPE", "")).upper() in {"NETCDF_DOUBLE", "NETCDF_FLOAT"}:
                    warnings.warn(
                        f"Legacy NetCDF4 output detected in '{self.simdir}' ({param_tmp['BIN_OUT'].name}). "
                        "Call sim.migrate(), swiftest.migrate_simulation(simdir), or run "
                        f"`swiftest-migrate {self.simdir}` to convert to the Swiftest Arrow IPC format.",
                        DeprecationWarning,
                        stacklevel=2,
                    )
                self._data = _held(io.swiftest2xr(param_tmp, verbose=verbose, dask=dask))
                _log.info("Read the Swiftest simulation output (sim.to_xarray())", verbose)
            _log.info(f"Output file {param_tmp['BIN_OUT']} not found.", verbose)
            if read_init_cond:
                try:
                    self._read_init_cond_quietly(dask=dask, verbose=verbose)
                except FileNotFoundError as e:
                    if not datafilefound:
                        raise
                    _warn.warn(f"{e} Using the first output frame as the initial conditions.")
                    self.init_cond = self._output_frame(0)
                    self._scrub_init_cond()

            if read_encounters:
                self._read_legacy_encounter_file(dask=dask, verbose=verbose)
            if read_collisions:
                self._read_legacy_collision_file(dask=dask, verbose=verbose)
            if self._legacy_ring_file.exists():
                self._read_legacy_ring_file(dask=dask, verbose=verbose)
            _log.info("Finished reading Swiftest dataset files.", verbose)

        elif self.codename in {"Swifter", "Swift"}:
            leg_param = self._legacy_param
            init_frame = self._legacy_init_frame
            if leg_param is None or init_frame is None:
                pfile = self.simdir / self.param_file
                if self.codename == "Swift":
                    leg_param = legacy.read_swift_param(pfile, simdir=self.simdir, verbose=verbose)
                else:
                    leg_param = legacy.read_swifter_param(pfile, verbose=verbose)
                init_frame, _ = legacy.load_legacy_initial_conditions(
                    self.simdir,
                    codename=self.codename,  # type: ignore[arg-type]
                    legacy_param=leg_param,
                )
                self._legacy_param = leg_param
                self._legacy_init_frame = init_frame

            out_frames = legacy.load_legacy_output_frames(
                self.simdir,
                codename=self.codename,  # type: ignore[arg-type]
                legacy_param=leg_param,
                init_frame=init_frame,
            )
            if out_frames:
                if self._legacy_tempdir is None:
                    self._legacy_tempdir = tempfile.TemporaryDirectory(prefix="swiftest_legacy_")
                stage_data_dir = Path(self._legacy_tempdir.name) / "data.swiftest"
                legacy.write_legacy_frames_to_arrow(
                    stage_data_dir,
                    out_frames,
                    param={**self.param, "INTEGRATOR": self.integrator},
                    migrated_from=self.codename.lower(),
                    out_type="ARROW_DOUBLE",
                    out_form="XV",
                )
                self._close_arrow_store()
                self._arrow_store = SwiftestArrowStore(stage_data_dir)
                self._data = _held()
                _log.info(f"Loaded {len(out_frames)} {self.codename} output frames into Swiftest Arrow IPC store.", verbose)
            else:
                bin_key = "BINARY_OUTPUTFILE" if self.codename == "Swift" else "BIN_OUT"
                _log.info(f"Output file {self.simdir / str(leg_param.get(bin_key, 'bin.dat'))} not found.", verbose)
        else:
            raise ValueError(_invalid_choice("code name", self.codename, ["Swiftest", "Swifter", "Swift"]))
        return

    def read_encounter_file(self, dask: bool = False, **kwargs: Any) -> None:
        """
        Deprecated: reads only the retired NetCDF encounter file. Arrow runs provide ``sim.encounters`` from the output store;
        convert an old NetCDF run with ``swiftest-migrate``.
        """
        _warn.warn(
            "read_encounter_file reads only retired NetCDF files and will be removed. Arrow runs provide sim.encounters from "
            "the output store; convert an old run with swiftest-migrate.",
            DeprecationWarning,
        )
        self._read_legacy_encounter_file(dask=dask, **kwargs)

    def _read_legacy_encounter_file(self, dask: bool = False, **kwargs: Any) -> None:
        """
        Reads in an encounter history file and stores it as an xarray Dataset in the `encounters` instance variable.

        Parameters
        ----------
        dask : bool, default False
            Use Dask to lazily load data (useful for very large datasets)

        Returns
        -------
        None
            Sets the encounters instance variable, an xarray Dataset
        """
        verbose = kwargs.pop("verbose", self.verbose)

        enc_file = self.simdir / "encounters.nc"
        if not enc_file.exists():
            return

        _log.info("Reading encounter history file as .encounters", verbose)

        io._require_legacy_netcdf4(f"Reading legacy encounter file '{enc_file}'")
        with xr.open_dataset(enc_file, engine="netcdf4", mask_and_scale=False) as ds:
            ds.load()
            self.encounters = io.process_netcdf_input(ds, self.param)

        # Remove any overlapping time values
        tgood, tid = np.unique(self.encounters.time, return_index=True)
        self.encounters = self.encounters.isel(time=tid)
        # Remove any NaN values
        self.encounters = self.encounters.isel(time=self.encounters.time.notnull())

        return

    def read_collision_file(self, dask: bool = False, **kwargs: Any) -> None:
        """
        Deprecated: reads only the retired NetCDF collision file. Arrow runs provide ``sim.collisions`` from the output store;
        convert an old NetCDF run with ``swiftest-migrate``.
        """
        _warn.warn(
            "read_collision_file reads only retired NetCDF files and will be removed. Arrow runs provide sim.collisions from "
            "the output store; convert an old run with swiftest-migrate.",
            DeprecationWarning,
        )
        self._read_legacy_collision_file(dask=dask, **kwargs)

    def _read_legacy_collision_file(self, dask: bool = False, **kwargs: Any) -> None:
        """
        Reads in a collision history file and stores it as an Xarray Dataset in the `collisions` instance variable.

        Parameters
        ----------
        dask : bool, default False
            Use Dask to lazily load data (useful for very large datasets)
        **kwargs : Any
            A dictionary of additional keyword arguments.

        Returns
        -------
        None
            Sets the collisions instance variable xarray dataset
        """
        verbose = kwargs.pop("verbose", self.verbose)

        col_file = self.simdir / "collisions.nc"
        if not col_file.exists():
            return

        _log.info("Reading collisions history file as .collisions", verbose)

        io._require_legacy_netcdf4(f"Reading legacy collision file '{col_file}'")
        with xr.open_dataset(col_file, engine="netcdf4", mask_and_scale=False) as ds:
            ds.load()
            self.collisions = io.process_netcdf_input(ds, self.param)

        return

    def read_ring_file(self, dask: bool = False, **kwargs: Any) -> None:
        """
        Deprecated: reads only the retired NetCDF ring file. Arrow runs provide ``sim.ring`` from the output store;
        convert an old NetCDF run with ``swiftest-migrate``.
        """
        _warn.warn(
            "read_ring_file reads only retired NetCDF files and will be removed. Arrow runs provide sim.ring from "
            "the output store; convert an old run with swiftest-migrate.",
            DeprecationWarning,
        )
        self._read_legacy_ring_file(dask=dask, **kwargs)

    def _read_legacy_ring_file(self, dask: bool = False, **kwargs: Any) -> None:
        """
        Reads in a Ringmoons history file and stores it as an Xarray Dataset in the `ring` instance variable.

        Parameters
        ----------
        dask : bool, default False
            Use Dask to lazily load data (useful for very large datasets)
        **kwargs : Any
            A dictionary of additional keyword arguments.

        Returns
        -------
        None
            Sets the collisions instance variable xarray dataset
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if not self._legacy_ring_file.exists():
            return

        _log.info("Reading ring history file as .ring", verbose)

        io._require_legacy_netcdf4(f"Reading legacy ring file '{self._legacy_ring_file}'")
        with xr.open_dataset(self._legacy_ring_file, engine="netcdf4", mask_and_scale=False) as ds:
            ds.load()
            self.ring = io.process_netcdf_input(ds, self.param)

        return

    def _scrub_init_cond(self) -> None:
        """Keep in :attr:`init_cond` only the variables needed for input (see :meth:`_scrubbed_init_cond`)."""
        self.init_cond = self._scrubbed_init_cond(self.init_cond)

    def _scrubbed_init_cond(self, ds: xr.Dataset) -> xr.Dataset:
        """
        The variables of ``ds`` needed for input, preserving each body's gravity field.
        """
        ds.load()

        # Drop any variables that may have been copied over from old runs. This is a list of all potential init_cond.nc variables
        ic_vars = [
            "rh",
            "vh",
            "gr_pseudo_vh",
            "a",
            "e",
            "inc",
            "capom",
            "omega",
            "capm",
            "varpi",
            "lam",
            "f",
            "cape",
            "capf",
            "Gmass",
            "mass",
            "radius",
            "density",
            "tau_a",
            "rhill",
            "j2rp2",
            "j4rp4",
            "rot",
            "rotphase",
            "Ip",
            "attitude",
            "frozen_inertia",
            "deformation",
            "id",
            "particle_type",
            "status",
            "c_lm",
            "ntp",
            "npl",
            "nplm",
            "albedo",
            "emissivity",
            "rot_k",
            "gamma",
            "heat_capacity",
            "k2",
            "tidal_time_lag",
            "k2_fluid",
            "k2_elastic",
            "relaxation_time",
            "k2_mode",
            "friction_yield",
            "core_inertia",
            "core_friction",
            "core_rot",
            "Q",
            "luminosity",
            "byorp_accel",
            *extensions.pl_state_columns(),
        ]

        ds = ds[[k for k in ic_vars if k in ds]]
        if "c_lm" in ds and ds.c_lm.isnull().all():
            ds = ds.drop_vars(["c_lm", "sign", "l", "m"])
        cbname = _central_body_name(ds)
        if "rotphase" in ds:
            if "name" in ds.rotphase.dims:
                rotphase = ds.rotphase.sel(name=cbname)
            elif "id" in ds.rotphase.dims:
                rotphase = ds.rotphase.sel(id=0)
            else:
                rotphase = ds.rotphase
            if np.isnan(rotphase.values[0]):
                ds = ds.drop_vars("rotphase")
            else:
                ds["rotphase"] = rotphase

        # Drop any variables that may have been copied over from old runs.
        if self.param["IN_FORM"] == "EL":
            ds = ds.drop_vars(["rh", "vh"], errors="ignore")
        elif self.param["IN_FORM"] == "XV":
            ds = ds.drop_vars(
                [
                    "a",
                    "e",
                    "inc",
                    "capom",
                    "omega",
                    "capm",
                    "cape",
                    "capf",
                    "varpi",
                    "lam",
                    "f",
                ],
                errors="ignore",
            )
        return ds

    def save(
        self,
        codename: Literal["Swiftest", "Swifter", "Swift"] | None = None,
        param_file: str | os.PathLike | None = None,
        param: dict | None = None,
        framenum: int | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Write the initial conditions (:attr:`init_cond`) and the parameter file.

        Nothing is written until this is called, or :meth:`run`, which saves first. To start the next run from an
        output frame, call :meth:`init_cond_from_frame` before saving.

        Parameters
        ----------
        codename : {"Swiftest", "Swifter", "Swift"}, optional
            Alternative name of the n-body code that the parameter file will be formatted for. Defaults to current instance
            variable self.codename
        param_file : str or path-like, optional
            Alternative file name of the input parameter file. Defaults to current instance variable self.param_file
        param : Dict, optional
            An alternative parameter dictionary to write out. Defaults to the current instance variable self.param
        framenum : int, optional
            Deprecated: call ``init_cond_from_frame(framenum)`` first. With output from a run, the initial conditions
            are taken from this output frame before saving.
        **kwargs : Any
            A dictionary of additional keyword argument.

        Returns
        -------
        None

        Raises
        ------
        NotImplementedError
            For ``codename="Swift"``.
        ValueError
            For any other code name than "Swiftest" or "Swifter".
        """
        verbose = kwargs.pop("verbose", self.verbose)

        if codename is None:
            codename = self.codename
        if codename == "Swift":
            raise NotImplementedError("Saving to Swift is not supported")
        if codename not in ("Swiftest", "Swifter"):
            raise ValueError(_invalid_choice("code name", codename, ["Swiftest", "Swifter"]))
        if param_file is None:
            param_file = self.param_file
        param_is_own = param is None
        # Extensions build whatever they kept for later (a Ringmoons ring waiting for its central body)
        if param_is_own:
            for ext in self.extensions.values():
                ext.prepare()
        # A tstep_out still waiting for the step size (set_parameter(dt=...) resolves it, and run() chooses a step size
        # if none was set) cannot be written: the saved file would write a frame every step
        if param_is_own and getattr(self, "_pending_tstep_out", None) is not None:
            _warn.warn(
                f"tstep_out = {self._pending_tstep_out} is not in the saved parameter file, which writes a frame every "
                f"{self.param.get('ISTEP_OUT', 1)} step(s): no step size is set yet. Set dt before saving, or give "
                f"istep_out instead."
            )
        if param_is_own and codename == "Swiftest" and not getattr(self, "_autosave_enabled", False):
            self._check_radiation_has_effect()  # run() checks it for a simulation that is saved after every change
        # A nested run needs its external perturber simulation written, with this system in it as the host, and
        # EXT_PERT_HOST_ID and EXT_PERT_NSUB set, so that the saved files run as they are (from the command line, or on
        # several Coarray images)
        if param_is_own and codename == "Swiftest" and self.param.get("EXT_PERT_DIR"):
            if not self.simdir.exists():
                self.simdir.mkdir(parents=True, exist_ok=True)
            self._write_external_perturbers(verbose=verbose)
        # A copy, so that saving never changes the caller's dictionary
        param = dict(self.param if param is None else param)
        if param.get("RADIATION_ENABLED") is not False:  # else the master switch turns the meshes off, and their own is kept
            param["FACET_RADIATION"] = self._uses_facet_radiation(param)

        if not self.simdir.exists():
            self.simdir.mkdir(parents=True, exist_ok=True)

        if not self.restart:
            if framenum is not None:
                _warn.warn(
                    "save(framenum=...) is deprecated: call init_cond_from_frame(framenum) to start from an output "
                    "frame, then save()",
                    DeprecationWarning,
                )
                # Frame 0 is the initial conditions, which init_cond already holds, edits included
                if self._has_output() and framenum % self._output_frame_count() != 0:
                    self.init_cond_from_frame(framenum)
            init_cond = self._scrubbed_init_cond(self.init_cond)
        else:
            init_cond = self.init_cond

        if codename == "Swiftest":
            infile_name = Path(self.simdir) / param.get("NC_IN", "init_cond.swiftest")
            if is_arrow_type(self.param["IN_TYPE"]):
                ring_to_write = self.ring if self._has_ring else None
                param_tmp = param.copy()
                param_tmp["OUT_FORM"] = param["IN_FORM"]
                frame = io.select_active_from_frame(init_cond, param_tmp, framenum=0)
                write_arrow_init_cond(
                    ds=frame,
                    param=param,
                    outdir=infile_name,
                    in_type=self.param["IN_TYPE"],
                    ring_ds=ring_to_write,
                    shapes=self.shapes,
                    verbose=verbose,
                )
                if self._uses_ringmoons:
                    # The ring is stored in the initial conditions dataset
                    param["RING_FILE"] = str(param["NC_IN"])
                    if param_is_own:
                        self.param["RING_FILE"] = param["RING_FILE"]
            else:
                io.swiftest_xr2infile(
                    ds=init_cond,
                    param=param,
                    in_type=self.param["IN_TYPE"],
                    infile_name=infile_name,
                    verbose=verbose,
                )
            self.write_param(param_file=param_file, param=param, verbose=verbose, **kwargs)
        else:
            swifter_param = io.swiftest2swifter_param(param)
            if "rhill" in init_cond:
                swifter_param["RHILL_PRESENT"] = "YES"
            io.swifter_xr2infile(init_cond, swifter_param, self.simdir)
            self.write_param(
                codename=codename,
                param_file=param_file,
                param=swifter_param,
                verbose=verbose,
                **kwargs,
            )

        if self._uses_ringmoons and len(self.ring) > 1 and not is_arrow_type(self.param["IN_TYPE"]):
            io.swiftest_xr2infile(
                ds=self.ring, param=param, in_type=self.param["IN_TYPE"], infile_name=self._legacy_ring_file, verbose=verbose
            )
        return

    def _edited(self, verbose: bool) -> None:
        """
        Tidy :attr:`init_cond` after a change to the bodies or units, and save only when the deprecated ``autosave``
        option is on. A Swift simulation can't be saved, so the change stays in memory with a warning.
        """
        ds = self._init_cond
        if "c_lm" in ds and ds["c_lm"].isnull().all():  # no body has a gravity field any more
            self.init_cond = ds.drop_vars(["c_lm", "sign", "l", "m"], errors="ignore")
            ds = self._init_cond
        # Bodies with an attitude rotate as rigid bodies, which the solver is told by RIGID_ROTATION
        rigid = "attitude" in ds and bool(np.isfinite(ds["attitude"].values).all(axis=-1).any())
        if "attitude" in ds and not rigid:
            self.init_cond = ds.drop_vars(["attitude", "quaternion"], errors="ignore")
        if rigid and not self.param.get("ROTATION", False):
            raise ValueError("Bodies with an attitude need rotation: set rotation=True")
        self.param["RIGID_ROTATION"] = rigid
        self.param["BYORP"] = bool(self.param.get("BYORP_FILE")) or (
            "byorp_accel" in ds and bool((ds["byorp_accel"].fillna(0) != 0).any())
        )
        if not getattr(self, "_autosave_enabled", False):
            return
        if self.codename == "Swift":
            _warn.warn("Saving to Swift is not supported: the change is kept in memory only")
            return
        self.save(verbose=verbose)

    def _close_arrow_store(self) -> None:
        """Close the active Arrow IPC store and release any open memory maps."""
        if getattr(self, "_arrow_store", None) is not None:
            self._arrow_store.close()
            self._arrow_store = None

    def _require_arrow_store(self) -> SwiftestArrowStore:
        """Return the attached Arrow IPC store, lazily opening ``BIN_OUT`` if present on disk."""
        if self._arrow_store is None:
            binpath = self.simdir / self.param["BIN_OUT"]
            if is_arrow_dataset_dir(binpath):
                self._arrow_store = SwiftestArrowStore(binpath)
            else:
                raise RuntimeError(
                    f"No Swiftest Arrow IPC dataset is attached (expected an Arrow dataset directory at {binpath}). "
                    "Run a simulation with output_file_type='ARROW' or open an existing data.swiftest/ directory."
                )
        return self._arrow_store

    def trajectory(
        self,
        body: int | str,
        *,
        include_encounters: bool = False,
        compute_elements: bool = False,
        compute_spin_elements: bool = False,
    ) -> ak.Array:
        """
        Extract the time-ordered trajectory of a single body (by ``id`` or ``name``) directly from Arrow IPC streams.

        Set ``compute_spin_elements=True`` to include obliquity and precession angle
        in degrees and rotation period in simulation time units. See
        :meth:`~swiftest.data.SwiftestDatasetAccessor.spin_elements` for the angle conventions.

        Returns
        -------
        traj : ak.Array
            The body's states, as ``SwiftestBodyState`` records sorted by time.

        Needs the Arrow output store, which exists once the simulation has run or when an existing ``data.swiftest``
        directory has been read.

        Raises
        ------
        RuntimeError
            If there is no Arrow output store.
        KeyError
            If no body has that id or name.
        """
        return self._require_arrow_store().trajectory(
            body,
            include_encounters=include_encounters,
            compute_elements=compute_elements,
            compute_spin_elements=compute_spin_elements,
        )

    def follow_lineage(
        self,
        body: int | str,
        direction: Literal["ancestors", "descendants", "both"] = "both",
    ) -> SwiftestLineage:
        """
        Traverse the collisional genealogy (ancestors and/or descendants) of ``body`` from ``bodies.arrows``.

        Needs the Arrow output store, which exists once the simulation has run or when an existing ``data.swiftest``
        directory has been read.

        Raises
        ------
        RuntimeError
            If there is no Arrow output store.
        """
        return self._require_arrow_store().follow_lineage(body, direction=direction)

    def to_parquet(
        self,
        output_dir: os.PathLike | str,
        *,
        compression: str = "zstd",
        compression_level: int | None = 3,
    ) -> Path:
        """
        Export the attached Arrow IPC dataset to compressed Apache Parquet files.

        Needs the Arrow output store, which exists once the simulation has run or when an existing ``data.swiftest``
        directory has been read.

        Raises
        ------
        RuntimeError
            If there is no Arrow output store.
        """
        return self._require_arrow_store().to_parquet(output_dir, compression=compression, compression_level=compression_level)

    def to_root(self, output_path: os.PathLike | str) -> Path:
        """
        Export the attached Arrow IPC dataset to a CERN ROOT RNTuple file (requires ``swiftest[hep]``).

        Needs the Arrow output store, which exists once the simulation has run or when an existing ``data.swiftest``
        directory has been read.

        Raises
        ------
        RuntimeError
            If there is no Arrow output store.
        """
        return self._require_arrow_store().to_root(output_path)

    def to_xarray(
        self,
        kind: Literal["data", "collisions", "encounters", "ring", "perturbers"] = "data",
        *,
        compute_elements: bool = True,
        frames: slice | None = None,
    ) -> xr.Dataset:
        """
        Convert the simulation's output to a dense xarray Dataset, one time per output frame.

        With an Arrow output store (after a run, or when ``data.swiftest`` has been read) the dataset is built from the
        store, which converts the whole run unless ``frames`` selects part of it. Without output, "data" gives the
        initial conditions (:attr:`init_cond`).

        Parameters
        ----------
        kind : {"data", "collisions", "encounters", "ring", "perturbers"}, default "data"
            Which dataset to convert. "perturbers" gives, for a run with external perturbers
            (:meth:`add_external_perturbers`), the perturbers' masses, radii, and positions and velocities relative to
            this simulation's central body at each of its output frames, interpolated across the perturber simulation's
            step as the forces are, with the perturbers named as the perturber simulation names them.
        compute_elements : bool, default True
            For "data", compute the orbital elements that the output does not hold.
        frames : slice, optional
            For "data", convert only these output frames, for example ``slice(-1, None)`` for the last one.

        Raises
        ------
        ValueError
            For an unknown ``kind``.
        """
        if self._arrow_store is not None:
            out = _held(self._arrow_store.to_xarray(kind=kind, compute_elements=compute_elements, frames=frames))
            if kind == "perturbers":
                return self._name_perturbers(out)
            return self._annotate_units(out) if kind == "data" else out
        if kind == "perturbers":
            return xr.Dataset()
        if kind == "data":
            if len(self._data) > 0:
                return self._data if frames is None else self._data.isel(time=frames)
            return self.init_cond
        if kind == "collisions":
            return self._collisions
        if kind == "encounters":
            return self._encounters
        if kind == "ring":
            return self._ring
        raise ValueError(f"Unknown dataset kind {kind!r}; expected 'data', 'collisions', 'encounters', 'ring', or 'perturbers'.")

    def _name_perturbers(self, ds: xr.Dataset) -> xr.Dataset:
        """Name the external perturbers in ``ds`` as the perturber simulation names them, where it can be read."""
        if "id" not in ds:
            return ds
        levels = self._perturber_levels()
        lookup = {}
        for depth, level in enumerate(levels):
            store = level._arrow_store
            if store is None or not len(store.bodies):
                continue
            bodies = store.bodies
            for i, name in zip(ak.to_list(bodies["id"]), ak.to_list(bodies["name"]), strict=True):
                # Match inherit_direct in swiftest_ext_pert.f90. Local ids stay unchanged.
                key = int(i) if depth == 0 else -(int(i) * (len(levels) - 1) + depth)
                lookup[key] = str(name).strip()
        names = [lookup.get(int(i), str(n)) for i, n in zip(ds["id"].values, ds["name"].values, strict=True)]
        return ds.assign_coords(name=np.asarray(names, dtype=str))

    def _output_frame_count(self) -> int:
        """The number of output frames."""
        if self._arrow_store is not None:
            return int(self._arrow_store.nframes)
        if len(self._data) > 0:
            return int(self._data.sizes.get("time", 1))
        raise ValueError("The simulation has no output to take a frame from: run it, or read a run's output")

    def _output_frame(self, frame: int) -> xr.Dataset:
        """One output frame as a dataset with a time dimension of length 1, read from the run's output."""
        nframes = self._output_frame_count()
        if not -nframes <= frame < nframes:
            raise IndexError(f"Frame {frame} is out of range: the output has {nframes} frames")
        index = frame % nframes
        if self._arrow_store is not None:
            ds = self._arrow_store.to_xarray(kind="data", frames=slice(index, index + 1))
        else:
            ds = self._data.isel(time=[index])
        return ds.copy(deep=True).load()

    def init_cond_from_frame(self, frame: int = -1, **kwargs: Any) -> None:
        """
        Make an output frame the initial conditions of the next run, to continue a run from it.

        :attr:`init_cond` becomes the bodies of that frame, and ``tstart`` becomes its time; set a new ``tstop`` before
        running again (with a ``dt`` of the other sign to turn a backward run around). The next :meth:`run` replaces the current output, so keep a copy of it if it is needed.
        Bodies can be edited after this, as before any run.

        Parameters
        ----------
        frame : int, default -1
            The output frame, counted from 0; negative values count from the end, so -1 is the last frame.
        **kwargs : Any
            ``verbose``.

        Raises
        ------
        ValueError
            If the simulation has no output.
        IndexError
            If there is no such frame.
        """
        verbose = kwargs.pop("verbose", self.verbose)
        _reject_unknown_kwargs("init_cond_from_frame", kwargs, ["frame", "verbose"])
        ds = self._output_frame(frame)
        old = self._init_cond
        self.init_cond = ds
        old.close()
        self._scrub_init_cond()
        tstart = float(ds["time"].values[0])
        self.set_parameter(tstart=tstart, verbose=False, _verbose_call_only=True)
        _log.info(f"The initial conditions are now output frame {frame}, at t = {tstart:.6g} {self.TU_name}", verbose)
        dt = self.param.get("DT")
        if self.param.get("TSTOP") is not None and (self.param["TSTOP"] - tstart) * (dt if dt else 1.0) <= 0:
            _warn.warn(
                f"tstop ({self.param['TSTOP']}) is not after the new tstart ({tstart}) in the direction of the run: set a new "
                f"tstop (and dt, to change direction)"
            )

    def replay_encounter(
        self,
        encounter: int | None = None,
        *,
        time: float | None = None,
        simdir: os.PathLike | str | None = None,
        encounter_save: Literal["TRAJECTORY", "BOTH"] = "BOTH",
        overwrite: bool = False,
        **kwargs: Any,
    ) -> Simulation:
        """
        Integrate through an encounter again, in detail, from the output frame before it.

        A run that saves only the closest approach of each encounter (``encounter_save="CLOSEST"``) stays small, and this
        gives the detail of the encounters that need it afterwards. A copy of the run, in its own directory, restarts from
        the last output frame before the encounter and runs to the next frame of the original, with a frame every step
        and the encounter trajectories saved. A restart reproduces the run exactly, so the replay ends on the original's
        next frame bit for bit; a warning says so if it does not. The replay holds the encountering bodies at every
        substep (``encounter_log.trajectory``) and the whole system at every step across the encounter (``frames``).

        Parameters
        ----------
        encounter : int, optional
            The row of the encounter in ``encounter_log.closest``.
        time : float, optional
            A time to replay through instead, in the run's time units: the run is replayed from the last frame at or
            before it.
        simdir : path-like, optional
            Where to put the replay. The default is ``<simdir>_replays/frame_<n>`` beside the simulation directory, with
            ``n`` the frame it starts from.
        encounter_save : {"BOTH", "TRAJECTORY"}, default "BOTH"
            The encounter records the replay saves.
        overwrite : bool, default False
            Replace a replay already in ``simdir``.
        **kwargs : Any
            ``verbose``.

        Returns
        -------
        Simulation
            The replay, with its output read.

        Raises
        ------
        ValueError
            If neither or both of `encounter` and `time` are given, the run has external perturbers, or the time is
            outside the run.
        IndexError
            If there is no such encounter.
        FileExistsError
            If `simdir` holds a replay and `overwrite` is false.

        Notes
        -----
        The replay matches the original only if it runs the same way: the same version of the solver, no parameters
        changed in the copy, and, where the summation order depends on them, the same number of OpenMP threads.
        A run that used Coarrays is replayed by the serial solver, so its test particles may differ in the last bits.
        """
        verbose = kwargs.pop("verbose", self.verbose)
        _reject_unknown_kwargs("replay_encounter", kwargs, ["verbose"])
        if (encounter is None) == (time is None):
            raise ValueError("Give either encounter (a row of encounter_log.closest) or time, not both or neither")
        if self.param.get("EXT_PERT_DIR"):
            raise ValueError("A run with external perturbers restarts only from its last frame, so it cannot be replayed")
        encounter_save = str(encounter_save).upper()
        if encounter_save not in ("TRAJECTORY", "BOTH"):
            raise ValueError(f"encounter_save must be TRAJECTORY or BOTH, not {encounter_save!r}")

        store = self._require_arrow_store()
        if encounter is not None:
            closest = self.encounter_log.closest
            if not -len(closest) <= int(encounter) < len(closest):
                raise IndexError(f"Encounter {encounter} is out of range: the run saved {len(closest)} closest approaches")
            t_enc = float(closest.time[int(encounter)])
        else:
            t_enc = float(time)  # type: ignore[arg-type]

        nframes = int(store.nframes)
        times = np.array([store.frame_time(i) for i in range(nframes)])
        direction = 1.0 if self.param.get("DT", 1.0) > 0 else -1.0
        before = np.nonzero((times - t_enc) * direction <= 0.0)[0]
        tstop = self.param.get("TSTOP")
        if before.size == 0 or (nframes > 0 and (t_enc - times[-1]) * direction > 0 and (tstop - t_enc) * direction < 0):
            raise ValueError(f"t = {t_enc:.15g} {self.TU_name} is outside the run, from {times[0]:.15g} to {tstop:.15g}")
        frame = int(before[-1])
        t_end = float(times[frame + 1]) if frame + 1 < nframes else float(tstop)

        dest = Path(simdir) if simdir is not None else Path(f"{self.simdir}_replays") / f"frame_{frame}"
        dest = dest.resolve()
        if dest == self.simdir.resolve():
            raise ValueError("The replay needs its own directory, not the simulation's")
        if dest.exists():
            if not overwrite:
                raise FileExistsError(f"{dest} exists: pass overwrite=True to replace it, or another simdir")
            shutil.rmtree(dest)

        # The replay saves its own encounters, and the original's may be large
        bin_out = str(self.param.get("BIN_OUT", "data.swiftest"))

        def skip(directory: str, names: list[str]) -> list[str]:
            if Path(directory).name == bin_out:
                return [n for n in names if n.startswith(("closest_encounters", "encounter_"))]
            if Path(directory).resolve() == self.simdir.resolve():
                return [n for n in names if n == "swiftest.log"]
            return []

        shutil.copytree(self.simdir, dest, ignore=skip)
        version = store.metadata.get("swiftest_version")
        _log.info(
            f"Replaying the run from frame {frame} (t = {times[frame]:.15g}) to t = {t_end:.15g} {self.TU_name} in {dest}",
            verbose,
        )

        replay = Simulation(simdir=str(dest), read_data=True, verbose=False)
        settings = {"tstop": t_end, "istep_out": 1, "encounter_save": encounter_save, "verbose": verbose}
        if frame == 0:
            # A run starts from its first frame, so it runs again from the initial conditions
            replay.run(restart=False, tstart=float(times[0]), **settings)
        else:
            replay.run(restart_from=frame, **settings)
        replay = Simulation(simdir=str(dest), read_data=True, verbose=False)

        if frame + 1 < nframes:
            original, replayed = self._output_frame(frame + 1), replay._output_frame(-1)
            differ = [name for name in ("rh", "vh") if not _frames_identical(original, replayed, name)]
            if differ:
                from . import __version__

                cause = ""
                if version and version != __version__:
                    cause = f" The run was made with Swiftest {version}, and this is {__version__}."
                _warn.warn(
                    f"The replay does not end on the original's frame {frame + 1}: {' and '.join(differ)} differ. The run "
                    f"did not go the same way, so the replay shows an encounter like the original's, not the same "
                    f"one.{cause} See the notes of replay_encounter."
                )
        return replay

    @property
    def is_legacy_format(self) -> bool:
        """
        True if ``simdir`` contains legacy NetCDF4 files (e.g. ``data.nc`` / ``init_cond.nc``)
        and is not currently backed by a Swiftest Arrow IPC store.
        """
        if self._arrow_store is not None:
            return False
        info = detect_legacy_simulation(self.simdir, param_file=Path(self.param_file).name)
        return info.is_legacy

    def migrate(
        self,
        *,
        output_dir: os.PathLike | str | None = None,
        output_format: Literal["XV", "XVEL"] = "XV",
        precision: Literal["preserve", "double", "float"] = "preserve",
        update_params: bool = True,
        verify: bool = True,
        remove_legacy: bool = False,
        overwrite: bool = False,
        dry_run: bool = False,
        to_parquet: bool = False,
        batch_frames: int = 128,
        verbose: bool | None = None,
    ) -> MigrationReport:
        """
        Migrate this simulation's legacy NetCDF4 files to the Swiftest Arrow IPC format.

        Closes open NetCDF handles, delegates to :func:`swiftest.migrate_simulation`, and
        reloads the migrated Arrow dataset in place (when ``output_dir is None`` and
        ``dry_run=False``) so ``sim.frames``, ``sim.bodies``, ``sim.collision_tree``, and
        ``sim.encounter_log`` are immediately available.
        """
        if verbose is None:
            verbose = self.verbose
        self.close()
        report = migrate_simulation(
            self.simdir,
            output_dir=output_dir,
            param_file=Path(self.param_file).name,
            output_format=output_format,
            precision=precision,
            update_params=update_params,
            verify=verify,
            remove_legacy=remove_legacy,
            overwrite=overwrite,
            dry_run=dry_run,
            to_parquet=to_parquet,
            batch_frames=batch_frames,
            verbose=verbose,
        )
        if report.migrated and output_dir is None and update_params:
            self.read_param(verbose=verbose)
            self.read_output_file(verbose=verbose)
        return report

    def close(self) -> None:
        """Close any open Arrow IPC memory maps and NetCDF file handles on this Simulation."""
        if self._external_perturbers is not None:
            self._external_perturbers.close()
        self._close_arrow_store()
        for attr in ("_data", "_init_cond", "_encounters", "_collisions", "_ring"):
            ds = getattr(self, attr, None)
            if ds is not None and hasattr(ds, "close"):
                ds.close()

    def __enter__(self) -> Simulation:
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close()

    def clean(self, deep: bool = False, **kwargs) -> None:
        """
        Cleans up simulation directory by deleting old files (dump, logs, and output files).

        Parameters
        ----------
        deep : bool, default False
            If True, delete everything Swiftest wrote in the simulation directory, including the initial conditions and
            parameter files, and then the directory itself if nothing else is left in it. Files that Swiftest did not
            write (a YORP table, a script, notes) are kept, with a warning, and so is the directory that holds them.
        **kwargs : Any
            A dictionary of additional keyword arguments.

        Returns
        -------
        None

        Raises
        ------
        ValueError
            If ``deep`` is True and the simulation directory is a file-system root, the home directory, the current
            working directory, or a directory containing one of them.
        """
        verbose = kwargs.pop("verbose", self.verbose)
        self._close_arrow_store()
        if getattr(self, "_encounters", None) is not None:
            self._encounters.close()
        if getattr(self, "_collisions", None) is not None:
            self._collisions.close()
        self.encounters = _held()
        self.collisions = _held()
        if deep:
            self.close()
            simdir = self.simdir
            if simdir.is_dir():
                _fsutil.check_removable_dir(simdir)
                _log.info(f"Removing simulation directory {simdir}", verbose)
                kept = _remove_simulation_products(simdir, self._simulation_product_names(), self._simulation_child_dirs())
                if kept:
                    shown = ", ".join(sorted(kept)[:5]) + (", ..." if len(kept) > 5 else "")
                    warnings.warn(
                        f"Kept {simdir} because it holds files that Swiftest did not write: {shown}. "
                        "Delete them yourself if they are not needed.",
                        stacklevel=2,
                    )
                else:
                    simdir.rmdir()
            self.init_cond = _held()
            self._data = _held()
            if self._uses_ringmoons:
                self.ring = _held()
            return
        else:
            self.init_cond.load()
            self.init_cond.close()
            if self._uses_ringmoons:
                self.ring.load()
                self.ring.close()

        # Forget the output read from the files about to be removed
        self._data.close()
        self._data = _held()

        _log.info(f"Cleaning up simulation directory {self.simdir} of old output files.", verbose)

        old_files = [self.simdir / name for name in _RUN_OUTPUT_NAMES]
        old_files.append(self.simdir / self.param["BIN_OUT"])
        old_files.extend(self.simdir.glob("param.*.in"))

        for f in old_files:
            if f.is_dir() and not f.is_symlink():
                shutil.rmtree(f)
            elif f.exists() or f.is_symlink():
                f.unlink()

        return

    def _simulation_product_names(self) -> set[str]:
        """Names, relative to ``simdir``, of the files and directories this simulation writes."""
        names = set(_RUN_OUTPUT_NAMES) | {"param.yaml", "param.in", "param.restart.in", "data.parquet"}
        if getattr(self, "_param_file", None):
            names.add(Path(self.param_file).name)
        for key in ("BIN_OUT", "NC_IN", "RING_FILE"):
            value = self.param.get(key)
            if value:
                names.add(os.fspath(value))
        return names

    def _simulation_child_dirs(self) -> list[str]:
        """Relative directory names along the chain, stopping at any symlink."""
        dirs = []
        level = self
        while level is not None and level.param.get("EXT_PERT_DIR"):
            name = _fsutil.validate_relative_name(level.param["EXT_PERT_DIR"], "EXT_PERT_DIR")
            if (level.simdir / name).is_symlink():
                break
            dirs.append(name)
            level = level.external_perturbers
        return dirs

    def _set_central_body(
        self,
        align_to_central_body_rotation: bool = False,
        cb_in_dsnew: bool = False,
        **kwargs: Any,
    ):
        """
        Sets the central body to be the most massive body in the dataset. Cartesian position and velocity Cartesian coordinates are rotated  If align_to_central_body_rotation is True, the rotation pole is set to the z-axis.

        Parameters
        ----------
        align_to_central_body_rotation : bool, default False
            If True, the rotation pole is set to the z-axis.

        Returns
        -------
        None

        """
        verbose = kwargs.pop("verbose", self.verbose)

        if "Gmass" not in self.init_cond:
            return  # no massive bodies yet: nothing to choose from

        if "name" in self.init_cond.dims:
            dim = "name"
        elif "id" in self.init_cond.dims:
            dim = "id"
        else:
            raise ValueError("No 'name' or 'id' dimensions found in dataset.")
        cbidx = int(self.init_cond.Gmass.isel(time=0, missing_dims="ignore").argmax(dim=dim))
        cbid = self.init_cond.id.isel({dim: cbidx}).item()
        cbname = self.init_cond.name.isel({dim: cbidx}).item()

        recompute_el = False
        if cbid != 0:
            recompute_el = True
            # The shapes follow their bodies' ids
            old_cb_shape = self.shapes.pop(0, None)
            if cbid in self.shapes:
                self.shapes[0] = self.shapes.pop(cbid)
            if old_cb_shape is not None:
                self.shapes[int(cbid)] = old_cb_shape
            if "name" in self.init_cond.dims:
                if 0 in self.init_cond.id.values:
                    name_0 = str(self.init_cond.name.isel(name=self.init_cond.id == 0).values[0])
                    self.init_cond["id"].loc[{"name": name_0}] = cbid
                self.init_cond["id"].loc[{"name": cbname}] = 0
                self.init_cond["particle_type"].loc[{"name": cbname}] = constants.CB_TYPE_NAME
            else:
                if 0 in self.init_cond.id.values:
                    self.init_cond["id"].loc[{"id": 0}] = cbid
                self.init_cond["id"].loc[{"id": cbid}] = 0
                self.init_cond["particle_type"].loc[{"id": cbid}] = constants.CB_TYPE_NAME
            self.init_cond = self._set_particle_type(self.init_cond)

        # Ensure that the central body is at the origin
        if "name" in self.init_cond.dims:
            cbda = self.init_cond.sel(name=cbname)
        else:
            cbda = self.init_cond.sel(id=cbid)

        pos_skip = ["space", "Ip", "rot"]
        for var in self.init_cond.variables:
            if (
                "space" in self.init_cond[var].dims
                and var not in pos_skip
                and bool(self.init_cond[var].notnull().all())
                and bool((cbda[var] != 0.0).any())
            ):
                recompute_el = True
                self.init_cond[var] = self.init_cond[var] - cbda[var]

        # If a new central body was added or the central body origin changed and rotation alignment is requested,
        # rotate the system onto the central body's spin axis and recompute orbital elements.
        if (
            align_to_central_body_rotation
            and (recompute_el or cb_in_dsnew)
            and "rot" in cbda
            and bool(cbda.rot.isel(time=0).notnull().all())
        ):
            cb_rot = cbda.rot.isel(time=0).values
            cb_rot_norm = np.linalg.norm(cb_rot)
            if cb_rot_norm > 0.0 and (np.hypot(cb_rot[0], cb_rot[1]) > 1e-12 * cb_rot_norm or cb_rot[2] < 0.0):
                self.init_cond = self.init_cond.swiftest.rotate(pole=cb_rot)
                recompute_el = True

        if recompute_el:
            self.init_cond = self.init_cond.swiftest.xv2el()

        # A point mass with close-encounter checking disabled has no radius column.
        radius = 0.0
        if "radius" in cbda:
            value = cbda.radius.isel(time=0) if "time" in cbda.radius.dims else cbda.radius
            radius = float(value.item())
        # A central body with a shape is hit through its shape when collision_geometry uses it, so rmin follows the
        # largest sphere the shape holds; the solver keeps the central body's radius as the limit otherwise
        if 0 in self.shapes:
            radius = min(radius, self.shapes[0].inner_radius) if radius > 0.0 else self.shapes[0].inner_radius
        self._set_rmin_from_central_body(radius, verbose=verbose)

        return

    def _shape_arguments(self, arguments: dict[str, Any]) -> Any:
        """
        Takes the shape arguments of add_body out of ``arguments`` and fills in what the shape gives the body.

        Returns the body's :class:`swiftest.shape.BodyShape`, or None if it has none.
        """
        from .shape import ELLIPSOID_FITS, body_shape_properties

        shape = arguments.pop("shape", None)
        semi_axes = arguments.pop("semi_axes", None)
        fit = str(arguments.pop("ellipsoid_fit", "inertia")).lower()
        lmax = arguments.pop("shape_lmax", 0)
        gravity = bool(arguments.pop("shape_gravity", False))
        if gravity and lmax and int(lmax) < 2:
            raise ValueError("shape_gravity requires shape_lmax >= 2 or the default")
        if gravity and not lmax:
            lmax = 16
        for key in ("CB_TYPE_NAME", "verbose", "kwargs"):
            arguments.pop(key, None)
        if shape is None and semi_axes is None:
            if gravity:
                raise ValueError("shape_gravity needs a shape model (shape)")
            return None
        if fit not in ELLIPSOID_FITS:
            raise ValueError(f"ellipsoid_fit must be one of {ELLIPSOID_FITS}, not {fit!r}")
        if lmax is None or int(lmax) < 0:
            raise ValueError("shape_lmax must be >= 0")

        def single(key: str, size: int = 1) -> Any:
            value = arguments.get(key)
            if value is None:
                return None
            flat = np.ravel(np.asarray(value, dtype=np.float64))
            if flat.size != size:
                raise ValueError(f"A body given a shape is added on its own: {key} must be one value")
            return flat if size > 1 else float(flat[0])

        name = arguments.get("name")
        if name is not None and np.size(name) != 1:
            raise ValueError("A body given a shape is added on its own: pass one name")
        if arguments.get("Gmass") is None and arguments.get("mass") is None and arguments.get("density") is None:
            raise ValueError("A body with a shape needs mass, Gmass or density")
        if semi_axes is not None:
            semi_axes = np.ravel(np.asarray(semi_axes, dtype=np.float64))
            if semi_axes.size != 3:
                raise ValueError("semi_axes must hold three semi-axes")
        if shape is not None:
            from pathlib import Path as _Path

            from .shape import ShapeModel

            if not isinstance(shape, (ShapeModel, str, _Path)):
                raise TypeError("shape must be a ShapeModel or the path of a shape model file")
        rotating = bool(self.param.get("ROTATION", False))
        if gravity and not rotating:
            raise ValueError("shape_gravity needs rotation=True: the body's field turns with its attitude")
        body, props = body_shape_properties(
            shape,
            semi_axes,
            du_unit=self._distance_unit(),
            ellipsoid_fit=fit,
            shape_lmax=int(lmax),
            shape_gravity=gravity,
            radius=single("radius"),
            attitude=single("attitude", 4),
            rotating=rotating,
        )
        if arguments.get("radius") is None:
            arguments["radius"] = props["radius"]
        if arguments.get("Gmass") is None and arguments.get("mass") is None:
            arguments["mass"] = single("density") * props["volume"]
        if arguments.get("Ip") is None:
            arguments["Ip"] = props["Ip"]
        if props["c_lm"] is not None and arguments.get("c_lm") is None:
            arguments["c_lm"] = props["c_lm"]
        if props["attitude"] is not None:
            arguments["attitude"] = props["attitude"]
        return body

    def _distance_unit(self) -> Any:
        """The simulation's distance unit, as an astropy unit."""
        import astropy.units as u

        return u.Unit(float(self.param["DU2M"]) * u.m)

    def _set_rmin_from_central_body(self, cb_radius: float, verbose: bool | None = None) -> None:
        """
        Make rmin follow the radius of the central body, unless the user has set it to a larger value of their own.

        rmin follows the central body while it is unset, still at its default (the radius of the Sun), or still at the
        value the central body last gave it. A value the user set is kept, unless it is inside the central body.
        """

        def _same(a: float, b: float | None) -> bool:
            return b is not None and np.isclose(a, b, rtol=1e-12, atol=0.0)

        try:
            current = float(self.param.get("CHK_RMIN"))
        except (TypeError, ValueError):
            current = None
        follows = (
            current is None
            or current < 0.0
            or _same(current, getattr(self, "_rmin_from_cb", None))
            or _same(current, constants.RSun * self.M2DU)
            or current < cb_radius
        )
        if follows:
            self.set_parameter(rmin=cb_radius, verbose=verbose, _verbose_call_only=True)
            self._rmin_from_cb = cb_radius

    @property
    def param(self) -> dict:
        """
        Dict: A dictionary of simulation parameters. These are stored in the param.in file.
        """
        return self._param

    @param.setter
    def param(self, value: dict) -> None:
        if not isinstance(value, dict):
            raise TypeError("Parameter value must be a dictionary")
        self._param = value
        return

    @property
    def frames(self) -> Any:
        """
        Ragged Awkward Array of simulation output frames (``nframes * SwiftestFrame``) backed by Arrow IPC.

        This converts the whole run into memory at once. For long runs, read a few frames at a time with
        :meth:`read_frames` or :meth:`iter_frames` instead.
        """
        return self._require_arrow_store().frames

    def read_frames(self, start: int | None = None, stop: int | None = None, step: int | None = None) -> Any:
        """
        Output frames ``start:stop:step``, the same as ``frames[start:stop:step]``, copying only those frames out of
        the Arrow store (see :meth:`SwiftestArrowStore.read_frames <swiftest.arrow_data.SwiftestArrowStore.read_frames>`).
        """
        return self._require_arrow_store().read_frames(start, stop, step)

    def iter_frames(self, batch_size: int = 64, start: int | None = None, stop: int | None = None) -> Any:
        """
        Iterate over output frames one record at a time, reading ``batch_size`` frames at once (see
        :meth:`SwiftestArrowStore.iter_frames <swiftest.arrow_data.SwiftestArrowStore.iter_frames>`).
        """
        return self._require_arrow_store().iter_frames(batch_size, start, stop)

    @property
    def conservation(self) -> Any:
        """
        Energy, angular momentum, and mass bookkeeping, one record per output frame (see
        :attr:`SwiftestArrowStore.conservation <swiftest.arrow_data.SwiftestArrowStore.conservation>`). ``None`` if the
        run did not track energy.
        """
        return self._require_arrow_store().conservation

    @property
    def ledger(self) -> Any:
        """
        Changes made by processes outside the N-body problem, one record per output frame and process (see
        :attr:`SwiftestArrowStore.ledger <swiftest.arrow_data.SwiftestArrowStore.ledger>`). ``None`` if the run did
        not track energy.
        """
        return self._require_arrow_store().ledger

    def conservation_errors(self) -> xr.Dataset | None:
        r"""
        The relative conservation errors of a run, one value per output frame.

        Energy errors are relative to the magnitude of the total energy at the first frame; the angular momentum error
        is the magnitude of the change of the total angular momentum vector relative to its initial magnitude. Changes
        made by modeled sources and sinks (collisions, escapes and the processes in :attr:`ledger`) are taken out of
        ``energy_numerical`` and ``angular_momentum``, so those two measure the integration error alone.

        Returns
        -------
        xarray.Dataset or None
            With dimension ``time``:

            - ``energy``: :math:`(E - E_0) / |E_0|`, the change of the total energy ``TE``, modeled changes included
            - ``energy_numerical``: ``dE_numerical`` / :math:`|E_0|`, the numerical part of that change
            - ``energy_modeled``: ``dE_modeled`` / :math:`|E_0|`, the part made by collisions, escapes and the ledger
            - ``angular_momentum``: :math:`|\mathbf{L} - \mathbf{L}_0| / |\mathbf{L}_0|`, with
              :math:`\mathbf{L}` = ``L_orbit`` + ``L_rot`` + ``L_escape`` less the ledger's changes

            ``None`` if the run did not track energy.
        """
        cons = self.conservation
        if cons is None or len(cons) == 0:
            return None
        time = ak.to_numpy(cons.time)
        te = ak.to_numpy(cons.TE)
        e0 = abs(te[0])
        if e0 == 0.0:
            raise ValueError("The total energy at the first frame is zero: relative errors are undefined")

        def _vec(v):
            return np.stack([ak.to_numpy(v.x), ak.to_numpy(v.y), ak.to_numpy(v.z)], axis=-1)

        ltot = _vec(cons.L_orbit) + _vec(cons.L_rot) + _vec(cons.L_escape)
        ledger = self.ledger
        if ledger is not None and len(ledger) > 0:
            frame_index = {int(f): i for i, f in enumerate(ak.to_numpy(cons.frame_id))}
            rows = np.array([frame_index.get(int(f), -1) for f in ak.to_numpy(ledger.frame_id)])
            keep = rows >= 0
            np.subtract.at(ltot, rows[keep], _vec(ledger.L)[keep])
        l0 = np.linalg.norm(ltot[0])
        dl = np.linalg.norm(ltot - ltot[0], axis=-1) / l0 if l0 > 0 else np.full(len(time), np.nan)

        data = {
            "energy": (te - te[0]) / e0,
            "energy_numerical": ak.to_numpy(cons.dE_numerical) / e0,
            "energy_modeled": ak.to_numpy(cons.dE_modeled) / e0,
            "angular_momentum": dl,
        }
        return xr.Dataset({k: ("time", np.asarray(v, dtype=np.float64)) for k, v in data.items()}, coords={"time": time})

    def body(self, key: str | int) -> Any:
        """
        The registry record of one body of a run, by name or id.

        Parameters
        ----------
        key : str or int
            The body's name, or its integer id.

        Returns
        -------
        awkward.Record
            The body's row of :attr:`bodies`: its id, name, particle type, status, genealogy and discard record.

        Raises
        ------
        KeyError
            If no body has that name or id (the message suggests close names), or more than one body has the name
            (the message lists their ids; look the body up by id instead).
        """
        bodies = self.bodies
        if isinstance(key, (int, np.integer)) and not isinstance(key, bool):
            matches = np.flatnonzero(ak.to_numpy(bodies.id) == int(key))
            if len(matches) == 0:
                raise KeyError(f"No body has id {int(key)}")
            return bodies[int(matches[0])]
        if not isinstance(key, str):
            raise TypeError(f"A body is looked up by name (str) or id (int), not {type(key).__name__}")
        names = [str(n) for n in ak.to_list(bodies.name)]
        matches = [i for i, n in enumerate(names) if n == key]
        if len(matches) == 1:
            return bodies[matches[0]]
        if len(matches) > 1:
            ids = ", ".join(str(int(bodies.id[i])) for i in matches)
            raise KeyError(f"{len(matches)} bodies are named {key!r} (ids {ids}): look one up by id")
        close = difflib.get_close_matches(key, sorted(set(names)), n=3)
        hint = f" Did you mean {', '.join(repr(c) for c in close)}?" if close else ""
        raise KeyError(f"No body is named {key!r}.{hint}")

    @property
    def bodies(self) -> Any:
        """
        Persistent body genealogy & static-property registry Awkward Array (``nbodies * SwiftestBodyRegistry``).
        """
        return self._require_arrow_store().bodies

    @property
    def collision_tree(self) -> Any:
        """
        Jagged Awkward Array of collision events with zero-copy ``before`` and ``after`` participant arrays.
        """
        return self._require_arrow_store().collision_tree

    @property
    def encounter_log(self) -> SwiftestEncounterLog:
        """
        Split encounter logs (:class:`SwiftestEncounterLog`) with ``.closest`` and ``.trajectory`` views.
        """
        return self._require_arrow_store().encounter_log

    @property
    def data(self) -> xr.Dataset:
        """
        Deprecated: the bodies being set up are :attr:`init_cond`, and a run's output is read with :attr:`frames`,
        :attr:`bodies` or :meth:`to_xarray`.

        After a run, this is the whole output as xarray (``to_xarray()``, kept in memory); before one, it is
        :attr:`init_cond`.

        .. deprecated:: 2026.12
        """
        if _called_from_outside_package():
            warnings.warn(
                "Simulation.data is deprecated: use sim.init_cond for the bodies being set up, and sim.frames, "
                "sim.bodies or sim.to_xarray() for the output of a run",
                DeprecationWarning,
                stacklevel=2,
            )
        if self._has_output():
            if len(self._data) == 0:
                self._data = _held(self._arrow_store.to_xarray(kind="data"))
            return self._data
        return self._init_cond

    @data.setter
    def data(self, value: xr.Dataset) -> None:
        if _called_from_outside_package():
            warnings.warn(
                "Setting Simulation.data is deprecated: set sim.init_cond, or edit the bodies with add_body, "
                "modify_body and remove_body",
                DeprecationWarning,
                stacklevel=2,
            )
        if not isinstance(value, xr.Dataset):
            raise TypeError("Data value must be an xarray Dataset")
        value = _held(value)
        if self._has_output():
            self._data = value
        else:
            self.init_cond = value
        return

    @property
    def init_cond(self) -> xr.Dataset:
        """
        xarray.Dataset: the initial conditions, the bodies that the next run starts from.

        The body methods (:meth:`add_body`, :meth:`modify_body`, :meth:`remove_body`, ...) edit this dataset, and
        :meth:`save` writes it. A run does not change it: to start from an output frame, use
        :meth:`init_cond_from_frame`.

        It records the simulation's units (see :meth:`~swiftest.data.SwiftestDatasetAccessor.to_units`).
        """
        self._annotate_units(self._init_cond)
        return self._init_cond

    @init_cond.setter
    def init_cond(self, value: xr.Dataset) -> None:
        if not isinstance(value, xr.Dataset):
            raise TypeError("Initial conditions value must be an xarray Dataset")
        value = _held(value)
        self._init_cond = value
        return

    @property
    def encounters(self) -> xr.Dataset:
        """
        xarray.Dataset: A dataset containing the encounter history.

        .. deprecated::
            When backed by a Swiftest Arrow IPC dataset, prefer ``sim.encounter_log``
            (or call ``sim.to_xarray("encounters")`` explicitly).
        """
        if len(self._encounters) == 0 and self._arrow_store is not None:
            if _called_from_outside_package():
                warnings.warn(
                    "Simulation.encounters on an Arrow-backed dataset is deprecated; use sim.encounter_log "
                    "or call sim.to_xarray('encounters') explicitly.",
                    DeprecationWarning,
                    stacklevel=2,
                )
            self._encounters = _held(self._arrow_store.to_xarray(kind="encounters"))
        return self._encounters

    @encounters.setter
    def encounters(self, value: xr.Dataset) -> None:
        if not isinstance(value, xr.Dataset):
            raise TypeError("Encounters value must be an xarray Dataset")
        value = _held(value)
        self._encounters = value
        return

    @property
    def collisions(self) -> xr.Dataset:
        """
        xarray.Dataset: A dataset containing the collision history.

        .. deprecated::
            When backed by a Swiftest Arrow IPC dataset, prefer ``sim.collision_tree``
            (or call ``sim.to_xarray("collisions")`` explicitly).
        """
        if len(self._collisions) == 0 and self._arrow_store is not None:
            if _called_from_outside_package():
                warnings.warn(
                    "Simulation.collisions on an Arrow-backed dataset is deprecated; use sim.collision_tree "
                    "or call sim.to_xarray('collisions') explicitly.",
                    DeprecationWarning,
                    stacklevel=2,
                )
            self._collisions = _held(self._arrow_store.to_xarray(kind="collisions"))
        return self._collisions

    @collisions.setter
    def collisions(self, value: xr.Dataset) -> None:
        if not isinstance(value, xr.Dataset):
            raise TypeError("Collisions value must be an xarray Dataset")
        value = _held(value)
        self._collisions = value
        return

    @property
    def ring(self) -> xr.Dataset:
        """
        xarray.Dataset: A dataset containing the ring model in the Ringmoons integrator.
        """
        return self._ring

    @ring.setter
    def ring(self, value: xr.Dataset) -> None:
        if not isinstance(value, xr.Dataset):
            raise TypeError("Ring value must be an xarray Dataset")
        value = _held(value)
        self._ring = value
        return

    @property
    def simdir(self) -> Path:
        """
        Path: The simulation directory.
        """
        return self._simdir

    @simdir.setter
    def simdir(self, value: os.PathLike | Path) -> None:
        try:
            value = Path(value).resolve()
        except TypeError as e:
            raise TypeError(f"The simulation directory must be a path, not {type(value).__name__}") from e

        if value.exists() and not value.is_dir():
            raise NotADirectoryError(
                f"Cannot use {value} as the simulation directory: a file of that name exists. "
                "Delete the file or choose another simdir."
            )
        self._simdir = value
        return

    @property
    def param_file(self) -> Path:
        """
        Path: The parameter file, relative to `simdir`. Setting it changes only the name: the file is written when the
        simulation is saved or run, and read with :meth:`read_param`.
        """
        return self._param_file

    @param_file.setter
    def param_file(self, value: os.PathLike | Path | str) -> None:
        # Only the name changes: read or write the file with read_param() and write_param()
        if not isinstance(value, (str, os.PathLike)):
            raise TypeError(f"param_file must be a path, not {type(value).__name__}")
        self._param_file = value
        return

    @property
    def MU_name(self) -> str:
        """
        str: The name of the mass unit currently defined in the simulation.
        """
        return self._MU_name

    @MU_name.setter
    def MU_name(self, value: str) -> None:
        if value is None:
            value = "MU"
        if not isinstance(value, str):
            raise TypeError("Mass unit name value must be a string")
        self._MU_name = value
        return

    @property
    def DU_name(self) -> str:
        """
        str: The name of the distance unit currently defined in the simulation.
        """
        return self._DU_name

    @DU_name.setter
    def DU_name(self, value: str) -> None:
        if value is None:
            value = "DU"
        if not isinstance(value, str):
            raise TypeError("Distance unit name value must be a string")
        self._DU_name = value
        return

    @property
    def TU_name(self) -> str:
        """
        str: The name of the time unit currently defined in the simulation.
        """
        return self._TU_name

    @TU_name.setter
    def TU_name(self, value: str) -> None:
        if value is None:
            value = "TU"
        if not isinstance(value, str):
            raise TypeError("Time unit name value must be a string")
        self._TU_name = value
        return

    @property
    def MU2KG(self) -> FloatLike:
        """
        np.float64: The conversion factor from mass unit to kilograms.
        """
        return self._MU2KG

    @MU2KG.setter
    def MU2KG(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Mass unit to kilogram conversion value must be a float")
        self._MU2KG = float(value)
        self._KG2MU = 1.0 / self._MU2KG
        return

    @property
    def KG2MU(self) -> FloatLike:
        """
        np.float64: The conversion factor from kilograms to mass unit.
        """
        return self._KG2MU

    @KG2MU.setter
    def KG2MU(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Kilogram to mass unit conversion value must be a float")
        self._KG2MU = float(value)
        self._MU2KG = 1.0 / self._KG2MU
        return

    @property
    def DU2M(self) -> FloatLike:
        """
        np.float64: The conversion factor from distance unit to meters.
        """
        return self._DU2M

    @DU2M.setter
    def DU2M(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Distance unit to meter conversion value must be a float")
        self._DU2M = float(value)
        self._M2DU = 1.0 / self._DU2M
        return

    @property
    def M2DU(self) -> FloatLike:
        """
        np.float64: The conversion factor from meters to distance unit.
        """
        return self._M2DU

    @M2DU.setter
    def M2DU(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Meter to distance unit conversion value must be a float")
        self._M2DU = float(value)
        self._DU2M = 1.0 / self._M2DU
        return

    @property
    def TU2S(self) -> FloatLike:
        """
        np.float64: The conversion factor from time unit to seconds.
        """
        return self._TU2S

    @TU2S.setter
    def TU2S(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Time unit to second conversion value must be a float")
        self._TU2S = float(value)
        self._S2TU = 1.0 / self._TU2S
        return

    @property
    def S2TU(self) -> FloatLike:
        """
        np.float64: The conversion factor from seconds to time unit.
        """
        return self._S2TU

    @S2TU.setter
    def S2TU(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Second to time unit conversion value must be a float")
        self._S2TU = float(value)
        self._TU2S = 1.0 / self._S2TU
        return

    @property
    def GU(self) -> FloatLike:
        """
        np.float64: The gravitational constant in the simulation units.
        """
        return self._GU

    @GU.setter
    def GU(self, value: FloatLike) -> None:
        if not isinstance(value, (float, int, np.number)):
            raise TypeError("Gravitational constant value must be a float")
        self._GU = np.float64(value)
        return

    @property
    def composition(self) -> str | None:
        """The active T+U composition, or None for an integrator without a composition."""
        return self.param.get("COMPOSITION")

    @property
    def integrator(self) -> str:
        """
        str: The name of the integrator used in the simulation. The built-in integrators are "symba" (SyMBA), "rmvs"
        (Regularized Mixed Variable Symplectic), "whm" (Wisdom-Holman Method), "helio" (Democratic Heliocentric), "tu" (also "tu4")
        (T+U 4th order) and "ias15" (IAS15). Add-ons such as Ringmoons ride on an integrator as extensions
        (:meth:`add_extension`).
        """
        return self._integrator

    @integrator.setter
    def integrator(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("Integrator value must be a string")

        valid_integrator = constants.INTEGRATOR_NAMES
        value = extensions.normalize_integrator_name(value)
        if value not in valid_integrator:
            raise ValueError(_invalid_choice("integrator", value, list(valid_integrator)))

        for ext in self.extensions.values() if getattr(self, "_extension_objs", None) is not None else ():
            ext.check_integrator(value)
        self._integrator = value
        if getattr(self, "_param", None):
            if value == "tu4":
                self.param.setdefault("COMPOSITION", "PEFRL")
            else:
                self.param.pop("COMPOSITION", None)
            self._apply_parameter_rules()
        return

    @property
    def _param_to_argument(self) -> dict[str, str]:
        """
        dict: Parameter-file keys mapped to the arguments of :meth:`set_parameter`. The parameters of extensions are
        set through each extension (``sim.ringmoons.set_parameter``).
        """
        return self._builtin_param_to_argument

    # -- Extensions (prototype for #216) ---------------------------------------------------------------------------

    @property
    def extensions(self) -> dict[str, extensions.Extension]:
        """
        dict: The enabled extensions, by name, in the order they are registered. An extension is enabled when its
        switch is on in the parameters (``RINGMOONS = T``), however it got there. The order in which the
        solver nests their operators is set by the solver, not by this order.
        """
        out = {}
        for name, cls in extensions.Extension._registry.items():
            if getattr(self, "_param", None) is not None and extensions._truthy(self.param.get(cls.switch_param, False)):
                if name not in self._extension_objs:
                    self._extension_objs[name] = extensions.Extension.maker(name, self)
                out[name] = self._extension_objs[name]
        return out

    def add_extension(self, name: str, **kwargs: Any) -> extensions.Extension:
        """
        Enable an extension (add-on) by its registered name, and set its parameters from ``kwargs``. Returns the
        extension, which is also reached as the attribute of the simulation named for it (``sim.ringmoons``).

        Parameters
        ----------
        name : str
            A name of :meth:`swiftest.extensions.Extension.available`, as in ``"ringmoons"``.
        **kwargs : Any
            Passed to the extension's ``set_parameter``.
        """
        key = name.strip().lower()
        ext = self._extension_objs.get(key) or extensions.Extension.maker(key, self)
        ext.enable()
        self._extension_objs[key] = ext
        if kwargs:
            ext.set_parameter(**kwargs)
        return ext

    def remove_extension(self, name: str, keep_parameters: bool = False) -> None:
        """
        Disable an extension. Unless ``keep_parameters``, its own parameters are taken out of the parameter file too.
        """
        key = name.strip().lower()
        if key not in self.extensions:
            raise KeyError(f"The {name!r} extension is not enabled. Enabled: {list(self.extensions)}")
        self._extension_objs.pop(key).remove(keep_parameters=keep_parameters)

    def __getattr__(self, name: str) -> Any:
        # Called only for attributes that are not found otherwise: an enabled extension, by its name
        if name.startswith("_"):
            raise AttributeError(name)
        if name in extensions.Extension._registry:
            enabled = self.extensions
            if name in enabled:
                return enabled[name]
            raise AttributeError(f"The {name!r} extension is not enabled: call sim.add_extension({name!r})")
        raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")

    @property
    def _in_symba_family(self) -> bool:
        """
        bool: True if the integrator is built on SyMBA (:data:`~swiftest.constants.SYMBA_FAMILY`).
        """
        return self.integrator in constants.SYMBA_FAMILY

    @property
    def _symba_plpl_active(self) -> bool:
        """
        bool: True if this integrator acts as SyMBA with massive-body close encounters enabled.
        """
        return self._acts_as_symba and bool(getattr(self, "_param", None) is None or self.param.get("CHK_PLPL", True))

    @property
    def _resolves_collisions(self) -> bool:
        """
        bool: True if the integrator can bounce or fragment colliding bodies. The solver merges every collision for the
        other integrators, whatever collision model is set.
        """
        return (self._in_symba_family and bool(getattr(self, "_param", None) is None or self.param.get("CHK_PLPL", True))) or (
            self.integrator == "ias15"
        )

    @staticmethod
    def _choice(name: str, value: Any, choices: Sequence[str]) -> str:
        """
        Return value upper-cased if it is one of choices, and raise ValueError otherwise.
        """
        if not isinstance(value, str) or value.strip().upper() not in choices:
            raise ValueError(_invalid_choice(name, value, choices))
        return value.strip().upper()

    @property
    def _acts_as_symba(self) -> bool:
        """
        bool: True for SyMBA itself, but not for the Ringmoons variants.
        """
        return self.integrator == "symba"

    @property
    def _has_ring(self) -> bool:
        """bool: True if a ring has been added (whether or not the integrator uses it)."""
        return "ringbin" in getattr(self, "_ring", _held()).dims

    @property
    def _uses_ringmoons(self) -> bool:
        """
        bool: True if the Ringmoons extension, with its ring and seeds, rides on the system (``RINGMOONS = T``).
        """
        return bool(getattr(self, "_param", None) and self.param.get("RINGMOONS", False))

    @property
    def codename(self) -> str:
        """
        Literal["Swiftest","Swifter","Swift"]: The name of the n-body code used in the simulation. Currently supports "Swiftest", "Swifter", and "Swift".
        """
        return self._codename

    @codename.setter
    def codename(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("Code name value must be a string")

        valid_codename = ["Swiftest", "Swifter", "Swift"]
        if value.title() not in valid_codename:
            raise ValueError(_invalid_choice("code name", value, valid_codename))

        self._codename = value.title()
        return

    @property
    def verbose(self) -> bool:
        """
        bool: A boolean value indicating whether verbose output is enabled.
        """
        return self._verbose

    @verbose.setter
    def verbose(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("verbose value must be a boolean")
        self._verbose = value
        return

    @property
    def restart(self) -> bool:
        """
        bool: A boolean value indicating whether the run should be restarted from a previous output.
        """
        return self._restart

    @restart.setter
    def restart(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("restart value must be a boolean")
        self._restart = value
        return

    @property
    def ephemeris_date(self) -> str:
        """
        The epoch of the ephemerides in TDB: an ISO date (YYYY-MM-DD) or date and time (YYYY-MM-DDTHH:MM:SS.ffffff).
        """
        return self._ephemeris_date

    @ephemeris_date.setter
    def ephemeris_date(self, value: Any) -> None:
        """
        Sets the epoch of the ephemerides: "MBCL", "TODAY", a date (YYYY-MM-DD), a date and time (YYYY-MM-DDTHH:MM:SS,
        in TDB), or an astropy ``Time``. Raises ``ValueError`` for anything else.
        """
        self._ephemeris_date = _parse_ephemeris_date(value)

    @property
    def ring_file(self) -> Path:
        """
        Path to the ring file in a Ringmoons integrator. An Arrow run keeps the ring in its initial conditions dataset;
        other runs have a separate file (``RING_FILE``, by default ring.nc).
        """
        if is_arrow_type(self.param.get("IN_TYPE")):
            return Path(self.simdir) / self.param["NC_IN"]
        return self._legacy_ring_file

    @property
    def _legacy_ring_file(self) -> Path:
        """Path to a separate ring file, as retired NetCDF runs and ASCII initial conditions have."""
        ring = self.param.get("RING_FILE")
        if ring and Path(ring).suffix.lower() not in ("", ".swiftest"):
            return Path(self.simdir) / ring
        return Path(self.simdir) / "ring.nc"
