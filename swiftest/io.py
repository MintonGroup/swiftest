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

import functools
import os
import re
import sys
import warnings
from collections.abc import Iterator
from pathlib import Path
from typing import Any, Literal

import numpy as np
import xarray as xr

from . import _log, _params
from ._fsutil import atomic_open
from .arrow_data import SwiftestArrowStore, is_arrow_dataset_dir, is_arrow_type, write_arrow_init_cond
from .constants import AU2M, GC, JD2S, YR2S, MSun


def _require_legacy_netcdf4(context: str = "Reading legacy NetCDF4 (.nc) files") -> Any:
    """Import optional ``netCDF4`` for legacy migration/reading or raise an actionable error."""
    try:
        import netCDF4
    except ImportError as exc:
        raise ImportError(
            f"{context} requires the optional 'legacy' extra (NetCDF4 has been retired from Swiftest core). "
            'Install it with: python -m pip install "swiftest[legacy]" and run `swiftest-migrate <simdir>` to convert to Arrow IPC.'
        ) from exc
    return netCDF4


def dask_netcdf_engine() -> str:
    """Return the xarray engine used to read legacy NetCDF4 files (requires ``swiftest[legacy]``)."""
    _require_legacy_netcdf4("Reading legacy NetCDF4 files")
    return "netcdf4"


# The parameter file keys by type, from the parameter schema (swiftest/parameters.yaml)
_SCHEMA = _params.schema()

# Keys that Swiftest has and Swifter does not, dropped when converting a parameter file for Swifter
newfeaturelist = (*(p.key for p in _SCHEMA.parameters if not p.swifter), "FRAGMENTATION")

# Values converted from their text when a parameter file is read
bool_param = _SCHEMA.keys_of_type("bool")
int_param = _SCHEMA.keys_of_type("int")
float_param = _SCHEMA.keys_of_type("float")
quad_param = _SCHEMA.keys_of_type("quad")
upper_str_param = _SCHEMA.keys_of_type("choice")

# The order in which the keys are written; SEED and keys outside the schema follow
param_keys = ["! VERSION"] + [p.key for p in _SCHEMA.parameters if p.key != "SEED"]

# This defines the dataset variables that are strings, which must be processed due to quirks in how NetCDF-Fortran
# handles strings differently than Python's Xarray.
string_varnames = ["name", "particle_type", "origin_type", "stage", "regime"]
char_varnames = ["space", "quaternion", "inertia_row", "inertia_col"]
int_varnames = ["id", "ntp", "npl", "nplm", "discard_body_id", "collision_id", "status", "collision_body", "ringbin"]


def _bool2yesno(boolval):
    """
    Converts a boolean into a string of either "YES" or "NO".

    Parameters
    ----------
    boolval : bool
        Input value

    Returns
    -------
    str
        {"YES","NO"}
    """
    if boolval:
        return "YES"
    else:
        return "NO"


def _bool2tf(boolval):
    """
    Converts a boolean into a string of either "T" or "F".

    Parameters
    ----------
    boolval : bool
        Input value

    Returns
    -------
    str
        {"T","F"}

    """
    if boolval:
        return "T"
    else:
        return "F"


def _str2bool(input_str):
    """
    Converts a string into an equivalent boolean.

    Parameters
    ----------
    input_str : {"YES", "Y", "T", "TRUE", ".TRUE.", "NO", "N", "F", "FALSE", ".FALSE."}
        Input string. Input is case-insensitive.

    Returns
    -------
    bool

    """
    if type(input_str) is bool:
        return input_str
    valid_true = ["YES", "Y", "T", "TRUE", ".TRUE."]
    valid_false = ["NO", "N", "F", "FALSE", ".FALSE."]
    if input_str.upper() in valid_true:
        return True
    elif input_str.upper() in valid_false:
        return False
    else:
        raise ValueError(f"{input_str} is not recognized as boolean")


def _real2float(realstr):
    """
    Converts a Fortran-generated ASCII string of a real value into a numpy float64 type.

    Handles cases where double precision
    numbers in exponential notation use 'd' or 'D' instead of 'e' or 'E'

    Parameters
    ----------
    realstr : str
        Fortran-generated ASCII string of a real value.

    Returns
    -------
    float
        The converted floating point value of the input string
    """
    return np.float64(realstr.replace("d", "E").replace("D", "E"))


def _real2quad(realstr):
    """
    Converts a Fortran-generated ASCII string of a real value into a float.

    Handles cases where double precision numbers in exponential notation use 'd' or 'D' instead of 'e' or 'E'

    Parameters
    ----------
    realstr : str
        Fortran-generated ASCII string of a real value.

    Returns
    -------
    float
        The converted floating point value of the input string
    """
    return float(realstr.replace("d", "E").replace("D", "E"))


def read_swiftest_param(param_file_name: os.PathLike, param: dict, verbose: bool = True) -> dict:
    """
    Reads in a Swiftest param.in file and saves it as a dictionary.

    Parameters
    ----------
    param_file_name : PathLike
        File name of the input parameter file
    param : dict
        Dictionary to store the entries in the user parameter file
    verbose : bool, default True
        Print out information about the file being read

    Returns
    -------
    param : dict
        A dictionary containing the entries in the user parameter file
    """
    param["! VERSION"] = "Swiftest parameter input file"

    # Read param.in file
    _log.info(f"Reading Swiftest file {param_file_name}", verbose)
    try:
        with Path.open(param_file_name) as f:
            for line in f.readlines():
                fields = line.split()
                if len(fields) > 0:
                    if fields[0][0] != "!":
                        key = fields[0].upper()
                        if key != "SPIN_PRECESSION":
                            param[key] = fields[1]
                    # Special case of CHK_QMIN_RANGE requires a second input
                    if fields[0].upper() == "CHK_QMIN_RANGE":
                        alo = _real2float(fields[1])
                        ahi = _real2float(fields[2])
                        param["CHK_QMIN_RANGE"] = f"{alo} {ahi}"
                    # Special case of SEED requires an array of inputs
                    if fields[0].upper() == "SEED":
                        nseed = int(fields[1])
                        seed = []
                        for i in range(nseed):
                            seed.append(int(fields[i + 2]))
                        param["SEED"] = np.array(seed, np.int64)

        for uc in upper_str_param:
            if uc in param:
                param[uc] = param[uc].upper()

        for i in int_param:
            if i in param and type(param[i]) is not int:
                param[i] = int(float(param[i]))

        for f in float_param:
            if f in param and type(param[f]) is str:
                param[f] = _real2float(param[f])

        for q in quad_param:
            if q in param and type(param[q]) is str:
                param[q] = _real2quad(param[q])

        for b in bool_param:
            if b in param:
                param[b] = _str2bool(param[b])
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"Parameter file {param_file_name} not found.") from exc
    return param


def reorder_dims(ds: xr.Dataset) -> xr.Dataset:
    """
    Re-order dimension coordinates so that they are in the same order as the Fortran side.

    Parameters
    ----------
    ds : xarray.Dataset

    Returns
    -------
    ds : xarray.Dataset with the dimensions re-ordered
    """
    idx = ds.indexes
    if "id" in idx:
        dim_order = ["time", "id", "space"]
    elif "name" in idx:
        dim_order = ["time", "name", "space"]
    else:
        dim_order = idx
    idx = {index_name: idx[index_name] for index_name in dim_order}
    ds = ds.reindex(idx)
    return ds


def read_swifter_param(param_file_name: os.PathLike | str, verbose: bool = True) -> dict:
    """
    Reads in a Swifter param.in file and saves it as a dictionary.

    Parameters
    ----------
    param_file_name : PathLike or str
        File name of the input parameter file
    verbose : bool, default True
        Print out information about the file being read

    Returns
    -------
    param : dict
        A dictionary containing the entries in the user parameter file
    """
    from . import legacy

    return legacy.read_swifter_param(param_file_name, verbose=verbose)


def read_swift_param(
    param_file_name: os.PathLike | str,
    startfile: os.PathLike | str | None = "swift.in",
    simdir: os.PathLike | str | None = None,
    verbose: bool = True,
) -> dict:
    """
    Reads in a Swift param.in file and saves it as a dictionary.

    Parameters
    ----------
    param_file_name : PathLike or str
        File name of the input parameter file
    startfile : PathLike or str, optional, default "swift.in"
        File name of the input start file
    simdir : PathLike or str, optional
        Simulation directory used to resolve relative start files
    verbose : bool, default True
        Print out information about the file being read

    Returns
    -------
    param : dict
        A dictionary containing the entries in the user parameter file
    """
    from . import legacy

    return legacy.read_swift_param(param_file_name, startfile=startfile, simdir=simdir, verbose=verbose)


def write_swift_param(param: dict, param_file_name: os.PathLike | str) -> None:
    """
    Writes a Swift param.in file.

    Parameters
    ----------
    param : dictionary
        The entries in the user parameter file
    param_file_name : PathLike or str
        File name of the input parameter file

    Returns
    -------
    None
    """
    with atomic_open(param_file_name) as outfile:
        print(param["T0"], param["TSTOP"], param["DT"], file=outfile)
        print(param["DTOUT"], param["DTDUMP"], file=outfile)
        print(param["L1"], param["L2"], param["L3"], param["L4"], param["L5"], param["L6"], file=outfile)
        if str(param.get("L2", "F")).upper() == "T":
            print(param["RMIN"], param["RMAX"], param["RMAXU"], param["QMIN"], param["LCLOSE"], file=outfile)
        if str(param.get("L5", "F")).upper() == "T" or str(param.get("L6", "F")).upper() == "T":
            print(param["BINARY_OUTPUTFILE"], file=outfile)
        print(param["STATUS_FLAG_FOR_OPEN_STATEMENTS"], file=outfile)
    return


def write_labeled_param(param: dict, param_file_name: os.PathLike | str) -> None:
    """
    Writes a Swifter/Swiftest param.in file.

    Parameters
    ----------
    param : dictionary
        The entries in the user parameter file
    param_file_name : PathLike or str
        File name of the input parameter file

    Returns
    -------
    None

    Notes
    -----
    Values are written with str(val), which keeps the full precision of a float.
    """
    with atomic_open(param_file_name) as outfile:
        ptmp = param.copy()
        # Print the list of key/value pairs in the preferred order
        for key in param_keys:
            val = ptmp.pop(key, None)
            if val is not None and not (isinstance(val, str) and val == ""):
                if type(val) is bool:
                    print(f"{key:<32} {_bool2yesno(val)}", file=outfile)
                else:
                    print(f"{key:<32} " + str(val), file=outfile)
        val = ptmp.pop("SEED", None)
        if val is not None:
            seed_str = f"{val.size} " + " ".join(map(str, val))
            print(f"{'SEED':<32} {seed_str}", file=outfile)

        # Print the remaining key/value pairs in whatever order
        for key, val in ptmp.items():
            if val != "":
                if type(val) is bool:
                    print(f"{key:<32} {_bool2yesno(val)}", file=outfile)
                else:
                    print(f"{key:<32} " + str(val), file=outfile)
    return


_YAML_PLAIN = re.compile(r"^[A-Za-z0-9_./+-][A-Za-z0-9_./+ -]*$")
_YAML_WORDS = {"true", "false", "yes", "no", "on", "off", "null", "y", "n", "~"}


def _yaml_scalar(value: Any) -> str:
    """Format one value as a scalar of the Swiftest YAML profile."""
    if isinstance(value, (bool, np.bool_)):
        return "true" if value else "false"
    if isinstance(value, (int, np.integer)):
        return str(value)
    if isinstance(value, (float, np.floating)):
        text = repr(float(value))
        # YAML 1.1 readers (PyYAML) take a float only with a decimal point: ``1e-09`` would come back a string.
        if "e" in text and "." not in text:
            mantissa, exponent = text.split("e")
            text = f"{mantissa}.0e{exponent}"
        return text
    import yaml

    text = str(value)
    if _YAML_PLAIN.match(text) and text == text.strip() and text.lower() not in _YAML_WORDS and yaml.safe_load(text) == text:
        return text
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def _yaml_value(key: str, value: Any) -> str:
    """Format the value of one parameter for the Swiftest YAML profile."""
    p = _SCHEMA.by_key.get(key)
    if p is not None and p.type in ("float_pair", "int_list"):
        items = value.split() if isinstance(value, str) else list(np.atleast_1d(value))
        convert = _real2quad if p.type == "float_pair" else int
        items = [convert(str(v)) for v in items]
        return "[" + ", ".join(_yaml_scalar(v) for v in items) + "]"
    if p is not None and p.type == "bool":
        return _yaml_scalar(_str2bool(value) if isinstance(value, str) else bool(value))
    return _yaml_scalar(value)


def write_yaml_param(param: dict, param_file_name: os.PathLike | str) -> None:
    """
    Write a parameter dictionary as a Swiftest YAML parameter file (``param.yaml``).

    Each key goes to its path in the parameter schema: a section, and the groups nested in it (``TIDE_MODEL`` is
    ``model`` in ``physics``, ``tides``). The master switch of radiation is on if any of its effects is. The extensions that are switched on are listed in an
    ``extensions`` block, each with its settings under it without its prefix (``RINGMOONS_NBINS`` is ``nbins`` under
    ``ringmoons``), as in the ``extensions`` argument of :class:`swiftest.Simulation`. Any other key the schema does not
    know goes in an ``extra`` block, which the Fortran reader passes on like the classic parameter file does.

    Parameters
    ----------
    param : dict
        The parameter dictionary.
    param_file_name : PathLike or str
        The file to write.
    """
    from . import extensions

    # The extensions that are switched on; those that are off, and their settings, are left out
    ext_on = {name for name in extensions.Extension.available() if extensions._truthy(param.get(name.upper(), False))}
    entries: list[tuple[str, str]] = []  # path and formatted value
    param = dict(param)
    off = param.pop("RADIATION_ENABLED", None) is False
    radiation = not off and any(extensions._truthy(param.get(key, False)) for key in _params.RADIATION_SWITCHES)
    if off or radiation or "FACET_RADIATION" in param:  # else it depends on the bodies, and is left to the solver
        param["RADIATION_ENABLED"] = radiation
        if (off or radiation) == extensions._truthy(param.get("FACET_RADIATION", False)):
            param.pop("FACET_RADIATION", None)  # Meshes follow the master switch unless the file says otherwise
    order = {p.key: i for i, p in enumerate(_SCHEMA.parameters)}
    for key, value in sorted(param.items(), key=lambda kv: order.get(kv[0], len(order))):
        if key == "! VERSION" or value is None or (isinstance(value, str) and value == ""):
            continue
        ext = extensions.extension_block_of(key)
        p = _SCHEMA.by_key.get(key)
        if ext is not None:
            if ext not in ext_on or key == ext.upper():
                continue
            path = f"extensions.{ext}.{key[len(ext) + 1 :].lower()}"
        elif p is not None:
            path = p.path
            if path.startswith("extensions.") and path.split(".")[1] not in ext_on:
                continue
        else:
            path = f"extra.{key.lower()}"
        entries.append((path, _yaml_value(key, value)))
    entries += [
        (f"extensions.{ext}", "{}") for ext in sorted(ext_on) if not any(p.startswith(f"extensions.{ext}.") for p, _ in entries)
    ]

    top = [p.path for p in _SCHEMA.parameters if not p.section]
    tree: dict[str, Any] = {name: {} for name in (*top, *_SCHEMA.sections, "extra")}
    for path, text in entries:
        *groups, name = path.split(".")
        node = tree
        for group in groups:
            node = node.setdefault(group, {})
        node[name] = text

    def lines(node: dict[str, Any], indent: str = "") -> Iterator[str]:
        for name, value in node.items():
            if isinstance(value, str):
                yield f"{indent}{name}: {value}"
            elif value:
                yield f"{indent}{name}:"
                yield from lines(value, indent + "  ")

    with atomic_open(param_file_name) as outfile:
        print(f"# Swiftest parameters (schema {_SCHEMA.version})", file=outfile)
        for line in lines(tree):
            print(line, file=outfile)
    return


def _flatten_yaml_param(raw: dict, source: Any, flat_form: bool = False) -> tuple[dict[str, Any], set[str]]:
    """
    The parameters of a parsed YAML parameter file by their keys, and the keys that switch an extension.

    With ``flat_form``, a setting of a core section is found by its key wherever it is, as in the files that development
    versions wrote before the sections had groups.
    """
    flat: dict[str, Any] = {}
    switches: set[str] = set()

    def walk(node: dict, path: str) -> None:
        for name, value in node.items():
            here = f"{path}.{str(name).lower()}"
            p = _SCHEMA.by_path.get(here)
            if p is None and flat_form:
                p = _SCHEMA.by_key.get(str(name).upper())
            if p is not None:
                if isinstance(value, dict):
                    raise ValueError(f"{source}: {here} takes a value, not a group of settings")
                flat[p.key] = value
            elif here in _SCHEMA.groups and (value is None or isinstance(value, dict)):
                walk(value or {}, here)
            elif here in _SCHEMA.groups:
                raise ValueError(f"{source}: {here} is a group of settings, indented under it")
            else:
                raise ValueError(f"{source}: {_SCHEMA.misplaced(here)}")

    for name, value in raw.items():
        section = str(name).lower()
        if section == "extensions":
            # Each entry switches an extension on (unless it is false), with its settings under it without the prefix
            if not isinstance(value, dict):
                raise ValueError(f"{source}: extensions is a mapping of extension names to their settings")
            for ext, settings in value.items():
                ext_key = str(ext).upper()
                switches.add(ext_key)
                if isinstance(settings, bool):
                    flat[ext_key] = settings
                    continue
                if settings is not None and not isinstance(settings, dict):
                    raise ValueError(f"{source}: the extension {ext} takes its settings as a mapping, or true or false")
                flat[ext_key] = True
                for key, val in (settings or {}).items():
                    if isinstance(val, dict):
                        raise ValueError(f"{source}: the settings of an extension do not nest ({ext}.{key})")  # noqa: TRY004
                    known = _SCHEMA.by_path.get(f"extensions.{ext_key.lower()}.{str(key).lower()}")
                    flat[known.key if known is not None else f"{ext_key}_{str(key).upper()}"] = val
        elif section in _SCHEMA.sections or (flat_form and section in ("collisions", "ringmoons")):
            if value is not None and not isinstance(value, dict):
                raise ValueError(f"{source}: {section} is a section, with its settings indented under it")
            walk(value or {}, section)
        elif section in _SCHEMA.by_path:  # a setting at the top of the file
            if isinstance(value, dict):
                raise ValueError(f"{source}: {section} takes a value, not a group of settings")  # noqa: TRY004
            flat[_SCHEMA.by_path[section].key] = value
        elif isinstance(value, dict):  # the block of an extension that Python does not know
            for key, val in value.items():
                if isinstance(val, dict):
                    raise ValueError(f"{source}: the block {name} nests only one level deep ({name}.{key})")  # noqa: TRY004
                flat[str(key).upper()] = val
        elif flat_form:
            flat[section.upper()] = value
        else:
            raise ValueError(f"{source}: {_SCHEMA.misplaced(section)}")
    return flat, switches


def read_yaml_param(param_file_name: os.PathLike | str, param: dict, verbose: bool = True, *, flat_form: bool = False) -> dict:
    """
    Read a Swiftest YAML parameter file (``param.yaml``) into a parameter dictionary.

    The values are converted to the types of the parameter schema, so the dictionary holds what
    :func:`read_swiftest_param` gives for the same parameters in a classic ``param.in``. Keys the schema does not know,
    those of the integrator extensions, are kept as strings, with booleans as ``YES`` or ``NO``.

    Parameters
    ----------
    param_file_name : PathLike or str
        The file to read.
    param : dict
        The dictionary to store the parameters in.
    verbose : bool, default True
        Print out information about the file being read.
    flat_form : bool, default False
        Also accept the form that development versions wrote before the sections had groups. ``swiftest-migrate --param``
        uses it to convert such a file.

    Returns
    -------
    dict
        The parameter dictionary.

    Raises
    ------
    ValueError
        A setting is unknown or out of its place.
    """
    import yaml

    _log.info(f"Reading Swiftest file {param_file_name}", verbose)
    try:
        text = Path(param_file_name).read_text(encoding="utf-8")
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"Parameter file {param_file_name} not found.") from exc
    raw = yaml.safe_load(text) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"{param_file_name}: a parameter file is a mapping of sections and keys")  # noqa: TRY004 (a malformed file)
    flat, switches = _flatten_yaml_param(raw, param_file_name, flat_form)

    param["! VERSION"] = "Swiftest parameter input file"
    for key, value in flat.items():
        if value is None:
            continue
        p = _SCHEMA.by_key.get(key)
        kind = p.type if p is not None else None
        if key in switches:
            kind = "bool"
        if kind == "int_list":
            param[key] = np.array([int(v) for v in np.atleast_1d(value)], np.int64)
        elif kind == "float_pair":
            lo, hi = (_real2float(str(v)) for v in value)
            param[key] = f"{lo} {hi}"
        elif kind == "bool":
            param[key] = value if isinstance(value, bool) else _str2bool(str(value))
        elif kind == "int":
            param[key] = int(float(str(value)))
        elif kind == "float":
            param[key] = _real2float(str(value))
        elif kind == "quad":
            param[key] = _real2quad(str(value))
        elif kind == "choice":
            param[key] = str(value).upper()
        elif kind == "str":
            param[key] = str(value)
        elif isinstance(value, bool):
            param[key] = _bool2yesno(value)
        elif isinstance(value, list):
            param[key] = " ".join(str(v) for v in value)
        else:
            param[key] = str(value)
    # The master switch of radiation is kept only when it turns off effects that the file switches on: otherwise it follows
    # from their switches (see write_yaml_param). The values that param came with, such as the defaults, do not count
    given = {key for key in (*_params.RADIATION_SWITCHES, "BYORP_FILE") if flat.get(key) is not None}
    enabled = param.pop("RADIATION_ENABLED", None) if flat.get("RADIATION_ENABLED") is not None else None
    param.pop("RADIATION_ENABLED", None)
    if enabled is False:
        if any(param[key] for key in given):
            param["RADIATION_ENABLED"] = False
        else:
            param["FACET_RADIATION"] = False
    elif enabled and "FACET_RADIATION" not in given:
        param["FACET_RADIATION"] = True
    return param


def process_netcdf_input(ds: xr.Dataset, param: dict) -> xr.Dataset:
    """
    Performs several tasks to convert raw NetCDF files output by the Fortran program into a form that is used by the Python side.

    These include:
    - Ensuring all types are correct

    Parameters
    ----------
    ds : Xarray dataset

    Returns
    -------
    ds : xarray.Dataset
    """
    close = ds._close

    if param["OUT_TYPE"] == "NETCDF_DOUBLE":
        ds = fix_types(ds, ftype=np.float64)
    elif param["OUT_TYPE"] == "NETCDF_FLOAT":
        ds = fix_types(ds, ftype=np.float32)

    if "name" in ds.dims:
        ds = fix_name_and_id(ds)

    if close is not None:
        ds.set_close(close)

    return ds


def swiftest2xr(param: dict, verbose: bool = True, dask: bool = False) -> xr.Dataset:
    """
    Converts a Swiftest binary data file into an xarray DataSet.

    Parameters
    ----------
    param : dict
        Swiftest parameters
    verbose : bool, default True
        Print out information about the file being read
    dask : bool, default False
        Use Dask to lazily load data (useful for very large datasets)

    Returns
    -------
    xarray.Dataset

    Raises
    ------
    ValueError
        For an output type other than Arrow or legacy NetCDF.
    """
    if is_arrow_type(param.get("OUT_TYPE")) or is_arrow_dataset_dir(param["BIN_OUT"]):
        _log.info("\nCreating Dataset from Arrow IPC dataset", verbose)
        with SwiftestArrowStore(param["BIN_OUT"]) as store:
            ds = store.to_xarray(kind="data")
    elif (param["OUT_TYPE"] == "NETCDF_DOUBLE") or (param["OUT_TYPE"] == "NETCDF_FLOAT"):
        _require_legacy_netcdf4(f"Reading legacy NetCDF4 output '{param['BIN_OUT']}'")
        _log.info("\nCreating Dataset from legacy NetCDF4 file", verbose)
        with xr.open_dataset(param["BIN_OUT"], engine="netcdf4", mask_and_scale=False) as ds:
            ds.load()
            ds = process_netcdf_input(ds, param)
    else:
        raise ValueError(f"OUT_TYPE {param['OUT_TYPE']!r} is not an output type Python can read")
    _log.info(f"Successfully converted {ds.sizes['time']} output frames.", verbose)

    return ds


def _xstrip_nonstr(da: xr.DataArray) -> xr.DataArray:
    """
    Cleans up the string values in the DataArray to remove extra white space.

    Parameters
    ----------
    da  : xarray.DataArray
        Input dataset

    Returns
    -------
    xarray.Dataset with the strings cleaned up
    """

    def func(x):
        return np.char.strip(x)

    return xr.apply_ufunc(func, da.str.decode(encoding="utf-8"), dask="parallelized")


def _xstrip_str(da: xr.Dataset) -> xr.Dataset:
    """
    Cleans up the string values in the DataArray to remove extra white space.

    Parameters
    ----------
    da    : xarray.DataArray
        Input DataArray padded with spaces.

    Returns
    -------
    xarray.Dataset with the strings cleaned up
    """

    def func(x):
        return np.char.strip(x)

    return xr.apply_ufunc(func, da, dask="parallelized")


def _string_converter(da: xr.DataArray) -> xr.DataArray:
    """
    Converts a string to a unicode string.

    Parameters
    ----------
    da    : xarray.DataArray
        Input DataArray with non-unicode strings

    Returns
    -------
    da : xarray.DataArray with the strings cleaned up
    """
    da = da.astype("<U32")
    da = _xstrip_str(da)

    return da


def _char_converter(da: xr.DataArray) -> xr.DataArray:
    """
    Converts a string to a unicode string.

    Parameters
    ----------
    da    : xarray.DataArray

    Returns
    -------
    da : xarray dataset with the strings cleaned up
    """
    if da.dtype == np.dtype(object):
        da = da.astype("<U1")
    elif not isinstance(da.values[0], np.str_):
        da = _xstrip_nonstr(da)
    return da


def _clean_string_values(ds: xr.Dataset) -> xr.Dataset:
    """
    Cleans up the string values in the DataSet that have artifacts as a result of coming from NetCDF Fortran.

    Parameters
    ----------
    ds    : xarray.Dataset

    Returns
    -------
    ds : xarray.Dataset with the strings cleaned up
    """
    for n in string_varnames:
        if n in ds:
            ds[n] = _string_converter(ds[n])

    for n in char_varnames:
        if n in ds:
            ds[n] = _char_converter(ds[n])
    return ds


def _unclean_string_values(ds: xr.Dataset) -> xr.Dataset:
    """
    Returns strings back to a format readable to NetCDF Fortran.

    Parameters
    ----------
    ds    : xarray.Dataset

    Returns
    -------
    ds : xarray.Dataset with the strings cleaned up
    """
    for c in string_varnames:
        if c in ds:
            n = _string_converter(ds[c])
            ds[c] = n.str.ljust(32).str.encode("utf-8")

    for c in char_varnames:
        if c in ds:
            n = _string_converter(ds[c])
            ds[c] = n.str.ljust(1).str.encode("utf-8")
    return ds


def fix_types(ds: xr.Dataset, itype: np.dtype = np.int64, ftype: np.dtype = np.float64) -> xr.Dataset:
    """
    Converts all variables in the dataset to the specified type.

    Parameters
    ----------
    ds : xarray.Dataset
        Input dataset to convert
    itype : numpy type, default np.int64
        Integer type to convert to
    ftype : numpy type, default np.float64
        Floating point type to convert to

    Returns
    -------
    ds : xarray.Dataset with the types converted
    """
    ds = _clean_string_values(ds)
    for intvar in int_varnames:
        if intvar in ds and ds[intvar].dtype != itype:
            ds[intvar] = ds[intvar].astype(itype)

    float_varnames = [x for x in list(ds.keys()) if x not in string_varnames + int_varnames + char_varnames]

    for floatvar in float_varnames:
        if ds[floatvar].dtype != ftype:
            ds[floatvar] = ds[floatvar].astype(ftype)

    float_coordnames = [x for x in list(ds.coords) if x not in string_varnames + int_varnames + char_varnames]
    for floatcoord in float_coordnames:
        if ds[floatcoord].dtype != np.float64:
            ds[floatcoord] = ds[floatcoord].astype(np.float64)

    return ds


def fix_name_and_id(ds: xr.Dataset) -> xr.Dataset:
    """
    Removes empty name/id slots that arise when bodies are created and destroyed between output frames, leaving gaps in the name and id arrays.

    Parameters
    ----------
    ds : xarray.Dataset
        Input dataset

    Returns
    -------
    ds : xarray.Dataset with the empty name slots removed
    """
    if (ds["id"] >= 0).all():
        return ds  # No bad values, so return the dataset as is
    ds["id"] = xr.DataArray(np.sign(ds.id) * np.arange(ds.name.size), dims="name")
    ds = ds.swap_dims({"name": "id"})
    goodid = ds.id.where(ds.id >= 0, drop=True).astype(np.int64).values
    ds = ds.sel(id=goodid)
    ds = ds.swap_dims({"id": "name"})

    return ds


def select_active_from_frame(ds: xr.Dataset, param: dict, framenum: int = -1) -> xr.Dataset:
    """
    Selects a particular frame from a DataSet and returns only the active particles in that frame.

    Parameters
    ----------
    ds : xarray.Dataset
        Dataset containing Swiftest n-body data
    param : dict
        Swiftest input parameters. This method uses the names of the cb, pl, and tp files from the input
    framenum : int, default=-1
        Time frame to extract. If this argument is not passed, the default is to use the last frame in the dataset.

    Returns
    -------
    xarray dataset
        Dataset containing only the active particles at frame, framenum
    """
    # Select the input time frame from the Dataset
    frame = ds.isel(time=[framenum])
    iframe = frame.isel(time=0).load()

    if "ringbin" in ds.dims:
        return frame
    elif "name" in ds.dims:
        count_dim = "name"
    elif "id" in ds.dims:
        count_dim = "id"

    # Select only the active particles at this time step
    # Remove the inactive particles
    if param["OUT_FORM"] == "XV" or param["OUT_FORM"] == "XVEL":
        if "rh" in iframe:
            iactive = iframe[count_dim].where((~np.isnan(iframe["Gmass"])) | (~np.isnan(iframe["rh"].isel(space=0))), drop=True)[
                count_dim
            ]
        else:
            iactive = iframe[count_dim].where(~np.isnan(iframe["Gmass"]))
    else:
        if "a" in iframe:
            iactive = iframe[count_dim].where((~np.isnan(iframe["Gmass"])) | (~np.isnan(iframe["a"])), drop=True)[count_dim]
        else:
            iactive = iframe[count_dim].where(~np.isnan(iframe["Gmass"]))
    if count_dim == "id":
        frame = frame.sel(id=iactive.values)
    elif count_dim == "name":
        frame = frame.sel(name=iactive.values)

    return frame


def _split_bodies(frame: xr.Dataset, dim: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Boolean masks over ``dim`` selecting the central body, the massive bodies and the test particles of one frame.

    Uses ``particle_type`` when present. Otherwise the central body has id 0 and a test particle has a Gmass that is
    NaN or zero, as :meth:`Simulation._set_particle_type` classifies them.
    """
    from .constants import CB_TYPE_NAME, TP_TYPE_NAME

    if "particle_type" in frame and frame["particle_type"].dims == (dim,):
        ptype = np.asarray(frame["particle_type"].values).astype(str)
        is_cb = ptype == CB_TYPE_NAME
        is_tp = ptype == TP_TYPE_NAME
    else:
        ids = np.asarray(frame["id"].values).reshape(-1)
        gmass = np.asarray(frame["Gmass"].values, dtype=np.float64).reshape(-1)
        is_cb = ids == 0
        is_tp = ~is_cb & (np.isnan(gmass) | (gmass == 0.0))
    if is_cb.sum() != 1:
        raise ValueError(f"Expected one central body in the frame, found {int(is_cb.sum())}")
    return is_cb, ~is_cb & ~is_tp, is_tp


def swiftest_xr2infile(
    ds: xr.Dataset,
    param: dict,
    in_type: str = "ARROW",
    infile_name: os.PathLike = None,
    framenum: int = -1,
    verbose: bool = True,
) -> None:
    """
    Writes a set of Swiftest input files from a single frame of a Swiftest xarray dataset.

    Parameters
    ----------
    ds : xarray.Dataset
        Dataset containing Swiftest n-body data in XV format
    param : dict
        Swiftest input parameters. This method uses the names of the cb, pl, and tp files from the input
    in_type : str, default="ARROW"
        Type of input file to write. Options are "ARROW", "ARROW_DOUBLE", "ARROW_FLOAT", or "ASCII".
    infile_name : PathLike, default=None
        Name of the input file to write. If not passed, the default is to use the name from the input parameters
    framenum : int (default=-1)
        Time frame to use to generate the initial conditions. If this argument is not passed, the default is to use the last frame in the dataset.
    verbose : bool, default True
        Print out information about the file being written.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        For an unknown file type or input format, or a frame without exactly one central body.
    """
    if not (is_arrow_type(in_type) or in_type in {"ASCII", "NETCDF_DOUBLE", "NETCDF_FLOAT"}):
        raise ValueError(f"{in_type!r} is not an initial conditions file type (use 'ARROW', 'ARROW_FLOAT' or 'ASCII')")
    if in_type == "ASCII" and param["IN_FORM"] not in ("XV", "EL"):
        raise ValueError(f"IN_FORM {param['IN_FORM']!r} is not an input format (use 'XV' or 'EL')")
    param_tmp = param.copy()
    param_tmp["OUT_FORM"] = param["IN_FORM"]
    frame = select_active_from_frame(ds, param_tmp, framenum)

    if is_arrow_type(in_type):
        if infile_name is None:
            infile_name = param.get("NC_IN", "init_cond.swiftest")
        write_arrow_init_cond(frame, param, infile_name, in_type=in_type, verbose=verbose)
        return

    if in_type in {"NETCDF_DOUBLE", "NETCDF_FLOAT"}:
        raise ValueError(
            f"NetCDF4 input writing (in_type='{in_type}') has been retired in Swiftest. "
            "Use 'ARROW', 'ARROW_DOUBLE', 'ARROW_FLOAT', or 'ASCII' instead."
        )

    # All other file types (ASCII) need separate files for cb, pl, and tp
    if "time" in frame.dims:
        frame = frame.isel(time=0)
    outdir = Path(infile_name).parent if infile_name is not None else Path()

    def _scalar(var: xr.DataArray, default: float = 0.0) -> float:
        val = float(np.asarray(var.values).reshape(-1)[0])
        return default if np.isnan(val) else val

    def _vec3(var: xr.DataArray, default: float = 0.0) -> tuple[float, float, float]:
        arr = np.asarray(var.values, dtype=np.float64).reshape(-1)
        vals = [default if np.isnan(v) else float(v) for v in arr[:3]]
        while len(vals) < 3:
            vals.append(default)
        return vals[0], vals[1], vals[2]

    is_cb, is_pl, is_tp = _split_bodies(frame, "name")
    cb = frame.isel(name=int(np.flatnonzero(is_cb)[0]))
    pl = frame.isel(name=np.flatnonzero(is_pl)).drop_vars(["j2rp2", "j4rp4"], errors="ignore")
    tp = frame.isel(name=np.flatnonzero(is_tp)).drop_vars(["Gmass", "radius", "j2rp2", "j4rp4"], errors="ignore")

    GMSun = _scalar(cb["Gmass"])
    if param["CHK_CLOSE"]:
        RSun = _scalar(cb["radius"])
    else:
        RSun = float(param["CHK_RMIN"])
    J2 = _scalar(cb["j2rp2"]) if "j2rp2" in cb else 0.0
    J4 = _scalar(cb["j4rp4"]) if "j4rp4" in cb else 0.0
    cbname = str(np.asarray(cb["name"].values).reshape(-1)[0])
    if param["ROTATION"]:
        Ip1cb, Ip2cb, Ip3cb = _vec3(cb["Ip"]) if "Ip" in cb else (0.0, 0.0, 0.0)
        rotxcb, rotycb, rotzcb = _vec3(cb["rot"]) if "rot" in cb else (0.0, 0.0, 0.0)

    # Swiftest Central body file
    with Path.open(outdir / param["CB_IN"], "w") as cbfile:
        print(cbname, file=cbfile)
        print(GMSun, file=cbfile)
        print(RSun, file=cbfile)
        print(J2, file=cbfile)
        print(J4, file=cbfile)
        if param["ROTATION"]:
            print(Ip1cb, Ip2cb, Ip3cb, file=cbfile)
            print(rotxcb, rotycb, rotzcb, file=cbfile)

    with Path.open(outdir / param["PL_IN"], "w") as plfile:
        pl_names = list(pl["name"].values) if "name" in pl.dims else []
        print(len(pl_names), file=plfile)
        for bname in pl_names:
            pli = pl.sel(name=bname)
            if param["RHILL_PRESENT"]:
                print(str(bname), _scalar(pli["Gmass"]), _scalar(pli["rhill"]), file=plfile)
            else:
                print(str(bname), _scalar(pli["Gmass"]), file=plfile)
            if param["CHK_CLOSE"]:
                print(_scalar(pli["radius"]), file=plfile)
            if param["IN_FORM"] == "XV":
                print(*_vec3(pli["rh"]), file=plfile)
                print(*_vec3(pli["vh"]), file=plfile)
            else:
                print(_scalar(pli["a"]), _scalar(pli["e"]), _scalar(pli["inc"]), file=plfile)
                print(_scalar(pli["capom"]), _scalar(pli["omega"]), _scalar(pli["capm"]), file=plfile)
            if param["ROTATION"]:
                print(*(_vec3(pli["Ip"]) if "Ip" in pli else (0.0, 0.0, 0.0)), file=plfile)
                print(*(_vec3(pli["rot"]) if "rot" in pli else (0.0, 0.0, 0.0)), file=plfile)
            if param.get("TIDES", False):
                print(_scalar(pli["k2"]) if "k2" in pli else 0.0, file=plfile)
                print(_scalar(pli["Q"]) if "Q" in pli else 0.0, file=plfile)

    # TP file
    with Path.open(outdir / param["TP_IN"], "w") as tpfile:
        tp_names = list(tp["name"].values) if "name" in tp.dims else []
        print(len(tp_names), file=tpfile)
        for bname in tp_names:
            tpi = tp.sel(name=bname)
            print(str(bname), file=tpfile)
            if param["IN_FORM"] == "XV":
                print(*_vec3(tpi["rh"]), file=tpfile)
                print(*_vec3(tpi["vh"]), file=tpfile)
            else:
                print(_scalar(tpi["a"]), _scalar(tpi["e"]), _scalar(tpi["inc"]), file=tpfile)
                print(_scalar(tpi["capom"]), _scalar(tpi["omega"]), _scalar(tpi["capm"]), file=tpfile)
    return


def swifter_xr2infile(ds: xr.Dataset, param: dict, simdir: os.PathLike | str | None = None, framenum: int = -1) -> None:
    """
    Writes a set of Swifter input files from a single frame of a Swiftest xarray dataset.

    Parameters
    ----------
    ds : xarray.Dataset
        Dataset containing Swifter n-body data in XV format
    param : dict
        Swifter input parameters. This method uses the names of the pl and tp files, and sets ``J2`` and ``J4`` from
        the central body (zero when it has no oblateness terms).
    simdir : path-like, optional
        Directory to write the files in. Defaults to the current working directory.
    framenum : int
        Time frame to use to generate the initial conditions. If this argument is not passed, the default is to use the last frame in the dataset.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If ``IN_TYPE`` is not "ASCII", the only input type Swifter reads, or the frame does not have exactly one
        central body.
    """
    if param["IN_TYPE"] != "ASCII":
        raise ValueError(f"Swifter reads ASCII initial conditions, not IN_TYPE {param['IN_TYPE']!r}")
    outdir = Path(simdir) if simdir is not None else Path.cwd()
    frame = ds.isel(time=framenum)

    if "name" in frame.dims:
        frame = frame.swap_dims({"name": "id"})
        frame = frame.reset_coords("name")

    is_cb, is_pl, is_tp = _split_bodies(frame, "id")
    cb = frame.isel(id=int(np.flatnonzero(is_cb)[0]))
    pl = frame.isel(id=np.flatnonzero(is_pl))
    tp = frame.isel(id=np.flatnonzero(is_tp))

    def _cb_scalar(var: str) -> float:
        if var not in cb:
            return 0.0
        value = float(np.asarray(cb[var].values).reshape(-1)[0])
        return 0.0 if np.isnan(value) else value

    GMSun = _cb_scalar("Gmass")
    param["J2"] = _cb_scalar("j2rp2")
    param["J4"] = _cb_scalar("j4rp4")

    with Path.open(outdir / param["PL_IN"], "w") as plfile:
        print(pl.sizes["id"] + 1, file=plfile)
        print(int(cb["id"].values), GMSun, file=plfile)
        print("0.0 0.0 0.0", file=plfile)
        print("0.0 0.0 0.0", file=plfile)
        for i in pl.id:
            pli = pl.sel(id=i)
            if param["RHILL_PRESENT"]:
                print(i.values, pli["Gmass"].values, pli["rhill"].values, file=plfile)
            else:
                print(i.values, pli["Gmass"].values, file=plfile)
            if param["CHK_CLOSE"]:
                print(pli["radius"].values, file=plfile)
            print(pli["rh"].values[0], pli["rh"].values[1], pli["rh"].values[2], file=plfile)
            print(pli["vh"].values[0], pli["vh"].values[1], pli["vh"].values[2], file=plfile)

    with Path.open(outdir / param["TP_IN"], "w") as tpfile:
        print(tp.sizes["id"], file=tpfile)
        for i in tp.id:
            tpi = tp.sel(id=i)
            print(i.values, file=tpfile)
            print(tpi["rh"].values[0], tpi["rh"].values[1], tpi["rh"].values[2], file=tpfile)
            print(tpi["vh"].values[0], tpi["vh"].values[1], tpi["vh"].values[2], file=tpfile)

    return


def swift2swifter(
    swift_param: dict,
    plname: os.PathLike | str = "",
    tpname: os.PathLike | str = "",
    conversion_questions: dict | None = None,
    simdir: os.PathLike | str | None = None,
    verbose: bool = True,
) -> dict:
    """
    Converts a Swift parameter dictionary and input files to Swifter format (non-interactive).

    Parameters
    ----------
    swift_param : dict
        Swift input parameters.
    plname : path-like or str, optional
        Output filename for the Swifter massive body file (default ``"pl.swifter.in"``).
    tpname : path-like or str, optional
        Output filename for the Swifter test particle file (default ``"tp.swifter.in"``).
    conversion_questions : dict, optional
        Optional conversion overrides (``RHILL``, ``DOUBLE``, ``OUT_FORM``, ``CHK_QMIN_COORD``,
        ``CHK_QMIN_RANGE``, ``ENC_OUT``, ``EXTRA_FORCE``, ``BIG_DISCARD``).
    simdir : path-like or str, optional
        Directory containing the Swift input files (defaults to current working directory). Relative
        ``plname`` and ``tpname`` are written into this directory.
    verbose : bool, default True
        Print the files being converted.

    Returns
    -------
    swifter_param : dict
        Converted Swifter parameter dictionary.
    """
    from . import legacy

    cq = dict(conversion_questions) if conversion_questions is not None else {}
    sdir = Path(simdir) if simdir is not None else Path.cwd()

    pl_src = Path(swift_param.get("PL_IN", "pl.in"))
    if not pl_src.is_absolute():
        pl_src = sdir / pl_src
    tp_src = Path(swift_param.get("TP_IN", "tp.in"))
    if not tp_src.is_absolute():
        tp_src = sdir / tp_src

    has_j2j4 = str(swift_param.get("L1", "F")).upper() == "T"
    lclose = str(swift_param.get("LCLOSE", "F")).upper() == "T"

    rhill_override: bool | None = None
    if "RHILL" in cq and cq["RHILL"] is not None:
        rhill_override = legacy._fortran_bool(cq["RHILL"])

    cb, pl, detected_rhill = legacy.read_swift_pl(
        pl_src,
        has_j2j4=has_j2j4,
        lclose=lclose,
        rhill_present=rhill_override,
    )

    is_double = True if "DOUBLE" not in cq else legacy._fortran_bool(cq["DOUBLE"])
    dt = float(swift_param["DT"])
    dtout = float(swift_param.get("DTOUT", dt))
    dtdump = float(swift_param.get("DTDUMP", dtout))

    swifter_param: dict[str, Any] = {
        "! VERSION": "Swifter parameter file converted from Swift",
        "T0": float(swift_param["T0"]),
        "TSTOP": float(swift_param["TSTOP"]),
        "DT": dt,
        "ISTEP_OUT": max(1, round(dtout / dt)) if dt > 0 else 1,
        "ISTEP_DUMP": max(1, round(dtdump / dt)) if dt > 0 else 1,
        "IN_TYPE": "ASCII",
        "BIN_OUT": swift_param.get("BINARY_OUTPUTFILE", "bin.dat"),
        "OUT_TYPE": "REAL8" if is_double else "REAL4",
        "OUT_FORM": str(cq.get("OUT_FORM", "XV")).upper(),
        "OUT_STAT": str(swift_param.get("STATUS_FLAG_FOR_OPEN_STATEMENTS", "UNKNOWN")).upper(),
        "J2": float(cb["j2rp2"]),
        "J4": float(cb["j4rp4"]),
        "CHK_CLOSE": lclose,
        "CHK_RMIN": float(swift_param.get("RMIN", -1.0)),
        "CHK_RMAX": float(swift_param.get("RMAX", -1.0)),
        "CHK_EJECT": float(swift_param.get("RMAXU", -1.0)),
        "CHK_QMIN": float(swift_param.get("QMIN", -1.0)),
        "RHILL_PRESENT": detected_rhill,
        "EXTRA_FORCE": legacy._fortran_bool(cq.get("EXTRA_FORCE", False)),
        "BIG_DISCARD": legacy._fortran_bool(cq.get("BIG_DISCARD", False)),
        "ENERGY": str(swift_param.get("L4", "F")).upper() == "T",
    }

    if swifter_param["CHK_QMIN"] > 0.0:
        swifter_param["CHK_QMIN_COORD"] = str(cq.get("CHK_QMIN_COORD", "HELIO")).upper()
        # Swift applies qmin to every orbit, while Swifter/Swiftest only apply it inside a (positive) semimajor axis
        # window: use one that holds every bound orbit. Hyperbolic orbits (a < 0) cannot be included.
        swifter_param["CHK_QMIN_RANGE"] = str(cq.get("CHK_QMIN_RANGE", "1.0e-30 1.0e30"))
    if cq.get("ENC_OUT"):
        swifter_param["ENC_OUT"] = str(cq["ENC_OUT"])
    if "GMTINY" in swift_param:
        swifter_param["GMTINY"] = float(swift_param["GMTINY"])

    pl_out_path = Path(plname) if plname else Path("pl.swifter.in")
    if not pl_out_path.is_absolute():
        pl_out_path = sdir / pl_out_path
    swifter_param["PL_IN"] = pl_out_path.name if pl_out_path.parent == sdir else str(pl_out_path)
    _log.info(f"Converting PL file: {pl_src} -> {pl_out_path}", verbose)
    npl = len(pl["id"])
    with pl_out_path.open("w", encoding="utf-8") as plnew:
        print(npl + 1, file=plnew)
        print(1, cb["Gmass"], file=plnew)
        print("0.0 0.0 0.0", file=plnew)
        print("0.0 0.0 0.0", file=plnew)
        for i in range(npl):
            if detected_rhill:
                print(i + 2, pl["Gmass"][i], pl["rhill"][i], file=plnew)
            else:
                print(i + 2, pl["Gmass"][i], file=plnew)
            if lclose:
                print(pl["radius"][i], file=plnew)
            print(pl["rh"][i, 0], pl["rh"][i, 1], pl["rh"][i, 2], file=plnew)
            print(pl["vh"][i, 0], pl["vh"][i, 1], pl["vh"][i, 2], file=plnew)

    tp_out_path = Path(tpname) if tpname else Path("tp.swifter.in")
    if not tp_out_path.is_absolute():
        tp_out_path = sdir / tp_out_path
    swifter_param["TP_IN"] = tp_out_path.name if tp_out_path.parent == sdir else str(tp_out_path)
    _log.info(f"Converting TP file: {tp_src} -> {tp_out_path}", verbose)
    if tp_src.is_file():
        tp = legacy.read_swift_tp(tp_src, id_offset=npl + 1)
    else:
        tp = {"id": np.zeros(0, dtype=np.int32), "rh": np.zeros((0, 3)), "vh": np.zeros((0, 3))}
    with tp_out_path.open("w", encoding="utf-8") as tpnew:
        ntp = len(tp["id"])
        print(ntp, file=tpnew)
        for i in range(ntp):
            print(int(tp["id"][i]), file=tpnew)
            print(tp["rh"][i, 0], tp["rh"][i, 1], tp["rh"][i, 2], file=tpnew)
            print(tp["vh"][i, 0], tp["vh"][i, 1], tp["vh"][i, 2], file=tpnew)

    return swifter_param


def _legacy_inputs_to_swiftest(
    codename: Literal["Swift", "Swifter"],
    legacy_param: dict,
    plname: os.PathLike | str,
    tpname: os.PathLike | str,
    cbname: os.PathLike | str,
    conversion_questions: dict | None,
    simdir: os.PathLike | str | None,
    in_type: str,
    output_dir: os.PathLike | str | None,
    verbose: bool,
) -> dict:
    """Shared implementation of :func:`swifter2swiftest` and :func:`swift2swiftest`."""
    from . import legacy

    cq = dict(conversion_questions) if conversion_questions is not None else {}
    sdir = Path(simdir) if simdir is not None else Path.cwd()
    odir = Path(output_dir) if output_dir is not None else sdir
    odir.mkdir(parents=True, exist_ok=True)

    def _in_odir(name: os.PathLike | str, default: str) -> Path:
        path = Path(name) if name else Path(default)
        return path if path.is_absolute() else odir / path

    eff_in_type = str(cq.get("IN_TYPE", in_type)).upper()
    cb_rad_override = float(cq["CBRAD"]) if cq.get("CBRAD") not in (None, "") else None
    cb_label = str(cq.get("CNAME") or "Central Body")
    gmtiny_raw = cq.get("GMTINY")
    gmtiny_override = float(legacy._fortran_float(str(gmtiny_raw))) if gmtiny_raw not in (None, "") else None

    init_frame, eff_rhill = legacy.load_legacy_initial_conditions(
        sdir,
        codename=codename,
        legacy_param=legacy_param,
        cb_radius=cb_rad_override,
    )

    swiftest_param, eff_integrator, _ = legacy.build_swiftest_param_from_legacy(
        codename,
        legacy_param,
        cb_gmass=init_frame.cb_gmass,
        integrator=cq.get("INTEGRATOR"),
        gmtiny=gmtiny_override,
        units=cq.get("UNITS"),
        MU2KG=cq.get("MU2KG"),
        DU2M=cq.get("DU2M"),
        TU2S=cq.get("TU2S"),
        rhill_present=eff_rhill,
    )

    if eff_in_type == "ASCII":
        cb_path = _in_odir(cbname, "cb.swiftest.in")
        pl_path = _in_odir(plname, "pl.swiftest.in")
        tp_path = _in_odir(tpname, "tp.swiftest.in")
        _log.info(f"Writing Swiftest ASCII inputs {cb_path.name}, {pl_path.name}, {tp_path.name} in {odir}", verbose)
        swiftest_param["IN_TYPE"] = "ASCII"
        swiftest_param.pop("NC_IN", None)
        swiftest_param["CB_IN"] = cb_path.name if cb_path.parent == odir else str(cb_path)
        swiftest_param["PL_IN"] = pl_path.name if pl_path.parent == odir else str(pl_path)
        swiftest_param["TP_IN"] = tp_path.name if tp_path.parent == odir else str(tp_path)

        lrot = bool(swiftest_param.get("ROTATION", False))
        lclose = bool(swiftest_param.get("CHK_CLOSE", False))

        with cb_path.open("w", encoding="utf-8") as cbnew:
            print(cb_label.replace(" ", "_"), file=cbnew)
            print(init_frame.cb_gmass, file=cbnew)
            print(init_frame.cb_radius, file=cbnew)
            print(init_frame.j2rp2, file=cbnew)
            print(init_frame.j4rp4, file=cbnew)
            if lrot:
                print("0.4 0.4 0.4", file=cbnew)
                print("0.0 0.0 0.0", file=cbnew)

        npl = len(init_frame.pl_id)
        with pl_path.open("w", encoding="utf-8") as plnew:
            print(npl, file=plnew)
            for i in range(npl):
                pid = int(init_frame.pl_id[i])
                if eff_rhill:
                    print(f"PL{pid:04d}", init_frame.pl_gmass[i], init_frame.pl_rhill[i], file=plnew)
                else:
                    print(f"PL{pid:04d}", init_frame.pl_gmass[i], file=plnew)
                if lclose:
                    print(init_frame.pl_radius[i], file=plnew)
                print(init_frame.pl_rh[i, 0], init_frame.pl_rh[i, 1], init_frame.pl_rh[i, 2], file=plnew)
                print(init_frame.pl_vh[i, 0], init_frame.pl_vh[i, 1], init_frame.pl_vh[i, 2], file=plnew)
                if lrot:
                    print("0.4 0.4 0.4", file=plnew)
                    print("0.0 0.0 0.0", file=plnew)

        ntp = len(init_frame.tp_id)
        with tp_path.open("w", encoding="utf-8") as tpnew:
            print(ntp, file=tpnew)
            for i in range(ntp):
                tid = int(init_frame.tp_id[i])
                print(f"TP{tid:05d}", file=tpnew)
                print(init_frame.tp_rh[i, 0], init_frame.tp_rh[i, 1], init_frame.tp_rh[i, 2], file=tpnew)
                print(init_frame.tp_vh[i, 0], init_frame.tp_vh[i, 1], init_frame.tp_vh[i, 2], file=tpnew)
    else:
        _log.info(f"Writing Swiftest Arrow IPC initial conditions {odir / swiftest_param['NC_IN']}", verbose)
        legacy.write_legacy_frames_to_arrow(
            odir / swiftest_param["NC_IN"],
            [init_frame],
            param={**swiftest_param, "INTEGRATOR": eff_integrator},
            migrated_from=codename.lower(),
            cb_name=cb_label,
            out_type="ARROW_DOUBLE",
            out_form="XV",
        )

    return swiftest_param


def swifter2swiftest(
    swifter_param: dict,
    plname: os.PathLike | str = "",
    tpname: os.PathLike | str = "",
    cbname: os.PathLike | str = "",
    conversion_questions: dict | None = None,
    simdir: os.PathLike | str | None = None,
    in_type: Literal["ARROW", "ASCII"] = "ARROW",
    output_dir: os.PathLike | str | None = None,
    verbose: bool = True,
) -> dict:
    """
    Converts a Swifter parameter dictionary and input files into Swiftest format (non-interactive).

    By default writes modern Arrow IPC initial conditions (``init_cond.swiftest``). When
    ``in_type="ASCII"``, writes Swiftest-compatible ASCII central body, massive body, and test particle
    files (``cb.swiftest.in``, ``pl.swiftest.in``, ``tp.swiftest.in`` unless named otherwise).

    Parameters
    ----------
    swifter_param : dict
        Swifter input parameters.
    plname : path-like or str, optional
        Output filename for the Swiftest ASCII massive body file (only used when ``in_type="ASCII"``).
    tpname : path-like or str, optional
        Output filename for the Swiftest ASCII test particle file (only used when ``in_type="ASCII"``).
    cbname : path-like or str, optional
        Output filename for the Swiftest ASCII central body file (only used when ``in_type="ASCII"``).
    conversion_questions : dict, optional
        Optional overrides (``UNITS``, ``MU2KG``, ``DU2M``, ``TU2S``, ``CBRAD``, ``CNAME``,
        ``GMTINY``, ``INTEGRATOR``, ``IN_TYPE``).
    simdir : path-like or str, optional
        Directory containing the Swifter input files (defaults to current working directory).
    in_type : {"ARROW", "ASCII"}, default "ARROW"
        Target Swiftest initial condition format.
    output_dir : path-like or str, optional
        Directory where Swiftest initial conditions are written (defaults to ``simdir``). Relative
        ``cbname``, ``plname`` and ``tpname`` are written into this directory.
    verbose : bool, default True
        Print the files being converted.

    Returns
    -------
    swiftest_param : dict
        Converted Swiftest parameter dictionary.
    """
    return _legacy_inputs_to_swiftest(
        "Swifter", swifter_param, plname, tpname, cbname, conversion_questions, simdir, in_type, output_dir, verbose
    )


def swift2swiftest(
    swift_param: dict,
    plname: os.PathLike | str = "",
    tpname: os.PathLike | str = "",
    cbname: os.PathLike | str = "",
    conversion_questions: dict | None = None,
    simdir: os.PathLike | str | None = None,
    in_type: Literal["ARROW", "ASCII"] = "ARROW",
    output_dir: os.PathLike | str | None = None,
    verbose: bool = True,
) -> dict:
    """
    Converts a Swift parameter dictionary and input files into Swiftest format (non-interactive).

    Takes the same arguments as :func:`swifter2swiftest`, with ``swift_param`` as returned by
    :func:`read_swift_param`. For SyMBA runs, ``GMTINY`` is taken from the ``mtiny`` value of the Swift start
    file when :func:`read_swift_param` found one, unless overridden in ``conversion_questions``.

    Returns
    -------
    swiftest_param : dict
        Converted Swiftest parameter dictionary.
    """
    swiftest_param = _legacy_inputs_to_swiftest(
        "Swift", swift_param, plname, tpname, cbname, conversion_questions, simdir, in_type, output_dir, verbose
    )
    swiftest_param["! VERSION"] = "Swiftest parameter file converted from Swift"
    return swiftest_param


def swiftest2swifter_param(swiftest_param, J2=0.0, J4=0.0):
    """
    Converts from a Swiftest run to a Swifter run.

    Parameters
    ----------
    swiftest_param : dictionary
        Swiftest input parameters.
    J2 : float
        Central body oblateness term. Default spherical.
    J4 : float
        Central body oblateness term. Default spherical.

    Returns
    -------
    swifter_param : dict
        The parameters of the new Swifter run. ``swiftest_param`` is not changed.
    """
    swifter_param = dict(swiftest_param)
    for key in newfeaturelist:
        swifter_param.pop(key, None)
    # Swifter reads ASCII initial conditions only, and has no central body file
    swifter_param.pop("CB_IN", None)
    swifter_param["IN_TYPE"] = "ASCII"
    swifter_param.setdefault("PL_IN", "pl.in")
    swifter_param.setdefault("TP_IN", "tp.in")
    if "ISTEP_DUMP" not in swifter_param:
        swifter_param["ISTEP_DUMP"] = swifter_param["ISTEP_OUT"]
    swifter_param["J2"] = J2
    swifter_param["J4"] = J4
    if swifter_param["OUT_STAT"] == "REPLACE":
        swifter_param["OUT_STAT"] = "UNKNOWN"
    if swifter_param["OUT_TYPE"] in {"NETCDF_DOUBLE", "ARROW", "ARROW_DOUBLE"}:
        swifter_param["OUT_TYPE"] = "REAL8"
    elif swifter_param["OUT_TYPE"] in {"NETCDF_FLOAT", "ARROW_FLOAT"}:
        swifter_param["OUT_TYPE"] = "REAL4"
    if swifter_param["OUT_FORM"] == "XVEL":
        swifter_param["OUT_FORM"] = "XV"
    swifter_param["! VERSION"] = "Swifter parameter file converted from Swiftest"

    return swifter_param
