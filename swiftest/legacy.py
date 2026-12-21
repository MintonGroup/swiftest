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

import contextlib
import json
import os
import struct
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import numpy as np

from . import _log, constants
from . import units as units_module
from ._compiled import core
from .arrow_data import (
    HAS_ARROW_STACK,
    _pa_fixed_list_array,
    _require_arrow_stack,
)

if HAS_ARROW_STACK:
    import pyarrow as pa
    import pyarrow.ipc as pa_ipc

LegacyCodeName = Literal["Swift", "Swifter", "Swiftest"]

_SWIFTER_ONLY_KEYS = frozenset({"NPLMAX", "NTPMAX", "J2", "J4", "ENC_OUT", "ISTEP_DUMP"})
_SWIFTEST_ONLY_KEYS = frozenset(
    {
        "MU2KG",
        "DU2M",
        "TU2S",
        "NC_IN",
        "CB_IN",
        "DUMP_CADENCE",
        "DUMP_INTERVAL",
        "COLLISION_MODEL",
        "ROTATION",
        "INTERACTION_LOOPS",
        "ENCOUNTER_CHECK",
        "ENCOUNTER_SAVE",
    }
)
_EL_COLS = ("a", "e", "inc", "capom", "omega", "capm", "varpi", "lam", "f", "cape", "capf")
_RAD2DEG = 180.0 / np.pi


@dataclass
class LegacyCodeInfo:
    """Summary of a detected Swift, Swifter, or Swiftest simulation directory."""

    simdir: Path
    codename: LegacyCodeName
    param_file: Path | None = None
    start_file: Path | None = None
    pl_in: Path | None = None
    tp_in: Path | None = None
    bin_out: Path | None = None
    mass_out: Path | None = None
    dump_pl: Path | None = None
    dump_tp: Path | None = None
    gmtiny: float | None = None
    is_symba: bool = False

    @property
    def has_output(self) -> bool:
        return self.bin_out is not None and self.bin_out.is_file()


@dataclass
class LegacyFrame:
    """In-memory representation of one output frame from Swift or Swifter."""

    time: float
    cb_gmass: float
    cb_radius: float
    j2rp2: float
    j4rp4: float
    pl_id: np.ndarray
    pl_gmass: np.ndarray
    pl_radius: np.ndarray
    pl_rhill: np.ndarray
    pl_rh: np.ndarray
    pl_vh: np.ndarray
    tp_id: np.ndarray
    tp_rh: np.ndarray
    tp_vh: np.ndarray
    out_form: str = "XV"


@dataclass
class LegacyConversionResult:
    """Summary returned after converting a Swift or Swifter simulation into Swiftest."""

    source_dir: Path
    output_dir: Path
    codename: Literal["Swift", "Swifter"]
    integrator: str
    param_file: Path
    init_cond_dir: Path
    data_dir: Path | None = None
    n_pl: int = 0
    n_tp: int = 0
    n_frames: int = 0
    unit_system: str = ""
    param: dict[str, Any] = field(default_factory=dict)


def _fortran_float(token: str) -> float:
    """Parse a Fortran real literal (including ``D``/``d`` exponents and leading/trailing whitespace)."""
    s = token.strip().replace("D", "E").replace("d", "e")
    return float(s)


def _fortran_bool(val: Any) -> bool:
    if isinstance(val, bool):
        return val
    s = str(val).strip().upper()
    return s in {"T", ".TRUE.", "TRUE", "Y", "YES", "1"}


def _strip_comment(line: str) -> str:
    return line.split("!", 1)[0].strip()


def _next_data_line(fh: Any) -> str:
    """Read the next non-empty, non-comment line from an ASCII Fortran input file."""
    for raw in fh:
        cleaned = _strip_comment(raw)
        if cleaned:
            return cleaned
    raise EOFError("Unexpected end of file while reading legacy ASCII input.")


def _parse_tokens(line: str) -> list[str]:
    return line.replace(",", " ").split()


def infer_units_from_gmcb(gm_cb: float) -> tuple[float, float, float, str]:
    """
    Guess ``(MU2KG, DU2M, TU2S, label)`` from a central body ``G * M`` value.

    Recognizes common solar-mass unit systems (MSun-AU-yr, MSun-AU-day, SI, CGS) when the value is near the Sun's in
    them, and defaults to MSun-AU-yr otherwise. Only a guess: a conversion no longer applies it (see
    :func:`resolve_unit_scales`).
    """
    candidates = [
        ("MSun-AU-yr", float(constants.MSun), float(constants.AU2M), float(constants.YR2S)),
        ("MSun-AU-day", float(constants.MSun), float(constants.AU2M), float(constants.JD2S)),
        ("SI", 1.0, 1.0, 1.0),
        ("CGS", 1.0e-3, 1.0e-2, 1.0),
    ]
    if gm_cb > 0.0:
        for label, mu2kg, du2m, tu2s in candidates:
            gu = float(constants.GC) / (du2m**3 / (mu2kg * tu2s**2))
            expected_gm_sun = gu * (float(constants.MSun) / mu2kg)
            if abs(gm_cb - expected_gm_sun) / expected_gm_sun < 0.25:
                return mu2kg, du2m, tu2s, label
    return float(constants.MSun), float(constants.AU2M), float(constants.YR2S), "MSun-AU-yr"


def resolve_unit_scales(
    gm_cb: float,
    *,
    units: str | None = None,
    MU2KG: float | None = None,
    DU2M: float | None = None,
    TU2S: float | None = None,
) -> tuple[float, float, float, str]:
    """
    Resolve ``(MU2KG, DU2M, TU2S, label)`` from explicit overrides or a named preset.

    Swift and Swifter runs carry no units: their masses are G*M in G = 1 units of whatever distance and time the run
    used. Without ``units`` or all three factors, the run is imported scale-free (:data:`swiftest.units.SCALE_FREE`,
    label "scaled"), with its numbers unchanged, and a warning suggests units when the central body's G*M looks like the
    Sun's in a common system. Unit-dependent physics refuses to run until units are attached with
    ``set_unit_system``.
    """
    if MU2KG is not None and DU2M is not None and TU2S is not None:
        return float(MU2KG), float(DU2M), float(TU2S), "custom"
    if units is not None:
        key = units.strip().upper().replace("_", "-")
        presets = {
            "MSUN-AU-YEAR": (float(constants.MSun), float(constants.AU2M), float(constants.YR2S), "MSun-AU-yr"),
            "MSUN-AU-YR": (float(constants.MSun), float(constants.AU2M), float(constants.YR2S), "MSun-AU-yr"),
            "MSUN-AU-Y": (float(constants.MSun), float(constants.AU2M), float(constants.YR2S), "MSun-AU-yr"),
            "MSUN-AU-DAY": (float(constants.MSun), float(constants.AU2M), float(constants.JD2S), "MSun-AU-day"),
            "MSUN-AU-D": (float(constants.MSun), float(constants.AU2M), float(constants.JD2S), "MSun-AU-day"),
            "SI": (1.0, 1.0, 1.0, "SI"),
            "CGS": (1.0e-3, 1.0e-2, 1.0, "CGS"),
        }
        if key not in presets:
            raise ValueError(f"Unrecognized unit preset '{units}'. Expected one of {sorted(presets)}.")
        mu, du, tu, label = presets[key]
        return (
            float(MU2KG) if MU2KG is not None else mu,
            float(DU2M) if DU2M is not None else du,
            float(TU2S) if TU2S is not None else tu,
            label,
        )
    if MU2KG is not None or DU2M is not None or TU2S is not None:
        raise ValueError("Give all three of MU2KG, DU2M and TU2S, or a units preset")
    suggestion = units_module.suggest_units(gm_cb)
    hint = (
        f" The central body's G*M is near the Sun's in {suggestion} units; if those are the run's units, pass units={suggestion!r}."
        if suggestion
        else ""
    )
    warnings.warn(
        "The legacy run carries no units, so it is imported scale-free (G = 1, with its numbers unchanged). Pass units= "
        "(or MU2KG=, DU2M= and TU2S=) to give it units, or attach them later with set_unit_system; physics that needs "
        f"units (GR, tides, radiation, Fraggle) refuses to run until then.{hint}",
        stacklevel=3,
    )
    free = units_module.SCALE_FREE
    return float(free.MU2KG), float(free.DU2M), float(free.TU2S), units_module.SCALE_FREE_NAME


def _is_swift_param_file(path: Path) -> bool:
    """Return True if ``path`` uses Swift's positional (unlabeled) parameter format."""
    try:
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            lines = [_strip_comment(raw) for raw in fh]
    except OSError:
        return False
    data_lines = [ln for ln in lines if ln]
    if len(data_lines) < 3:
        return False
    first = _parse_tokens(data_lines[0])
    second = _parse_tokens(data_lines[1])
    third = _parse_tokens(data_lines[2])
    if len(first) < 3 or len(second) < 2 or len(third) < 6:
        return False
    try:
        for tok in first[:3]:
            _fortran_float(tok)
        for tok in second[:2]:
            _fortran_float(tok)
    except ValueError:
        return False
    return all(tok.upper() in {"T", "F", ".TRUE.", ".FALSE."} for tok in third[:6])


def _resolve_existing(path: os.PathLike | str, base_dir: Path) -> Path | None:
    """
    Resolve ``path`` to an existing file, trying it relative to ``base_dir`` first and then as given
    (absolute, or relative to the current working directory). Returns ``None`` if neither exists.
    """
    cand = Path(path)
    if not cand.is_absolute() and (base_dir / cand).is_file():
        return base_dir / cand
    if cand.is_file():
        return cand
    return None


def _read_swift_start_file(start_path: Path) -> tuple[str | None, str | None, str | None, float | None]:
    """
    Parse a Swift driver stdin/start file (``start.in`` or ``swift.in``).

    Standard Swift drivers expect ``param.in``, ``pl.in``, ``tp.in`` (3 lines);
    ``swift_symba5`` expects ``param.in``, ``pl.in``, ``mtiny`` (3 lines).
    """
    try:
        with start_path.open("r", encoding="utf-8", errors="replace") as fh:
            lines = [_strip_comment(raw) for raw in fh if _strip_comment(raw)]
    except OSError:
        return None, None, None, None
    if len(lines) < 2:
        return None, None, None, None
    param_name = lines[0].split()[0]
    pl_name = lines[1].split()[0]
    tp_name: str | None = None
    mtiny: float | None = None
    if len(lines) >= 3:
        third = lines[2].split()[0]
        try:
            mtiny = _fortran_float(third)
        except ValueError:
            tp_name = third
            if len(lines) >= 4:
                with contextlib.suppress(ValueError):
                    mtiny = _fortran_float(lines[3].split()[0])
    return param_name, pl_name, tp_name, mtiny


def detect_legacy_code(
    simdir: os.PathLike | str,
    param_file: os.PathLike | str = "param.in",
    start_file: os.PathLike | str | None = None,
) -> LegacyCodeInfo:
    """
    Inspect ``simdir`` and determine whether it contains a Swift, Swifter, or Swiftest simulation.
    """
    sdir = Path(simdir)
    if not sdir.is_dir():
        return LegacyCodeInfo(simdir=sdir, codename="Swiftest")

    # Check for Swift start/driver files first
    resolved_start: Path | None = None
    if start_file is not None:
        resolved_start = _resolve_existing(start_file, sdir)
    else:
        for name in ("start.in", "swift.in"):
            cand = sdir / name
            if cand.is_file():
                resolved_start = cand
                break

    start_param_name: str | None = None
    start_pl_name: str | None = None
    start_tp_name: str | None = None
    start_mtiny: float | None = None
    if resolved_start is not None:
        start_param_name, start_pl_name, start_tp_name, start_mtiny = _read_swift_start_file(resolved_start)

    pfile = Path(param_file)
    if not pfile.is_absolute():
        pfile = sdir / pfile
    if not pfile.is_file() and start_param_name:
        alt = sdir / start_param_name
        if alt.is_file():
            pfile = alt

    if pfile.is_file() and _is_swift_param_file(pfile):
        sp = read_swift_param(pfile, startfile=resolved_start, simdir=sdir, verbose=False)
        pl_path = sdir / sp["PL_IN"] if sp.get("PL_IN") else None
        tp_path = sdir / sp["TP_IN"] if sp.get("TP_IN") else None
        if pl_path is not None and not pl_path.is_file():
            pl_path = None
        if tp_path is not None and not tp_path.is_file():
            tp_path = None
        bin_name = sp.get("BINARY_OUTPUTFILE", "bin.dat")
        bin_path = sdir / bin_name if bin_name else None
        if bin_path is not None and not bin_path.is_file():
            bin_path = None
        mass_path = (bin_path.parent / f"mass.{bin_path.name}") if bin_path is not None else (sdir / "mass.bin.dat")
        if not mass_path.is_file():
            mass_path = None
        dump_pl = sdir / "dump_pl.dat" if (sdir / "dump_pl.dat").is_file() else None
        dump_tp = sdir / "dump_tp.dat" if (sdir / "dump_tp.dat").is_file() else None
        is_symba = mass_path is not None or start_mtiny is not None
        return LegacyCodeInfo(
            simdir=sdir,
            codename="Swift",
            param_file=pfile,
            start_file=resolved_start,
            pl_in=pl_path,
            tp_in=tp_path,
            bin_out=bin_path,
            mass_out=mass_path,
            dump_pl=dump_pl,
            dump_tp=dump_tp,
            gmtiny=start_mtiny,
            is_symba=is_symba,
        )

    # Check key-value param.in to distinguish Swifter vs Swiftest
    if pfile.is_file():
        keys: set[str] = set()
        out_type = ""
        with pfile.open("r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                cleaned = _strip_comment(raw)
                if not cleaned:
                    continue
                toks = cleaned.split()
                if not toks:
                    continue
                k = toks[0].upper()
                keys.add(k)
                if k == "OUT_TYPE" and len(toks) >= 2:
                    out_type = toks[1].upper()

        has_swiftest_keys = bool(keys & _SWIFTEST_ONLY_KEYS) or out_type in {
            "ARROW",
            "ARROW_DOUBLE",
            "ARROW_FLOAT",
            "NETCDF_DOUBLE",
            "NETCDF_FLOAT",
        }
        has_swifter_keys = bool(keys & _SWIFTER_ONLY_KEYS) or out_type in {"REAL4", "REAL8", "XDR4", "XDR8"}

        if has_swifter_keys and not has_swiftest_keys:
            swp = read_swifter_param(pfile, verbose=False)
            pl_path = sdir / swp["PL_IN"] if swp.get("PL_IN") else None
            tp_path = sdir / swp["TP_IN"] if swp.get("TP_IN") else None
            if pl_path is not None and not pl_path.is_file():
                pl_path = None
            if tp_path is not None and not tp_path.is_file():
                tp_path = None
            bin_path = sdir / swp["BIN_OUT"] if swp.get("BIN_OUT") else None
            if bin_path is not None and not bin_path.is_file():
                bin_path = None
            return LegacyCodeInfo(
                simdir=sdir,
                codename="Swifter",
                param_file=pfile,
                pl_in=pl_path,
                tp_in=tp_path,
                bin_out=bin_path,
                is_symba=bool(swp.get("RHILL_PRESENT", False)),
            )

    return LegacyCodeInfo(simdir=sdir, codename="Swiftest", param_file=pfile if pfile.is_file() else None)


def read_swift_param(
    param_file_name: os.PathLike | str,
    startfile: os.PathLike | str | None = None,
    simdir: os.PathLike | str | None = None,
    verbose: bool = True,
) -> dict[str, Any]:
    """
    Read a Swift ``param.in`` file (and optional ``start.in``/``swift.in``) into a dictionary.
    """
    pfile = Path(param_file_name)
    base_dir = Path(simdir) if simdir is not None else pfile.parent

    param: dict[str, Any] = {
        "! VERSION": f"Swift parameter input from file {pfile}",
        "T0": 0.0,
        "TSTOP": 0.0,
        "DT": 0.0,
        "DTOUT": 0.0,
        "DTDUMP": 0.0,
        "L1": "F",
        "L2": "F",
        "L3": "F",
        "L4": "F",
        "L5": "F",
        "L6": "F",
        "RMIN": -1.0,
        "RMAX": -1.0,
        "RMAXU": -1.0,
        "QMIN": -1.0,
        "LCLOSE": "F",
        "BINARY_OUTPUTFILE": "bin.dat",
        "STATUS_FLAG_FOR_OPEN_STATEMENTS": "NEW",
        "PL_IN": "pl.in",
        "TP_IN": "tp.in",
    }

    sfile: Path | None = None
    if startfile is not None:
        sfile = _resolve_existing(startfile, base_dir)
    else:
        for candidate_name in ("swift.in", "start.in"):
            cand = base_dir / candidate_name
            if cand.is_file():
                sfile = cand
                break

    if sfile is not None:
        _, plname, tpname, mtiny = _read_swift_start_file(sfile)
        if plname:
            param["PL_IN"] = plname
        if tpname:
            param["TP_IN"] = tpname
        if mtiny is not None:
            param["GMTINY"] = mtiny

    _log.info(f"Reading Swift file {pfile}", verbose)

    with pfile.open("r", encoding="utf-8", errors="replace") as fh:
        toks = _parse_tokens(_next_data_line(fh))
        param["T0"] = _fortran_float(toks[0])
        param["TSTOP"] = _fortran_float(toks[1])
        param["DT"] = _fortran_float(toks[2])

        toks = _parse_tokens(_next_data_line(fh))
        param["DTOUT"] = _fortran_float(toks[0])
        param["DTDUMP"] = _fortran_float(toks[1])

        toks = _parse_tokens(_next_data_line(fh))
        for idx in range(6):
            param[f"L{idx + 1}"] = "T" if _fortran_bool(toks[idx]) else "F"

        if param["L2"] == "T":
            toks = _parse_tokens(_next_data_line(fh))
            param["RMIN"] = _fortran_float(toks[0])
            param["RMAX"] = _fortran_float(toks[1])
            param["RMAXU"] = _fortran_float(toks[2])
            param["QMIN"] = _fortran_float(toks[3])
            param["LCLOSE"] = "T" if _fortran_bool(toks[4]) else "F"

        if param["L5"] == "T" or param["L6"] == "T":
            param["BINARY_OUTPUTFILE"] = _next_data_line(fh).split()[0]

        with contextlib.suppress(EOFError):
            param["STATUS_FLAG_FOR_OPEN_STATEMENTS"] = _next_data_line(fh).split()[0].upper()

    return param


def read_swifter_param(param_file_name: os.PathLike | str, verbose: bool = True) -> dict[str, Any]:
    """
    Read a Swifter ``param.in`` file into a dictionary.
    """
    pfile = Path(param_file_name)
    param: dict[str, Any] = {
        "! VERSION": f"Swifter parameter input from file {pfile}",
        "T0": 0.0,
        "TSTOP": 0.0,
        "DT": 0.0,
        "PL_IN": "",
        "TP_IN": "",
        "IN_TYPE": "ASCII",
        "ISTEP_OUT": -1,
        "ISTEP_DUMP": -1,
        "BIN_OUT": "bin.dat",
        "OUT_TYPE": "REAL8",
        "OUT_FORM": "XV",
        "OUT_STAT": "NEW",
        "J2": 0.0,
        "J4": 0.0,
        "CHK_CLOSE": False,
        "CHK_RMIN": -1.0,
        "CHK_RMAX": -1.0,
        "CHK_EJECT": -1.0,
        "CHK_QMIN": -1.0,
        "CHK_QMIN_COORD": "HELIO",
        "CHK_QMIN_RANGE": "",
        "ENC_OUT": "",
        "EXTRA_FORCE": False,
        "BIG_DISCARD": False,
        "RHILL_PRESENT": False,
        "ENERGY": False,
        "WALLTIME": False,
    }
    bool_keys = {"CHK_CLOSE", "EXTRA_FORCE", "BIG_DISCARD", "RHILL_PRESENT", "ENERGY", "WALLTIME"}
    float_keys = {"T0", "TSTOP", "DT", "J2", "J4", "CHK_RMIN", "CHK_RMAX", "CHK_EJECT", "CHK_QMIN", "C", "GMTINY", "MTINY"}
    int_keys = {"ISTEP_OUT", "ISTEP_DUMP", "NPLMAX", "NTPMAX"}

    _log.info(f"Reading Swifter file {pfile}", verbose)

    with pfile.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            cleaned = _strip_comment(raw)
            if not cleaned:
                continue
            fields = cleaned.split()
            if len(fields) < 2:
                continue
            key = fields[0].upper()
            if key == "CHK_QMIN_RANGE" and len(fields) >= 3:
                alo = _fortran_float(fields[1])
                ahi = _fortran_float(fields[2])
                param["CHK_QMIN_RANGE"] = f"{alo} {ahi}"
            elif key in bool_keys:
                param[key] = _fortran_bool(fields[1])
            elif key in float_keys:
                param[key] = _fortran_float(fields[1])
            elif key in int_keys:
                param[key] = int(_fortran_float(fields[1]))
            elif key in param:
                param[key] = (
                    fields[1].upper() if key in {"IN_TYPE", "OUT_TYPE", "OUT_FORM", "OUT_STAT", "CHK_QMIN_COORD"} else fields[1]
                )

    if "MTINY" in param and "GMTINY" not in param:
        param["GMTINY"] = param.pop("MTINY")
    return param


def read_swift_pl(
    pl_file: os.PathLike | str,
    *,
    has_j2j4: bool = False,
    lclose: bool = False,
    rhill_present: bool | None = None,
) -> tuple[dict[str, Any], dict[str, np.ndarray], bool]:
    """
    Read a Swift ASCII ``pl.in`` (or ``dump_pl.dat``) file.

    Automatically detects whether Hill radii (``rhill``) are present (SyMBA5 format) when
    ``rhill_present`` is ``None`` by inspecting the number of columns on the first planet line.

    Returns
    -------
    cb : dict
        Central body fields (``Gmass``, ``j2rp2``, ``j4rp4``).
    pl : dict
        Massive body arrays (``id``, ``Gmass``, ``radius``, ``rhill``, ``rh``, ``vh``).
    detected_rhill : bool
        Whether Hill radii were present in ``pl_file``.
    """
    path = Path(pl_file)
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        nbod = int(_parse_tokens(_next_data_line(fh))[0])
        cb_toks = _parse_tokens(_next_data_line(fh))
        gm_cb = _fortran_float(cb_toks[0])
        if has_j2j4 and len(cb_toks) >= 3:
            j2rp2 = _fortran_float(cb_toks[1])
            j4rp4 = _fortran_float(cb_toks[2])
        else:
            j2rp2 = 0.0
            j4rp4 = 0.0
        _ = _next_data_line(fh)  # cb rh (0, 0, 0)
        _ = _next_data_line(fh)  # cb vh (0, 0, 0)

        npl = max(0, nbod - 1)
        # Swift numbers the central body 1 and the planets 2..nbod (as Swifter does); keep that numbering
        pl_id = np.arange(2, npl + 2, dtype=np.int32)
        pl_gm = np.zeros(npl, dtype=np.float64)
        pl_rad = np.zeros(npl, dtype=np.float64)
        pl_rhill = np.zeros(npl, dtype=np.float64)
        pl_rh = np.zeros((npl, 3), dtype=np.float64)
        pl_vh = np.zeros((npl, 3), dtype=np.float64)

        detected_rhill = bool(rhill_present) if rhill_present is not None else False
        for i in range(npl):
            toks = _parse_tokens(_next_data_line(fh))
            if i == 0 and rhill_present is None:
                if lclose:
                    detected_rhill = len(toks) >= 3
                else:
                    detected_rhill = len(toks) >= 2

            pl_gm[i] = _fortran_float(toks[0])
            if detected_rhill:
                pl_rhill[i] = _fortran_float(toks[1])
                if lclose and len(toks) >= 3:
                    pl_rad[i] = _fortran_float(toks[2])
            elif lclose and len(toks) >= 2:
                pl_rad[i] = _fortran_float(toks[1])

            r_toks = _parse_tokens(_next_data_line(fh))
            v_toks = _parse_tokens(_next_data_line(fh))
            pl_rh[i] = [_fortran_float(r_toks[0]), _fortran_float(r_toks[1]), _fortran_float(r_toks[2])]
            pl_vh[i] = [_fortran_float(v_toks[0]), _fortran_float(v_toks[1]), _fortran_float(v_toks[2])]

    cb = {"id": 0, "Gmass": gm_cb, "j2rp2": j2rp2, "j4rp4": j4rp4}
    pl = {
        "id": pl_id,
        "Gmass": pl_gm,
        "radius": pl_rad,
        "rhill": pl_rhill,
        "rh": pl_rh,
        "vh": pl_vh,
    }
    return cb, pl, detected_rhill


def read_swift_tp(tp_file: os.PathLike | str, *, id_offset: int = 0) -> dict[str, np.ndarray]:
    """
    Read a Swift ASCII ``tp.in`` or ``dump_tp.dat`` file.

    Handles arbitrary Fortran list-directed line wrapping for ``istat(1:ns)`` and ``rstat(1:ns)``.
    Returns active test particles (``istat(1) == 0``) along with their ``id``, ``rh``, ``vh``,
    and ``status``.
    """
    path = Path(tp_file)
    tokens: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            cleaned = _strip_comment(raw)
            if cleaned:
                tokens.extend(_parse_tokens(cleaned))

    if not tokens:
        return {
            "id": np.zeros(0, dtype=np.int32),
            "rh": np.zeros((0, 3), dtype=np.float64),
            "vh": np.zeros((0, 3), dtype=np.float64),
            "status": np.zeros(0, dtype=np.int32),
        }

    ntp = int(_fortran_float(tokens[0]))
    if ntp <= 0:
        return {
            "id": np.zeros(0, dtype=np.int32),
            "rh": np.zeros((0, 3), dtype=np.float64),
            "vh": np.zeros((0, 3), dtype=np.float64),
            "status": np.zeros(0, dtype=np.int32),
        }

    body_tokens = tokens[1:]
    per_tp = len(body_tokens) // ntp
    if per_tp < 6 or len(body_tokens) % ntp != 0:
        raise ValueError(f"Malformed Swift test particle file '{path}': {len(body_tokens)} tokens for {ntp} particles.")
    ns = (per_tp - 6) // 2

    ids: list[int] = []
    rhs: list[list[float]] = []
    vhs: list[list[float]] = []
    statuses: list[int] = []

    for i in range(ntp):
        base = i * per_tp
        status_flag = int(_fortran_float(body_tokens[base + 6])) if ns > 0 else 0
        if status_flag == 0:
            ids.append(id_offset + i + 1)
            rhs.append(
                [
                    _fortran_float(body_tokens[base]),
                    _fortran_float(body_tokens[base + 1]),
                    _fortran_float(body_tokens[base + 2]),
                ]
            )
            vhs.append(
                [
                    _fortran_float(body_tokens[base + 3]),
                    _fortran_float(body_tokens[base + 4]),
                    _fortran_float(body_tokens[base + 5]),
                ]
            )
            statuses.append(status_flag)

    n = len(ids)
    return {
        "id": np.asarray(ids, dtype=np.int32),
        "rh": np.asarray(rhs, dtype=np.float64).reshape((n, 3)),
        "vh": np.asarray(vhs, dtype=np.float64).reshape((n, 3)),
        "status": np.asarray(statuses, dtype=np.int32),
    }


#: Swifter ``discard.out`` status codes (module_parameters.f90) as Swiftest status names.
SWIFTER_STATUS = {
    -1: "DISCARDED_RMAX",
    -2: "DISCARDED_RMIN",
    -3: "DISCARDED_RMAXU",
    -4: "DISCARDED_PERI",
    -5: "DISCARDED_PLR",
    -6: "DISCARDED_PLQ",
    -7: "DISCARDED_DRIFTERR",
    -8: "MERGED",
}

#: Swift ``istat(i,2)`` discard codes (discard.f) as Swiftest status names. Codes >= 2 are planet indices.
SWIFT_STATUS = {1: "DISCARDED_RMIN", -2: "DISCARDED_RMAXU", -3: "DISCARDED_RMAX", -4: "DISCARDED_PERI"}


def read_swifter_discards(discard_file: os.PathLike | str) -> dict[int, tuple[float, str]]:
    """
    Read a Swifter ``discard.out`` file.

    Returns ``{id: (time, status)}`` for every body removed during the run, with ``status`` a Swiftest status name
    (see :data:`SWIFTER_STATUS`). Swifter lists both parents of a merger as removed and then adds the merged body back
    under the larger parent's id; that id is not listed, so, as in Swiftest, only the absorbed parent is ``MERGED``.
    """
    out: dict[int, tuple[float, str]] = {}
    path = Path(discard_file)
    if not path.is_file():
        return out
    lines = [ln for ln in path.read_text().splitlines() if ln.strip()]
    i = 0
    while i < len(lines):
        t, nsp, big = lines[i].split()[:3]
        i += 1
        added: set[int] = set()
        for _ in range(int(nsp)):
            sub, bid, st = lines[i].split()[:3]
            i += 3
            if sub in ("-", "-1"):
                out[int(bid)] = (_fortran_float(t), SWIFTER_STATUS.get(int(st), f"STATUS_{st}"))
            else:
                added.add(int(bid))
        for body_id in added:
            out.pop(body_id, None)
        if big.upper().startswith("T"):
            i += 1 + 3 * int(lines[i].split()[0])
    return out


def read_swift_tp_discards(tp_file: os.PathLike | str, *, id_offset: int = 0) -> dict[int, tuple[float | None, str]]:
    """
    Read the discarded test particles from a Swift ``dump_tp.dat`` (or ``tp.in``) file.

    Returns ``{id: (time, status)}`` with ids numbered like :func:`read_swift_tp` and ``status`` a Swiftest status
    name. Planet encounters map to ``DISCARDED_PLQ`` when Swift discarded on the planetocentric periapsis
    (``rstat(i,2) < 0``) and to ``DISCARDED_PLR`` otherwise. Swift's discard_peri.f does not record the time of a
    ``qmin`` discard (``rstat(i,1)`` keeps its previous value), so the time is ``None`` for ``DISCARDED_PERI``.
    """
    path = Path(tp_file)
    tokens: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            cleaned = _strip_comment(raw)
            if cleaned:
                tokens.extend(_parse_tokens(cleaned))
    out: dict[int, tuple[float | None, str]] = {}
    if not tokens:
        return out
    ntp = int(_fortran_float(tokens[0]))
    if ntp <= 0:
        return out
    body = tokens[1:]
    per_tp = len(body) // ntp
    ns = (per_tp - 6) // 2
    if ns < 2:
        return out
    for i in range(ntp):
        b = body[i * per_tp : (i + 1) * per_tp]
        istat = [int(_fortran_float(x)) for x in b[6 : 6 + ns]]
        rstat = [_fortran_float(x) for x in b[6 + ns :]]
        if istat[0] == 0:
            continue
        code = istat[1]
        if code in SWIFT_STATUS:
            status = SWIFT_STATUS[code]
        else:
            status = "DISCARDED_PLQ" if rstat[1] < 0.0 else "DISCARDED_PLR"
        out[id_offset + i + 1] = (None if status == "DISCARDED_PERI" else rstat[0], status)
    return out


def _xdr_read_int(buf: memoryview, pos: int) -> tuple[int, int]:
    (val,) = struct.unpack_from(">i", buf, pos)
    return int(val), pos + 4


def _xdr_read_float(buf: memoryview, pos: int) -> tuple[float, int]:
    (val,) = struct.unpack_from(">f", buf, pos)
    return float(val), pos + 4


def _xdr_read_double(buf: memoryview, pos: int) -> tuple[float, int]:
    (val,) = struct.unpack_from(">d", buf, pos)
    return float(val), pos + 8


def _xdr_read_array(buf: memoryview, pos: int, fmt_char: str, item_size: int) -> tuple[np.ndarray, int]:
    """Read an FXDR ``xdr_array`` (4-byte big-endian element count followed by elements)."""
    (n,) = struct.unpack_from(">I", buf, pos)
    pos += 4
    nbytes = int(n) * item_size
    arr = np.frombuffer(buf[pos : pos + nbytes], dtype=f">{fmt_char}").copy()
    return arr, pos + nbytes


def read_swifter_pl(
    pl_file: os.PathLike | str,
    *,
    in_type: str = "ASCII",
    lclose: bool = False,
    rhill_present: bool = False,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """
    Read a Swifter ``pl.in`` file in either ``ASCII`` or ``XDR8`` format.
    """
    path = Path(pl_file)
    fmt = in_type.strip().upper()
    if fmt == "ASCII":
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            nbod = int(_parse_tokens(_next_data_line(fh))[0])
            cb_toks = _parse_tokens(_next_data_line(fh))
            cb_id_raw = int(_fortran_float(cb_toks[0]))
            gm_cb = _fortran_float(cb_toks[1])
            _ = _next_data_line(fh)  # cb rh
            _ = _next_data_line(fh)  # cb vh

            npl = max(0, nbod - 1)
            pl_id = np.zeros(npl, dtype=np.int32)
            pl_gm = np.zeros(npl, dtype=np.float64)
            pl_rad = np.zeros(npl, dtype=np.float64)
            pl_rhill = np.zeros(npl, dtype=np.float64)
            pl_rh = np.zeros((npl, 3), dtype=np.float64)
            pl_vh = np.zeros((npl, 3), dtype=np.float64)

            for i in range(npl):
                toks = _parse_tokens(_next_data_line(fh))
                pl_id[i] = int(_fortran_float(toks[0]))
                pl_gm[i] = _fortran_float(toks[1])
                if rhill_present and len(toks) >= 3:
                    pl_rhill[i] = _fortran_float(toks[2])
                if lclose:
                    pl_rad[i] = _fortran_float(_parse_tokens(_next_data_line(fh))[0])
                r_toks = _parse_tokens(_next_data_line(fh))
                v_toks = _parse_tokens(_next_data_line(fh))
                pl_rh[i] = [_fortran_float(r_toks[0]), _fortran_float(r_toks[1]), _fortran_float(r_toks[2])]
                pl_vh[i] = [_fortran_float(v_toks[0]), _fortran_float(v_toks[1]), _fortran_float(v_toks[2])]
    elif fmt == "XDR8":
        raw = path.read_bytes()
        mv = memoryview(raw)
        pos = 0
        nbod, pos = _xdr_read_int(mv, pos)
        cb_id_raw, pos = _xdr_read_int(mv, pos)
        gm_cb, pos = _xdr_read_double(mv, pos)
        _, pos = _xdr_read_array(mv, pos, "f8", 8)
        _, pos = _xdr_read_array(mv, pos, "f8", 8)

        npl = max(0, nbod - 1)
        pl_id = np.zeros(npl, dtype=np.int32)
        pl_gm = np.zeros(npl, dtype=np.float64)
        pl_rad = np.zeros(npl, dtype=np.float64)
        pl_rhill = np.zeros(npl, dtype=np.float64)
        pl_rh = np.zeros((npl, 3), dtype=np.float64)
        pl_vh = np.zeros((npl, 3), dtype=np.float64)

        for i in range(npl):
            pid, pos = _xdr_read_int(mv, pos)
            pl_id[i] = pid
            pl_gm[i], pos = _xdr_read_double(mv, pos)
            if rhill_present:
                pl_rhill[i], pos = _xdr_read_double(mv, pos)
            if lclose:
                pl_rad[i], pos = _xdr_read_double(mv, pos)
            r_arr, pos = _xdr_read_array(mv, pos, "f8", 8)
            v_arr, pos = _xdr_read_array(mv, pos, "f8", 8)
            pl_rh[i] = r_arr[:3]
            pl_vh[i] = v_arr[:3]
    else:
        raise ValueError(f"Unsupported Swifter IN_TYPE '{in_type}'. Expected 'ASCII' or 'XDR8'.")

    cb = {"id": 0, "orig_id": cb_id_raw, "Gmass": gm_cb, "j2rp2": 0.0, "j4rp4": 0.0}
    pl = {
        "id": pl_id,
        "Gmass": pl_gm,
        "radius": pl_rad,
        "rhill": pl_rhill,
        "rh": pl_rh,
        "vh": pl_vh,
    }
    return cb, pl


def read_swifter_tp(tp_file: os.PathLike | str, *, in_type: str = "ASCII") -> dict[str, np.ndarray]:
    """
    Read a Swifter ``tp.in`` file in either ``ASCII`` or ``XDR8`` format.
    """
    path = Path(tp_file)
    fmt = in_type.strip().upper()
    if fmt == "ASCII":
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            ntp = int(_parse_tokens(_next_data_line(fh))[0])
            tp_id = np.zeros(ntp, dtype=np.int32)
            tp_rh = np.zeros((ntp, 3), dtype=np.float64)
            tp_vh = np.zeros((ntp, 3), dtype=np.float64)
            for i in range(ntp):
                tp_id[i] = int(_fortran_float(_parse_tokens(_next_data_line(fh))[0]))
                r_toks = _parse_tokens(_next_data_line(fh))
                v_toks = _parse_tokens(_next_data_line(fh))
                tp_rh[i] = [_fortran_float(r_toks[0]), _fortran_float(r_toks[1]), _fortran_float(r_toks[2])]
                tp_vh[i] = [_fortran_float(v_toks[0]), _fortran_float(v_toks[1]), _fortran_float(v_toks[2])]
    elif fmt == "XDR8":
        raw = path.read_bytes()
        mv = memoryview(raw)
        pos = 0
        ntp, pos = _xdr_read_int(mv, pos)
        tp_id = np.zeros(ntp, dtype=np.int32)
        tp_rh = np.zeros((ntp, 3), dtype=np.float64)
        tp_vh = np.zeros((ntp, 3), dtype=np.float64)
        for i in range(ntp):
            tid, pos = _xdr_read_int(mv, pos)
            tp_id[i] = tid
            r_arr, pos = _xdr_read_array(mv, pos, "f8", 8)
            v_arr, pos = _xdr_read_array(mv, pos, "f8", 8)
            tp_rh[i] = r_arr[:3]
            tp_vh[i] = v_arr[:3]
    else:
        raise ValueError(f"Unsupported Swifter IN_TYPE '{in_type}'. Expected 'ASCII' or 'XDR8'.")

    return {"id": tp_id, "rh": tp_rh, "vh": tp_vh}


def _iter_fortran_records(raw: bytes, endian: str = "<"):
    """Yield raw payload slices from a Fortran unformatted sequential file (4-byte record markers)."""
    mv = memoryview(raw)
    n = len(mv)
    pos = 0
    hdr_fmt = f"{endian}i"
    while pos + 4 <= n:
        (reclen,) = struct.unpack_from(hdr_fmt, mv, pos)
        pos += 4
        if reclen < 0 or pos + reclen + 4 > n:
            raise ValueError(f"Corrupt Fortran record marker (reclen={reclen}) at offset {pos - 4}.")
        payload = mv[pos : pos + reclen]
        pos += reclen
        (reclen_end,) = struct.unpack_from(hdr_fmt, mv, pos)
        pos += 4
        if reclen_end != reclen:
            raise ValueError(f"Mismatched Fortran record trailer ({reclen_end} != {reclen}) at offset {pos - 4}.")
        yield payload


def _detect_fortran_endian(raw: bytes, expected_sizes: tuple[int, ...]) -> str:
    if len(raw) < 4:
        return "<"
    (le_len,) = struct.unpack_from("<i", raw, 0)
    if le_len in expected_sizes:
        return "<"
    (be_len,) = struct.unpack_from(">i", raw, 0)
    if be_len in expected_sizes:
        return ">"
    return "<"


def _el_rad_to_xv(mu: np.ndarray, el: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert Swift/Swifter orbital elements ``(a, e, inc[rad], capom[rad], omega[rad], capm[rad])`` to ``(rh, vh)``."""
    n = el.shape[0]
    if n == 0:
        return np.zeros((0, 3), dtype=np.float64), np.zeros((0, 3), dtype=np.float64)
    a = np.ascontiguousarray(el[:, 0], dtype=np.float64)
    e = np.ascontiguousarray(el[:, 1], dtype=np.float64)
    inc = np.ascontiguousarray(el[:, 2] * _RAD2DEG, dtype=np.float64)
    capom = np.ascontiguousarray(el[:, 3] * _RAD2DEG, dtype=np.float64)
    omega = np.ascontiguousarray(el[:, 4] * _RAD2DEG, dtype=np.float64)
    capm = np.ascontiguousarray(el[:, 5] * _RAD2DEG, dtype=np.float64)
    rh, vh = core.el2xv(np.ascontiguousarray(mu, dtype=np.float64), a, e, inc, capom, omega, capm)
    return np.asarray(rh, dtype=np.float64), np.asarray(vh, dtype=np.float64)


def read_swifter_binary(
    bin_file: os.PathLike | str,
    *,
    out_type: str = "REAL8",
    out_form: str = "XV",
    cb_gmass: float = 1.0,
    cb_radius: float = 0.0,
    j2rp2: float = 0.0,
    j4rp4: float = 0.0,
    pl_rhill_map: dict[int, float] | None = None,
) -> list[LegacyFrame]:
    """
    Read a Swifter ``bin.dat`` binary output file in ``REAL4``, ``REAL8``, ``XDR4``, or ``XDR8`` format.

    Supports both ``XV`` (heliocentric Cartesian) and ``EL`` (orbital elements, automatically converted
    to heliocentric ``XV`` via ``swiftest.core.el2xv``).
    """
    path = Path(bin_file)
    raw = path.read_bytes()
    otype = out_type.strip().upper()
    oform_default = out_form.strip().upper()
    rhill_lookup = pl_rhill_map or {}
    frames: list[LegacyFrame] = []

    if otype in {"REAL4", "REAL8"}:
        is_double = otype == "REAL8"
        endian = _detect_fortran_endian(raw, (20,) if is_double else (16,))
        fchar = "d" if is_double else "f"
        hdr_fmt = f"{endian}{fchar}3i"
        pl_fmt = f"{endian}i8{fchar}"
        tp_fmt = f"{endian}i6{fchar}"
        rec_iter = iter(_iter_fortran_records(raw, endian=endian))

        while True:
            try:
                hdr_payload = next(rec_iter)
            except StopIteration:
                break
            t_val, npl_incl_sun, ntp, iout_form = struct.unpack(hdr_fmt, hdr_payload)
            npl = max(0, int(npl_incl_sun) - 1)
            ntp_i = max(0, int(ntp))
            frame_form = {1: "EL", 2: "XV", 3: "FILT"}.get(int(iout_form), oform_default)

            pl_id = np.zeros(npl, dtype=np.int32)
            pl_gm = np.zeros(npl, dtype=np.float64)
            pl_rad = np.zeros(npl, dtype=np.float64)
            pl_rhill = np.zeros(npl, dtype=np.float64)
            pl_vec = np.zeros((npl, 6), dtype=np.float64)
            for i in range(npl):
                rec = struct.unpack(pl_fmt, next(rec_iter))
                pid = int(rec[0])
                pl_id[i] = pid
                pl_gm[i] = float(rec[1])
                pl_rad[i] = float(rec[2])
                pl_rhill[i] = float(rhill_lookup.get(pid, 0.0))
                pl_vec[i] = rec[3:9]

            tp_id = np.zeros(ntp_i, dtype=np.int32)
            tp_vec = np.zeros((ntp_i, 6), dtype=np.float64)
            for i in range(ntp_i):
                rec = struct.unpack(tp_fmt, next(rec_iter))
                tp_id[i] = int(rec[0])
                tp_vec[i] = rec[1:7]

            if frame_form == "EL":
                pl_rh, pl_vh = _el_rad_to_xv(cb_gmass + pl_gm, pl_vec)
                tp_rh, tp_vh = _el_rad_to_xv(np.full(ntp_i, cb_gmass, dtype=np.float64), tp_vec)
            else:
                pl_rh, pl_vh = pl_vec[:, :3].copy(), pl_vec[:, 3:6].copy()
                tp_rh, tp_vh = tp_vec[:, :3].copy(), tp_vec[:, 3:6].copy()

            frames.append(
                LegacyFrame(
                    time=float(t_val),
                    cb_gmass=float(cb_gmass),
                    cb_radius=float(cb_radius),
                    j2rp2=float(j2rp2),
                    j4rp4=float(j4rp4),
                    pl_id=pl_id,
                    pl_gmass=pl_gm,
                    pl_radius=pl_rad,
                    pl_rhill=pl_rhill,
                    pl_rh=pl_rh,
                    pl_vh=pl_vh,
                    tp_id=tp_id,
                    tp_rh=tp_rh,
                    tp_vh=tp_vh,
                    out_form=frame_form,
                )
            )

    elif otype in {"XDR4", "XDR8"}:
        is_double = otype == "XDR8"
        f_dtype = "f8" if is_double else "f4"
        f_size = 8 if is_double else 4
        mv = memoryview(raw)
        nbytes = len(mv)
        pos = 0

        while pos < nbytes:
            t_val, pos = _xdr_read_double(mv, pos) if is_double else _xdr_read_float(mv, pos)
            nn, pos = _xdr_read_array(mv, pos, "i4", 4)
            npl = max(0, int(nn[0]) - 1)
            ntp_i = max(0, int(nn[1]))
            iout_form = int(nn[2])
            frame_form = {1: "EL", 2: "XV", 3: "FILT"}.get(iout_form, oform_default)

            pl_id = np.zeros(npl, dtype=np.int32)
            pl_gm = np.zeros(npl, dtype=np.float64)
            pl_rad = np.zeros(npl, dtype=np.float64)
            pl_rhill = np.zeros(npl, dtype=np.float64)
            pl_vec = np.zeros((npl, 6), dtype=np.float64)
            for i in range(npl):
                pid, pos = _xdr_read_int(mv, pos)
                gm, pos = _xdr_read_double(mv, pos) if is_double else _xdr_read_float(mv, pos)
                rad, pos = _xdr_read_double(mv, pos) if is_double else _xdr_read_float(mv, pos)
                vec, pos = _xdr_read_array(mv, pos, f_dtype, f_size)
                pl_id[i] = pid
                pl_gm[i] = gm
                pl_rad[i] = rad
                pl_rhill[i] = float(rhill_lookup.get(pid, 0.0))
                pl_vec[i] = vec[:6]

            tp_id = np.zeros(ntp_i, dtype=np.int32)
            tp_vec = np.zeros((ntp_i, 6), dtype=np.float64)
            for i in range(ntp_i):
                tid, pos = _xdr_read_int(mv, pos)
                vec, pos = _xdr_read_array(mv, pos, f_dtype, f_size)
                tp_id[i] = tid
                tp_vec[i] = vec[:6]

            if frame_form == "EL":
                pl_rh, pl_vh = _el_rad_to_xv(cb_gmass + pl_gm, pl_vec)
                tp_rh, tp_vh = _el_rad_to_xv(np.full(ntp_i, cb_gmass, dtype=np.float64), tp_vec)
            else:
                pl_rh, pl_vh = pl_vec[:, :3].copy(), pl_vec[:, 3:6].copy()
                tp_rh, tp_vh = tp_vec[:, :3].copy(), tp_vec[:, 3:6].copy()

            frames.append(
                LegacyFrame(
                    time=float(t_val),
                    cb_gmass=float(cb_gmass),
                    cb_radius=float(cb_radius),
                    j2rp2=float(j2rp2),
                    j4rp4=float(j4rp4),
                    pl_id=pl_id,
                    pl_gmass=pl_gm,
                    pl_radius=pl_rad,
                    pl_rhill=pl_rhill,
                    pl_rh=pl_rh,
                    pl_vh=pl_vh,
                    tp_id=tp_id,
                    tp_rh=tp_rh,
                    tp_vh=tp_vh,
                    out_form=frame_form,
                )
            )
    else:
        raise ValueError(f"Unsupported Swifter OUT_TYPE '{out_type}'. Expected REAL4, REAL8, XDR4, or XDR8.")

    return frames


def _read_swift_mass_file(mass_file: Path) -> list[tuple[float, np.ndarray]]:
    """Read a Swift SyMBA5 ``mass.<binfile>`` (``io_write_mass_r.f``) binary file."""
    raw = mass_file.read_bytes()
    endian = _detect_fortran_endian(raw, (6,))
    hdr_fmt = f"{endian}fh"
    rec_iter = iter(_iter_fortran_records(raw, endian=endian))
    out: list[tuple[float, np.ndarray]] = []
    while True:
        try:
            hdr_payload = next(rec_iter)
        except StopIteration:
            break
        t_val, nbod = struct.unpack(hdr_fmt, hdr_payload)
        m_payload = next(rec_iter)
        masses = np.frombuffer(m_payload, dtype=f"{endian}f4", count=int(nbod)).astype(np.float64)
        out.append((float(t_val), masses))
    return out


def read_swift_binary(
    bin_file: os.PathLike | str,
    *,
    cb_gmass: float,
    pl_gmass: np.ndarray | None = None,
    pl_radius: np.ndarray | None = None,
    pl_rhill: np.ndarray | None = None,
    mass_file: os.PathLike | str | None = None,
    cb_radius: float = 0.0,
    j2rp2: float = 0.0,
    j4rp4: float = 0.0,
) -> list[LegacyFrame]:
    """
    Read a Swift ``REAL*4`` Fortran binary output file (``io_write_frame_r.f``) and optional
    ``mass.<binfile>`` (``io_write_mass_r.f`` for SyMBA5).

    Swift writes orbital elements ``(a, e, inc, capom, omega, capm)`` in single precision with
    angles in radians, planet IDs as negative integers ``-2..-nbod``, and test particle IDs as
    positive integers ``1..ntp``. Planets keep their Swift index ``2..nbod`` as their id (the same
    numbering Swifter uses) and test particles become ``nbod+1..nbod+ntp``, so all IDs are unique
    and match those of the equivalent Swifter run.
    """
    path = Path(bin_file)
    raw = path.read_bytes()
    endian = _detect_fortran_endian(raw, (8,))
    hdr_fmt = f"{endian}f2h"
    line_fmt = f"{endian}h6f"

    mass_frames: list[tuple[float, np.ndarray]] = []
    if mass_file is not None and Path(mass_file).is_file():
        mass_frames = _read_swift_mass_file(Path(mass_file))

    init_pl_gm = np.asarray(pl_gmass, dtype=np.float64) if pl_gmass is not None else np.zeros(0, dtype=np.float64)
    init_pl_rad = np.asarray(pl_radius, dtype=np.float64) if pl_radius is not None else np.zeros(0, dtype=np.float64)
    init_pl_rhill = np.asarray(pl_rhill, dtype=np.float64) if pl_rhill is not None else np.zeros(0, dtype=np.float64)

    rec_iter = iter(_iter_fortran_records(raw, endian=endian))
    frames: list[LegacyFrame] = []
    tp_id_offset: int | None = None
    frame_idx = 0

    while True:
        try:
            hdr_payload = next(rec_iter)
        except StopIteration:
            break
        t_val, nbod, nleft = struct.unpack(hdr_fmt, hdr_payload)
        npl = max(0, int(nbod) - 1)
        ntp = max(0, int(nleft))
        if tp_id_offset is None:
            tp_id_offset = max(npl, len(init_pl_gm)) + 1

        if frame_idx < len(mass_frames) and len(mass_frames[frame_idx][1]) >= int(nbod):
            frame_cb_gm = float(mass_frames[frame_idx][1][0])
            frame_pl_gm = mass_frames[frame_idx][1][1 : 1 + npl].copy()
        else:
            frame_cb_gm = float(cb_gmass)
            frame_pl_gm = np.zeros(npl, dtype=np.float64)
            ncopy = min(npl, len(init_pl_gm))
            frame_pl_gm[:ncopy] = init_pl_gm[:ncopy]

        pl_id = np.zeros(npl, dtype=np.int32)
        pl_rad = np.zeros(npl, dtype=np.float64)
        pl_rhill_arr = np.zeros(npl, dtype=np.float64)
        pl_el = np.zeros((npl, 6), dtype=np.float64)

        for i in range(npl):
            rec = struct.unpack(line_fmt, next(rec_iter))
            raw_id = int(rec[0])
            # Swift writes planet index j (2..nbod) as -j; keep j as the body id
            mapped_id = -raw_id if raw_id < 0 else (i + 2)
            pl_id[i] = mapped_id
            if 0 <= mapped_id - 2 < len(init_pl_rad):
                pl_rad[i] = init_pl_rad[mapped_id - 2]
            if 0 <= mapped_id - 2 < len(init_pl_rhill):
                pl_rhill_arr[i] = init_pl_rhill[mapped_id - 2]
            pl_el[i] = rec[1:7]

        tp_id = np.zeros(ntp, dtype=np.int32)
        tp_el = np.zeros((ntp, 6), dtype=np.float64)
        for i in range(ntp):
            rec = struct.unpack(line_fmt, next(rec_iter))
            tp_id[i] = tp_id_offset + int(rec[0])
            tp_el[i] = rec[1:7]

        pl_rh, pl_vh = _el_rad_to_xv(frame_cb_gm + frame_pl_gm, pl_el)
        tp_rh, tp_vh = _el_rad_to_xv(np.full(ntp, frame_cb_gm, dtype=np.float64), tp_el)

        frames.append(
            LegacyFrame(
                time=float(t_val),
                cb_gmass=frame_cb_gm,
                cb_radius=float(cb_radius),
                j2rp2=float(j2rp2),
                j4rp4=float(j4rp4),
                pl_id=pl_id,
                pl_gmass=frame_pl_gm,
                pl_radius=pl_rad,
                pl_rhill=pl_rhill_arr,
                pl_rh=pl_rh,
                pl_vh=pl_vh,
                tp_id=tp_id,
                tp_rh=tp_rh,
                tp_vh=tp_vh,
                out_form="EL",
            )
        )
        frame_idx += 1

    return frames


def write_legacy_frames_to_arrow(
    out_dir: os.PathLike | str,
    frames: list[LegacyFrame],
    *,
    param: dict[str, Any],
    migrated_from: str,
    cb_name: str = "Central Body",
    out_type: str = "ARROW_DOUBLE",
    out_form: str = "XV",
) -> Path:
    """
    Write one or more :class:`LegacyFrame` objects into a Swiftest Arrow IPC dataset directory
    (``init_cond.swiftest`` or ``data.swiftest``).
    """
    _require_arrow_stack()
    if not frames:
        raise ValueError("Cannot write an empty list of frames to an Arrow dataset.")

    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)

    is_float32 = out_type.upper() == "ARROW_FLOAT"
    ftype = pa.float32() if is_float32 else pa.float64()
    np_ftype = np.float32 if is_float32 else np.float64

    mu2kg = float(param.get("MU2KG", constants.MSun))
    du2m = float(param.get("DU2M", constants.AU2M))
    tu2s = float(param.get("TU2S", constants.YR2S))
    gu = float(constants.GC) / (du2m**3 / (mu2kg * tu2s**2))
    lclose = bool(param.get("CHK_CLOSE", False))
    write_xv = out_form.upper() in {"XV", "XVEL"}
    write_el = out_form.upper() in {"EL", "XVEL"}

    n_frames = len(frames)
    cb_gm0 = float(frames[0].cb_gmass)
    cb_rad0 = float(frames[0].cb_radius)

    # Accumulate flat frame & state columns
    f_frame_id = np.arange(n_frames, dtype=np.int64)
    f_time = np.empty(n_frames, dtype=np_ftype)
    f_npl = np.empty(n_frames, dtype=np.int32)
    f_ntp = np.empty(n_frames, dtype=np.int32)
    f_pl_off = np.empty(n_frames, dtype=np.int64)
    f_tp_off = np.empty(n_frames, dtype=np.int64)
    f_cb_id = np.zeros(n_frames, dtype=np.int32)
    f_cb_gm = np.empty(n_frames, dtype=np_ftype)
    f_cb_m = np.empty(n_frames, dtype=np_ftype)
    f_cb_rad = np.empty(n_frames, dtype=np_ftype)
    f_cb_rb = np.zeros((n_frames, 3), dtype=np.float64)
    f_cb_vb = np.zeros((n_frames, 3), dtype=np.float64)
    f_cb_j2 = np.empty(n_frames, dtype=np_ftype)
    f_cb_j4 = np.empty(n_frames, dtype=np_ftype)
    f_cb_gm0 = np.full(n_frames, cb_gm0, dtype=np_ftype)
    f_cb_dgm = np.empty(n_frames, dtype=np_ftype)
    f_cb_r0 = np.full(n_frames, cb_rad0, dtype=np_ftype)
    f_cb_dr = np.empty(n_frames, dtype=np_ftype)

    pl_id_parts: list[np.ndarray] = []
    pl_gm_parts: list[np.ndarray] = []
    pl_rad_parts: list[np.ndarray] = []
    pl_rhill_parts: list[np.ndarray] = []
    pl_rh_parts: list[np.ndarray] = []
    pl_vh_parts: list[np.ndarray] = []
    pl_mu_parts: list[np.ndarray] = []

    tp_id_parts: list[np.ndarray] = []
    tp_rh_parts: list[np.ndarray] = []
    tp_vh_parts: list[np.ndarray] = []
    tp_mu_parts: list[np.ndarray] = []

    body_meta: dict[int, dict[str, Any]] = {
        0: {
            "name": cb_name,
            "particle_type": constants.CB_TYPE_NAME,
            "origin_time": float(frames[0].time),
            "origin_rh": np.zeros(3, dtype=np.float64),
            "origin_vh": np.zeros(3, dtype=np.float64),
            "last_seen": 0,
        }
    }

    pl_offset = 0
    tp_offset = 0
    for idx, fr in enumerate(frames):
        npl = len(fr.pl_id)
        ntp = len(fr.tp_id)
        f_time[idx] = fr.time
        f_npl[idx] = npl
        f_ntp[idx] = ntp
        f_pl_off[idx] = pl_offset
        f_tp_off[idx] = tp_offset
        f_cb_gm[idx] = fr.cb_gmass
        f_cb_m[idx] = fr.cb_gmass / gu
        f_cb_rad[idx] = fr.cb_radius
        f_cb_j2[idx] = fr.j2rp2
        f_cb_j4[idx] = fr.j4rp4
        f_cb_dgm[idx] = fr.cb_gmass - cb_gm0
        f_cb_dr[idx] = fr.cb_radius - cb_rad0

        # Compute exact barycentric central body position & velocity for self-consistency
        if npl > 0:
            m_tot = fr.cb_gmass + float(np.sum(fr.pl_gmass))
            if m_tot > 0.0:
                f_cb_rb[idx] = -np.sum(fr.pl_gmass[:, None] * fr.pl_rh, axis=0) / m_tot
                f_cb_vb[idx] = -np.sum(fr.pl_gmass[:, None] * fr.pl_vh, axis=0) / m_tot

        body_meta[0]["last_seen"] = idx

        if npl > 0:
            pl_id_parts.append(fr.pl_id.astype(np.int32))
            pl_gm_parts.append(fr.pl_gmass.astype(np.float64))
            pl_rad_parts.append(fr.pl_radius.astype(np.float64))
            pl_rhill_parts.append(fr.pl_rhill.astype(np.float64))
            pl_rh_parts.append(fr.pl_rh.astype(np.float64))
            pl_vh_parts.append(fr.pl_vh.astype(np.float64))
            pl_mu_parts.append(fr.cb_gmass + fr.pl_gmass.astype(np.float64))
            for k in range(npl):
                bid = int(fr.pl_id[k])
                if bid not in body_meta:
                    body_meta[bid] = {
                        "name": f"PL{bid:04d}",
                        "particle_type": constants.PL_TYPE_NAME,
                        "origin_time": float(fr.time),
                        "origin_rh": fr.pl_rh[k].copy(),
                        "origin_vh": fr.pl_vh[k].copy(),
                        "last_seen": idx,
                    }
                else:
                    body_meta[bid]["last_seen"] = idx

        if ntp > 0:
            tp_id_parts.append(fr.tp_id.astype(np.int32))
            tp_rh_parts.append(fr.tp_rh.astype(np.float64))
            tp_vh_parts.append(fr.tp_vh.astype(np.float64))
            tp_mu_parts.append(np.full(ntp, fr.cb_gmass, dtype=np.float64))
            for k in range(ntp):
                bid = int(fr.tp_id[k])
                if bid not in body_meta:
                    body_meta[bid] = {
                        "name": f"TP{bid:05d}",
                        "particle_type": constants.TP_TYPE_NAME,
                        "origin_time": float(fr.time),
                        "origin_rh": fr.tp_rh[k].copy(),
                        "origin_vh": fr.tp_vh[k].copy(),
                        "last_seen": idx,
                    }
                else:
                    body_meta[bid]["last_seen"] = idx

        pl_offset += npl
        tp_offset += ntp

    # Write frames.arrows
    frames_cols: dict[str, Any] = {
        "frame_id": pa.array(f_frame_id, type=pa.int64()),
        "time": pa.array(f_time, type=ftype),
        "npl": pa.array(f_npl, type=pa.int32()),
        "ntp": pa.array(f_ntp, type=pa.int32()),
        "pl_offset": pa.array(f_pl_off, type=pa.int64()),
        "tp_offset": pa.array(f_tp_off, type=pa.int64()),
        "cb_id": pa.array(f_cb_id, type=pa.int32()),
        "cb_Gmass": pa.array(f_cb_gm, type=ftype),
        "cb_mass": pa.array(f_cb_m, type=ftype),
        "cb_radius": pa.array(f_cb_rad, type=ftype),
        "cb_rb": _pa_fixed_list_array(f_cb_rb, ftype),
        "cb_vb": _pa_fixed_list_array(f_cb_vb, ftype),
        "cb_j2rp2": pa.array(f_cb_j2, type=ftype),
        "cb_j4rp4": pa.array(f_cb_j4, type=ftype),
        "cb_GM0": pa.array(f_cb_gm0, type=ftype),
        "cb_dGM": pa.array(f_cb_dgm, type=ftype),
        "cb_R0": pa.array(f_cb_r0, type=ftype),
        "cb_dR": pa.array(f_cb_dr, type=ftype),
    }
    frames_tbl = pa.table(frames_cols)
    with pa.OSFile(str(target / "frames.arrows"), "wb") as sink, pa_ipc.new_stream(sink, frames_tbl.schema) as writer:
        writer.write_table(frames_tbl)

    # Write pl_states.arrows
    if pl_offset > 0:
        pl_ids_all = np.concatenate(pl_id_parts)
        pl_gm_all = np.concatenate(pl_gm_parts)
        pl_rad_all = np.concatenate(pl_rad_parts)
        pl_rhill_all = np.concatenate(pl_rhill_parts)
        pl_rh_all = np.vstack(pl_rh_parts)
        pl_vh_all = np.vstack(pl_vh_parts)
        pl_mu_all = np.concatenate(pl_mu_parts)
    else:
        pl_ids_all = np.zeros(0, dtype=np.int32)
        pl_gm_all = np.zeros(0, dtype=np.float64)
        pl_rad_all = np.zeros(0, dtype=np.float64)
        pl_rhill_all = np.zeros(0, dtype=np.float64)
        pl_rh_all = np.zeros((0, 3), dtype=np.float64)
        pl_vh_all = np.zeros((0, 3), dtype=np.float64)
        pl_mu_all = np.zeros(0, dtype=np.float64)

    pl_cols: dict[str, Any] = {
        "id": pa.array(pl_ids_all, type=pa.int32()),
        "status": pa.array(np.zeros(pl_offset, dtype=np.int32), type=pa.int32()),
        "Gmass": pa.array(pl_gm_all.astype(np_ftype), type=ftype),
        "mass": pa.array((pl_gm_all / gu).astype(np_ftype), type=ftype),
        "rhill": pa.array(pl_rhill_all.astype(np_ftype), type=ftype),
    }
    if lclose or np.any(pl_rad_all > 0.0):
        pl_cols["radius"] = pa.array(pl_rad_all.astype(np_ftype), type=ftype)
    if write_xv:
        pl_cols["rh"] = _pa_fixed_list_array(pl_rh_all, ftype)
        pl_cols["vh"] = _pa_fixed_list_array(pl_vh_all, ftype)
    if write_el:
        if pl_offset > 0:
            a, e, inc, capom, omega, capm, varpi, lam, f_an, cape, capf = core.xv2el(pl_mu_all, pl_rh_all, pl_vh_all)
            cape = np.where(e < 1.0, cape, np.nan)
            capf = np.where(e > 1.0, capf, np.nan)
            el_vals = (a, e, inc, capom, omega, capm, varpi, lam, f_an, cape, capf)
        else:
            el_vals = tuple(np.zeros(0, dtype=np.float64) for _ in _EL_COLS)
        for col_name, arr in zip(_EL_COLS, el_vals, strict=True):
            pl_cols[col_name] = pa.array(arr.astype(np_ftype), type=ftype)

    pl_tbl = pa.table(pl_cols)
    with pa.OSFile(str(target / "pl_states.arrows"), "wb") as sink, pa_ipc.new_stream(sink, pl_tbl.schema) as writer:
        writer.write_table(pl_tbl)

    # Write tp_states.arrows
    if tp_offset > 0:
        tp_ids_all = np.concatenate(tp_id_parts)
        tp_rh_all = np.vstack(tp_rh_parts)
        tp_vh_all = np.vstack(tp_vh_parts)
        tp_mu_all = np.concatenate(tp_mu_parts)
    else:
        tp_ids_all = np.zeros(0, dtype=np.int32)
        tp_rh_all = np.zeros((0, 3), dtype=np.float64)
        tp_vh_all = np.zeros((0, 3), dtype=np.float64)
        tp_mu_all = np.zeros(0, dtype=np.float64)

    tp_cols: dict[str, Any] = {
        "id": pa.array(tp_ids_all, type=pa.int32()),
        "status": pa.array(np.zeros(tp_offset, dtype=np.int32), type=pa.int32()),
    }
    if write_xv:
        tp_cols["rh"] = _pa_fixed_list_array(tp_rh_all, ftype)
        tp_cols["vh"] = _pa_fixed_list_array(tp_vh_all, ftype)
    if write_el:
        if tp_offset > 0:
            a, e, inc, capom, omega, capm, varpi, lam, f_an, cape, capf = core.xv2el(tp_mu_all, tp_rh_all, tp_vh_all)
            cape = np.where(e < 1.0, cape, np.nan)
            capf = np.where(e > 1.0, capf, np.nan)
            el_vals = (a, e, inc, capom, omega, capm, varpi, lam, f_an, cape, capf)
        else:
            el_vals = tuple(np.zeros(0, dtype=np.float64) for _ in _EL_COLS)
        for col_name, arr in zip(_EL_COLS, el_vals, strict=True):
            tp_cols[col_name] = pa.array(arr.astype(np_ftype), type=ftype)

    tp_tbl = pa.table(tp_cols)
    with pa.OSFile(str(target / "tp_states.arrows"), "wb") as sink, pa_ipc.new_stream(sink, tp_tbl.schema) as writer:
        writer.write_table(tp_tbl)

    # Write bodies.arrows
    sorted_ids = sorted(body_meta.keys())
    nb = len(sorted_ids)
    fmax = float(np.finfo(np_ftype).max)
    b_ids = np.asarray(sorted_ids, dtype=np.int32)
    b_names = [body_meta[i]["name"] for i in sorted_ids]
    b_ptypes = [body_meta[i]["particle_type"] for i in sorted_ids]
    b_status = ["ACTIVE" if body_meta[i]["last_seen"] == n_frames - 1 else "INACTIVE" for i in sorted_ids]
    b_orig_t = np.asarray([body_meta[i]["origin_time"] for i in sorted_ids], dtype=np_ftype)
    b_orig_rh = np.vstack([body_meta[i]["origin_rh"] for i in sorted_ids]) if nb > 0 else np.zeros((0, 3))
    b_orig_vh = np.vstack([body_meta[i]["origin_vh"] for i in sorted_ids]) if nb > 0 else np.zeros((0, 3))
    b_disc_t = np.asarray(
        [fmax if body_meta[i]["last_seen"] == n_frames - 1 else frames[body_meta[i]["last_seen"]].time for i in sorted_ids],
        dtype=np_ftype,
    )

    b_tbl = pa.table(
        {
            "id": pa.array(b_ids, type=pa.int32()),
            "name": pa.array(b_names, type=pa.string()),
            "particle_type": pa.array(b_ptypes, type=pa.string()),
            "status": pa.array(b_status, type=pa.string()),
            "parent_id": pa.array(np.full(nb, -1, dtype=np.int32), type=pa.int32()),
            "origin_collision_id": pa.array(np.zeros(nb, dtype=np.int32), type=pa.int32()),
            "origin_type": pa.array(["Initial conditions"] * nb, type=pa.string()),
            "origin_time": pa.array(b_orig_t, type=ftype),
            "origin_rh": _pa_fixed_list_array(b_orig_rh, ftype),
            "origin_vh": _pa_fixed_list_array(b_orig_vh, ftype),
            "discard_collision_id": pa.array(np.zeros(nb, dtype=np.int32), type=pa.int32()),
            "discard_body_id": pa.array(np.full(nb, -1, dtype=np.int32), type=pa.int32()),
            "discard_time": pa.array(b_disc_t, type=ftype),
            "discard_rh": _pa_fixed_list_array(np.zeros((nb, 3), dtype=np.float64), ftype),
            "discard_vh": _pa_fixed_list_array(np.zeros((nb, 3), dtype=np.float64), ftype),
        }
    )
    with pa.OSFile(str(target / "bodies.arrows"), "wb") as sink, pa_ipc.new_stream(sink, b_tbl.schema) as writer:
        writer.write_table(b_tbl)

    # Write metadata.json
    meta = {
        "format_version": 3,
        "format": "swiftest-arrow-ipc",
        "migrated_from": migrated_from,
        "integrator": str(param.get("INTEGRATOR", "")),
        "out_type": out_type,
        "out_form": out_form,
        "MU2KG": mu2kg,
        "DU2M": du2m,
        "TU2S": tu2s,
        "GU": gu,
        "t0": float(frames[0].time),
        "dt": float(param.get("DT", 0.0)),
        "lclose": lclose,
        "lenergy": False,
        "lgr": bool(param.get("GR", False)),
        "lrotation": bool(param.get("ROTATION", False)),
        "ltides": False,
        "lyarkovsky": False,
        "lyarkovsky_schach": False,
        "lc_lm_exists": False,
    }
    with (target / "metadata.json").open("w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2)

    return target


def build_swiftest_param_from_legacy(
    codename: Literal["Swift", "Swifter"],
    legacy_param: dict[str, Any],
    *,
    cb_gmass: float,
    integrator: str | None = None,
    gmtiny: float | None = None,
    units: str | None = None,
    MU2KG: float | None = None,
    DU2M: float | None = None,
    TU2S: float | None = None,
    rhill_present: bool = False,
) -> tuple[dict[str, Any], str, str]:
    """
    Map a Swift or Swifter parameter dictionary into a modern Swiftest Arrow IPC parameter dictionary.

    Returns ``(swiftest_param, resolved_integrator, unit_label)``.
    """
    mu2kg, du2m, tu2s, unit_label = resolve_unit_scales(cb_gmass, units=units, MU2KG=MU2KG, DU2M=DU2M, TU2S=TU2S)

    if codename == "Swift":
        dt = float(legacy_param["DT"])
        dtout = float(legacy_param.get("DTOUT", dt))
        dtdump = float(legacy_param.get("DTDUMP", dtout))
        istep_out = max(1, round(dtout / dt)) if dt > 0 else 1
        dump_cadence = max(0, round(dtdump / dtout)) if dtout > 0 else 0
        lclose = legacy_param.get("LCLOSE", "F") == "T"
        rmin = float(legacy_param.get("RMIN", -1.0))
        rmax = float(legacy_param.get("RMAX", -1.0))
        rmaxu = float(legacy_param.get("RMAXU", -1.0))
        qmin = float(legacy_param.get("QMIN", -1.0))
        lenergy = legacy_param.get("L4", "F") == "T"
        lgr = False
        qmin_coord = "HELIO"
        # Swift applies qmin to every orbit; Swiftest only inside a positive semimajor axis window, so use one that
        # holds every bound orbit (hyperbolic orbits cannot be included).
        qmin_range = "1.0e-30 1.0e30" if qmin > 0 else f"-1.0 {rmax if rmax > 0 else 10000.0}"
        extra_force = False
        big_discard = False
        eff_gmtiny = gmtiny if gmtiny is not None else legacy_param.get("GMTINY", 0.0)
        inferred_integrator = integrator or ("symba" if (rhill_present or (eff_gmtiny and eff_gmtiny > 0)) else "rmvs")
    else:
        dt = float(legacy_param["DT"])
        istep_out = max(1, int(legacy_param.get("ISTEP_OUT", 1)))
        istep_dump = int(legacy_param.get("ISTEP_DUMP", -1))
        dump_cadence = max(0, round(istep_dump / istep_out)) if (istep_dump > 0 and istep_out > 0) else 0
        lclose = bool(legacy_param.get("CHK_CLOSE", False))
        rmin = float(legacy_param.get("CHK_RMIN", -1.0))
        rmax = float(legacy_param.get("CHK_RMAX", -1.0))
        rmaxu = float(legacy_param.get("CHK_EJECT", -1.0))
        qmin = float(legacy_param.get("CHK_QMIN", -1.0))
        qmin_coord = str(legacy_param.get("CHK_QMIN_COORD", "HELIO")).upper()
        qmin_range = str(legacy_param.get("CHK_QMIN_RANGE", "")).strip()
        if not qmin_range:
            qmin_range = f"{rmin} {rmaxu}" if qmin > 0 else f"-1.0 {rmax if rmax > 0 else 10000.0}"
        lenergy = bool(legacy_param.get("ENERGY", False))
        lgr = "C" in legacy_param and float(legacy_param["C"]) > 0.0
        extra_force = bool(legacy_param.get("EXTRA_FORCE", False))
        big_discard = bool(legacy_param.get("BIG_DISCARD", False))
        rhill_present = bool(legacy_param.get("RHILL_PRESENT", rhill_present))
        eff_gmtiny = gmtiny if gmtiny is not None else legacy_param.get("GMTINY", 0.0)
        inferred_integrator = integrator or ("symba" if (rhill_present or (eff_gmtiny and eff_gmtiny > 0)) else "rmvs")

    inferred_integrator = inferred_integrator.lower()
    if inferred_integrator in {"symba", "symba5"} and codename == "Swifter" and not eff_gmtiny:
        warnings.warn(
            "Swifter's SyMBA driver reads MTINY from standard input, so it is not recorded in param.in. "
            "Pass gmtiny= the value used for the Swifter run; GMTINY=0 (every body fully interacting) is assumed.",
            stacklevel=3,
        )
    if inferred_integrator == "mvs":
        inferred_integrator = "whm"
    elif inferred_integrator in {"rmvs3", "rmvs4"}:
        inferred_integrator = "rmvs"
    elif inferred_integrator == "symba5":
        inferred_integrator = "symba"

    # Match legacy physics faithfully: no GR (unless Swifter C > 0), perfect mergers, no spin tracking unless SyMBA requires it.
    swiftest_param: dict[str, Any] = {
        "! VERSION": f"Swiftest parameter file converted from {codename}",
        "T0": float(legacy_param.get("T0", 0.0)),
        "TSTART": float(legacy_param.get("T0", 0.0)),
        "TSTOP": float(legacy_param.get("TSTOP", 0.0)),
        "DT": dt,
        "ISTEP_OUT": istep_out,
        "DUMP_CADENCE": dump_cadence,
        "IN_TYPE": "ARROW",
        "NC_IN": "init_cond.swiftest",
        "IN_FORM": "XV",
        "OUT_TYPE": "ARROW",
        "BIN_OUT": "data.swiftest",
        "OUT_FORM": "XV",
        "OUT_STAT": "REPLACE",
        "MU2KG": mu2kg,
        "DU2M": du2m,
        "TU2S": tu2s,
        "CHK_CLOSE": lclose,
        "CHK_RMIN": rmin,
        "CHK_RMAX": rmax,
        "CHK_EJECT": rmaxu,
        "CHK_QMIN": qmin,
        "CHK_QMIN_COORD": qmin_coord,
        "CHK_QMIN_RANGE": qmin_range,
        "EXTRA_FORCE": extra_force,
        "BIG_DISCARD": big_discard,
        "RHILL_PRESENT": rhill_present,
        "ENERGY": lenergy or (inferred_integrator == "symba"),
        "GR": lgr,
        "ROTATION": inferred_integrator == "symba",
        "COLLISION_MODEL": "MERGE",
        "GMTINY": float(eff_gmtiny) if eff_gmtiny is not None else 0.0,
        "INTERACTION_LOOPS": "TRIANGULAR",
        "ENCOUNTER_CHECK": "SORTSWEEP",
        "ENCOUNTER_SAVE": "NONE",
        "RESTART": False,
        "TIDES": False,
        "YARKOVSKY": False,
        "YARKOVSKY_SCHACH": False,
    }
    return swiftest_param, inferred_integrator, unit_label


def load_legacy_initial_conditions(
    simdir: os.PathLike | str,
    *,
    codename: Literal["Swift", "Swifter"],
    legacy_param: dict[str, Any],
    cb_radius: float | None = None,
    rhill_present: bool | None = None,
) -> tuple[LegacyFrame, bool]:
    """
    Load initial conditions (``cb``, ``pl``, ``tp``) from a Swift or Swifter directory into a
    single ``LegacyFrame`` at ``t0``.
    """
    sdir = Path(simdir)
    if codename == "Swift":
        pl_path = sdir / legacy_param.get("PL_IN", "pl.in")
        has_j2j4 = legacy_param.get("L1", "F") == "T"
        lclose = legacy_param.get("LCLOSE", "F") == "T"
        cb, pl, detected_rhill = read_swift_pl(pl_path, has_j2j4=has_j2j4, lclose=lclose, rhill_present=rhill_present)
        tp_name = legacy_param.get("TP_IN", "tp.in")
        tp_path = sdir / tp_name if tp_name else None
        if tp_path is not None and tp_path.is_file():
            tp = read_swift_tp(tp_path, id_offset=len(pl["id"]) + 1)
        else:
            tp = {"id": np.zeros(0, dtype=np.int32), "rh": np.zeros((0, 3)), "vh": np.zeros((0, 3))}
        rmin_val = float(legacy_param.get("RMIN", -1.0))
        eff_cb_rad = float(cb_radius) if cb_radius is not None else (rmin_val if rmin_val > 0.0 else 0.0)
        frame = LegacyFrame(
            time=float(legacy_param.get("T0", 0.0)),
            cb_gmass=float(cb["Gmass"]),
            cb_radius=eff_cb_rad,
            j2rp2=float(cb["j2rp2"]),
            j4rp4=float(cb["j4rp4"]),
            pl_id=pl["id"],
            pl_gmass=pl["Gmass"],
            pl_radius=pl["radius"],
            pl_rhill=pl["rhill"],
            pl_rh=pl["rh"],
            pl_vh=pl["vh"],
            tp_id=tp["id"],
            tp_rh=tp["rh"],
            tp_vh=tp["vh"],
            out_form="XV",
        )
        return frame, detected_rhill

    # Swifter
    in_type = str(legacy_param.get("IN_TYPE", "ASCII")).upper()
    lclose = bool(legacy_param.get("CHK_CLOSE", False))
    eff_rhill = bool(legacy_param.get("RHILL_PRESENT", False)) if rhill_present is None else bool(rhill_present)
    pl_path = sdir / legacy_param["PL_IN"]
    cb, pl = read_swifter_pl(pl_path, in_type=in_type, lclose=lclose, rhill_present=eff_rhill)
    tp_name = legacy_param.get("TP_IN", "")
    tp_path = sdir / tp_name if tp_name else None
    if tp_path is not None and tp_path.is_file():
        tp = read_swifter_tp(tp_path, in_type=in_type)
    else:
        tp = {"id": np.zeros(0, dtype=np.int32), "rh": np.zeros((0, 3)), "vh": np.zeros((0, 3))}
    rmin_val = float(legacy_param.get("CHK_RMIN", -1.0))
    eff_cb_rad = float(cb_radius) if cb_radius is not None else (rmin_val if rmin_val > 0.0 else 0.0)
    frame = LegacyFrame(
        time=float(legacy_param.get("T0", 0.0)),
        cb_gmass=float(cb["Gmass"]),
        cb_radius=eff_cb_rad,
        j2rp2=float(legacy_param.get("J2", 0.0)),
        j4rp4=float(legacy_param.get("J4", 0.0)),
        pl_id=pl["id"],
        pl_gmass=pl["Gmass"],
        pl_radius=pl["radius"],
        pl_rhill=pl["rhill"],
        pl_rh=pl["rh"],
        pl_vh=pl["vh"],
        tp_id=tp["id"],
        tp_rh=tp["rh"],
        tp_vh=tp["vh"],
        out_form="XV",
    )
    return frame, eff_rhill


def load_legacy_output_frames(
    simdir: os.PathLike | str,
    *,
    codename: Literal["Swift", "Swifter"],
    legacy_param: dict[str, Any],
    init_frame: LegacyFrame,
) -> list[LegacyFrame]:
    """
    Read legacy Swift or Swifter binary output frames from ``simdir``.
    """
    sdir = Path(simdir)
    if codename == "Swift":
        bin_name = str(legacy_param.get("BINARY_OUTPUTFILE", "bin.dat")).strip()
        bin_path = sdir / bin_name
        if not bin_path.is_file():
            return []
        mass_path = bin_path.parent / f"mass.{bin_path.name}"
        return read_swift_binary(
            bin_path,
            cb_gmass=init_frame.cb_gmass,
            pl_gmass=init_frame.pl_gmass,
            pl_radius=init_frame.pl_radius,
            pl_rhill=init_frame.pl_rhill,
            mass_file=mass_path if mass_path.is_file() else None,
            cb_radius=init_frame.cb_radius,
            j2rp2=init_frame.j2rp2,
            j4rp4=init_frame.j4rp4,
        )

    bin_name = str(legacy_param.get("BIN_OUT", "bin.dat")).strip()
    bin_path = sdir / bin_name
    if not bin_path.is_file():
        return []
    rhill_map = {int(pid): float(rh) for pid, rh in zip(init_frame.pl_id, init_frame.pl_rhill, strict=True)}
    return read_swifter_binary(
        bin_path,
        out_type=str(legacy_param.get("OUT_TYPE", "REAL8")),
        out_form=str(legacy_param.get("OUT_FORM", "XV")),
        cb_gmass=init_frame.cb_gmass,
        cb_radius=init_frame.cb_radius,
        j2rp2=init_frame.j2rp2,
        j4rp4=init_frame.j4rp4,
        pl_rhill_map=rhill_map,
    )


def convert_legacy_simulation(
    source_dir: os.PathLike | str,
    output_dir: os.PathLike | str | None = None,
    *,
    codename: Literal["Swift", "Swifter"] | None = None,
    integrator: str | None = None,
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
) -> LegacyConversionResult:
    """
    Convert a legacy Swift or Swifter simulation directory into a modern Swiftest Arrow IPC
    simulation directory (inputs and optionally binary outputs).

    Parameters
    ----------
    source_dir : path-like
        Directory containing legacy Swift or Swifter input (and optionally output) files.
    output_dir : path-like, optional
        Destination directory for the converted Swiftest files. Defaults to ``source_dir``
        (writing ``init_cond.swiftest``, ``data.swiftest`` and ``param.yaml`` beside the legacy files; an
        ``out_param_file`` with the name of the legacy parameter file becomes ``param.swiftest.in``, so that the
        legacy file is preserved).
    codename : {"Swift", "Swifter"}, optional
        Explicit legacy code format. Auto-detected if omitted.
    integrator : str, optional
        Target Swiftest integrator (``"whm"``, ``"rmvs"``, ``"helio"``, ``"symba"``).
        Inferred from legacy flags when omitted.
    param_file : path-like, default "param.in"
        Legacy parameter filename inside ``source_dir``.
    start_file : path-like, optional
        Optional Swift start file (``start.in`` / ``swift.in``).
    gmtiny : float, optional
        Value of ``GMTINY`` for SyMBA runs.
    units : str, optional
        Unit preset (``"MSun-AU-yr"``, ``"MSun-AU-day"``, ``"SI"``, ``"CGS"``). Without it (or all three factors)
        the run is imported scale-free (G = 1, numbers unchanged), with a warning that suggests units when the central
        body's ``G * M`` looks like the Sun's.
    MU2KG, DU2M, TU2S : float, optional
        Explicit unit scale overrides.
    cb_name : str, default "Central Body"
        Name to assign to the central body.
    cb_radius : float, optional
        Central body physical radius. Defaults to ``CHK_RMIN`` / ``RMIN`` if positive, else ``0.0``.
    convert_output : bool, default True
        If True and a legacy binary output file exists in ``source_dir``, migrate its frames
        into ``data.swiftest`` (Arrow IPC).
    out_param_file : str, default "param.yaml"
        Output parameter filename written into ``output_dir``: a YAML parameter file if it ends in ``.yaml`` or
        ``.yml``, else a classic one.
    verbose : bool, default True
        Print conversion progress messages.

    Returns
    -------
    LegacyConversionResult
        Paths and summary metadata for the converted Swiftest simulation.
    """
    from . import io

    src = Path(source_dir)
    info = detect_legacy_code(src, param_file=param_file, start_file=start_file)
    eff_code = codename or info.codename
    if eff_code not in {"Swift", "Swifter"}:
        raise ValueError(
            f"Directory '{src}' does not appear to contain a legacy Swift or Swifter simulation (detected '{eff_code}')."
        )

    eff_param_path = info.param_file if info.param_file is not None else (src / param_file)
    if not eff_param_path.is_file():
        raise FileNotFoundError(f"Legacy parameter file '{eff_param_path}' not found.")

    if eff_code == "Swift":
        legacy_param = read_swift_param(eff_param_path, startfile=info.start_file, simdir=src, verbose=verbose)
    else:
        legacy_param = read_swifter_param(eff_param_path, verbose=verbose)

    init_frame, detected_rhill = load_legacy_initial_conditions(
        src,
        codename=eff_code,
        legacy_param=legacy_param,
        cb_radius=cb_radius,
    )

    swiftest_param, eff_integrator, unit_label = build_swiftest_param_from_legacy(
        eff_code,
        legacy_param,
        cb_gmass=init_frame.cb_gmass,
        integrator=integrator,
        gmtiny=gmtiny,
        units=units,
        MU2KG=MU2KG,
        DU2M=DU2M,
        TU2S=TU2S,
        rhill_present=detected_rhill,
    )

    dst = Path(output_dir) if output_dir is not None else src
    dst.mkdir(parents=True, exist_ok=True)
    if dst.resolve() == src.resolve() and out_param_file == eff_param_path.name:
        out_param_file = "param.swiftest.in"

    init_cond_dir = write_legacy_frames_to_arrow(
        dst / swiftest_param["NC_IN"],
        [init_frame],
        param={**swiftest_param, "INTEGRATOR": eff_integrator},
        migrated_from=eff_code.lower(),
        cb_name=cb_name,
        out_type="ARROW_DOUBLE",
        out_form="XV",
    )

    data_dir: Path | None = None
    n_frames = 0
    if convert_output:
        out_frames = load_legacy_output_frames(
            src,
            codename=eff_code,
            legacy_param=legacy_param,
            init_frame=init_frame,
        )
        if out_frames:
            data_dir = write_legacy_frames_to_arrow(
                dst / swiftest_param["BIN_OUT"],
                out_frames,
                param={**swiftest_param, "INTEGRATOR": eff_integrator},
                migrated_from=eff_code.lower(),
                cb_name=cb_name,
                out_type="ARROW_DOUBLE",
                out_form="XV",
            )
            n_frames = len(out_frames)

    out_param_path = dst / out_param_file
    if out_param_path.suffix.lower() in (".yaml", ".yml"):
        io.write_yaml_param(swiftest_param, out_param_path)
    else:
        io.write_labeled_param(swiftest_param, out_param_path)

    _log.info(
        f"Converted {eff_code} simulation '{src}' -> Swiftest ({eff_integrator}, {unit_label}) at '{dst}': "
        f"{len(init_frame.pl_id)} massive bodies, {len(init_frame.tp_id)} test particles"
        + (f", {n_frames} output frames migrated." if n_frames > 0 else "."),
        verbose,
    )

    return LegacyConversionResult(
        source_dir=src,
        output_dir=dst,
        codename=eff_code,
        integrator=eff_integrator,
        param_file=out_param_path,
        init_cond_dir=init_cond_dir,
        data_dir=data_dir,
        n_pl=len(init_frame.pl_id),
        n_tp=len(init_frame.tp_id),
        n_frames=n_frames,
        unit_system=unit_label,
        param=swiftest_param,
    )
