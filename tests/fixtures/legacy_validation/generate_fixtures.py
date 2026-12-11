#!/usr/bin/env python3
r"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Regenerate the canonical Swift / Swifter validation fixtures used by ``tests/test_legacy_validation.py``.

The canonical inputs of every scenario are the committed Swifter body files ``<scenario>/swifter/pl.in`` and
``<scenario>/swifter/tp.in`` together with the run parameters in ``scenarios.json``. This script

1. builds Swift out-of-tree from a pristine source checkout (optionally with diagnostic patches applied),
2. writes the Swifter ``param.in`` and the equivalent Swift ``param.in`` / ``pl.in`` / ``tp.in`` / ``start.in``,
3. runs the legacy drivers and copies their outputs (``bin.dat``, ``mass.bin.dat``, ``dump_*.dat``, discard files)
   into the scenario directories.

Swifter is not built by this script; build it in its own tree first, e.g. on macOS with Homebrew gfortran::

    cd ~/git/swifter
    make all AR=/usr/bin/ar RANLIB=/usr/bin/ranlib \\
        CFLAGS="-O3 -w -std=gnu89 -Wno-implicit-function-declaration -Wno-incompatible-function-pointer-types"

Usage::

    python generate_fixtures.py --swift-src ~/git/swift --swifter-src ~/git/swifter
    python generate_fixtures.py --swift-src ~/git/swift --swifter-src ~/git/swifter --scenario symba_merger
    python generate_fixtures.py --swift-src ~/git/swift --build-only --swift-patch ntenc3 --build-dir /tmp/swift_ntenc3

``--swift-patch`` builds Swift with one or more of the diagnostic patches in :data:`SWIFT_PATCHES`. Patched builds
are only meant for investigating the documented Swift differences; never commit fixtures generated from them.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

FIXTURE_ROOT = Path(__file__).resolve().parent
MANIFEST = FIXTURE_ROOT / "scenarios.json"

# Library directories compiled by Swift's ``@makeall`` (in order).
SWIFT_LIB_DIRS = (
    "anal",
    "bs",
    "coord",
    "discard",
    "io",
    "lyap",
    "lyap2",
    "mvs/drift",
    "mvs/getacch",
    "mvs/kickvh",
    "mvs/step",
    "orbel",
    "rmvs",
    "rmvs2",
    "rmvs3",
    "rmvs4",
    "tu4",
    "obl",
    "util",
    "helio",
    "symba5",
    "skeel",
)
SWIFT_DRIVERS = ("swift_mvs", "swift_helio", "swift_rmvs3", "swift_symba5")
SWIFT_FFLAGS = ("-O3", "-frecursive")
SWIFT_CPPFLAGS = ("-traditional", "-D_OPEN_POSITION", "-U_RECUR_SUB", "-U_FXDR_AVAIL")

# Diagnostic source patches: name -> list of (relative file, old text, new text).
# Each one removes a single documented Swift difference relative to Swifter / Swiftest.
SWIFT_PATCHES: dict[str, list[tuple[str, str, str]]] = {
    # Swift's symba5.inc pairs NTENC=4 with RSHELL=0.48075 = 3**(-2/3), the shell ratio for NTENC=3.
    "ntenc3": [("symba5/symba5.inc", "parameter (NTENC=4)", "parameter (NTENC=3)")],
    # Swift keeps a merged body at the position of the more massive parent rather than at the center of mass.
    "merge_com": [
        (
            "discard/discard_mass_merge5_mtiny.f",
            "      vxh(ip1) = (mass(ip1)*vx1 + mass(ip2)*vx2)/mtot\n",
            "      xh(ip1) = (mass(ip1)*x1 + mass(ip2)*x2)/mtot\n"
            "      yh(ip1) = (mass(ip1)*y1 + mass(ip2)*y2)/mtot\n"
            "      zh(ip1) = (mass(ip1)*z1 + mass(ip2)*z2)/mtot\n"
            "      vxh(ip1) = (mass(ip1)*vx1 + mass(ip2)*vx2)/mtot\n",
        )
    ],
}


def _fmt(x: float) -> str:
    return f"{x:.16e}"


def _run(cmd: list[str], cwd: Path, stdin: str | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, cwd=cwd, input=stdin, text=True, capture_output=True)
    # Swift and Swifter both exit with status 0 when they stop on an error ("Terminating SWIFT(ER) ... due to ERROR")
    if proc.returncode != 0 or "due to ERROR" in proc.stdout:
        raise RuntimeError(f"Command {' '.join(cmd)} failed in {cwd}:\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}")
    return proc


# ---------------------------------------------------------------------------------------------------------------------
# Swift build
# ---------------------------------------------------------------------------------------------------------------------
def build_swift(
    swift_src: Path,
    build_dir: Path,
    *,
    patches: tuple[str, ...] = (),
    extra_patches: tuple[tuple[str, str, str], ...] = (),
    fortran: str = "gfortran",
    cpp: str = "/usr/bin/cpp",
) -> Path:
    """
    Copy ``swift_src`` into ``build_dir``, apply the named ``patches`` (keys of :data:`SWIFT_PATCHES`) and any
    ``extra_patches`` given as ``(relative file, old text, new text)``, then build ``libswift.a`` and the drivers in
    :data:`SWIFT_DRIVERS`. Returns the directory containing the driver executables.
    """
    if not Path(cpp).is_file():  # e.g. a Linux system without the system compiler: use the one on PATH
        cpp = shutil.which("cpp") or cpp
    src_copy = build_dir / "swift"
    if src_copy.exists():
        shutil.rmtree(src_copy)
    # symlinks=True: Swift's main/swift.inc and tools/swift.inc are symlinks to ../swift.inc. Copied as regular files
    # they would keep the unpatched values, so a patched NTPMAX would size the drivers' arrays differently from the
    # library's (and the drivers then overrun them).
    shutil.copytree(
        swift_src,
        src_copy,
        symlinks=True,
        ignore=shutil.ignore_patterns(".git", "example", "*.o", "*.a", "*.mod", "*_CPP.f", "*.i", "*__genmod.f90"),
    )

    edits = [(name, *edit) for name in patches for edit in SWIFT_PATCHES[name]]
    edits += [("extra", *edit) for edit in extra_patches]
    for name, rel, old, new in edits:
        target = src_copy / rel
        text = target.read_text()
        if text.count(old) != 1:
            raise RuntimeError(f"Patch '{name}' does not apply cleanly to {rel}.")
        target.write_text(text.replace(old, new))

    lib = src_copy / "libswift.a"
    for rel in SWIFT_LIB_DIRS:
        d = src_copy / rel
        for f in sorted(d.glob("*.F")):
            _run([cpp, *SWIFT_CPPFLAGS, f.name, f"{f.stem}_CPP.f"], cwd=d)
        # Like Swift's @make, compile file-by-file and skip sources that do not compile (e.g. io_mvits_init.f and
        # io_symba6_init_zones.f include headers from directories that @makeall never builds).
        for src in sorted(d.glob("*.f")):
            proc = subprocess.run([fortran, *SWIFT_FFLAGS, "-c", src.name], cwd=d, capture_output=True, text=True)
            if proc.returncode != 0:
                print(f"  skipped {rel}/{src.name} (does not compile)")
        objs = sorted(p.name for p in d.glob("*.o"))
        if not objs:
            continue
        _run(["/usr/bin/ar", "rs", str(lib), *objs], cwd=d)

    main = src_copy / "main"
    for drv in SWIFT_DRIVERS:
        _run([fortran, *SWIFT_FFLAGS, "-o", drv, f"{drv}.f", f"-L{src_copy}", "-lswift"], cwd=main)
    return main


# ---------------------------------------------------------------------------------------------------------------------
# Canonical Swifter body files
# ---------------------------------------------------------------------------------------------------------------------
def _data_lines(path: Path) -> list[list[str]]:
    lines = []
    for raw in path.read_text().splitlines():
        s = raw.split("!", 1)[0].strip()
        if s:
            lines.append(s.split())
    return lines


def read_canonical_bodies(scen_dir: Path, rhill_present: bool, chk_close: bool) -> tuple[float, list[dict], list[dict]]:
    """Read the canonical Swifter ``pl.in`` and ``tp.in`` (kept as raw strings to preserve every digit)."""
    pl_lines = _data_lines(scen_dir / "swifter" / "pl.in")
    nbod = int(pl_lines[0][0])
    gm_cb = pl_lines[1][1]
    pos = 4
    pls = []
    for _ in range(nbod - 1):
        hdr = pl_lines[pos]
        pos += 1
        body = {"id": hdr[0], "Gmass": hdr[1], "rhill": hdr[2] if rhill_present else None, "radius": None}
        if chk_close:
            body["radius"] = pl_lines[pos][0]
            pos += 1
        body["rh"] = pl_lines[pos][:3]
        body["vh"] = pl_lines[pos + 1][:3]
        pos += 2
        pls.append(body)

    tp_lines = _data_lines(scen_dir / "swifter" / "tp.in")
    ntp = int(tp_lines[0][0])
    tps = []
    for i in range(ntp):
        base = 1 + 3 * i
        tps.append({"id": tp_lines[base][0], "rh": tp_lines[base + 1][:3], "vh": tp_lines[base + 2][:3]})
    return gm_cb, pls, tps


# ---------------------------------------------------------------------------------------------------------------------
# Input writers
# ---------------------------------------------------------------------------------------------------------------------
def write_swifter_param(path: Path, sc: dict, nbod: int, ntp: int) -> None:
    def yn(b: bool) -> str:
        return "yes" if b else "no"

    rows = [
        ("NPLMAX", str(nbod + 9)),
        ("NTPMAX", str(ntp + 10)),
        ("T0", _fmt(sc["t0"])),
        ("TSTOP", _fmt(sc["tstop"])),
        ("DT", _fmt(sc["dt"])),
        ("PL_IN", "pl.in"),
        ("TP_IN", "tp.in"),
        ("IN_TYPE", "ASCII"),
        ("ISTEP_OUT", str(sc["istep_out"])),
        ("ISTEP_DUMP", str(100 * sc["istep_out"])),
        ("BIN_OUT", "bin.dat"),
        ("OUT_TYPE", "REAL8"),
        ("OUT_FORM", "XV"),
        ("OUT_STAT", "UNKNOWN"),
        ("J2", _fmt(sc["j2rp2"])),
        ("J4", _fmt(sc["j4rp4"])),
        ("CHK_CLOSE", yn(sc["chk_close"])),
        ("CHK_RMIN", _fmt(sc["rmin"])),
        ("CHK_RMAX", _fmt(sc["rmax"])),
        ("CHK_EJECT", _fmt(sc["rmaxu"])),
        ("CHK_QMIN", _fmt(sc["qmin"])),
        # Swifter only applies qmin to orbits with qmin_alo <= a <= qmin_ahi and insists on a positive window when
        # qmin > 0. Swift has no window, so use one that holds every bound orbit inside rmax.
        *([("CHK_QMIN_RANGE", f"{_fmt(1.0e-3)} {_fmt(sc['rmax'])}")] if sc["qmin"] > 0.0 else []),
        ("EXTRA_FORCE", "no"),
        ("BIG_DISCARD", "no"),
        ("RHILL_PRESENT", yn(sc["rhill_present"])),
        ("ENERGY", "no"),
    ]
    path.write_text("".join(f"{k:<16}{v}\n" for k, v in rows))


def write_swift_inputs(out: Path, sc: dict, gm_cb: str, pls: list[dict], tps: list[dict]) -> str:
    """Write Swift ``param.in``, ``pl.in``, ``tp.in`` (if the driver uses one) and ``start.in``. Returns stdin text."""
    is_symba = sc["swift"]["driver"] == "swift_symba5"
    has_obl = sc["j2rp2"] != 0.0 or sc["j4rp4"] != 0.0
    lclose = sc["chk_close"]
    tf = lambda b: "T" if b else "F"  # noqa: E731

    dtout = sc["istep_out"] * sc["dt"]
    (out / "param.in").write_text(
        f"{_fmt(sc['t0'])} {_fmt(sc['tstop'])} {_fmt(sc['dt'])}\n"
        f"{_fmt(dtout)} {_fmt(sc['tstop'])}\n"
        f"{tf(has_obl)} T F F T F\n"
        f"{_fmt(sc['rmin'])} {_fmt(sc['rmax'])} {_fmt(sc['rmaxu'])} {_fmt(sc['qmin'])} {tf(lclose)}\n"
        "bin.dat\n"
        "UNKNOWN\n"
    )

    cb_line = f"{gm_cb} {_fmt(sc['j2rp2'])} {_fmt(sc['j4rp4'])}" if has_obl else gm_cb
    rows = [str(len(pls) + 1), cb_line, "0.0 0.0 0.0", "0.0 0.0 0.0"]
    for b in pls:
        hdr = [b["Gmass"]]
        if is_symba:
            hdr.append(b["rhill"])
        if lclose:
            hdr.append(b["radius"])
        rows += [" ".join(hdr), " ".join(b["rh"]), " ".join(b["vh"])]
    (out / "pl.in").write_text("\n".join(rows) + "\n")

    if is_symba:
        stdin = f"param.in\npl.in\n{_fmt(sc['gmtiny'])}\n"
    else:
        # Swift's io_init_tp detects the number of status words per line; 13 keeps the files compact.
        rows = [str(len(tps))]
        for t in tps:
            rows += [" ".join(t["rh"]), " ".join(t["vh"]), " ".join(["0"] * 13), " ".join(["0.0"] * 13)]
        (out / "tp.in").write_text("\n".join(rows) + "\n")
        stdin = "param.in\npl.in\ntp.in\n"
    (out / "start.in").write_text(stdin)
    return stdin


# ---------------------------------------------------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------------------------------------------------
SWIFTER_OUTPUTS = ("bin.dat", "discard.out")
SWIFT_OUTPUTS = ("bin.dat", "mass.bin.dat", "dump_pl.dat", "dump_tp.dat", "dump_param.dat", "discard_mass.out")


def run_swifter(scen_dir: Path, sc: dict, swifter_bin: Path) -> None:
    gm_cb, pls, tps = read_canonical_bodies(scen_dir, sc["rhill_present"], sc["chk_close"])
    dst = scen_dir / "swifter"
    write_swifter_param(dst / "param.in", sc, len(pls) + 1, len(tps))
    for name in SWIFTER_OUTPUTS:
        (dst / name).unlink(missing_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("param.in", "pl.in", "tp.in"):
            shutil.copy2(dst / name, work / name)
        stdin = "param.in\n"
        if sc["swifter"]["driver"] == "swifter_symba":
            stdin += f"{_fmt(sc['gmtiny'])}\n"
        _run([str(swifter_bin / sc["swifter"]["driver"])], cwd=work, stdin=stdin)
        for name in SWIFTER_OUTPUTS:
            if (work / name).is_file() and (work / name).stat().st_size > 0:
                shutil.copy2(work / name, dst / name)


def run_swift(scen_dir: Path, sc: dict, swift_bin: Path, dst: Path | None = None) -> Path:
    gm_cb, pls, tps = read_canonical_bodies(scen_dir, sc["rhill_present"], sc["chk_close"])
    dst = dst if dst is not None else scen_dir / "swift"
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    stdin = write_swift_inputs(dst, sc, gm_cb, pls, tps)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for f in dst.iterdir():
            shutil.copy2(f, work / f.name)
        _run([str(swift_bin / sc["swift"]["driver"])], cwd=work, stdin=stdin)
        for name in SWIFT_OUTPUTS:
            if (work / name).is_file() and (work / name).stat().st_size > 0:
                shutil.copy2(work / name, dst / name)
    return dst


def load_manifest() -> dict:
    with MANIFEST.open() as fh:
        data = json.load(fh)
    return {k: v for k, v in data.items() if not k.startswith("_")}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--swift-src", type=Path, help="Pristine Swift source tree (e.g. ~/git/swift).")
    ap.add_argument("--swifter-src", type=Path, help="Swifter tree with drivers already built in bin/.")
    ap.add_argument("--build-dir", type=Path, help="Where to build Swift (default: a temporary directory).")
    ap.add_argument("--scenario", action="append", help="Only regenerate these scenarios (repeatable).")
    ap.add_argument("--swift-patch", action="append", default=[], choices=sorted(SWIFT_PATCHES))
    ap.add_argument("--build-only", action="store_true", help="Only build Swift and print the driver directory.")
    ap.add_argument("--fortran", default="gfortran")
    args = ap.parse_args(argv)

    manifest = load_manifest()
    names = args.scenario or list(manifest)
    unknown = sorted(set(names) - set(manifest))
    if unknown:
        ap.error(f"Unknown scenario(s): {unknown}")
    if args.swift_patch and not args.build_only:
        ap.error("--swift-patch is only allowed with --build-only; patched Swift must not produce committed fixtures.")

    tmp_ctx = tempfile.TemporaryDirectory() if args.build_dir is None and not args.build_only else None
    build_dir = args.build_dir or (Path(tmp_ctx.name) if tmp_ctx else Path(tempfile.mkdtemp(prefix="swift_build_")))
    build_dir.mkdir(parents=True, exist_ok=True)
    try:
        swift_bin = None
        if args.swift_src is not None:
            print(f"Building Swift from {args.swift_src} in {build_dir} (patches: {args.swift_patch or 'none'})")
            swift_bin = build_swift(args.swift_src.expanduser(), build_dir, patches=tuple(args.swift_patch), fortran=args.fortran)
            if args.build_only:
                print(swift_bin)
                return 0
        elif args.build_only:
            ap.error("--build-only requires --swift-src")

        swifter_bin = args.swifter_src.expanduser() / "bin" if args.swifter_src is not None else None
        for name in names:
            sc = manifest[name]
            scen_dir = FIXTURE_ROOT / name
            if swifter_bin is not None and sc.get("swifter"):
                print(f"[{name}] Swifter {sc['swifter']['driver']}")
                run_swifter(scen_dir, sc, swifter_bin)
            if swift_bin is not None and sc.get("swift"):
                print(f"[{name}] Swift {sc['swift']['driver']}")
                run_swift(scen_dir, sc, swift_bin)
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()
    return 0


if __name__ == "__main__":
    sys.exit(main())
