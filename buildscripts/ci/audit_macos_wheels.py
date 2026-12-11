#!/usr/bin/env python3
"""Audit built macOS wheels: every Mach-O binary in every wheel must target macOS 14.0 or older (LC_BUILD_VERSION minos)
and load only relocatable (@loader_path/, @rpath/) or system libraries.

macOS wheels are built on macos-latest with MACOSX_DEPLOYMENT_TARGET=14.0. Rather than waiting on a separate, older
hosted macOS runner pool, this checks the binaries directly. Used by .github/workflows/build_wheels.yml and
buildscripts/ci_local.sh.

Usage: audit_macos_wheels.py [WHEELHOUSE] [--expect-abi3-and-free-threaded]
"""

import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

MAX_MINOS = (14, 0)
ALLOWED_LOAD_PREFIXES = ("@loader_path/", "@rpath/", "/usr/lib/", "/System/Library/")

args = [a for a in sys.argv[1:] if not a.startswith("--")]
wheelhouse = Path(args[0] if args else "wheelhouse")
wheels = sorted(str(w) for w in wheelhouse.glob("*.whl"))
if not wheels:
    raise RuntimeError(f"No macOS wheels found in {wheelhouse}/")
for whl in wheels:
    if "x86_64" in whl or "universal2" in whl:
        raise RuntimeError(f"Unexpected Intel/universal2 macOS wheel built: {whl}")
if "--expect-abi3-and-free-threaded" in sys.argv and (
    not any("cp311-abi3" in w for w in wheels) or not any("t-macosx" in w for w in wheels)
):
    raise RuntimeError(f"Expected both cp311-abi3 and free-threaded macOS wheels, got: {wheels}")

for whl in wheels:
    checked = 0
    with tempfile.TemporaryDirectory() as d:
        with zipfile.ZipFile(whl) as zf:
            zf.extractall(d)
        for path in sorted(Path(d).rglob("*")):
            if path.is_file():
                p = str(path)
                rel = str(path.relative_to(d))
                ft = subprocess.check_output(["file", "-b", p], text=True)
                if "Mach-O" not in ft:
                    continue
                checked += 1
                vt = subprocess.check_output(["vtool", "-show-build", p], text=True)
                versions = []
                for blk in re.split(r"Load command \d+", vt)[1:]:
                    if "LC_BUILD_VERSION" in blk:
                        m = re.search(r"^\s*minos\s+(\d+)\.(\d+)", blk, flags=re.M)
                        if m:
                            versions.append((int(m.group(1)), int(m.group(2))))
                    elif "LC_VERSION_MIN_MACOSX" in blk:
                        m = re.search(r"^\s*version\s+(\d+)\.(\d+)", blk, flags=re.M)
                        if m:
                            versions.append((int(m.group(1)), int(m.group(2))))
                if not versions:
                    raise RuntimeError(f"{Path(whl).name}:{rel}: missing deployment target load command:\n{vt}")
                for ver in versions:
                    if ver > MAX_MINOS:
                        raise RuntimeError(f"{Path(whl).name}:{rel}: minos {ver[0]}.{ver[1]} exceeds {MAX_MINOS[0]}.{MAX_MINOS[1]}")

                ot = subprocess.check_output(["otool", "-l", p], text=True)
                for blk in re.split(r"Load command \d+", ot)[1:]:
                    if any(cmd in blk for cmd in ("LC_LOAD_DYLIB", "LC_LOAD_WEAK_DYLIB", "LC_REEXPORT_DYLIB")):
                        m = re.search(r"^\s*name\s+(\S+)\s+\(offset", blk, flags=re.M)
                        if m and not m.group(1).startswith(ALLOWED_LOAD_PREFIXES):
                            raise RuntimeError(f"{Path(whl).name}:{rel}: non-relocatable load dylib {m.group(1)}")
    if checked == 0:
        raise RuntimeError(f"{Path(whl).name}: found 0 Mach-O binaries")
    print(f"Mach-O audit OK: {Path(whl).name} ({checked} binaries, all minos <= 14.0 and relocatable)")
