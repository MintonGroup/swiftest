#!/usr/bin/env python3
# Copyright 2026 - David Minton
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
"""
Generate the per-field statements of the body utility methods from the field table in
src/swiftest/swiftest_body_fields.fypp: one file, swiftest_<type>_<op>.inc, for each body type and operation.

CMake runs this into its build directory. The documentation builds run it into a temporary directory and pass that to
FORD with -I, so that FORD can read the files swiftest_util.f90 includes.

Usage:
    generate_body_fields.py OUTDIR    write the files into OUTDIR
    generate_body_fields.py --list    print the file names, one per line
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TEMPLATE = HERE.parents[1] / "src" / "swiftest" / "swiftest_body_fields.fypp"
TYPES = ("body", "pl", "tp")
OPS = ("dealloc", "resize", "rearrange")


def outputs():
    """Yield (type, op, file name) for every generated file."""
    for body_type in TYPES:
        for op in OPS:
            yield body_type, op, f"swiftest_{body_type}_{op}.inc"


def generate(outdir):
    """Write every generated file into outdir (a Path). Plain Python 3, so that an old system python3 can run it."""
    sys.path.insert(0, str(HERE))
    import fypp

    outdir.mkdir(parents=True, exist_ok=True)
    for body_type, op, name in outputs():
        options = fypp.FyppOptions()
        options.defines = [f"TYPE='{body_type}'", f"OP='{op}'"]
        fypp.Fypp(options).process_file(str(TEMPLATE), str(outdir / name))


def main(argv):
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    if argv[1] == "--list":
        print("\n".join(name for _, _, name in outputs()))
    else:
        generate(Path(argv[1]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
