#!/bin/bash
# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest, distributed under the GNU General Public License version 3 or later.
#
# Builds and runs the LIPAD unit tests against an existing Swiftest build:
#
#   test_lipad_nbody      N-body coupling (pair exclusions, collision radius) and disk field
#   verify_lipad_kernels  physics kernels compared against the original LIPAD routines (lipad_ref_*.f)
#
# Usage: run_lipad_tests.sh SWIFTEST_BUILD_DIR
#
# SWIFTEST_BUILD_DIR is a configured and built Swiftest tree (it holds mod/ and bin/libswiftest.*).
# The kernel comparison also needs the include files of the original codes, found through
#   LIPAD_SRC  LIPAD source directory (default ~/git/LIPAD), for DRAG1.v3.inc
#   SWIFT_SRC  Swift source directory (default ~/git/SWIFT_P), for swift.inc
# and is skipped if they are not present. FC selects the Fortran compiler (default gfortran).
set -euo pipefail

if [ $# -ne 1 ]; then
   echo "Usage: $0 SWIFTEST_BUILD_DIR" >&2
   exit 2
fi
BUILD=$(cd "$1" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
FC=${FC:-gfortran}
LIPAD_SRC=${LIPAD_SRC:-$HOME/git/LIPAD}
SWIFT_SRC=${SWIFT_SRC:-$HOME/git/SWIFT_P}
LIB=$BUILD/bin
if [ ! -d "$BUILD/mod" ] || ! ls "$LIB"/libswiftest.* >/dev/null 2>&1; then
   echo "No Swiftest build found in $BUILD (expected mod/ and bin/libswiftest.*)" >&2
   exit 2
fi

WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
FFLAGS="-O2 -fopenmp -ffree-line-length-512 -I$BUILD/mod"
LDFLAGS="-L$LIB -lswiftest -Wl,-rpath,$LIB"
status=0

echo "=== test_lipad_nbody"
$FC $FFLAGS "$HERE/test_lipad_nbody.f90" $LDFLAGS -o test_lipad_nbody 2> build_nbody.log || { cat build_nbody.log; exit 1; }
./test_lipad_nbody || status=1

echo "=== verify_lipad_kernels"
if [ -f "$LIPAD_SRC/DRAG1.v3.inc" ] && [ -f "$SWIFT_SRC/swift.inc" ]; then
   for f in "$HERE"/lipad_ref_*.f; do
      # LIPAD's particle-mesh routines take the annulus edges from float(i-1) and blend between annuli with the default
      # (single-precision) constants 0.4, 0.6 and 0.2, which moves the force by about 3e-7 of its size. The kernels use
      # double precision throughout, so the reference is compiled with default reals promoted to match.
      # The same holds for bondi_rpl_tr, whose exponent 0.65 and margin 1.0001 are default-real constants.
      ffl=""
      [ "$(basename "$f")" = "lipad_ref_pm.f" ] && ffl="-fdefault-real-8 -fdefault-double-8"
      [ "$(basename "$f")" = "lipad_ref_bondi.f" ] && ffl="-fdefault-real-8 -fdefault-double-8"
      $FC -c -O2 -std=legacy -ffixed-line-length-none $ffl -I"$LIPAD_SRC" -I"$SWIFT_SRC" "$f" -o "$(basename "${f%.f}").o" \
         2>> build_ref.log || { cat build_ref.log; exit 1; }
   done
   $FC $FFLAGS "$HERE/verify_lipad_kernels.f90" lipad_ref_*.o $LDFLAGS -o verify_lipad_kernels 2> build_kernels.log \
      || { cat build_kernels.log; exit 1; }
   ./verify_lipad_kernels || status=1
else
   echo "SKIPPED: LIPAD or Swift include files not found (set LIPAD_SRC and SWIFT_SRC)"
fi

exit $status
