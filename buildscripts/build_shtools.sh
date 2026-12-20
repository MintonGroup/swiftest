#!/usr/bin/env bash
# Builds the SHTOOLS Fortran static libraries (libSHTOOLS.a and libSHTOOLS-mp.a) from pinned, checksummed source and
# installs them into $PREFIX. FindSHTOOLS.cmake runs this script automatically during source builds when SHTOOLS is not
# already installed on the system.
#
# Copyright 2026 - David Minton
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.

set -euo pipefail

SHTOOLS_VERSION="4.13.1"
SHTOOLS_URL="https://github.com/SHTOOLS/SHTOOLS/releases/download/v${SHTOOLS_VERSION}/SHTOOLS-${SHTOOLS_VERSION}.tar.gz"
SHTOOLS_SHA256="d5890049fb915604f25576cbbb9f18980a3fc88d28fe380809e3c3497448dacb"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

PREFIX="${PREFIX:-${ROOT_DIR}/build/deps/prefix}"
WORK_DIR="${SWIFTEST_DEPS_WORK_DIR:-${PREFIX}/_shtools_work}"
NPROC="$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN 2> /dev/null || echo 4)"
FC="${FC:-gfortran}"
OS="$(uname -s)"

die() {
    printf 'build_shtools.sh: %s\n' "$*" >&2
    exit 1
}

sha256() {
    if command -v sha256sum > /dev/null; then
        sha256sum "$1" | cut -d' ' -f1
    else
        shasum -a 256 "$1" | cut -d' ' -f1
    fi
}

mkdir -p "${WORK_DIR}/downloads" "${WORK_DIR}/src"
TARBALL="${WORK_DIR}/downloads/SHTOOLS-${SHTOOLS_VERSION}.tar.gz"

if [ ! -f "${TARBALL}" ] || [ "$(sha256 "${TARBALL}")" != "${SHTOOLS_SHA256}" ]; then
    printf '==> Downloading %s\n' "${SHTOOLS_URL}"
    curl -fsSL --retry 5 --retry-delay 10 -o "${TARBALL}.part" "${SHTOOLS_URL}"
    mv "${TARBALL}.part" "${TARBALL}"
fi

ACTUAL_SHA256="$(sha256 "${TARBALL}")"
[ "${ACTUAL_SHA256}" = "${SHTOOLS_SHA256}" ] ||
    die "checksum mismatch for ${TARBALL}: expected ${SHTOOLS_SHA256}, got ${ACTUAL_SHA256}"

SRC_DIR="${WORK_DIR}/src/SHTOOLS-${SHTOOLS_VERSION}"
rm -rf "${SRC_DIR}"
tar -xzf "${TARBALL}" -C "${WORK_DIR}/src"
[ -d "${SRC_DIR}" ] || die "Archive did not unpack to ${SRC_DIR}"
cd "${SRC_DIR}"

FC_BASENAME="$(basename "${FC}")"
MAKE_JOBS="${NPROC}"
case "${FC_BASENAME}" in
    ifx* | ifort* | mpiifort*)
        flags="-fPIC -m64 -fpp -free -O3 -Tf ${FFLAGS:-}"
        omp_flags="-qopenmp"
        # SHTOOLS's Makefile compiles SHTOOLS.f95 a second time (for SHTOOLS.o) while other files read its module. gfortran
        # leaves an unchanged .mod file alone, but the Intel compilers rewrite it, so a parallel make fails at random.
        MAKE_JOBS=1
        ;;
    *flang*)
        flags="-fPIC -O3 -ffast-math ${FFLAGS:-}"
        omp_flags="-fopenmp"
        ;;
    *)
        flags="-fPIC -O3 -std=gnu -ffast-math ${FFLAGS:-}"
        omp_flags="-fopenmp"
        ;;
esac

printf '==> Building SHTOOLS %s with FC=%s\n' "${SHTOOLS_VERSION}" "${FC}"
case "${OS}" in
    MINGW* | MSYS* | CYGWIN*)
        PREFIX_CMAKE="$(cygpath -m "${PREFIX}")"
        FC_CMAKE="$(cygpath -m "${FC}" 2> /dev/null || echo "${FC}")"
        cp "${SCRIPT_DIR}/shtools/CMakeLists.txt" ./CMakeLists.txt
        cmake -G Ninja -S . -B build \
            -DCMAKE_BUILD_TYPE=Release \
            -DCMAKE_INSTALL_PREFIX="${PREFIX_CMAKE}" \
            -DCMAKE_INSTALL_LIBDIR=lib \
            -DCMAKE_Fortran_COMPILER="${FC_CMAKE}"
        cmake --build build --config Release --parallel "${NPROC}"
        cmake --install build --config Release
        ;;
    *)
        make -j"${MAKE_JOBS}" F95="${FC}" F95FLAGS="${flags}" fortran
        make -j"${MAKE_JOBS}" F95="${FC}" F95FLAGS="${flags}" OPENMPFLAGS="${omp_flags}" fortran-mp
        mkdir -p "${PREFIX}/lib" "${PREFIX}/include"
        cp lib/libSHTOOLS.a lib/libSHTOOLS-mp.a "${PREFIX}/lib/"
        cp include/*.mod include/*.h "${PREFIX}/include/"
        ;;
esac
