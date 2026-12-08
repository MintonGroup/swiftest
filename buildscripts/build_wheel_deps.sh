#!/usr/bin/env bash
# Builds the native libraries bundled in the Swiftest wheels from pinned, checksummed sources and installs them into
# $PREFIX: zlib, HDF5, netCDF-C, netCDF-Fortran, FFTW and SHTOOLS. cibuildwheel runs this script as before-all (see
# pyproject.toml), and the build_wheels workflow caches $PREFIX between runs.
#
# netCDF-C is built without remote-data access (DAP, byte-range, S3, NCZarr), HDF4 or the optional compression filters
# (szip, bzip2, blosc, zstd), so the wheels do not bundle curl, OpenSSL or Kerberos. Swiftest only reads and writes local
# files, compressed with zlib.
#
# On macOS the wheels target $MACOSX_DEPLOYMENT_TARGET (set in pyproject.toml). Homebrew's libraries and gfortran
# runtime are built for the runner's own macOS version, so they are not used: in CI this script installs the pinned
# gfortran below, whose runtime libraries target macOS 14.
#
# A finished build writes $PREFIX/.build-signature: a hash of this script, the platform, the Fortran compiler and the
# deployment target. When the signature matches, the script exits without rebuilding. Otherwise it empties $PREFIX and
# builds everything again. Fortran modules (.mod files) only work with the compiler that wrote them, which is why the
# Fortran compiler is part of the signature.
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

# ---------------------------------------------------------------------------------------------------------------------
# Pinned sources. To update one, change its version and URL and replace the SHA-256 with the published checksum.
# ---------------------------------------------------------------------------------------------------------------------
ZLIB_VERSION="1.3.1"
ZLIB_URL="https://github.com/madler/zlib/releases/download/v${ZLIB_VERSION}/zlib-${ZLIB_VERSION}.tar.gz"
ZLIB_SHA256="9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23"

HDF5_VERSION="1.14.6"
HDF5_URL="https://github.com/HDFGroup/hdf5/releases/download/hdf5_${HDF5_VERSION}/hdf5-${HDF5_VERSION}.tar.gz"
HDF5_SHA256="e4defbac30f50d64e1556374aa49e574417c9e72c6b1de7a4ff88c4b1bea6e9b"

NETCDF_C_VERSION="4.9.3"
NETCDF_C_URL="https://github.com/Unidata/netcdf-c/archive/refs/tags/v${NETCDF_C_VERSION}.tar.gz"
NETCDF_C_SHA256="990f46d49525d6ab5dc4249f8684c6deeaf54de6fec63a187e9fb382cc0ffdff"

NETCDF_FORTRAN_VERSION="4.6.2"
NETCDF_FORTRAN_URL="https://github.com/Unidata/netcdf-fortran/archive/refs/tags/v${NETCDF_FORTRAN_VERSION}.tar.gz"
NETCDF_FORTRAN_SHA256="44cc7b5626b0b054a8503b8fe7c1b0ac4e0a79a69dad792c212454906a9224ca"

FFTW_VERSION="3.3.10"
FFTW_URL="https://www.fftw.org/fftw-${FFTW_VERSION}.tar.gz"
FFTW_SHA256="56c932549852cddcfafdab3820b0200c7742675be92179e59e6215b340e26467"

SHTOOLS_VERSION="4.13.1"
SHTOOLS_URL="https://github.com/SHTOOLS/SHTOOLS/releases/download/v${SHTOOLS_VERSION}/SHTOOLS-${SHTOOLS_VERSION}.tar.gz"
SHTOOLS_SHA256="d5890049fb915604f25576cbbb9f18980a3fc88d28fe380809e3c3497448dacb"

# macOS only: gfortran from https://github.com/fxcoudert/gfortran-for-macOS. Its runtime libraries (libgfortran,
# libgomp, libquadmath) target macOS 14, and it uses GNU libgomp for OpenMP, which does not clash with the LLVM libomp
# that other packages (scikit-learn, PyTorch) bundle.
GFORTRAN_MACOS_VERSION="14.2.0"
GFORTRAN_MACOS_URL="https://github.com/fxcoudert/gfortran-for-macOS/releases/download/14.2-sonoma/gfortran-ARM-14.2-Sonoma.dmg"
GFORTRAN_MACOS_SHA256="80b3477741950f839b0e56aae9f9365f061e13f057fcfdf139080fd931d091e0"

# ---------------------------------------------------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------------------------------------------------
SCRIPT_PATH="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
ROOT_DIR="$(cd "$(dirname "${SCRIPT_PATH}")/.." && pwd)"
OS="$(uname -s)"
ARCH="$(uname -m)"

: "${PREFIX:?Set PREFIX to the directory the dependencies are installed into}"
# Downloads and build trees. They are not part of the cached result.
WORK_DIR="${SWIFTEST_DEPS_WORK_DIR:-${ROOT_DIR}/build/deps/work}"
NPROC="$(getconf _NPROCESSORS_ONLN)"
CC="${CC:-cc}"
FC="${FC:-gfortran}"

log() {
    printf '\n==> %s\n' "$*"
}

die() {
    printf 'build_wheel_deps.sh: %s\n' "$*" >&2
    exit 1
}

sha256() {
    if command -v sha256sum > /dev/null; then
        sha256sum "$1" | cut -d' ' -f1
    else
        shasum -a 256 "$1" | cut -d' ' -f1
    fi
}

# fetch <url> <sha256> <file name>: downloads into WORK_DIR/downloads (once) and checks the checksum.
fetch() {
    local url="$1" expected="$2" file="${WORK_DIR}/downloads/$3"
    mkdir -p "${WORK_DIR}/downloads"
    if [ ! -f "${file}" ] || [ "$(sha256 "${file}")" != "${expected}" ]; then
        log "Downloading ${url}"
        curl -fsSL --retry 5 --retry-delay 10 -o "${file}.part" "${url}"
        mv "${file}.part" "${file}"
    fi
    local actual
    actual="$(sha256 "${file}")"
    [ "${actual}" = "${expected}" ] || die "checksum mismatch for ${file}: expected ${expected}, got ${actual}"
}

# unpack <file name> <directory name>: extracts a fresh copy of the source tree into WORK_DIR/src and cds into it.
unpack() {
    local file="${WORK_DIR}/downloads/$1" dir="${WORK_DIR}/src/$2"
    rm -rf "${dir}"
    mkdir -p "${WORK_DIR}/src"
    tar -xzf "${file}" -C "${WORK_DIR}/src"
    [ -d "${dir}" ] || die "$1 did not unpack to ${dir}"
    cd "${dir}"
}

# Settings shared by every CMake-based build.
cmake_build() {
    local extra_args=()
    if [ "${OS}" = "Darwin" ]; then
        # Absolute install names, so delocate can find each library's dependencies when it repairs the wheel. (HDF5
        # uses @rpath names regardless, with an rpath to its own directory.) Homebrew's prefixes are ignored, so that
        # nothing installed on the runner gets linked in.
        extra_args+=(-DCMAKE_INSTALL_NAME_DIR="${PREFIX}/lib" -DCMAKE_IGNORE_PREFIX_PATH="/opt/homebrew;/usr/local")
    fi
    cmake -S . -B build \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_PREFIX_PATH="${PREFIX}" \
        -DCMAKE_INSTALL_RPATH="${PREFIX}/lib" \
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
        -DBUILD_SHARED_LIBS=ON \
        -DBUILD_TESTING=OFF \
        ${extra_args[@]+"${extra_args[@]}"} \
        "$@"
    cmake --build build --parallel "${NPROC}"
    cmake --install build
}

# ---------------------------------------------------------------------------------------------------------------------
# macOS: the pinned gfortran
# ---------------------------------------------------------------------------------------------------------------------
install_gfortran_macos() {
    if "${FC}" --version 2> /dev/null | head -1 | grep -q " ${GFORTRAN_MACOS_VERSION}\$"; then
        return
    fi
    if [ "${CI:-}" != "true" ]; then
        die "FC=${FC} is not gfortran ${GFORTRAN_MACOS_VERSION}. Install it from ${GFORTRAN_MACOS_URL} (it goes to /usr/local/gfortran) or point FC at it."
    fi
    fetch "${GFORTRAN_MACOS_URL}" "${GFORTRAN_MACOS_SHA256}" gfortran.dmg
    log "Installing gfortran ${GFORTRAN_MACOS_VERSION}"
    local mount_point="${WORK_DIR}/gfortran-dmg"
    mkdir -p "${mount_point}"
    hdiutil attach -nobrowse -readonly -mountpoint "${mount_point}" "${WORK_DIR}/downloads/gfortran.dmg" > /dev/null
    sudo installer -pkg "${mount_point}"/gfortran.pkg -target /
    hdiutil detach "${mount_point}" > /dev/null
    "${FC}" --version | head -1 | grep -q " ${GFORTRAN_MACOS_VERSION}\$" ||
        die "after installing gfortran ${GFORTRAN_MACOS_VERSION}, FC=${FC} reports: $("${FC}" --version | head -1)"
}

# ---------------------------------------------------------------------------------------------------------------------
# The libraries
# ---------------------------------------------------------------------------------------------------------------------
build_zlib() {
    fetch "${ZLIB_URL}" "${ZLIB_SHA256}" "zlib-${ZLIB_VERSION}.tar.gz"
    unpack "zlib-${ZLIB_VERSION}.tar.gz" "zlib-${ZLIB_VERSION}"
    log "Building zlib ${ZLIB_VERSION}"
    cmake_build -DZLIB_BUILD_EXAMPLES=OFF
    # zlib's CMake build installs a static library too. Remove it so nothing links zlib statically by accident.
    rm -f "${PREFIX}"/lib/libz.a
}

build_hdf5() {
    fetch "${HDF5_URL}" "${HDF5_SHA256}" "hdf5-${HDF5_VERSION}.tar.gz"
    unpack "hdf5-${HDF5_VERSION}.tar.gz" "hdf5-${HDF5_VERSION}"
    log "Building HDF5 ${HDF5_VERSION}"
    cmake_build \
        -DBUILD_STATIC_LIBS=OFF \
        -DHDF5_ALLOW_EXTERNAL_SUPPORT=NO \
        -DHDF5_ENABLE_Z_LIB_SUPPORT=ON \
        -DZLIB_USE_EXTERNAL=OFF \
        -DHDF5_ENABLE_SZIP_SUPPORT=OFF \
        -DHDF5_ENABLE_PLUGIN_SUPPORT=OFF \
        -DHDF5_ENABLE_PARALLEL=OFF \
        -DHDF5_ENABLE_THREADSAFE=OFF \
        -DHDF5_BUILD_HL_LIB=ON \
        -DHDF5_BUILD_CPP_LIB=OFF \
        -DHDF5_BUILD_FORTRAN=OFF \
        -DHDF5_BUILD_JAVA=OFF \
        -DHDF5_BUILD_TOOLS=OFF \
        -DHDF5_BUILD_UTILS=OFF \
        -DHDF5_BUILD_EXAMPLES=OFF \
        -DHDF5_BUILD_DOC=OFF \
        -DHDF5_ENABLE_ALL_WARNINGS=OFF \
        -DHDF5_TEST_SERIAL=OFF \
        -DHDF5_TEST_PARALLEL=OFF \
        -DHDF5_TEST_SWMR=OFF
}

build_netcdf_c() {
    fetch "${NETCDF_C_URL}" "${NETCDF_C_SHA256}" "netcdf-c-${NETCDF_C_VERSION}.tar.gz"
    unpack "netcdf-c-${NETCDF_C_VERSION}.tar.gz" "netcdf-c-${NETCDF_C_VERSION}"
    log "Building netCDF-C ${NETCDF_C_VERSION}"
    cmake_build \
        -DHDF5_ROOT="${PREFIX}" \
        -DNETCDF_ENABLE_HDF5=ON \
        -DNETCDF_ENABLE_HDF4=OFF \
        -DNETCDF_ENABLE_DAP=OFF \
        -DNETCDF_ENABLE_BYTERANGE=OFF \
        -DNETCDF_ENABLE_S3=OFF \
        -DNETCDF_ENABLE_NCZARR=OFF \
        -DNETCDF_ENABLE_LIBXML2=OFF \
        -DNETCDF_ENABLE_PLUGINS=OFF \
        -DNETCDF_ENABLE_FILTER_SZIP=OFF \
        -DNETCDF_ENABLE_FILTER_BZ2=OFF \
        -DNETCDF_ENABLE_FILTER_BLOSC=OFF \
        -DNETCDF_ENABLE_FILTER_ZSTD=OFF \
        -DNETCDF_ENABLE_FILTER_TESTING=OFF \
        -DNETCDF_ENABLE_PARALLEL4=OFF \
        -DNETCDF_BUILD_UTILITIES=OFF \
        -DNETCDF_ENABLE_TESTS=OFF \
        -DNETCDF_ENABLE_EXAMPLES=OFF \
        -DNETCDF_ENABLE_DOXYGEN=OFF
}

build_netcdf_fortran() {
    fetch "${NETCDF_FORTRAN_URL}" "${NETCDF_FORTRAN_SHA256}" "netcdf-fortran-${NETCDF_FORTRAN_VERSION}.tar.gz"
    unpack "netcdf-fortran-${NETCDF_FORTRAN_VERSION}.tar.gz" "netcdf-fortran-${NETCDF_FORTRAN_VERSION}"
    log "Building netCDF-Fortran ${NETCDF_FORTRAN_VERSION}"
    cmake_build \
        -DCMAKE_Fortran_COMPILER="${FC}" \
        -DnetCDF_DIR="${PREFIX}/lib/cmake/netCDF" \
        -DENABLE_TESTS=OFF \
        -DBUILD_EXAMPLES=OFF \
        -DENABLE_DOXYGEN=OFF
}

build_fftw() {
    fetch "${FFTW_URL}" "${FFTW_SHA256}" "fftw-${FFTW_VERSION}.tar.gz"
    unpack "fftw-${FFTW_VERSION}.tar.gz" "fftw-${FFTW_VERSION}"
    log "Building FFTW ${FFTW_VERSION}"
    # Only instruction sets every CPU of the architecture has: SSE2 is part of x86_64 itself. The wheels must run on
    # any CPU, so no AVX.
    local simd=()
    if [ "${ARCH}" = "x86_64" ]; then
        simd+=(--enable-sse2)
    fi
    ./configure --prefix="${PREFIX}" --enable-shared --disable-static --disable-fortran ${simd[@]+"${simd[@]}"} \
        CC="${CC}" CFLAGS="-O3 -fPIC ${CFLAGS:-}"
    make -j"${NPROC}"
    make install
}

build_shtools() {
    fetch "${SHTOOLS_URL}" "${SHTOOLS_SHA256}" "SHTOOLS-${SHTOOLS_VERSION}.tar.gz"
    unpack "SHTOOLS-${SHTOOLS_VERSION}.tar.gz" "SHTOOLS-${SHTOOLS_VERSION}"
    log "Building SHTOOLS ${SHTOOLS_VERSION}"
    local flags="-fPIC -O3 -ffast-math"
    case "$(basename "${FC}")" in
        *flang*) ;;
        *)       flags="${flags} -std=gnu" ;;
    esac
    # SHTOOLS's Makefile builds the serial and OpenMP static libraries. Only the libraries, modules and header are
    # installed; its install target would also copy about 40 MB of examples and data files.
    make -j"${NPROC}" F95="${FC}" F95FLAGS="${flags}" fortran
    make -j"${NPROC}" F95="${FC}" F95FLAGS="${flags}" fortran-mp
    mkdir -p "${PREFIX}/lib" "${PREFIX}/include"
    cp lib/libSHTOOLS.a lib/libSHTOOLS-mp.a "${PREFIX}/lib/"
    cp include/*.mod include/*.h "${PREFIX}/include/"
}

# ---------------------------------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------------------------------
if [ "${OS}" = "Darwin" ]; then
    : "${MACOSX_DEPLOYMENT_TARGET:?Set MACOSX_DEPLOYMENT_TARGET to the oldest macOS the wheels support}"
    export MACOSX_DEPLOYMENT_TARGET
    # The pinned gfortran has no built-in SDK path, so it needs SDKROOT (CMake also passes it on as -isysroot).
    SDKROOT="${SDKROOT:-$(xcrun --sdk macosx --show-sdk-path)}"
    export SDKROOT
    install_gfortran_macos
fi

signature="$(
    {
        cat "${SCRIPT_PATH}"
        echo "${OS} ${ARCH}"
        "${FC}" --version | head -1
        echo "${MACOSX_DEPLOYMENT_TARGET:-}"
    } | if command -v sha256sum > /dev/null; then sha256sum; else shasum -a 256; fi | cut -d' ' -f1
)"

if [ -f "${PREFIX}/.build-signature" ] && [ "$(cat "${PREFIX}/.build-signature")" = "${signature}" ]; then
    log "Dependencies in ${PREFIX} are up to date"
    exit 0
fi

# Rebuild from scratch. Only empty PREFIX if this script created it, so that a mistyped PREFIX can't delete anything else.
if [ -d "${PREFIX}" ] && [ -n "$(ls -A "${PREFIX}")" ]; then
    [ -f "${PREFIX}/.swiftest-deps" ] || die "${PREFIX} is not empty and was not created by this script; refusing to delete it"
    log "Dependencies in ${PREFIX} are out of date; rebuilding"
    find "${PREFIX}" -mindepth 1 -delete
fi
mkdir -p "${PREFIX}"
touch "${PREFIX}/.swiftest-deps"

log "Building dependencies into ${PREFIX} with CC=${CC}, FC=${FC} ($("${FC}" --version | head -1))"
build_zlib
build_hdf5
build_netcdf_c
build_netcdf_fortran
build_fftw
build_shtools

echo "${signature}" > "${PREFIX}/.build-signature"
log "Dependencies are installed in ${PREFIX}"
