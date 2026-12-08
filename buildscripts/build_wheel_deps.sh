#!/usr/bin/env bash
# Builds the native libraries bundled in the Swiftest wheels from pinned, checksummed sources and installs them into
# $PREFIX: zlib, HDF5, netCDF-C, netCDF-Fortran, FFTW and SHTOOLS (plus prebuilt OpenBLAS on Windows). cibuildwheel runs
# this script as before-all (see pyproject.toml), and the build_wheels workflow caches $PREFIX between runs.
#
# netCDF-C is built without remote-data access (DAP, byte-range, S3, NCZarr), HDF4 or the optional compression filters
# (szip, bzip2, blosc, zstd), so the wheels do not bundle curl, OpenSSL or Kerberos. Swiftest only reads and writes local
# files, compressed with zlib.
#
# On macOS the wheels target $MACOSX_DEPLOYMENT_TARGET (set in pyproject.toml). Homebrew's libraries and gfortran
# runtime are built for the runner's own macOS version, so they are not used: in CI this script installs the pinned
# gfortran below, whose runtime libraries target macOS 14.
#
# On Windows the C libraries are built with MSVC through CMake + Ninja, while Fortran libraries (netCDF-Fortran and
# SHTOOLS) are built with conda-forge's pinned LLVM Flang targeting the dynamic MSVC runtime (-fms-runtime-lib=dll).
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

# Windows only: prebuilt LP64 OpenBLAS (links only against KERNEL32.dll and msvcrt.dll) and conda-forge's LLVM Flang +
# flang-rt + OpenMP Fortran modules (official LLVM Windows releases omit flang-rt).
OPENBLAS_WIN_VERSION="0.3.34"
OPENBLAS_WIN_URL="https://github.com/OpenMathLib/OpenBLAS/releases/download/v${OPENBLAS_WIN_VERSION}/OpenBLAS-${OPENBLAS_WIN_VERSION}-x64.zip"
OPENBLAS_WIN_SHA256="e9cb6134541f36c27346d5fc5995652f060fba227cebbbabcbda5a5a44d7c76b"

FLANG_WIN_VERSION="23.1.7"
MICROMAMBA_WIN_VERSION="2.10.0-0"
MICROMAMBA_WIN_URL="https://github.com/mamba-org/micromamba-releases/releases/download/${MICROMAMBA_WIN_VERSION}/micromamba-win-64.exe"
MICROMAMBA_WIN_SHA256="f8b4284bd4eb1134122eaf93b3ea6c7be567e596de5829e1a6f478e34e41974a"

# ---------------------------------------------------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------------------------------------------------
SCRIPT_PATH="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
ROOT_DIR="$(cd "$(dirname "${SCRIPT_PATH}")/.." && pwd)"
OS="$(uname -s)"
ARCH="$(uname -m)"

case "${OS}" in
    MINGW* | MSYS* | CYGWIN*)
        IS_WINDOWS=1
        ;;
    *)
        IS_WINDOWS=0
        ;;
esac

: "${PREFIX:?Set PREFIX to the directory the dependencies are installed into}"
# Downloads and build trees. They are not part of the cached result.
WORK_DIR="${SWIFTEST_DEPS_WORK_DIR:-${ROOT_DIR}/build/deps/work}"
NPROC="$(nproc 2> /dev/null || getconf _NPROCESSORS_ONLN 2> /dev/null || echo 4)"

if [ "${IS_WINDOWS}" -eq 1 ]; then
    export CC="${CC:-cl.exe}"
    export CXX="${CXX:-cl.exe}"
    FLANG_ROOT="${FLANG_ROOT:-C:/flang}"
    FC="${FC:-${FLANG_ROOT}/Library/bin/flang.exe}"
    PREFIX_POSIX="$(cygpath -u "${PREFIX}")"
    PREFIX_CMAKE="$(cygpath -m "${PREFIX}")"
    WORK_DIR="$(cygpath -u "${WORK_DIR}")"
    FLANG_ROOT_POSIX="$(cygpath -u "${FLANG_ROOT}")"
    FLANG_ROOT_CMAKE="$(cygpath -m "${FLANG_ROOT}")"
    FC_POSIX="$(cygpath -u "${FC}")"
    FC_CMAKE="$(cygpath -m "${FC}")"
    export PATH="${PREFIX_POSIX}/bin:${FLANG_ROOT_POSIX}/Library/bin:${PATH}"
    case " ${FFLAGS:-} " in
        *" -fms-runtime-lib=dll "*) ;;
        *) export FFLAGS="-D_CRT_SECURE_NO_WARNINGS -fms-runtime-lib=dll ${FFLAGS:-}" ;;
    esac
else
    CC="${CC:-cc}"
    FC="${FC:-gfortran}"
    PREFIX_POSIX="${PREFIX}"
    PREFIX_CMAKE="${PREFIX}"
    FC_POSIX="${FC}"
    FC_CMAKE="${FC}"
fi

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
    if [ "${IS_WINDOWS}" -eq 1 ]; then
        # Force single-config Ninja and MSVC cl.exe (C:/flang/Library/bin also contains clang.exe, which CMake's Ninja
        # generator would otherwise pick ahead of cl.exe).
        extra_args+=(-G Ninja -DCMAKE_INSTALL_BINDIR=bin -DCMAKE_C_COMPILER="${CC}" -DCMAKE_CXX_COMPILER="${CXX}")
    elif [ "${OS}" = "Darwin" ]; then
        # Absolute install names, so delocate can find each library's dependencies when it repairs the wheel. (HDF5
        # uses @rpath names regardless, with an rpath to its own directory.) Homebrew's prefixes are ignored, so that
        # nothing installed on the runner gets linked in.
        extra_args+=(
            -DCMAKE_INSTALL_NAME_DIR="${PREFIX_CMAKE}/lib"
            -DCMAKE_INSTALL_RPATH="${PREFIX_CMAKE}/lib"
            -DCMAKE_IGNORE_PREFIX_PATH="/opt/homebrew;/usr/local"
        )
    else
        extra_args+=(-DCMAKE_INSTALL_RPATH="${PREFIX_CMAKE}/lib")
    fi
    cmake -S . -B build \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="${PREFIX_CMAKE}" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_PREFIX_PATH="${PREFIX_CMAKE}" \
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
        -DBUILD_SHARED_LIBS=ON \
        -DBUILD_TESTING=OFF \
        ${extra_args[@]+"${extra_args[@]}"} \
        "$@"
    cmake --build build --config Release --parallel "${NPROC}"
    cmake --install build --config Release
    if [ "${IS_WINDOWS}" -eq 1 ]; then
        # MSVC builds of HDF5 / netCDF-C export raw "/utf-8" in INTERFACE_COMPILE_OPTIONS, which leaks to downstream
        # Fortran targets (netcdff, swiftest) where GNU-style flang.exe treats "/utf-8" as an input filename.
        find "${PREFIX_POSIX}" -name '*.cmake' -exec sed -i -E 's|([";])/utf-8([";])|\1$<$<COMPILE_LANGUAGE:C,CXX>:/utf-8>\2|g' {} +
    fi
}

# ---------------------------------------------------------------------------------------------------------------------
# Platform Fortran toolchains
# ---------------------------------------------------------------------------------------------------------------------
install_gfortran_macos() {
    if "${FC_POSIX}" --version 2> /dev/null | head -1 | grep -q " ${GFORTRAN_MACOS_VERSION}\$"; then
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
    "${FC_POSIX}" --version | head -1 | grep -q " ${GFORTRAN_MACOS_VERSION}\$" ||
        die "after installing gfortran ${GFORTRAN_MACOS_VERSION}, FC=${FC} reports: $("${FC_POSIX}" --version | head -1)"
}

install_flang_windows() {
    if [ -x "${FC_POSIX}" ] && "${FC_POSIX}" --version 2> /dev/null | head -1 | grep -q "flang version ${FLANG_WIN_VERSION}"; then
        return
    fi
    if [ "${CI:-}" != "true" ]; then
        die "FC=${FC} is not LLVM Flang ${FLANG_WIN_VERSION}. Install conda-forge flang_win-64=${FLANG_WIN_VERSION} and llvm-openmp-fortran=${FLANG_WIN_VERSION} into ${FLANG_ROOT}, or set FC."
    fi
    fetch "${MICROMAMBA_WIN_URL}" "${MICROMAMBA_WIN_SHA256}" micromamba.exe
    chmod +x "${WORK_DIR}/downloads/micromamba.exe"
    log "Installing conda-forge LLVM Flang ${FLANG_WIN_VERSION} into ${FLANG_ROOT_CMAKE}"
    "${WORK_DIR}/downloads/micromamba.exe" create -y -p "${FLANG_ROOT_CMAKE}" \
        --override-channels -c conda-forge \
        "flang_win-64=${FLANG_WIN_VERSION}" \
        "llvm-openmp-fortran=${FLANG_WIN_VERSION}"
    "${FC_POSIX}" --version | head -1 | grep -q "flang version ${FLANG_WIN_VERSION}" ||
        die "after installing Flang ${FLANG_WIN_VERSION}, FC=${FC} reports: $("${FC_POSIX}" --version | head -1)"
}

# ---------------------------------------------------------------------------------------------------------------------
# The libraries
# ---------------------------------------------------------------------------------------------------------------------
install_openblas_windows() {
    local archive="OpenBLAS-${OPENBLAS_WIN_VERSION}-x64.zip"
    fetch "${OPENBLAS_WIN_URL}" "${OPENBLAS_WIN_SHA256}" "${archive}"
    log "Installing prebuilt OpenBLAS ${OPENBLAS_WIN_VERSION}"
    local extract_dir="${WORK_DIR}/src/openblas-${OPENBLAS_WIN_VERSION}"
    rm -rf "${extract_dir}"
    mkdir -p "${extract_dir}"
    if command -v unzip > /dev/null; then
        unzip -q "${WORK_DIR}/downloads/${archive}" -d "${extract_dir}"
    else
        python -m zipfile -e "${WORK_DIR}/downloads/${archive}" "${extract_dir}"
    fi
    mkdir -p "${PREFIX_POSIX}/bin" "${PREFIX_POSIX}/lib" "${PREFIX_POSIX}/include"
    cp "${extract_dir}/bin/libopenblas.dll" "${PREFIX_POSIX}/bin/"
    cp "${extract_dir}/lib/libopenblas.lib" "${PREFIX_POSIX}/lib/libopenblas.lib"
    # CMake's FindBLAS (BLA_VENDOR=OpenBLAS) searches for openblas.lib when CMAKE_FIND_LIBRARY_PREFIXES is empty on MSVC.
    cp "${extract_dir}/lib/libopenblas.lib" "${PREFIX_POSIX}/lib/openblas.lib"
    cp "${extract_dir}"/include/*.h "${PREFIX_POSIX}/include/"
}

build_zlib() {
    fetch "${ZLIB_URL}" "${ZLIB_SHA256}" "zlib-${ZLIB_VERSION}.tar.gz"
    unpack "zlib-${ZLIB_VERSION}.tar.gz" "zlib-${ZLIB_VERSION}"
    log "Building zlib ${ZLIB_VERSION}"
    cmake_build -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DZLIB_BUILD_EXAMPLES=OFF
    # zlib's CMake build installs a static library too. Remove it so nothing links zlib statically by accident.
    rm -f "${PREFIX_POSIX}"/lib/libz.a "${PREFIX_POSIX}"/lib/zlibstatic.lib "${PREFIX_POSIX}"/lib/zs.lib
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
        -DHDF5_ROOT="${PREFIX_CMAKE}" \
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
        -DCMAKE_Fortran_COMPILER="${FC_CMAKE}" \
        -DnetCDF_DIR="${PREFIX_CMAKE}/lib/cmake/netCDF" \
        -DENABLE_TESTS=OFF \
        -DBUILD_EXAMPLES=OFF \
        -DENABLE_DOXYGEN=OFF
}

build_fftw() {
    fetch "${FFTW_URL}" "${FFTW_SHA256}" "fftw-${FFTW_VERSION}.tar.gz"
    unpack "fftw-${FFTW_VERSION}.tar.gz" "fftw-${FFTW_VERSION}"
    log "Building FFTW ${FFTW_VERSION}"
    if [ "${IS_WINDOWS}" -eq 1 ]; then
        local fftw_simd=()
        if [ "${ARCH}" = "x86_64" ]; then
            fftw_simd+=(-DENABLE_SSE2=ON)
        fi
        cmake_build \
            -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
            -DBUILD_TESTS=OFF \
            -DDISABLE_FORTRAN=ON \
            ${fftw_simd[@]+"${fftw_simd[@]}"}
    else
        # Only instruction sets every CPU of the architecture has: SSE2 is part of x86_64 itself. The wheels must run on
        # any CPU, so no AVX.
        local simd=()
        if [ "${ARCH}" = "x86_64" ]; then
            simd+=(--enable-sse2)
        fi
        ./configure --prefix="${PREFIX_POSIX}" --enable-shared --disable-static --disable-fortran ${simd[@]+"${simd[@]}"} \
            CC="${CC}" CFLAGS="-O3 -fPIC ${CFLAGS:-}"
        make -j"${NPROC}"
        make install
    fi
}

build_shtools() {
    fetch "${SHTOOLS_URL}" "${SHTOOLS_SHA256}" "SHTOOLS-${SHTOOLS_VERSION}.tar.gz"
    unpack "SHTOOLS-${SHTOOLS_VERSION}.tar.gz" "SHTOOLS-${SHTOOLS_VERSION}"
    log "Building SHTOOLS ${SHTOOLS_VERSION}"
    if [ "${IS_WINDOWS}" -eq 1 ]; then
        cp "${ROOT_DIR}/buildscripts/shtools/CMakeLists.txt" ./CMakeLists.txt
        cmake -G Ninja -S . -B build \
            -DCMAKE_BUILD_TYPE=Release \
            -DCMAKE_INSTALL_PREFIX="${PREFIX_CMAKE}" \
            -DCMAKE_INSTALL_LIBDIR=lib \
            -DCMAKE_Fortran_COMPILER="${FC_CMAKE}"
        cmake --build build --config Release --parallel "${NPROC}"
        cmake --install build --config Release
    else
        local flags="-fPIC -O3 -ffast-math"
        local omp_flags="-fopenmp"
        case "$(basename "${FC_POSIX}")" in
            *flang*) ;;
            ifx* | ifort*) omp_flags="-qopenmp" ;;
            *)             flags="${flags} -std=gnu" ;;
        esac
        # SHTOOLS's Makefile builds the serial and OpenMP static libraries. Only the libraries, modules and header are
        # installed; its install target would also copy about 40 MB of examples and data files.
        make -j"${NPROC}" F95="${FC_POSIX}" F95FLAGS="${flags}" fortran
        make -j"${NPROC}" F95="${FC_POSIX}" F95FLAGS="${flags}" OPENMPFLAGS="${omp_flags}" fortran-mp
        mkdir -p "${PREFIX_POSIX}/lib" "${PREFIX_POSIX}/include"
        cp lib/libSHTOOLS.a lib/libSHTOOLS-mp.a "${PREFIX_POSIX}/lib/"
        cp include/*.mod include/*.h "${PREFIX_POSIX}/include/"
    fi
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
elif [ "${IS_WINDOWS}" -eq 1 ]; then
    install_flang_windows
fi

signature="$(
    {
        cat "${SCRIPT_PATH}"
        if [ "${IS_WINDOWS}" -eq 1 ]; then
            cat "${ROOT_DIR}/buildscripts/shtools/CMakeLists.txt"
        fi
        echo "${OS} ${ARCH}"
        "${FC_POSIX}" --version | head -1
        echo "${MACOSX_DEPLOYMENT_TARGET:-}"
    } | if command -v sha256sum > /dev/null; then sha256sum; else shasum -a 256; fi | cut -d' ' -f1
)"

if [ -f "${PREFIX_POSIX}/.build-signature" ] && [ "$(cat "${PREFIX_POSIX}/.build-signature")" = "${signature}" ]; then
    log "Dependencies in ${PREFIX_CMAKE} are up to date"
    exit 0
fi

# Rebuild from scratch. Only empty PREFIX if this script created it, so that a mistyped PREFIX can't delete anything else.
if [ -d "${PREFIX_POSIX}" ] && [ -n "$(ls -A "${PREFIX_POSIX}")" ]; then
    [ -f "${PREFIX_POSIX}/.swiftest-deps" ] || die "${PREFIX_CMAKE} is not empty and was not created by this script; refusing to delete it"
    log "Dependencies in ${PREFIX_CMAKE} are out of date; rebuilding"
    find "${PREFIX_POSIX}" -mindepth 1 -delete
fi
mkdir -p "${PREFIX_POSIX}"
touch "${PREFIX_POSIX}/.swiftest-deps"

log "Building dependencies into ${PREFIX_CMAKE} with CC=${CC}, FC=${FC_CMAKE} ($("${FC_POSIX}" --version | head -1))"
if [ "${IS_WINDOWS}" -eq 1 ]; then
    install_openblas_windows
fi
build_zlib
build_hdf5
build_netcdf_c
build_netcdf_fortran
build_fftw
build_shtools

echo "${signature}" > "${PREFIX_POSIX}/.build-signature"
log "Dependencies are installed in ${PREFIX_CMAKE}"
