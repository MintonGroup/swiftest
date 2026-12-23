#!/usr/bin/env bash
# Build Swiftest with LLVM Flang (conda-forge) in a manylinux_2_28 container and run the test suite.
#
# Used by .github/workflows/flang_linux.yml and by buildscripts/ci_local.sh, so the two run the same steps. Run from the
# repository root, as root, inside quay.io/pypa/manylinux_2_28_x86_64. conda-forge has no LLVM Flang for linux-aarch64,
# so on an arm64 machine the container runs emulated.
#
# Phases (default: all):
#   toolchain  install LLVM Flang, Clang and OpenMP into $FLANG_ENV with micromamba, and build omp_lib.mod
#   deps       build the native dependencies (FFTW, SHTOOLS) into $PREFIX with buildscripts/build_wheel_deps.sh
#   test       build Swiftest with Flang and run the test suite
#
# Environment:
#   FLANG_ENV  conda environment for the toolchain (default: /opt/flang)
#   PREFIX     where the native dependencies are installed (default: build/flang-deps/prefix)
#   PYTEST_WORKERS  pytest-xdist workers (default: 2)
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"
FLANG_ENV="${FLANG_ENV:-/opt/flang}"
export PREFIX="${PREFIX:-${ROOT_DIR}/build/flang-deps/prefix}"
PYTEST_WORKERS="${PYTEST_WORKERS:-2}"
MICROMAMBA_VERSION="2.10.0-0"

ARCH="$(uname -m)"
case "${ARCH}" in
    x86_64)
        CONDA_SUBDIR="linux-64"
        # sha256 of the conda-forge package micromamba-${MICROMAMBA_VERSION}.tar.bz2, as conda-forge lists it
        MICROMAMBA_SHA256="9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b"
        ;;
    *) echo "conda-forge has LLVM Flang for linux-64 only; run this in an x86_64 container, not ${ARCH}" >&2; exit 2 ;;
esac
TRIPLE="${ARCH}-conda-linux-gnu"

# micromamba lives in the container, not in FLANG_ENV, so a new container that reuses a cached FLANG_ENV volume must
# fetch it again before it can activate the toolchain. It comes from its conda-forge package, which never changes once
# uploaded: the standalone binaries of mamba-org/micromamba-releases can be regenerated under the same tag (2.10.0-0
# was, on 2026-12-18), which breaks a checksum of the binary.
ensure_micromamba() {
    if ! command -v micromamba > /dev/null; then
        local pkg
        pkg="$(mktemp -d)/micromamba.tar.bz2"
        curl -fsSL --retry 5 -o "${pkg}" \
            "https://conda.anaconda.org/conda-forge/${CONDA_SUBDIR}/micromamba-${MICROMAMBA_VERSION}.tar.bz2"
        echo "${MICROMAMBA_SHA256}  ${pkg}" | sha256sum -c -
        tar -xjf "${pkg}" -C /usr/local bin/micromamba
        rm -f "${pkg}"
        chmod +x /usr/local/bin/micromamba
    fi
}

# micromamba's shell hook reads unset variables, so source the activation script without set -u
activate_toolchain() {
    ensure_micromamba
    set +u
    # shellcheck disable=SC1091
    source "${FLANG_ENV}/activate-swiftest.sh"
    set -u
}

phase_toolchain() {
    if [ -f "${FLANG_ENV}/.swiftest-toolchain-ok" ]; then
        echo "LLVM Flang toolchain already installed in ${FLANG_ENV}"
        return
    fi
    # Clear what an interrupted install left behind (FLANG_ENV may be a mounted volume, so keep the directory itself)
    if [ -d "${FLANG_ENV}" ] && [ "${FLANG_ENV}" != "/" ]; then
        find "${FLANG_ENV}" -mindepth 1 -delete
    fi
    ensure_micromamba
    micromamba create -y -p "${FLANG_ENV}" -c conda-forge --override-channels \
        "flang_${CONDA_SUBDIR}>=19" \
        "clang_${CONDA_SUBDIR}>=19" \
        "clangxx_${CONDA_SUBDIR}>=19" \
        llvm-openmp \
        openblas \
        "cmake>=3.24,<4" \
        curl \
        ninja \
        pkg-config

    cat > "${FLANG_ENV}/activate-swiftest.sh" << EOF
# Populate HOST/BUILD before conda activation so activate-flang_${CONDA_SUBDIR}.sh resolves ${TRIPLE}-flang even
# without gcc_${CONDA_SUBDIR} installed.
export HOST="${TRIPLE}"
export BUILD="${TRIPLE}"
eval "\$(micromamba shell hook -s bash)"
micromamba activate "${FLANG_ENV}"

# Clear conda-forge packaging flags that restrict CMake find_package() to ${FLANG_ENV} (which would hide /opt/python
# and \$PREFIX) or pass gfortran/packaging flags into builds.
unset CMAKE_ARGS CMAKE_PREFIX_PATH CPPFLAGS CFLAGS CXXFLAGS FFLAGS FORTRANFLAGS \\
      DEBUG_CFLAGS DEBUG_CXXFLAGS DEBUG_FFLAGS DEBUG_FORTRANFLAGS

for tool in FC:flang CC:clang CXX:clang++; do
    var="\${tool%%:*}"
    name="\${tool#*:}"
    if [ ! -x "\${!var:-}" ]; then
        if [ -x "${FLANG_ENV}/bin/${TRIPLE}-\${name}" ]; then
            export "\${var}=${FLANG_ENV}/bin/${TRIPLE}-\${name}"
        else
            export "\${var}=${FLANG_ENV}/bin/\${name}"
        fi
    fi
done

export CMAKE_POLICY_VERSION_MINIMUM="3.5"
export OPENMPFLAGS="-fopenmp"
export LDFLAGS="-L${FLANG_ENV}/lib -Wl,-rpath,${FLANG_ENV}/lib"
export LD_LIBRARY_PATH="${FLANG_ENV}/lib:\${LD_LIBRARY_PATH:-}"
EOF

    activate_toolchain
    echo "FC=${FC}"
    echo "CC=${CC}"
    echo "CXX=${CXX}"
    "${FC}" --version
    "${CC}" --version
    cmake --version

    # conda-forge builds llvm-openmp on Linux without flang to avoid a bootstrap cycle, so omp_lib.mod is not
    # pre-packaged on Linux yet (unlike llvm-openmp-fortran on win-64). Compile omp_lib.F90 from the matching LLVM
    # release tag directly into Flang's intrinsic module directory, and align the <arch>-conda-linux-gnu target-triple
    # resource subdirectories with <arch>-unknown-linux-gnu.
    local res_dir flang_ver intrinsic_mod_dir
    res_dir="$("${FC}" -print-resource-dir)"
    if [ -d "${res_dir}/lib/${ARCH}-unknown-linux-gnu" ] && [ ! -e "${res_dir}/lib/${TRIPLE}" ]; then
        ln -s "${ARCH}-unknown-linux-gnu" "${res_dir}/lib/${TRIPLE}"
    fi
    if [ -d "${res_dir}/finclude/flang/${ARCH}-unknown-linux-gnu" ] && [ ! -e "${res_dir}/finclude/flang/${TRIPLE}" ]; then
        ln -s "${ARCH}-unknown-linux-gnu" "${res_dir}/finclude/flang/${TRIPLE}"
    fi
    flang_ver="$("${FC}" --version | head -1 | sed -E 's/.*flang version ([0-9]+\.[0-9]+\.[0-9]+).*/\1/')"
    intrinsic_mod_dir="$(dirname "$(find "${FLANG_ENV}" -name '__fortran_builtins.mod' | head -1)")"
    echo "Building omp_lib.mod for LLVM ${flang_ver} into ${intrinsic_mod_dir}"
    curl -fsSL --retry 5 \
        "https://raw.githubusercontent.com/llvm/llvm-project/llvmorg-${flang_ver}/openmp/module/omp_lib.F90.var" |
        sed -e 's/@LIBOMP_OMP_YEAR_MONTH@/201611/g' \
            -e 's/@LIBOMP_VERSION_MAJOR@/5/g' \
            -e 's/@LIBOMP_VERSION_MINOR@/0/g' \
            -e 's/@LIBOMP_VERSION_BUILD@/20140926/g' \
            -e 's/@LIBOMP_BUILD_DATE@/No_Timestamp/g' \
            > /tmp/omp_lib.F90
    (cd "${intrinsic_mod_dir}" && "${FC}" -c /tmp/omp_lib.F90 -o /tmp/omp_lib.o)
    rm -f /tmp/omp_lib.F90 /tmp/omp_lib.o

    # Verify Fortran + OpenMP compilation, linking, and runtime execution up front.
    cat > /tmp/smoke_flang_omp.f90 << 'EOF'
program smoke_flang_omp
  use omp_lib
  implicit none
  integer :: i, s
  s = 0
  !$omp parallel do reduction(+:s)
  do i = 1, 10
    s = s + i
  end do
  !$omp end parallel do
  if (s /= 55) stop 1
  print *, "Flang OpenMP smoke test ok, max_threads =", omp_get_max_threads(), "sum =", s
end program smoke_flang_omp
EOF
    # shellcheck disable=SC2086
    "${FC}" -O3 -fopenmp /tmp/smoke_flang_omp.f90 ${LDFLAGS} -o /tmp/smoke_flang_omp
    /tmp/smoke_flang_omp
    rm -f /tmp/smoke_flang_omp.f90 /tmp/smoke_flang_omp
    touch "${FLANG_ENV}/.swiftest-toolchain-ok"
}

activate() {
    activate_toolchain
    export LD_LIBRARY_PATH="${PREFIX}/lib:${LD_LIBRARY_PATH}"
}

phase_deps() {
    activate
    mkdir -p "${PREFIX}"
    buildscripts/build_wheel_deps.sh
}

phase_test() {
    activate
    export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
    export CMAKE_PREFIX_PATH="${PREFIX};${FLANG_ENV}"
    export FFTW3_HOME="${PREFIX}"
    export SHTOOLS_HOME="${PREFIX}"
    local pybin="/opt/python/cp313-cp313/bin"
    export PATH="${pybin}:${PATH}"
    "${pybin}/python" -m pip install --upgrade pip
    "${pybin}/python" -m pip install pytest pytest-xdist pytest-rerunfailures
    "${pybin}/python" -m pip install -v ".[all]" \
        --config-settings=cmake.define.MACHINE_CODE_VALUE=generic \
        --config-settings=cmake.define.USE_COARRAY=OFF

    # Run a copy of the tests outside the source tree so the installed package, not ./swiftest, is imported
    rm -rf /tmp/swiftest_test_root
    mkdir -p /tmp/swiftest_test_root
    cp -r "${ROOT_DIR}/tests" "${ROOT_DIR}/examples" /tmp/swiftest_test_root/
    cd /tmp
    "${pybin}/python" -m pytest -v -n "${PYTEST_WORKERS}" --dist worksteal -m "not live_horizons" /tmp/swiftest_test_root/tests
}

phases=("$@")
[ "${#phases[@]}" -gt 0 ] || phases=(toolchain deps test)
for phase in "${phases[@]}"; do
    case "${phase}" in
        toolchain) phase_toolchain ;;
        deps) phase_deps ;;
        test) phase_test ;;
        *) echo "unknown phase: ${phase}" >&2; exit 2 ;;
    esac
done
