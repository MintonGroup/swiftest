#!/usr/bin/env bash
# Build Swiftest with USE_COARRAY=ON against gfortran + OpenCoarrays and run the Coarray tests, on Ubuntu 24.04.
#
# Used by .github/workflows/coarray_linux.yml on the runner and by buildscripts/ci_local.sh in an ubuntu:24.04 container,
# so the two run the same steps. Run from the repository root.
#
# Phases (default: all):
#   deps   install the system packages (apt) and build SHTOOLS into $PREFIX
#   test   build Swiftest into a virtual environment and run tests/test_coarray.py
#
# Environment:
#   PREFIX    where SHTOOLS is installed (default: build/coarray-deps/prefix)
#   VENV_DIR  virtual environment to build and test in (default: build/coarray-venv)
#   PYTHON    interpreter that creates the virtual environment (default: python3)
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"
export PREFIX="${PREFIX:-${ROOT_DIR}/build/coarray-deps/prefix}"
VENV_DIR="${VENV_DIR:-${ROOT_DIR}/build/coarray-venv}"
PYTHON="${PYTHON:-python3}"
SUDO=""
[ "$(id -u)" -eq 0 ] || SUDO="sudo"

phase_deps() {
    export DEBIAN_FRONTEND=noninteractive
    ${SUDO} apt-get update
    ${SUDO} apt-get install -y --no-install-recommends \
        gfortran gcc g++ \
        libcoarrays-openmpi-dev libopenmpi-dev openmpi-bin \
        libfftw3-dev libopenblas-dev liblapack-dev \
        cmake ninja-build pkg-config make git curl ca-certificates \
        python3 python3-venv python3-dev
    gfortran --version | head -1
    if [ ! -f "${PREFIX}/lib/libSHTOOLS.a" ]; then
        mkdir -p "${PREFIX}"
        buildscripts/build_shtools.sh
    fi
}

phase_test() {
    export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
    export OMPI_MCA_rmaps_base_oversubscribe=1
    export PRTE_MCA_rmaps_default_mapping_policy=":oversubscribe"
    # With one process Open MPI 4.1 picks the UCX one-sided component, whose MPI_Win_create fails ("invalid window") for
    # OpenCoarrays even in a program that only allocates a coarray. With more processes it picks sm, which works
    export OMPI_MCA_osc="^ucx"
    # Open MPI refuses to start as root unless told it may (the local container runs as root)
    export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
    export SHTOOLS_HOME="${PREFIX}"
    export CMAKE_PREFIX_PATH="${PREFIX}"
    [ -x "${VENV_DIR}/bin/python" ] || "${PYTHON}" -m venv "${VENV_DIR}"
    local py="${VENV_DIR}/bin/python"
    "${py}" -m pip install --upgrade pip
    "${py}" -m pip install pytest
    "${py}" -m pip install -v . \
        --config-settings=cmake.define.USE_COARRAY=ON \
        --config-settings=cmake.define.MACHINE_CODE_VALUE=generic
    # Run outside the source tree so the installed package, not ./swiftest, is imported
    cd /tmp
    "${py}" -m pytest -v "${ROOT_DIR}/tests/test_coarray.py"
}

phases=("$@")
[ "${#phases[@]}" -gt 0 ] || phases=(deps test)
for phase in "${phases[@]}"; do
    case "${phase}" in
        deps) phase_deps ;;
        test) phase_test ;;
        *) echo "unknown phase: ${phase}" >&2; exit 2 ;;
    esac
done
