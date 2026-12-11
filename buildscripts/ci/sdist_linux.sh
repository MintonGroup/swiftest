#!/usr/bin/env bash
# Install Swiftest from its source distribution with Ubuntu's system libraries and run the smoke tests. This checks that
# the sdist is complete and that the FindSHTOOLS.cmake fallback, which builds SHTOOLS from source when it is not
# installed, works.
#
# Used by .github/workflows/build_wheels.yml (test_source_install) on the runner and by buildscripts/ci_local.sh in an
# ubuntu:24.04 container, so the two run the same steps. Run from the repository root.
#
# Usage: buildscripts/ci/sdist_linux.sh [deps] [test SDIST_DIR]
#   deps   install the system packages (apt)
#   test   install the single swiftest-*.tar.gz in SDIST_DIR into a virtual environment and run tests/test_smoke.py
#
# Environment:
#   VENV_DIR  virtual environment to install into (default: a new temporary directory)
#   PYTHON    interpreter that creates the virtual environment (default: python3)
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"
PYTHON="${PYTHON:-python3}"
SUDO=""
[ "$(id -u)" -eq 0 ] || SUDO="sudo"

phase_deps() {
    export DEBIAN_FRONTEND=noninteractive
    ${SUDO} apt-get update
    ${SUDO} apt-get install -y --no-install-recommends \
        gfortran gcc g++ cmake ninja-build pkg-config make git curl ca-certificates \
        libopenblas-dev liblapack-dev libfftw3-dev \
        python3 python3-venv python3-dev
}

phase_test() {
    local sdist_dir="$1"
    shopt -s nullglob
    local sdists=("${sdist_dir}"/swiftest-*.tar.gz)
    shopt -u nullglob
    if [ "${#sdists[@]}" -ne 1 ]; then
        echo "Expected one sdist archive in ${sdist_dir}, found: ${sdists[*]:-none}" >&2
        ls -la "${sdist_dir}" >&2
        exit 1
    fi
    export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
    local venv="${VENV_DIR:-$(mktemp -d)/venv}"
    [ -x "${venv}/bin/python" ] || "${PYTHON}" -m venv "${venv}"
    "${venv}/bin/python" -m pip install --upgrade pip
    "${venv}/bin/python" -m pip install --no-binary swiftest -v "${sdists[0]}" pytest
    # Run a copy of the smoke tests outside the source tree so the installed package, not ./swiftest, is imported
    local work
    work="$(mktemp -d)"
    cp "${ROOT_DIR}/tests/test_smoke.py" "${work}/test_smoke.py"
    cd "${work}"
    "${venv}/bin/python" -m pytest -v test_smoke.py
}

[ "$#" -gt 0 ] || { echo "usage: $0 [deps] [test SDIST_DIR]" >&2; exit 2; }
while [ "$#" -gt 0 ]; do
    case "$1" in
        deps) phase_deps; shift ;;
        test)
            [ "$#" -ge 2 ] || { echo "test needs the sdist directory" >&2; exit 2; }
            sdist_dir="$(cd "$2" && pwd)"
            (phase_test "${sdist_dir}")
            shift 2
            ;;
        *) echo "unknown phase: $1" >&2; exit 2 ;;
    esac
done
