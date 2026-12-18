#!/usr/bin/env bash
# Run the GitHub Actions CI jobs locally, on macOS (Apple silicon) with Docker, before pushing.
#
# Usage: buildscripts/ci_local.sh [options] [JOB|GROUP ...]
#
# Jobs (each mirrors a CI job; the container jobs run the same scripts as CI, from buildscripts/ci/):
#   lint                 ruff check + mypy, as in lint.yml
#   docs                 a quick Sphinx build (gallery examples not run), failing on any warning; Read the Docs runs
#                        the full build on every pull request
#   pytest               the test suite on the development build (.venv) with OMP_NUM_THREADS = 1, 2 and all cores,
#                        to catch results that depend on the thread count
#   stress               the test suite with more pytest workers than cores, as on a busy 2-4 vCPU CI runner, to
#                        catch tests that depend on timing or machine load
#   wheel-macos          cibuildwheel macOS arm64 wheel + full test suite + Mach-O audit (build_wheels.yml, macos-latest)
#   wheel-linux-aarch64  cibuildwheel manylinux aarch64 wheel + full test suite in Docker (ubuntu-24.04-arm), native
#   wheel-linux-x86_64   the same for x86_64 (ubuntu-latest), emulated by Docker: slow
#   flang                LLVM Flang build + test suite in manylinux_2_28 x86_64 (flang_linux.yml); conda-forge has no
#                        Flang for linux-aarch64, so on Apple silicon Docker emulates x86_64 (about half speed)
#   coarray              gfortran + OpenCoarrays build + Coarray tests in ubuntu:24.04 (coarray_linux.yml)
#   sdist                build the sdist and install it in ubuntu:24.04 with system libraries (build_wheels.yml)
#   min-versions         a wheel tested on Python 3.11 with every dependency at its lower bound (build_wheels.yml), native
#
# Groups:
#   quick (default)      lint docs pytest stress
#   full                 quick + wheel-macos wheel-linux-aarch64 flang coarray sdist min-versions
#   all                  full + wheel-linux-x86_64
#
# Windows is not covered: its wheels are x64 only (*-win_arm64 is skipped) and need a Windows x64 machine.
#
# Options:
#   --all-pythons   build every wheel CI builds (cp311-abi3, cp314t, cp315t, with the full suite on cp313), not just
#                   cp313 with the full suite
#   --no-build      pytest/stress: test the current .venv build instead of rebuilding it first
#   --stop          stop at the first failing job (default: run every job and report)
#   --list          list the jobs and exit
#
# Each job's output goes to build/ci-local/logs/<job>.log; a summary is printed at the end. Container jobs build from a
# copy of the working tree (tracked files plus untracked files that are not ignored, so uncommitted changes are
# included) in build/ci-local/src/<job>, and keep their dependency builds in Docker volumes named swiftest-ci-*, so
# later runs skip them. Remove those volumes (docker volume ls) to start from scratch.
set -uo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}" || exit 2
WORK="${ROOT_DIR}/build/ci-local"
LOGS="${WORK}/logs"
ALL_PYTHONS=0
NO_BUILD=0
STOP=0
NCPU="$(sysctl -n hw.ncpu 2> /dev/null || nproc)"
ALL_JOBS="lint docs pytest stress wheel-macos wheel-linux-aarch64 wheel-linux-x86_64 flang coarray sdist min-versions"
GFORTRAN_MACOS="/usr/local/gfortran/bin/gfortran"

log() { printf '%s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 2; }

# ---------------------------------------------------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------------------------------------------------
dev_python() {
    if [ -n "${VIRTUAL_ENV:-}" ] && [ -x "${VIRTUAL_ENV}/bin/python" ]; then
        echo "${VIRTUAL_ENV}/bin/python"
    elif [ -x "${ROOT_DIR}/.venv/bin/python" ]; then
        echo "${ROOT_DIR}/.venv/bin/python"
    else
        return 1
    fi
}

# The cibuildwheel version the build_wheels workflow pins
cibw_version() {
    sed -nE 's#.*uses: pypa/cibuildwheel@v([0-9.]+).*#\1#p' .github/workflows/build_wheels.yml | head -1
}

# Version for setuptools_scm, which cannot see the git history from a copy of the source
scm_version() {
    uvx --quiet --from setuptools-scm python -m setuptools_scm 2> /dev/null | tail -1
}

# Copy the working tree (tracked + untracked-but-not-ignored files) to build/ci-local/src/<name>; prints the path
stage_source() {
    local dest="${WORK}/src/$1"
    mkdir -p "${dest}"
    git ls-files -z --cached --others --exclude-standard |
        rsync -a --delete --from0 --files-from=- --filter='P build/' ./ "${dest}/"
    # --delete with --files-from removes nothing, so drop files that left the tree since the last run
    (cd "${dest}" && find . -path ./build -prune -o -type f -print | sed 's#^\./##' | sort) > "${WORK}/staged.txt"
    git ls-files --cached --others --exclude-standard | sort > "${WORK}/tree.txt"
    comm -23 "${WORK}/staged.txt" "${WORK}/tree.txt" | (cd "${dest}" && while IFS= read -r f; do rm -f "$f"; done)
    echo "${dest}"
}

docker_ready() {
    docker info > /dev/null 2>&1 || { log "Docker is not running"; return 1; }
}

docker_arch() {
    docker info --format '{{.Architecture}}' 2> /dev/null
}

# Docker memory in GB, rounded down
docker_mem_gb() {
    echo $(($(docker info --format '{{.MemTotal}}' 2> /dev/null || echo 0) / 1073741824))
}

# ---------------------------------------------------------------------------------------------------------------------
# Jobs
# ---------------------------------------------------------------------------------------------------------------------
job_lint() {
    uvx ruff check swiftest tests && uvx mypy swiftest
}

job_docs() {
    dev_build || return 1
    local py
    py="$(dev_python)"
    if command -v uv > /dev/null; then
        uv pip install -q --python "${py}" -r docs/requirements.txt || return 1
    else
        "${py}" -m pip install -q -r docs/requirements.txt || return 1
    fi
    rm -rf "${WORK}/docs-html"
    # plot_gallery=0 builds the gallery pages without running the examples, which take most of a full build's time
    (cd docs && "${py}" -m sphinx -b html -D plot_gallery=0 -W --keep-going -q -j auto . "${WORK}/docs-html")
}

dev_build() {
    local py
    py="$(dev_python)" || { log "No development virtual environment: activate one or create .venv"; return 1; }
    [ "${NO_BUILD}" -eq 1 ] && return 0
    log "Rebuilding the development install in $(dirname "$(dirname "${py}")")"
    "${py}" -m pip install -ve . > "${WORK}/dev_build.log" 2>&1 || { tail -40 "${WORK}/dev_build.log"; return 1; }
}

job_pytest() {
    dev_build || return 1
    local py rc=0 nt
    py="$(dev_python)"
    for nt in 1 2 "${NCPU}"; do
        log "=== OMP_NUM_THREADS=${nt}"
        OMP_NUM_THREADS="${nt}" "${py}" -m pytest -q -n 4 --dist worksteal tests || rc=1
    done
    return "${rc}"
}

job_stress() {
    dev_build || return 1
    local py rc=0 i workers mem_gb
    py="$(dev_python)"
    # Twice as many workers as cores, twice, so every test runs on an oversubscribed machine; at most one worker per
    # 2 GB of memory, since some tests peak near 3 GB
    mem_gb=$(($(sysctl -n hw.memsize 2> /dev/null || echo 17179869184) / 1073741824))
    workers=$((2 * NCPU))
    [ "${workers}" -gt "$((mem_gb / 2))" ] && workers=$((mem_gb / 2))
    for i in 1 2; do
        log "=== pass ${i}: ${workers} workers on ${NCPU} cores"
        "${py}" -m pytest -q -n "${workers}" --dist worksteal tests || rc=1
    done
    return "${rc}"
}

# cibuildwheel selection: every identifier for the platform and architecture, or just cp313 (which runs the full suite).
# $1: platform (macos, linux), $2: arch (arm64, aarch64, x86_64), $3: identifier suffix (macosx_arm64, ...)
wheel_select_args() {
    if [ "${ALL_PYTHONS}" -eq 1 ]; then
        echo "--platform $1 --archs $2"
    else
        echo "--only cp313-$3"
    fi
}

job_wheel_macos() {
    if ! "${GFORTRAN_MACOS}" --version > /dev/null 2>&1; then
        log "The wheels are built with the pinned gfortran in /usr/local/gfortran, which is not installed."
        log "Install it once (it does not touch Homebrew's gfortran):"
        log "  $(sed -nE 's/^GFORTRAN_MACOS_URL="(.*)"/\1/p' buildscripts/build_wheel_deps.sh)"
        log "Open the .dmg and run gfortran.pkg."
        return 1
    fi
    local src version
    src="$(stage_source wheel-macos)"
    version="$(scm_version)"
    rm -rf "${src}/wheelhouse"
    # shellcheck disable=SC2046
    (cd "${src}" && SETUPTOOLS_SCM_PRETEND_VERSION="${version}" \
        uvx --from "cibuildwheel==$(cibw_version)" cibuildwheel \
        $(wheel_select_args macos arm64 macosx_arm64) --output-dir wheelhouse) || return 1
    local expect=""
    [ "${ALL_PYTHONS}" -eq 1 ] && expect="--expect-abi3-and-free-threaded"
    # shellcheck disable=SC2086
    /usr/bin/python3 buildscripts/ci/audit_macos_wheels.py "${src}/wheelhouse" ${expect}
}

job_wheel_linux() {
    local arch="$1" src version mem workers
    docker_ready || return 1
    src="$(stage_source "wheel-linux-${arch}")"
    version="$(scm_version)"
    rm -rf "${src}/wheelhouse"
    # The Linux runners have 4 vCPUs and 16 GB. Pin the container to 4 CPUs, so timing-sensitive tests see the same
    # contention as on CI; the full suite runs -n auto --maxprocesses 4, and tests peak at up to ~3 GB each.
    mem="$(docker_mem_gb)"
    workers=4
    [ "${mem}" -lt 14 ] && workers=2
    [ "${workers}" -lt 4 ] && log "Docker has ${mem} GB of memory: running the suite on ${workers} workers (raise it to 14 GB or more for CI's 4)"
    # shellcheck disable=SC2046
    (cd "${src}" &&
        SETUPTOOLS_SCM_PRETEND_VERSION="${version}" \
        PYTEST_XDIST_AUTO_NUM_WORKERS="${workers}" \
        CIBW_ENVIRONMENT_PASS_LINUX="SETUPTOOLS_SCM_PRETEND_VERSION PYTEST_XDIST_AUTO_NUM_WORKERS" \
        CIBW_CONTAINER_ENGINE="docker; create_args: --cpuset-cpus=0-3 --volume swiftest-ci-deps-linux-${arch}:/opt/swiftest-deps" \
        uvx --from "cibuildwheel==$(cibw_version)" cibuildwheel \
        $(wheel_select_args linux "${arch}" "manylinux_${arch}") --output-dir wheelhouse)
}

# Run a buildscripts/ci script in a container. $1: image, $2: docker platform arch, $3: source copy name, then the
# docker run options up to "--", then the command.
run_in_container() {
    local image="$1" arch="$2" name="$3"
    shift 3
    local opts=()
    while [ "$#" -gt 0 ] && [ "$1" != "--" ]; do
        opts+=("$1")
        shift
    done
    shift
    docker_ready || return 1
    local src
    src="$(stage_source "${name}")"
    docker run --rm --platform "linux/${arch}" \
        -e SETUPTOOLS_SCM_PRETEND_VERSION="$(scm_version)" \
        -v "${src}:/src" -w /src "${opts[@]}" "${image}" "$@"
}

job_flang() {
    local arch=x86_64
    local mem
    mem="$(docker_mem_gb)"
    # CI caps the container at 8 GB; leave the Docker VM some room when it only has about that much
    local cap="8g"
    [ "${mem}" -lt 9 ] && cap="$((mem > 1 ? mem - 1 : 1))g"
    run_in_container "quay.io/pypa/manylinux_2_28_${arch}:latest" "${arch}" "flang-${arch}" \
        --memory="${cap}" --memory-swap="${cap}" \
        -v "swiftest-ci-flang-env-${arch}:/opt/flang" \
        -v "swiftest-ci-flang-deps-${arch}:/opt/flang-deps" \
        -e PREFIX=/opt/flang-deps \
        -- bash -c 'git config --global --add safe.directory /src; buildscripts/ci/flang_linux.sh toolchain deps test'
}

job_coarray() {
    local arch
    arch="$(docker_arch)"
    run_in_container ubuntu:24.04 "${arch}" coarray \
        -v "swiftest-ci-coarray-deps-${arch}:/opt/coarray-deps" \
        -e PREFIX=/opt/coarray-deps -e VENV_DIR=/tmp/venv \
        -- buildscripts/ci/coarray_linux.sh deps test
}

job_sdist() {
    local arch sdist_dir
    arch="$(docker_arch)"
    sdist_dir="${WORK}/sdist"
    rm -rf "${sdist_dir}"
    # Built from this checkout, as CI does, so setuptools_scm sees the git history
    uvx --from build pyproject-build --sdist --outdir "${sdist_dir}" . || return 1
    run_in_container ubuntu:24.04 "${arch}" sdist \
        -v "${sdist_dir}:/sdist:ro" \
        -- buildscripts/ci/sdist_linux.sh deps test /sdist
}

# The test suite on Python 3.11 with every dependency at the lower bound pyproject.toml gives it (tools/min_versions.py)
job_min_versions() {
    local dir="${WORK}/min-versions"
    rm -rf "${dir}" && mkdir -p "${dir}/wheel" || return 1
    uv build --wheel --out-dir "${dir}/wheel" || return 1
    "$(dev_python)" tools/min_versions.py horizons plot legacy > "${dir}/constraints.txt" || return 1
    cat "${dir}/constraints.txt"
    uv venv --python 3.11 "${dir}/venv" || return 1
    local wheel
    wheel="$(ls "${dir}"/wheel/*.whl)"
    VIRTUAL_ENV="${dir}/venv" uv pip install --only-binary :all: --constraint "${dir}/constraints.txt" \
        "${wheel}[horizons,plot,legacy]" pytest pytest-xdist || return 1
    # From tests/, so that the installed wheel is imported rather than the checkout's swiftest/
    (cd tests && OMP_NUM_THREADS=1 "${dir}/venv/bin/python" -m pytest -n 4 --dist worksteal -q -p no:cacheprovider .)
}

run_job() {
    case "$1" in
        lint) job_lint ;;
        docs) job_docs ;;
        pytest) job_pytest ;;
        stress) job_stress ;;
        wheel-macos) job_wheel_macos ;;
        wheel-linux-aarch64) job_wheel_linux aarch64 ;;
        wheel-linux-x86_64) job_wheel_linux x86_64 ;;
        flang) job_flang ;;
        coarray) job_coarray ;;
        sdist) job_sdist ;;
        min-versions) job_min_versions ;;
        *) die "unknown job: $1" ;;
    esac
}

# ---------------------------------------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------------------------------------
jobs=()
add_jobs() {
    local j k
    for j in "$@"; do
        for k in "${jobs[@]:-}"; do
            [ "${k}" = "${j}" ] && continue 2
        done
        jobs+=("${j}")
    done
}
while [ "$#" -gt 0 ]; do
    case "$1" in
        --all-pythons) ALL_PYTHONS=1 ;;
        --no-build) NO_BUILD=1 ;;
        --stop) STOP=1 ;;
        --list) printf '%s\n' ${ALL_JOBS}; exit 0 ;;
        -h | --help) sed -n '2,/^set /p' "$0" | sed -e '$d' -e 's/^# \{0,1\}//'; exit 0 ;;
        quick) add_jobs lint docs pytest stress ;;
        full) add_jobs lint docs pytest stress wheel-macos wheel-linux-aarch64 flang coarray sdist min-versions ;;
        all) add_jobs ${ALL_JOBS} ;;
        -*) die "unknown option: $1" ;;
        *)
            case " ${ALL_JOBS} " in
                *" $1 "*) add_jobs "$1" ;;
                *) die "unknown job: $1 (see --list)" ;;
            esac
            ;;
    esac
    shift
done
[ "${#jobs[@]}" -gt 0 ] || add_jobs lint pytest stress

mkdir -p "${LOGS}"
results=()
failed=0
for job in "${jobs[@]}"; do
    logfile="${LOGS}/${job}.log"
    printf '%-22s ' "${job}"
    start=$(date +%s)
    (run_job "${job}") > "${logfile}" 2>&1
    rc=$?
    secs=$(($(date +%s) - start))
    took="$((secs / 60))m$(printf '%02d' $((secs % 60)))s"
    if [ "${rc}" -eq 0 ]; then
        printf 'PASS  %s\n' "${took}"
        results+=("PASS  ${job}  ${took}")
    else
        printf 'FAIL  %s  (%s)\n' "${took}" "${logfile}"
        tail -25 "${logfile}" | sed 's/^/    | /'
        results+=("FAIL  ${job}  ${took}  ${logfile}")
        failed=1
        [ "${STOP}" -eq 1 ] && break
    fi
done

log ""
log "Summary:"
printf '  %s\n' "${results[@]}"
exit "${failed}"
