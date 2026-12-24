#!/usr/bin/env bash
# Run the tests that exercise Swiftest's Python dependencies, with an installed Swiftest, for the job that checks the
# lower bounds pyproject.toml gives them (tools/min_versions.py).
#
# The files skipped here test the Fortran solver's physics. Their results do not depend on the Python libraries, which
# they use only through the same Simulation set-up and output reading that the files run here cover, and the wheel jobs
# run them with current libraries. A new test file runs here unless it is added to this list.
#
# Used by .github/workflows/build_wheels.yml (test_min_versions) and buildscripts/ci_local.sh (min-versions). Run from
# the repository root.
#
# Usage: buildscripts/ci/min_versions.sh PYTHON [PYTEST_ARGS...]
#   PYTHON  interpreter of the environment Swiftest and pytest are installed in
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PYTHON="$1"
shift

SOLVER_PHYSICS=(
    test_accel_total.py
    test_backward_integration.py
    test_cb_spin_torque.py
    test_coarray.py
    test_collision_cascade.py
    test_collision_regime.py
    test_collisions.py
    test_cpu_dispatch.py
    test_dump_cadence_invariance.py
    test_encounter_broadphase.py
    test_encounter_trajectory.py
    test_energy_ledger.py
    test_external_perturbers.py
    test_fast_path.py
    test_fraggle.py
    test_fraggle_generate.py
    test_HG20_cratering.py
    test_ias15.py
    test_kepler_solvers.py
    test_openmp.py
    test_pairwise_gravity.py
    test_radiation.py
    test_radiation_forces.py
    test_regression.py
    test_rigid_body.py
    test_ringmoons.py
    test_rmin.py
    test_rubble_pile.py
    test_spin_evolution.py
    test_tides.py
    test_tp_damping.py
    test_tp_migration.py
    test_tp_physical.py
    test_tu4.py
    test_whm_discard.py
    test_yarkovsky_integrators.py
    test_yarkovsky_luminous.py
    test_yarkovsky_schach.py
    test_yarkovsky_thermal.py
)

ignore=()
for f in "${SOLVER_PHYSICS[@]}"; do
    [ -f "${ROOT_DIR}/tests/${f}" ] || { echo "min_versions.sh: tests/${f} does not exist" >&2; exit 1; }
    ignore+=("--ignore=${f}")
done

# From tests/, so that the installed Swiftest is imported rather than the checkout's swiftest/
cd "${ROOT_DIR}/tests"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
exec "${PYTHON}" -m pytest -n 4 --dist worksteal -q "${ignore[@]}" "$@" .
