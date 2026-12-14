# LIPAD unit tests

Fortran tests for the LIPAD (Lagrangian Integrator for Planetary Accretion and Dynamics) prototype in `src/lipad`. They build against an existing Swiftest build tree:

```sh
tests/lipad/run_lipad_tests.sh path/to/build
```

| Program | What it checks |
|---|---|
| `test_lipad_nbody.f90` | `lipad_pl` pairwise accelerations against a brute-force sum over the pairs that Swiftest's pair rule (`swiftest_util_pair_interacts` with `GMfull = GMEMBRYO`) lets interact, so sub-embryo/tracer and tracer/tracer pairs do not; that LIPAD reduces to SyMBA when `GMEMBRYO = 0`; that the rule matches LIPAD's classes; the `collision_radius` hook; the potential energy over the interacting pairs; disk-field mass conservation, agreement with a direct evaluation of the orbit fractions, and that no stale values remain after tracers move. |
| `verify_lipad_kernels.f90` | Each physics kernel against the original LIPAD routine it replaces: gravitational focusing, fragment parameters, the fragment mass distribution (both value by value and with a two-sample Kolmogorov-Smirnov test), the gas drag coefficient, the orbit-averaged radial distribution, and the gas drag acceleration (`a_drag1`) assembled from the gas kernels as `lipad_gas_drag_system` does. |

`lipad_ref_*.f` are routines extracted from LIPAD's `swift_lipadBC.f` (Levison, Duncan & Thommes 2012; GPL version 3), used only as references. They need the include files of the original codes, located through `LIPAD_SRC` (default `~/git/LIPAD`) and `SWIFT_SRC` (default `~/git/SWIFT_P`). If those are not present, the kernel comparison is skipped. LIPAD does not ship `DRAG5.inc`, so the extracted `a_drag1` declares its one variable (`ldfast`) in place of the include, and the gaps in the gas disk are switched off by stubs in `lipad_ref_stubs.f`. LIPAD's particle-mesh routines (`lipad_ref_pm.f`) use single-precision constants in places, so the test script compiles that file with default reals promoted to double precision; otherwise the force differs from the kernels' by about 3e-7 of its size. The same is done for the Bondi capture radius (`lipad_ref_bondi.f`), whose exponent 0.65 is a default-real constant.
