# LIPAD unit tests

Fortran tests for the LIPAD (Lagrangian Integrator for Planetary Accretion and Dynamics) prototype in `src/lipad`. They build against an existing Swiftest build tree:

```sh
tests/lipad/run_lipad_tests.sh path/to/build
```

| Program | What it checks |
|---|---|
| `test_lipad_nbody.f90` | `lipad_pl` pairwise accelerations against a brute-force sum in which sub-embryo/tracer and tracer/tracer pairs do not interact; that LIPAD reduces to SyMBA when `GMEMBRYO = 0`; the `lpair_gravity` and `collision_radius` hooks; disk-field mass conservation, agreement with a direct evaluation of the orbit fractions, and that no stale values remain after tracers move. |
| `verify_lipad_kernels.f90` | Each physics kernel against the original LIPAD routine it replaces: gravitational focusing, fragment parameters, the fragment mass distribution (both value by value and with a two-sample Kolmogorov-Smirnov test), the gas drag coefficient, and the orbit-averaged radial distribution. |

`lipad_ref_*.f` are routines extracted from LIPAD's `swift_lipadBC.f` (Levison, Duncan & Thommes 2012; GPL version 3), used only as references. They need the include files of the original codes, located through `LIPAD_SRC` (default `~/git/LIPAD`) and `SWIFT_SRC` (default `~/git/SWIFT_P`). If those are not present, the kernel comparison is skipped.
