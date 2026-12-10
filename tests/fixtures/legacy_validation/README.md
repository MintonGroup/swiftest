# Legacy Swift / Swifter validation fixtures

These fixtures are short, canonical runs of the legacy codes **Swift** (Levison & Duncan) and **Swifter**
(Kaufmann). `tests/test_legacy_validation.py` converts each run with `swiftest.Simulation.from_legacy`, which also
migrates the legacy binary output, re-runs it with Swiftest, and compares the two. Coverage is limited to the
features Swiftest shares with the legacy codes: the WHM, RMVS, helio and SyMBA integrators, central body J2/J4,
semi-interacting bodies (GMTINY), perfect mergers, and test particle close encounters. GR and fragmentation are
excluded.

## Scenarios

| scenario | integrator | Swift driver | Swifter driver | exercises |
|---|---|---|---|---|
| `whm_solar_system` | whm | `swift_mvs` | `swifter_whm` | 4 giant planets + 5 test particles |
| `whm_oblate_j2j4` | whm | `swift_mvs` | `swifter_whm` | same, central body J2 = 1e-3, J4 = -1e-5 |
| `helio_solar_system` | helio | `swift_helio` | `swifter_helio` | 4 giant planets + 5 test particles |
| `helio_oblate` | helio | `swift_helio` | `swifter_helio` | same, J2 = 5e-4, J4 = -5e-6 |
| `rmvs_close_encounter` | rmvs | `swift_rmvs3` | `swifter_rmvs` | test particle passes 0.07 R_Hill from a planet |
| `symba_massive_semi` | symba | `swift_symba5` | `swifter_symba` | 7 massive bodies, some below GMTINY; a planet-planet encounter |
| `symba_merger` | symba | `swift_symba5` | `swifter_symba` | 3 bodies → 2 by a perfect merger |
| `symba_tp_encounter` | symba | — | `swifter_symba` | test particle close encounter (Swift's symba5 has no test particles) |
| `symba_oblate` | symba | `swift_symba5` | `swifter_symba` | `helio_oblate`'s bodies under SyMBA (Swift: massive bodies only) |

`scenarios.json` holds every run parameter, the GMTINY value given to each SyMBA run, the comparison tolerances, and
the documented Swift differences. The tests read it directly.

## Provenance and regeneration

The canonical inputs are the Swifter body files `<scenario>/swifter/pl.in` and `tp.in`. Everything else is
written by `generate_fixtures.py`, which:

1. builds Swift out-of-tree from a pristine checkout (`gfortran -O3 -frecursive`, the flags of Swift's `@make`);
2. writes the Swifter `param.in` and the equivalent Swift `param.in`, `pl.in`, `tp.in`, `start.in`;
3. runs both codes and copies `bin.dat`, `mass.bin.dat`, `dump_*.dat` and the discard files into place.

The committed fixtures were produced on macOS 27.2 / arm64 with Homebrew GCC 16.2.0 from Swift `8f81260` and
Swifter `46cfaeb`. The Swifter outputs of the two oblate democratic heliocentric scenarios, `helio_oblate` and
`symba_oblate`, come instead from Swifter's `fix-dh-oblateness-reflex` branch (`46cfaeb` plus the fix described
below), because stock Swifter has the oblateness bug. Re-running the generator with that toolchain reproduces every
file byte for byte.

```sh
# Swifter must already be built (Swifter's Makefile, with gfortran as FORTRAN in Makefile.Defines). On macOS:
cd ~/git/swifter
make all AR=/usr/bin/ar RANLIB=/usr/bin/ranlib \
    CFLAGS="-O3 -w -std=gnu89 -Wno-implicit-function-declaration -Wno-incompatible-function-pointer-types"

cd <swiftest>/tests/fixtures/legacy_validation
python generate_fixtures.py --swift-src ~/git/swift --swifter-src ~/git/swifter
# with ~/git/swifter on fix-dh-oblateness-reflex (or a build of it) for the oblate helio/SyMBA scenarios:
python generate_fixtures.py --swifter-src <patched swifter> --scenario helio_oblate --scenario symba_oblate
```

Swifter's SyMBA driver reads MTINY from standard input, and Swift's from `start.in`. Swifter never writes it to
`param.in`, so `from_legacy` cannot recover it from a Swifter directory: pass `gmtiny=` (a warning reminds you).

## Measured agreement

Over every output frame, the maximum absolute difference in heliocentric position and velocity (simulation units,
AU and AU/yr), with Swiftest built on the same macOS arm64 machine as the fixtures, is:

| scenario | vs Swifter (all frames, REAL8) | vs Swift (final state, `dump_*.dat`) |
|---|---|---|
| `whm_solar_system` | 1e-13 | 4e-15 |
| `whm_oblate_j2j4` | 2e-13 | 2e-15 |
| `helio_solar_system` | 7e-14 | 2e-14 |
| `helio_oblate` | 2e-14 (patched Swifter) | 4e-16 |
| `rmvs_close_encounter` | 5e-14 | 5e-12 (test particle in deep encounter) |
| `symba_massive_semi` | 8e-14 | 1.3e-6 (known difference) |
| `symba_merger` | 5e-15 | 1.3e-2 (known difference) |
| `symba_tp_encounter` | 4e-15 | — |
| `symba_oblate` | 2e-14 (patched Swifter) | 4e-16 |

The tests use 1e-11 throughout, except 1e-10 for the Swift RMVS comparison. In that run the encountering test
particle is so sensitive that a 1-ulp change in its initial position moves its final position by about 1e-13.

The 1e-11 allows for the build platform. On x86_64 (Linux gfortran and LLVM Flang, Windows), Swiftest's test particle
velocities differ from these arm64 fixtures by up to 1.2e-12 in `symba_tp_encounter` and `whm_solar_system`, the same
values on all three toolchains. That is consistent with arm64 compilers fusing multiply-adds by default where
generic x86_64 builds do not; test particles in long or encounter-heavy runs amplify the last-bit differences.
Swift's `bin.dat` stores REAL*4 orbital elements, so frame-by-frame comparisons against it use a relative
tolerance of 2e-5.

## Known differences with Swift, and what caused them

Each difference was traced by rebuilding Swift with a one-line patch (`generate_fixtures.py --build-only
--swift-patch <name>`) and confirming that the difference then vanishes to roundoff.

| scenario | patch | stock Swift vs Swiftest | patched Swift vs Swiftest |
|---|---|---|---|
| `symba_massive_semi` | `ntenc3` | 1.3e-6 | 8.7e-18 |
| `symba_merger` | `ntenc3` + `merge_com` | 1.8e-2 | 1.1e-15 |

### Swift: NTENC / RSHELL inconsistency (`symba5/symba5.inc`)

Swift uses `NTENC = 4` recursion substeps per encounter shell, with `RSHELL = 0.48075`. The source comment says
RSHELL should be about NTENC^(-2/3), and 0.48075 = 3^(-2/3), the ratio for NTENC = 3. Swifter and Swiftest use
NTENC = 3 with the same RSHELL. Swift's inner shells therefore take more substeps than the shell geometry calls for.
That is inconsistent but not wrong, since it only adds accuracy and cost.

### Swift: merged body is not placed at the center of mass (`discard/discard_mass_merge5_mtiny.f`)

On a merger, Swift averages the velocities by mass (conserving momentum) but leaves the remnant at the position of
the more massive parent. The system barycenter therefore jumps by m₂/(m₁+m₂) times the separation. Swifter and
Swiftest place the remnant at the center of mass. This is a defect in Swift.

### Swiftest and Swifter (fixed): spurious oblateness reflex term in helio and SyMBA

In democratic heliocentric coordinates (heliocentric positions, barycentric velocities) the central body's J2/J4
potential depends only on each body's heliocentric position. The kick to a body's barycentric velocity is therefore
just `aobl_i`; the central body's reaction is carried implicitly by the barycentric momenta. Swiftest and Swifter
(`helio_getacch*.f90`, `symba_helio_getacch.f90`, `symba_getacch*.f90`) used to kick by `aobl_i − aobl_cb`. That
central body reflex term belongs only with heliocentric velocities, as in WHM and RMVS. Swift's helio and symba5
routines have always omitted it.

Swiftest now omits it too: helio and SyMBA call `accel_non_spherical_cb(..., lreflex=.false.)`, and WHM and RMVS keep
the default. The same fix for Swifter and Swifter-OMP is on their `fix-dh-oblateness-reflex` branches. Stock Swifter
differs from the fixed codes by up to 4e-7 in planet positions and 9e-7 in test particle positions over these 4-year
runs.

An independent check integrates `helio_oblate` with SciPy DOP853 (rtol 1e-13) in an inertial barycentric frame,
applying the oblateness reaction to the central body explicitly. Maximum planet position error at t = 4:

| run | dt = 0.02 | dt = 0.00125 |
|---|---|---|
| Swift `swift_helio` | 1.2e-7 | **4.8e-10** |
| Swiftest helio (fixed) | 1.2e-7 | **4.8e-10** |
| Swiftest helio before the fix (= Swift + reflex term) | 3.8e-7 | 4.3e-7 |
| Swiftest WHM | 1.4e-8 | 5.7e-11 |

With the reflex term, helio stops converging as dt shrinks; the error is O(m_pl/M_cb). Without it, Swiftest and
Swift agree to roundoff and both converge.

### Swift: output frames can be written one step late

Swift's drivers write a frame when the accumulated time `t = t + dt` reaches `tout`. When `t` lands just below
`tout` because of floating point accumulation, the frame is written one step later. For example, the WHM fixtures
have frames at steps 81, 121 and 161 instead of 80, 120 and 160, at t = 2.025 instead of 2.0. The migrated frames
keep Swift's actual times. Swifter counts integer steps and does not have this problem.
