# Legacy Swift / Swifter validation fixtures

These fixtures are short, canonical runs of the legacy codes **Swift** (Levison & Duncan) and **Swifter**
(Kaufmann). `tests/test_legacy_validation.py` converts each run with `swiftest.Simulation.from_legacy`, which also
migrates the legacy binary output, re-runs it with Swiftest, and compares the two. Coverage is limited to the
features Swiftest shares with the legacy codes: the WHM, RMVS, helio and SyMBA integrators, central body J2/J4, the
heliocentric discard checks, planet hits, semi-interacting bodies (GMTINY), perfect mergers, and test particle close
encounters. GR and fragmentation are excluded.

## Scenarios

Instead of one scenario per feature, a few runs share one designed system (`design_ics.py`): an oblate Sun
(J2 = 5e-4, J4 = -5e-6), the four giant planets, and particles that each have a *role*, placed so that they reach
one specific fate. Every run is 3 years at dt = 0.01 with rmin 0.1, rmax 100, rmaxu 50 and qmin 0.3, so a single
run exercises many code paths, and a failure names the body, and so the feature, that broke.

| role | fate | exercises |
|---|---|---|
| `TP_SURVIVE_7AU` … `_45AU` | active | plain Keplerian drift and kicks at 7–45 AU |
| `TP_RMIN` | `DISCARDED_RMIN` at t = 0.03 | rmin |
| `TP_QMIN` | `DISCARDED_PERI` at t = 0.06 | qmin (CHK_QMIN with CHK_QMIN_RANGE), periapsis tracking |
| `TP_RMAX` | `DISCARDED_RMAX` at t = 2.05 | rmax |
| `TP_RMAXU` | `DISCARDED_RMAXU` at t = 1.51 | rmaxu (unbound) |
| `TP_HIT_JUPITER` | planet hit at t = 1.0 | closest-approach prediction (`DISCARDED_PLR`), RMVS planetocentric periapsis (`DISCARDED_PLQ`), SyMBA test particle collision |
| `TP_ENC_DEEP_SATURN` | active | 0.02 R_Hill pass of Saturn: RMVS inner encounter steps |
| `TP_ENC_SHALLOW_JUPITER` | active | 0.4 R_Hill pass of Jupiter: RMVS outer encounter steps only |
| `EMBRYO` (SyMBA) | active | GM 2e-4 body with a deep Saturn encounter: multi-level SyMBA recursion |
| `PL_SEMI_*` (SyMBA) | active | semi-interacting bodies (GM < GMTINY) |

| scenario | integrator | Swift driver | Swift mode | Swifter driver | bodies |
|---|---|---|---|---|---|
| `whm_discards` | whm | `swift_mvs` | exact | `swifter_whm` | planets + heliocentric-discard particles + planet hit |
| `helio_discards` | helio | `swift_helio` | exact | `swifter_helio` | same as `whm_discards` |
| `rmvs_encounters` | rmvs | `swift_rmvs3` | exact | `swifter_rmvs` | `whm_discards` + the encounter particles |
| `symba_oblate` | symba | `swift_symba5` | exact | `swifter_symba` | planets + heliocentric-discard particles, no encounters |
| `symba_encounters` | symba | `swift_symba5` | behavior | `swifter_symba` | everything: embryo, semi-interacting bodies, encounter particles, planet hit |
| `symba_merger` | symba | `swift_symba5` | behavior | `swifter_symba` | two colliding bodies merge at t ≈ 0.05; a test particle then hits the remnant (0.5 yr run) |

Swift's symba5 has no test particles, so its SyMBA runs carry only the massive bodies.

The SyMBA comparisons with Swift fall into two buckets, set by `mode` in `scenarios.json`:

* **exact**: the run avoids every documented Swift difference, so Swift and Swiftest must agree to roundoff, like
  WHM, helio and RMVS.
* **behavior**: the run hits a documented Swift difference (below). The tests check the overall outcome: the same
  bodies survive and merge, the masses agree, and the final state differs by an amount inside the scenario's
  `known_difference` band.

SyMBA scenarios with close encounters (`symba_encounters`, `symba_merger`) also carry `encounter_shells`. Swiftest
sizes its encounter shells differently (see "Encounter shells" below), so these runs need not match Swift and Swifter
to roundoff. The same bodies must survive, merge and be discarded,
with the same masses, but positions and velocities only have to stay within the scenario's `encounter_shells.max`.

`scenarios.json` holds every run parameter, the GMTINY given to each SyMBA run, each body's role and designed
fate, the tolerances, and the documented differences. The tests read it directly.

## What the tests compare

* **Swifter**, every output frame (REAL*8): body ids, masses, and heliocentric positions and velocities to `tol`.
  Also every entry in `discard.out`: the same bodies are removed, with the same status, at the same time. The one
  exception is collisions in SyMBA (mergers and planet hits). Swiftest resolves a collision when it happens within
  the step, so Fraggle can place fragments at the impact site. Swifter stamps the end of the step. So a collision
  time must fall within the one step that ends at Swifter's time.
* **Designed fates**: every body ends with its designed status. A planet hit may be `DISCARDED_PLR` or
  `DISCARDED_PLQ`.
* **Swift, exact mode**: the final double precision state in `dump_pl.dat` and `dump_tp.dat` to `tol`; every
  `bin.dat` frame (REAL*4 orbital elements, so each body's position must agree to 2e-6 of its distance); and the
  status and time of every discarded test particle in `dump_tp.dat`.
* **Swift, behavior mode**: the surviving bodies and their masses, and the final-state difference within the band.

Swift's final dump is at step 301, not 300: see "Swift: time accumulates roundoff" below. The Swift runs are
therefore compared at the step Swift actually reached.

## Provenance and regeneration

`design_ics.py` writes the canonical inputs: the Swifter body files `<scenario>/swifter/pl.in` and `tp.in`, plus
the roles in `scenarios.json`. `python design_ics.py --check` prints the designed close approaches. Everything else
is written by `generate_fixtures.py`, which:

1. builds Swift out-of-tree from a pristine checkout (`gfortran -O3 -frecursive`, the flags of Swift's `@make`);
2. writes the Swifter `param.in` and the equivalent Swift `param.in`, `pl.in`, `tp.in` and `start.in`;
3. runs both codes and copies `bin.dat`, `mass.bin.dat`, `dump_*.dat` and the discard files into place. A legacy
   run that prints an error fails the script. Both codes exit with status 0 even on a fatal input error.

The committed fixtures were produced on macOS 27.2 / arm64 with Homebrew GCC 16.2.0 from Swift `8f81260` and
from Swifter's `fix-dh-oblateness-reflex` branch (`46cfaeb` plus the oblateness fix described below). Stock Swifter
gives the same WHM and RMVS output but has the oblateness bug in helio and SyMBA. Re-running the generator with that
toolchain reproduces every file byte for byte.

```sh
# Swifter must already be built (Swifter's Makefile, with gfortran as FORTRAN in Makefile.Defines). On macOS:
cd ~/git/swifter      # on fix-dh-oblateness-reflex
make all AR=/usr/bin/ar RANLIB=/usr/bin/ranlib \
    CFLAGS="-O3 -w -std=gnu89 -Wno-implicit-function-declaration -Wno-incompatible-function-pointer-types"

cd <swiftest>/tests/fixtures/legacy_validation
python design_ics.py                 # only when changing the designed system
python generate_fixtures.py --swift-src ~/git/swift --swifter-src ~/git/swifter
```

Swifter's SyMBA driver reads MTINY from standard input, and Swift's from `start.in`. Swifter never writes it to
`param.in`, so `from_legacy` cannot recover it from a Swifter directory: pass `gmtiny=` (a warning reminds you).
Swifter also rejects `CHK_QMIN` unless `CHK_QMIN_RANGE` is given, and applies qmin only to orbits whose semimajor
axis is inside that range. The generator writes `CHK_QMIN_RANGE 1e-3 <rmax>`, which covers every bound orbit here,
as Swift (which has no range) would.

## Measured agreement

Maximum absolute difference in heliocentric position and velocity (AU, AU/yr), with Swiftest built on the same
macOS arm64 machine as the fixtures:

| scenario | vs Swifter, every frame (massive / test particles) | vs Swift, final dump (massive / test particles) |
|---|---|---|
| `whm_discards` | 1.1e-13 / 3.6e-13 | 9.9e-14 / 3.6e-13 |
| `helio_discards` | 1.3e-13 / 3.1e-13 | 1.3e-13 / 3.1e-13 |
| `rmvs_encounters` | 1.1e-13 / 1.0e-12 | 9.9e-14 / 2.9e-12 |
| `symba_oblate` | 1.3e-13 / 3.1e-13 | 1.3e-13 / — |
| `symba_encounters` | 7.9e-6 (encounter shells) / 9.3e-5 (known difference) | 1.8e-7 (encounter shells) / — |
| `symba_merger` | 1.2e-12 / 4.4e-15 | 7.0e-2 (known difference) / — |

These differences come from the Kepler drift. Swift and Swifter use Danby's universal-variable solver; Swiftest
uses one adapted from REBOUND: the vectorized solver of WHFast512, with WHFast's solver as fallback
(`swiftest_drift.f90`). Both
are accurate to roundoff, but they round differently, and Danby's solver is the less accurate of the two on
eccentric orbits (errors up to about 1e-12 of the position, against about 1e-14). With the same solver, the codes
agreed to about 1e-15.

`symba_encounters` differs by more because its encounter shells differ (below). With Swift's own shells it agreed
with Swifter to 1.3e-10 (massive bodies), and `symba_merger` to 1.0e-13.

The tests use 1e-11, except 1e-10 for the Swift RMVS comparison, where the particle with the deep Saturn encounter
amplifies last-bit differences (2.9e-12 above). The margin also allows for the build platform: arm64 compilers
fuse multiply-adds by default and generic x86_64 builds do not.

## Encounter shells (Swift and Swifter)

Swift and Swifter give each massive body an encounter radius of 6.5 Hill radii, a (m/3M)^(1/3) times 6.5. A body on a
wide or nearly parabolic orbit gets a very large Hill radius, so a pair that has just collided or passed can stay
inside each other's shells for many recursion levels. Swiftest takes the larger of two radii: the free-fall radius of
Hernandez & Dehnen (2024, MNRAS 530, 3870), r0 = (G m)^(1/3) (30 dt)^(2/3), and 6.5 Hill radii with the Hill radius
taken at the body's current distance from the central body, |r| (m/3M)^(1/3), at the start of each step. The ratio
between recursion levels is the same as Swift's. For the bodies of these fixtures, whose orbits are longer than 20
steps, the Hill radius is the larger, so Swiftest's shells match Swift's except where |r| differs from a. The
trajectories then differ by that, not only by roundoff:

| scenario | vs Swifter, every frame (position / velocity) | vs Swift, final positions | `encounter_shells.max` |
|---|---|---|---|
| `symba_encounters` | 1.5e-7 / 7.9e-6 (massive bodies); 6.1e-5 / 9.3e-5 (test particles, see below) | 1.8e-7 | 5e-2 |
| `symba_merger` | 3.7e-13 / 1.2e-12 | 1.3e-2 (merger difference dominates) | 1e-5 |

The test particles of `symba_encounters` differ from Swifter by the known difference below, which the band covers.
Between v2026.12.4 and v2026.12.6 the shells were the free-fall radius alone, and these runs differed from Swifter by
up to 7.3e-4 (`symba_encounters`) and 4.3e-7 (`symba_merger`).

## Known difference with Swifter

### Swifter: test particles ignore semi-interacting bodies (`symba_encounters`)

A semi-interacting body (GM < GMTINY) pulls on every body that is not itself semi-interacting, test particles
included. Swift's design is this way, and Swiftest keeps it. Swifter's SyMBA leaves test particles out:
`symba_getacch_tp` sums only over the fully interacting bodies, and `symba_step` stops the encounter search at the
first semi-interacting body. So Swifter's test particles in `symba_encounters` drift from Swiftest's by about 6e-5,
while the massive bodies agree to roundoff. The test checks the test particles against the band in `scenarios.json`
(`swifter.known_difference`). Swifter rebuilt with `swifter_tp_semi.patch` (in this directory) matches Swiftest to
1.8e-15 for the whole run.

## Known differences with Swift, and what caused them

Each difference was traced by rebuilding Swift with a one-line patch (`generate_fixtures.py --build-only
--swift-patch <name>`) and confirming that the difference then vanishes to roundoff.

| scenario | patch | stock Swift vs Swiftest (positions) | patched Swift vs Swiftest | band in `scenarios.json` |
|---|---|---|---|---|
| `symba_encounters` | `ntenc3` | 2.5e-8 | 2.3e-13 | 1e-9 – 1e-6 |
| `symba_merger` | `ntenc3` + `merge_com` | 1.3e-2 | 8.9e-16 | 1e-3 – 5e-2 |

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
differed from the fixed codes by up to 4e-7 in planet positions and 9e-7 in test particle positions over the 4-year
oblate helio runs of the previous fixture set.

An independent check integrated the previous `helio_oblate` fixture (giant planets, J2 = 5e-4) with SciPy DOP853 (rtol 1e-13) in an inertial barycentric frame,
applying the oblateness reaction to the central body explicitly. Maximum planet position error at t = 4:

| run | dt = 0.02 | dt = 0.00125 |
|---|---|---|
| Swift `swift_helio` | 1.2e-7 | **4.8e-10** |
| Swiftest helio (fixed) | 1.2e-7 | **4.8e-10** |
| Swiftest helio before the fix (= Swift + reflex term) | 3.8e-7 | 4.3e-7 |
| Swiftest WHM | 1.4e-8 | 5.7e-11 |

With the reflex term, helio stops converging as dt shrinks; the error is O(m_pl/M_cb). Without it, Swiftest and
Swift agree to roundoff and both converge.

### Swift: time accumulates roundoff

Swift's drivers advance time with `t = t + dt` and compare the sum against `tout` and `tstop`. When the sum lands
just below a target, the frame, or the end of the run, comes one step late. Every scenario here ends at step 301 of a
300-step run (`dump_param.dat` records t = 3.00999999999998). Some `bin.dat` frames are likewise written one step
late. The migrated frames keep Swift's actual times, and the tests compare each one with Swiftest at the same step.
Swifter counts integer steps and does not have this problem.

### Swift: the time of a qmin discard is not recorded

`discard_peri.f` sets a test particle's status but not `rstat(i,1)`, the discard time. Every other Swift discard
records the time. The tests therefore compare only the status of `DISCARDED_PERI` particles against Swift.

## Swiftest bugs this suite found

These were fixed in Swiftest alongside the suite, and each one fails at least one test when reintroduced:

* RMVS did not carry a test particle's periapsis flag (`peri`) into or out of the planetocentric encounter step. A
  particle leaving a deep encounter could then be discarded as a planet hit (`DISCARDED_PLQ`).
* RMVS used a stale central body oblateness reflex (`cb%aoblbeg`/`aoblend`) for the test particles that took the
  whole step outside an encounter, and for every particle in an outer substep that had an encounter. Errors reached
  ~1e-8.
* SyMBA skipped the test particle encounter check whenever the massive bodies had an encounter. The Fortran `.or.`
  short-circuited around a function with side effects.
* SyMBA's test particle-planet collision routine reset every test particle's heliocentric position from stale
  barycentric positions mid-step. SyMBA also applied the straight-line closest-approach prediction, which Swifter's
  SyMBA does not use, and which could discard a particle one step early.
* `swiftest_util_peri` swapped the inbound and outbound flags when setting a particle's periapsis-passage state,
  so passages, and with them the qmin check, were detected at the wrong time.
* Python: reading `param.in` reset `CHK_QMIN`, `CHK_QMIN_RANGE` and `CHK_EJECT` to rmin/rmax, so qmin and rmaxu were
  never applied to converted runs.
