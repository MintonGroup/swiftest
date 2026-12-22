# Why the Yarkovsky drift differs

**Swiftest's original Veras model predicts 23.2% less outward drift than Brož in this case.** The discrepancy persists when both compiled acceleration routines evaluate identical positions and velocities, with no gravitational integration or spin evolution. The main difference is how each model converts thermal inertia and spin into transverse recoil. A single change to the efficiency cannot reconcile the models across conductivities.

Throughout the historical comparison below, “Swiftest” means the Veras model at `rot_k=0.25`. The benchmark explicitly selects it. The new default when Yarkovsky is enabled is `VOKROUHLICKY`.

## Matched force experiment

The benchmark uses a 5 m radius, 2500 kg/m³ bulk density, 1500 kg/m³ surface density, 680 J/(kg K) specific heat, conductivity 0.001 W/(m K), Bond albedo 0.1, emissivity 0.9 and a 6 h rotation period. The spin points 60° from the reference z axis in the x–z plane. The orbit has a = 2.5 au, e = 0.03, inclination 1°, node 0° and argument of perihelion 21°. Both models use 1361.1665 W/m² at 1 au.

For 1,024 equally spaced mean anomalies, the test computes the orbital work of the native forces. It averages `da/dt = 2a² (v · a_recoil) / GM`. Doubling the sample count changes each result by less than 10⁻⁹ au/Myr.

| Contribution in au/Myr | Swiftest | Brož | Brož minus Swiftest |
| --- | ---: | ---: | ---: |
| Diurnal | +0.01022115 | +0.01308509 | +0.00286395 |
| Remaining effect | −0.00036490 | −0.00024730 | +0.00011760 |
| **Full force** | **+0.00985625** | **+0.01283780** | **+0.00298155** |

The diurnal comparison accounts for **96.1%** of the net gap under this decomposition. Brož’s [force routine](https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp/blob/e9a2fc39bba262f3598a11e04228464c4aec955f/yarko/getacc_yarko.f#L93-L160) sums two contributions. We zeroed the seasonal Fourier coefficients for a second evaluation. [Swiftest](../../src/swiftest/swiftest_radiation.f90) composes two rotations. Its diurnal column uses the spin rotation alone. The remainder includes the orbital rotation and its interaction with the spin rotation. An independent evaluation of both rotations reproduces the full native vector. Adding the velocity-dependent incident direction used by [REBOUNDx](https://github.com/dtamayo/reboundx/blob/main/src/yarkovsky_effect.c) would change Swiftest’s drift by only −0.00000508 au/Myr.

## Where the difference comes from

Let Θ = Γ √ω / (ε σ T★³), with Γ = √(conductivity × surface density × specific heat) and ε σ T★⁴ equal to the absorbed subsolar flux. At 2.5 au, Γ ≈ 31.94 SI, T★ ≈ 248.95 K and Θ ≈ 0.692. Factor out the absorbed radiation force per unit mass and the spin geometry. The diurnal transverse coefficients for a circular orbit are

```text
Swiftest              k sin φ,   tan φ = Θ / (2 + Θ)
Linear, large sphere  (2/9) Θ / (1 + Θ + Θ²/2)
```

The [Ferich et al. formulation](https://arxiv.org/abs/2208.09987) rotates a vector of fixed amplitude at fixed k. [Brož’s thermal calculation](https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp/blob/e9a2fc39bba262f3598a11e04228464c4aec955f/yarko/yarko_omega.f) also changes the amplitude. See the [large-body limit in Vokrouhlický et al. (2015), pp. 510–511](https://www.boulder.swri.edu/~bottke/Reprints/Vokrouhlicky_2015_Asteroids_IV_509_Yarkovsky_YORP_Effects.pdf#page=3). For k = 0.25, these coefficients are 0.06223 and 0.07961. Their ratio predicts a 21.8% diurnal shortfall before accounting for seasonal terms. The large-sphere estimate of the diurnal drift agrees with Brož’s finite-size result to 0.06% in this experiment.

Two further checks distinguish the prescriptions.

- With spin parallel to the normal of a circular orbit, Brož’s seasonal contribution vanishes. Swiftest still has an orbital rotation contribution of −0.000361 au/Myr.
- Raising conductivity from 0.001 to 0.01 W/(m K) changes total drift to 0.01794 in Swiftest and 0.01359 au/Myr in Brož. **The ordering reverses.** Matching the baseline alone would require k ≈ 0.326, above the 0.25 upper limit in Ferich et al. At large Θ the linear diurnal coefficient decays, while the fixed-k rotation tends to k/√2.

## Why the first estimate was 21.5%

The original 100 yr fit used only eleven epochs. These are least-squares slopes of osculating semimajor axis after subtracting a gravity-only control for each code. The same continuous fixed-spin trajectories were sampled at two intervals. Both RMVS implementations ran at 200 steps/yr, with Brož’s thermal coefficients refreshed every 0.05 yr. The Swiftest body has the small positive mass implied by its density and radius. Brož uses a massless tracer.

| Starting mean anomaly | Span | Samples every | Swiftest (au/Myr) | Brož (au/Myr) | Shortfall |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0° | 100 yr | 10 yr | 0.00985962 | 0.01256864 | 21.55% |
| 19° | 100 yr | 10 yr | 0.00986425 | 0.01290893 | 23.59% |
| 0° | 100 yr | 0.05 yr | 0.00985563 | 0.01283494 | 23.21% |
| 0° | 1,000 yr | 0.05 yr | 0.00985640 | 0.01283803 | 23.23% |
| 19° | 1,000 yr | 0.05 yr | 0.00985638 | 0.01283804 | 23.23% |

The original scripts supplied `M`, which the tested Python API ignored. The initial state was at perihelion. The scripts now say `capm=0` explicitly to preserve the original runs and test `capm=19` independently. The dense results agree with direct orbit averaging to within 0.002%. The remaining gap is intrinsic to the two recoil laws for this configuration.

## Swiftest linear model

With the same inputs, the new default gives **+0.012837800 au/Myr**, compared with +0.012837798 for Brož. The 1,000 yr RMVS fit at 0.05 yr cadence from perihelion gives +0.012838036 and +0.012838034 respectively. The driver tests both force vectors and orbit-averaged work. At exact alignment of the solar direction with the spin pole, Swiftest retains the continuous axial limit while the reference zeros the diurnal vector. This difference contributes zero work in the circular test.

The linear implementation uses the finite-sphere response for the spin frequency. Along the spin axis it advances a radial temperature profile of each body in time (32 layers), so it needs no expansion in the eccentricity; the reference uses polynomials through sixth order. (The analysis above predates this and used seven seasonal harmonics.) The shared surface heat capacity defaults to 1.02 × 10⁶ J/(m³ K). See the [user guide](../../docs/user-guide/Yarkovsky-effect.rst) for the selector, unit conventions and restart behavior.

## Reproduce

Use the [pinned reference checkout and environment](README.md) and a matching shared Swiftest build made with gfortran. The second argument points to the CMake build tree containing `mod/swiftest.mod` and `bin/libswiftest` with the platform library extension. Run from the repository root. The driver links `forces.f` against `swiftest_yarkovsky_getacch_pl_all`, which the luminous-body radiation forces (#218) replaced, so build Swiftest at commit 3e448d8c, the last that has it, to rerun these results.

```sh
OMP_NUM_THREADS=1 python examples/SpinBenchmarks/recoil.py "$reference" /path/to/swiftest-build
```

The driver compiles a temporary reference with matched flux. Its sweep prints drift in au/Myr, including the large-body comparison and the incremental effect of the incident direction correction. It then tests both initial phases and checks agreement of the long runs with orbit averaging. No reference source or binaries are included.
