# Spin and orbital drift benchmarks

These experiments support [#183](https://github.com/MintonGroup/swiftest/issues/183) and [#182](https://github.com/MintonGroup/swiftest/issues/182). They separate three questions. Does a higher-degree gravity field change a measured obliquity? Can an independent spin update reproduce Brož’s YORP routine when given the same orbit? How do the two integrators compare when each uses its own Yarkovsky force?

## Reproduce the checks

Use a Python environment with Swiftest built from this branch, NumPy and SciPy. The external comparison also needs Git, gfortran and ar. From the Swiftest repository root, run the following commands. The external checkout stays outside this repository. The driver builds from source in a temporary directory and reads the reference tables in place.

```sh
export OMP_NUM_THREADS=1
python examples/SpinBenchmarks/gravity.py

reference=$(mktemp -d)
git clone https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp.git "$reference"
git -C "$reference" checkout --detach e9a2fc39bba262f3598a11e04228464c4aec955f
python examples/SpinBenchmarks/benchmark.py "$reference"
python examples/SpinBenchmarks/benchmark.py "$reference" --match-flux
```

The reference routines and coefficients belong to the external project. See [Brož’s citation instructions](https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp/blob/e9a2fc39bba262f3598a11e04228464c4aec955f/LICENSE), including Brož et al. (2011), Čapek & Vokrouhlický (2004), Šidlichovský & Nesvorný (1996), and Levison & Duncan (1994). These drivers bypass the proper-element filters and collision machinery.

## What the tests establish

Results below use Swiftest e8283b28. Expect small differences across machines and compilers.

### Central spin and SHTOOLS

In a synthetic system with a tilted rotating primary and a massive moon, measure the angle between the **primary's spin** and the **moon's orbit normal** over 0.2 yr. The equivalent J₂ and normalized C₂₀ runs agree to within 0.0000005 arcsec. Adding C₃₁ = 0.001 shifts the angle by up to 3.751 arcsec at the finest step. The final shift converges from 0.76455 to 0.76744 arcsec as the step drops from 0.0002 to 0.000025 yr. Successive changes shrink by a factor of four. Fractional total angular momentum error stays below 10⁻¹². A point tracer leaves the primary's spin unchanged.

This checks the existing central-body reaction torque and orbital motion. The moon has no intrinsic spin here. The same benchmark can enable native secular spin precession for the orbiting body. Its direct torque uses the central monopole, with the osculating plane supplied by the SHTOOLS orbit.

### Matched YORP coefficients

The replay driver calls the original table reader and spin routine. The Python prototype uses vector rotations and a cubic Hermite interpolant with finite-difference slopes. Both read shape 160 at conductivity 0.001 W m⁻¹ K⁻¹ and efficiency 0.33. At 60° tilt, period 6 h, radius 1 km, density 2500 kg/m³ and distance 2.5 au on a circular orbit, one 10 yr step gives Δω = +7.352778 × 10⁻¹² rad/s and Δε = −3.663721 × 10⁻⁷ rad.

A second test uses a 100 m radius tracer on an inclined orbit integrated by Swiftest RMVS for 1,000 yr. Its orbital pole moves 1.538°. With identical orbital histories and 1, 2, 5 and 10 yr spin intervals, the largest angular separation between calculated spin poles was below 9 × 10⁻¹⁵ rad for the prograde and retrograde cases. This validates the implementation of the same table law away from the poles, spin stall and breakup. It does not measure the physical accuracy of an analytic approximation.

Run the native comparison on the same shape with `python examples/SpinBenchmarks/native_spin.py "$reference"`. Brož's table gives angular accelerations at 2.5 au from the Sun for a 1 km, 2500 kg/m³ body, while Swiftest's tables hold dimensionless torque coefficients; the script converts the table with `swiftest.tool.yorp_torque_coefficients`, stating that reference body, the Sun's luminosity and the test orbit's eccentricity (Brož scales by the semimajor axis alone). Swiftest advances spin with a midpoint method and the reference advances with Euler steps. Comparing their 1,000 yr histories at 1 yr and 10 yr reference cadences shows the expected first-order convergence of the reference. The native comparison keeps the orbital pole fixed. The gravity benchmark also checks a moving orbital pole with a degree-three harmonic.

### Independent RMVS integrations

The historical 100 yr comparison explicitly selects Swiftest’s Veras model. It uses a 5 m radius body at 2.5 au with a 6 h period and a weak outer perturber. Brož’s RMVS3 uses a massless tracer. Swiftest currently needs a small positive mass for Yarkovsky, so the prototype uses the mass of a sphere at 2500 kg/m³ and updates spin in Python between Swiftest segments. Both sides start with identical heliocentric states. The reference driver recomputes the thermal coefficients at the segment boundaries. Mode 0 is gravity alone, mode 1 adds fixed-spin Yarkovsky and mode 2 also evolves spin. Each drift is a linear fit to the change in osculating semimajor axis relative to that code's gravity-only control, sampled every 10 yr.

| Drift in au/Myr at 200 orbital steps/yr | Swiftest | Brož, original flux | Brož, matched flux |
| --- | ---: | ---: | ---: |
| Fixed spin, 5 yr segments | 0.009860 | 0.012633 | 0.012569 |
| Evolving spin, 10 yr segments | 0.011051 | 0.014177 | 0.014105 |
| Evolving spin, 5 yr segments | 0.011122 | 0.014295 | 0.014222 |

The gravity-only orbital positions agreed within 1.1 × 10⁻¹¹ au at the sampled epochs. Matching solar flux changes the reference from 1371 to 1361.1665 W/m² in the temporary build. Swiftest’s fixed-spin drift remains about 21.5% lower. The models differ in thermal response and Swiftest uses rot_k = 0.25. This single experiment cannot establish which recoil prescription is more accurate. Compare the diurnal and seasonal accelerations separately before calibrating an efficiency. Repeat with real finite-size massless tracers when #182 lands.

See the [fixed-spin Yarkovsky investigation](YARKOVSKY.md) for the measured force decomposition, sampling sensitivity and reproducible checks.
