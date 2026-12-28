# Inward BYORP migration

This benchmark tests whether Swiftest can produce the two outcomes in
[Ćuk & Nesvorný (2010), Section 4.4](https://doi.org/10.1016/j.icarus.2009.12.005).
A synchronously rotating secondary initially migrates inward. In Figure 10 it changes
which hemisphere leads and subsequently moves outward. In Figure 11 damping limits
the libration and the separation falls below 1.4 primary radii.

## Running the experiment

Use the Python environment and CMake build from the same checkout. On macOS or Linux,
pass the build directory containing `mod/swiftest.mod` and `bin/libswiftest.*`.
Set `FC` to the matching Fortran compiler if it is not gfortran.

```sh
python benchmarks/byorp/validate.py path/to/build --rubble
python benchmarks/byorp/validate.py path/to/build --dt 0.2 --output benchmarks/byorp/coarse
```

The script builds a temporary driver linked to Swiftest, generates initial conditions
with the Python API and advances the actual WHM system one step at a time. Output
defaults to `benchmarks/byorp/results/`. The CSV files record time, osculating
semimajor axis and eccentricity, signed libration angle in degrees, separation and
spin rate in radians per time unit. Each file includes the command settings.
The plot uses normalized time. The separation cutoff is checked every step, including
between output samples. It is a stopping condition, not a prediction of disruption.

## Assumptions

- Length is in primary radii and total GM is one. Both bodies have equal density.
  The radius ratio is 0.336 and the secondary has (B − A)/C = 0.27. We assume
  principal moments (0.292, 0.4, 0.4) in units of secondary mass times radius squared.
  Swiftest includes the full quadrupole and finite mass ratio. The primary is spherical.
  There is no solar gravitational perturbation.
- Figure 10 continues Figure 8. The paper does not tabulate the complete state at
  the start of Figure 10. Both runs start at pericenter with a = 4.5 and e = 0.06.
  The default spin of 1.27 times the mean motion was selected from a sweep to
  illustrate a flip. It is neither a measured value nor a prediction of flip probability.
- The prescribed acceleration magnitude of 2 × 10⁻⁷ is deliberately large to make
  the runs practical. Vary it with `--recoil`. This changes the competition with
  dissipation, so the time axis cannot simply be converted into the paper's years.
- The undamped run starts at 180° with positive recoil. The second run starts at
  0° with negative recoil, giving the same initial inertial force. The benchmark
  driver applies the paper's spin acceleration −10⁻⁶ (ω − n) (3/a)³ in two half
  steps around each WHM step, freezing the orbital elements over each half step.
  We return the opposite angular momentum impulse to the relative orbit.
  This phenomenological damping is confined to the driver.
- `--rubble` adds a third run with the second orientation and recoil. It replaces
  the empirical damping with Swiftest's relaxation modes for a 168 m secondary
  (assumed primary radius 500 m), Q/k₂ = 50,400 over periods of 5–100 normalized
  time units. Only the secondary responds. The linear response becomes uncertain
  at close separations inside the fluid Roche limit.

## Interpreting the result

On the development machine at dt = 0.1, the undamped orbit reached a minimum
sampled a of 3.46 and returned to 4.45. The mean cosine of the libration angle
over the final 500 samples was +0.87, after starting at −1. Figure 10 turns
around near 3.2. At dt = 0.2 the orbit instead ended at 3.46 without a sustained
outward branch. The chaotic transition is sensitive to step size, initial spin
and recoil. Do not use its timing as a regression tolerance.

The damped orbit reached the separation cutoff at normalized times 1,826,192
and 1,826,535 at steps of 0.1 and 0.2. The eccentricity and libration envelopes
differ from Figure 11. These experiments check the qualitative outcomes.
For a quantitative test, `tests/test_byorp.py` compares WHM and IAS15 with
an independent integration in polar coordinates over the first two orbits.

The optional rubble-pile run reached the same cutoff at t = 1,867,568 with
dt = 0.1. Across its last 500 outputs, the maximum absolute libration angle
was 1.75° versus 13.97° for the empirical damping model. This comparison
depends on the selected radius, tidal band and accelerated migration rate.

For the radar-mesh comparison with McMahon & Scheeres (2010), see [1999 KW4](kw4/README.md).
