# Solar recoil on (66391) 1999 KW4

[McMahon & Scheeres (2010), Icarus 209, 494–509](https://doi.org/10.1016/j.icarus.2010.05.016)
predict about **+7 cm per Julian year** for the present mutual semimajor axis.
The direct integration with both radar shapes and degree-two gravity gives **+7.30 cm/yr** for the
orientation corresponding to their Figure 10. Rotating Squannit half a turn
gives **−6.70 cm/yr**. These are annualized estimates over one orbit around
the Sun (187.89 days, about 259 mutual periods).

![Semimajor axis and orbital phase with the dark controls subtracted](kw4.png)

The upper panel averages the differences in 16 equal sample groups. Diamonds
show the circular secular prediction accumulated over the entire run. The
lower panel shows the signed angle between the illuminated and dark radius
vectors projected onto the initial mutual plane. A lag corresponds to a
longer period. This angle includes oscillations and differs from the paper's
secular mean anomaly over a Julian year.

## Run

Use a Swiftest installation built from the facet radiation branch. From
this directory, the following commands run the 50 integrations and regenerate
[the rate table](rates.csv) and plot. The first run downloads the
[Ostro et al. radar models from NASA PDS](https://doi.org/10.26033/xtkf-wz81)
and verifies the archive checksum. Local trajectories and the archive live
under the ignored runs directory. Temporary Swiftest output is discarded.

```sh
python compare.py all
python analyze.py
python gravity.py
```

For both polyhedra and rubble-pile tides, run `python compare.py dualtide_in 128`.
Individual runs use the automatic outer timestep as in gallery example 1.7.
Add `--step-multiplier 128` for one outer step per mutual period or
`--step-multiplier 1` for the reference. Add `--days 1` for a quick check.
Automatic and intermediate runs have suffixes `_auto` and `_k128`.
The suite uses a common K = 1 reference across gravity models and repeats
the illuminated and dark dual-mesh tidal case at the two larger steps.
With the full trajectories on disk, only the two analysis commands are needed.

## Four solar revolutions

These runs follow the inward orientation for 751.56 days (about 1,035 mutual periods). Gallery example 3.10 also
follows four revolutions, but on the orbit of Scheirich et al. (2021), with the planets, general relativity, tides, thermal
inertia, self-heating and mutual heating. Use the following from this directory.

```sh
python compare.py long
python long_arc.py
```

These eight integrations use 128 steps per mutual period and K = 128.
The [long-arc results](long_arc.csv) include fits for each solar
revolution and the full run, a direct time fit and a check comparing
the first and last 16 mutual periods. The individual fits are consecutive
segments of the same trajectories. They share the phase differences
accumulated in earlier segments.

The gallery example does not use these trajectories. It keeps its own in the directory named by
`SWIFTEST_KW4_RUNS`, if that is set.

## Physical setup

The 2001 Arecibo and Goldstone models from
[Ostro et al. (2006)](https://doi.org/10.1126/science.1133622) have 9,168
triangles on Moshup and 2,292 on Squannit. The meshes are centered assuming
uniform density and converted from km to m without scaling or repair.
Tables 1 and 2 of McMahon & Scheeres supply the masses (2.353e12 and
1.35e11 kg), mutual elements (2,548 m, eccentricity 0.0004), heliocentric
elements (0.642 au, eccentricity 0.6884), solar inclination (168.07°),
solar node (−28.1487°) and radiation constant (1e17 N in SI).
The solar GM is 1.3271244e20 m³/s². The luminosity is 4πc times the
radiation constant. Solar gravity remains active in the dark controls.

The reference plane is the initial mutual orbit. Squannit starts at periapse
with its spin rate equal to the Keplerian mean motion. Moshup starts tilted
3° about the radial axis with the PDS rotation period of 2.7645 hours.
The choice of heliocentric aphelion with sunlight along the solar node and
the initial primary rotation phase are experimental choices. This is a
comparison of rates, not an epoch-specific orbit reconstruction.

The PDS long axis has two possible alignments. For the case called **in**,
the archived +x points toward Moshup. The radial and prograde directions
then correspond to −x and −y of the file. This gives the signs and approximate
sizes of the two in-plane bars in Figure 10. The paper defines its own +x
outward. The mapping here uses the averaged coefficients as a diagnostic
and does not independently determine the observed attitude. **Out** rotates
the secondary by 180° around the mutual orbit normal.

## Models and checks

The secular calculation in analyze.py uses Eq. (87), the circular limit of
Eq. (93). For each facet it averages positive incidence over solar longitude
analytically and averages over 720 synchronous phases. The transverse
projected area is +1,500.8 m² before the Lambertian factor of 2/3.
Multiplying by mean pressure and 2/3, dividing by Squannit's mass and
multiplying by 2/n gives **+6.978 cm/yr**. This independent approximation
omits occlusion. None of its coefficients enter the integrations.

WHM evolves the spin and orbit with incident photon momentum, instantaneous
Lambertian reradiation, self-shadowing and eclipses. In the original comparison below there is no imposed
synchronization, thermal inertia, tidal dissipation or prescribed BYORP.
The table gives fitted rates in cm/yr at 128 steps per nominal mutual orbit.

| Model | +x toward | +x away | What changes |
|---|---:|---:|---|
| beta | +6.75 | −6.79 | Only Squannit has a mesh. Equal moments, circular orbit and a 1 m primary radius suppress figure coupling and most eclipses. |
| both | +8.77 | −5.58 | Both meshes and their measured geometry, free rotation, physical radii and initial eccentricity. Moshup has monopole gravity. |
| quad | +7.30 | −6.70 | Adds Moshup's degree-two gravity from its mesh, including tesseral terms. |

The primary's mesh yields a J2 R² magnitude of 0.02702 km² versus
0.02728 km² in Table 1. Squannit's longitudinal libration reaches about
7.9° in the quad runs. Different orientations need not produce equal and
opposite rates when both bodies can recoil and exchange angular momentum.

## Gravity and rubble-pile tides

![Mutual phase and drift over the heliocentric orbit](gravity.png)

All rows use the inward orientation and 128 inner steps per mutual period.
Rates are annualized cm/yr. The tidal contribution is a fit against time
of the dark deformable run minus the dark rigid run. Radiation with tides
uses illuminated minus dark deformable runs, fitted against solar fluence.
The sum is the combined estimate. See [all fits](gravity.csv).

| Gravity | Radiation alone | Tides alone | Radiation with tides | Sum |
|---|---:|---:|---:|---:|
| Degree two | +7.30 | +0.86 | +7.30 | +8.16 |
| Both polyhedra | +12.34 | +0.85 | +12.33 | +13.18 |

Each uniform polyhedron acts at the other's mass centre, with recoil and
spin torque. This omits higher multipole products between the two extended
bodies. The dual run deliberately moves the blend to 10–11 enclosing radii
to keep both evaluations in the exact region. At this separation, the
ordinary far field is sufficient. In [the rigid dark controls](fields.csv)
mesh harmonics to degrees 16 and 12 track the two polyhedra within 7 µm.
The poly case uses Moshup's polyhedron and degree 12 for Squannit. Alpha
keeps Squannit at degree two and uses degree 16 for Moshup.

Starting from identical positions and velocities, the two polyhedra advance
the final orbital phase by 58.52° relative to degree two. Peak dark libration
increases from 7.84° to 8.95°. The spin and orbit therefore sample different
illumination histories. This comparison does not refit the initial state to
hold the observed mean motion fixed. At 64 steps the poly radiation-only
estimate is +12.71 cm/yr. At 128 steps the two window estimates with tides
are +12.66 and +12.03 cm/yr. Long-term extrapolation needs further testing.

Both bodies use `rheology="rubble_pile"`, with elastic k₂ = 10⁻⁵ R and
Q/k₂ = 3 × 10⁵ R for volume-equivalent radius R in km. These are preset
estimates. No separate equilibrium tide is added. Deformation updates
degree two while the radiation mesh stays fixed in the body frame.

## Nested solar orbit

The binary WHM integration receives differential solar gravity from
`add_external_perturbers` even when radiation is off. The outer simulation
advances the barycentre around the Sun. The default K uses 1/20 of the
shortest outer orbital period rounded down to whole inner steps. At
eccentricity 0.6884 the strongest forcing is concentrated near perihelion.

| Outer multiplier | Outer step | Radiation with tides (cm/yr) | Peak flux error estimate |
|---|---:|---:|---:|
| 1 (reference) | 8.17 min | +12.33099 | 0 at inner nodes |
| 128 | 17.42 h | +12.33094 | 0.00060% |
| 1,656 (automatic) | 9.39 d | +12.48586 | 2.54% |

The rates come from paired Swiftest runs. The [interpolation check](outer.csv)
separately samples a Kepler ellipse and reconstructs it with cubic Hermite
interpolation at the inner nodes. The peak errors in the inverse-cube
tidal scale are 0.00090% at K = 128 and 3.83% at K = 1,656. They estimate
interpolation alone and exclude reflex motion. Use K = 128 for precise
comparisons here. The default changes the fitted rate by 1.26%.

## Measuring drift

For each model subtract the matched dark osculating semimajor axis at
each output time. Only beta shares its dark control across orientations
because the equal moments remove attitude-dependent gravity. Output is
sampled about 16 times per mutual orbit. Fit an intercept and slope against
the fraction of integrated sunlight, calculated from unwrapped heliocentric
true anomaly since inverse-square flux cancels the Keplerian time weighting.
Divide the slope by the run length in Julian years. This accounts for the
strong concentration of irradiation near perihelion without assuming a
constant rate in time. It remains an estimator of a short arc.

At 64 steps per mutual orbit the quad results are +7.28 and −6.68 cm/yr.
Using differences of the first and last 16 or 32 mutual periods, divided
by their mean fluence separation, instead gives +6.87 and +7.40 cm/yr
at 128 steps for the expanding case. This estimator sensitivity exceeds
the timestep difference. The 4% difference from the published rounded rate
is therefore weak evidence for a physical discrepancy. The Kepler-equivalent
period change uses 1.5 P da/a. The photon angular momentum column includes
both spins and the orbit. This benchmark does not test the paper's long-term
eccentricity or Hill-sphere evolution, or fit modern observations.

## Longer-arc comparison

| Gravity | Radiation alone | Dark tides | Radiation with tides | Sum | End windows |
|---|---:|---:|---:|---:|---:|
| Degree two | +4.97 | +0.86 | +4.93 | +5.79 | +5.85 |
| Degrees 16 and 12 | +6.97 | +0.84 | +6.99 | +7.83 | +8.50 |

All rates are in cm per Julian year. The four higher-degree radiation-only
fits are +12.35, +4.27, +5.12 and +11.20. The full-arc slope gives the
middle passages more leverage than the endpoints. It is not the arithmetic
mean of those four fits. Its agreement with the +6.978 circular calculation
is encouraging but does not establish convergence. The example uses the
same initial Cartesian state for the two gravity fields.
