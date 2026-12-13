# collresolve (vendored)

The three machine-learned models of Cambioni et al. (2019) and Emsenhuber et al. (2020), copied without changes from
[collresolve](https://github.com/aemsenhuber/collresolve) by Alexandre Emsenhuber and Saverio Cambioni, commit
`39d4edb74ae330236919b3fc8113d99267cb89e0` (2021-01-21). They are distributed under the Apache License, Version 2.0
(`LICENSE`), Copyright (c) 2019 Arizona Board of Regents.

- `cambioni2019/collision_classifier.c`: classifies a collision as accretion, hit and run, or erosion.
- `cambioni2019/accretion_efficiency.c`: accretion efficiencies of the largest and second largest remnants.
- `cambioni2019/orbital_hnr.c`: the relative orbit of the two remnants of a hit and run.

Swiftest calls them from `src/collision/collision_regime.f90` and `src/collision/collision_generate.f90`. Each takes
log10 of the target mass in Earth masses, the projectile to target mass ratio, the impact angle in degrees, and the
impact speed over the mutual escape speed. Swiftest clamps these inputs to the ranges the models were trained on.

If you use them, cite:

- Cambioni, S., Asphaug, E., Emsenhuber, A., Gabriel, T. S. J., Furfaro, R., and Schwartz, S. R. (2019). Realistic
  On-the-fly Outcomes of Planetary Collisions: Machine Learning Applied to Simulations of Giant Impacts. ApJ, 875, 40.
- Emsenhuber, A., Cambioni, S., Asphaug, E., Gabriel, T. S. J., Schwartz, S. R., and Furfaro, R. (2020). Realistic
  On-the-fly Outcomes of Planetary Collisions. II. Bringing Machine Learning to N-body Simulations. ApJ, 891, 6.
