``sim.to_xarray("data")`` now fills in the state of Ringmoons seeds from the seed output, where it listed the seeds with
every value NaN. A seed has its semimajor axis, mass, Gmass, radius, Hill radius, density and status, and ``e`` and
``inc`` of zero, since seeds are on circular, equatorial orbits; its position and velocity remain NaN.
