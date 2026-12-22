WHM, RMVS, Helio and SyMBA runs of up to 16 massive bodies take a small-system fast path between output frames: many
steps in one call, on fixed-width arrays held across steps, with the same kicks, coordinates, Kepler solver, GR terms,
central-body J2/J4 (with the reaction of its spin), spin precession of oblate bodies, tides, external perturbers (nested
runs) and discard checks as the normal path, so results agree with it to roundoff. The kernel is written once and
compiled for 2, 4, 8 and 16 bodies, and a run uses the smallest that holds it. All four take test particles along,
with GR and the central body's zonal field, unless the run also has tides or external perturbers, or enough particles
that the normal path would spread them over threads. A step that could discard a body or a particle is handed back to
the normal path, which takes it with its full discard pass. SyMBA hands back each step with a close encounter in the
same way, so the normal path takes it with its recursion and collisions. RMVS hands back each step in which a particle
may come within 3.5 Hill radii of a planet, so the normal path takes it with its planetocentric substeps, and SyMBA
each step in which a particle may come within a planet's encounter radius. An 8-planet
solar system with GR runs about twice as fast, and so does a satellite system with constant-time-lag tides. With ten
test particles, WHM and Helio run about twice as fast and RMVS and SyMBA nearly three times as fast; with a hundred,
the Kepler solves of the particles dominate, and the fast path saves from a few percent (WHM) to a third (SyMBA). Set ``SWIFTEST_FAST_PATH=0`` to turn it off;
``swiftest.log`` reports how many steps it took (issue #273). Helio's normal path now combines the closing spin
half-step of one step with the opening one of the next, as WHM's does. This changes its spins only at roundoff, or by an
amount of order dt squared when external perturbers torque them.
