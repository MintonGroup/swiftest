A run's orbits no longer depend on how often it writes output frames. Each frame used to rebuild the coordinates the
integrator carries from one step to the next (WHM's and RMVS's Jacobi positions, Helio's and SyMBA's barycentric
velocities) from the heliocentric state, as a restart does, so that a restart from it would take the same steps. That
changed the run in the last bits at every frame, and the change grew. The integrators now rebuild them at the start of
every step, so a frame changes nothing in the orbits and a restart from any frame is still exact, for about 2% of the
run time. Results change in the last bits. In WHM and Helio the spins, whose closing half-step is combined with the
opening one of the next step except where a frame is written, still differ at roundoff with the output cadence; they
are combined only when nothing in the run depends on the spins (issue #276).
