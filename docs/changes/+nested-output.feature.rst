A run with external perturbers now records the perturbers' masses, radii, positions and velocities, relative to its
central body and interpolated between the perturber simulation's steps, with each of its own output frames. Read them
with ``sim.to_xarray("perturbers")``. Such a run also restarts from any of its frames, not only from its last: the
perturber simulation takes a frame at the start of each of its steps that holds a frame of the main run, and a restart
takes that step again from there. ``ext_pert.restart.bin`` is no longer written.
