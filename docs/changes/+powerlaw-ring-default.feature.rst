A power-law ring in :meth:`~swiftest.Simulation.add_ring` no longer needs ``r_outer``. Without it, the grid reaches 1.2
times the fluid Roche limit, as for a Gaussian ring, and the surface density is zero beyond the fluid Roche limit, so a
script no longer has to clear those bins itself (:issue:`303`).
