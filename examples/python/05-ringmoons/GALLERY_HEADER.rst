.. _gal-ringmoons:

Ring-Satellite Systems
======================

The Ringmoons extension (``extensions=["ringmoons"]``) evolves a viscous ring, read through ``sim.ring``, together
with the satellites that form at its outer edge and migrate by ring and planetary tides. Its grid and particles are
set with ``sim.ringmoons.set_parameter``, and :meth:`~swiftest.Simulation.add_ring` fills the grid with the ring's
initial surface density.
