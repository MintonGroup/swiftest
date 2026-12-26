.. _gal-collisions:

Collisions, Fragmentation, and Close Encounters
===============================================

These examples showcase Swiftest's ``symba`` integrator paired with the ``fraggle`` collisional
fragmentation model and high-cadence close-encounter logging. They demonstrate inspecting jagged
collisional histories with ``sim.collision_tree``, tracing progenitor/fragment genealogy with
``sim.follow_lineage()``, and splicing substep close-encounter trajectories via
``sim.encounter_log`` and ``sim.trajectory(..., include_encounters=True)``.
