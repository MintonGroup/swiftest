The Fraggle fragmentation examples (``Fragmentation_Movie.py`` and ``visualize_fragmentation.py``) now use the current
Python API: they read body histories with ``Simulation.trajectory`` and ``Simulation.collision_tree`` instead of
combining the output and encounter datasets by hand. The PyVista viewer can step through a saved run interactively, and
the last movie shows target spin preventing a merger.
