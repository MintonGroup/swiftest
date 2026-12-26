Helpers for common work with a run. :meth:`Simulation.body() <swiftest.Simulation.body>` looks up one body's registry
record by name or id, suggesting close names for a misspelled one. :meth:`Simulation.conservation_errors()
<swiftest.Simulation.conservation_errors>` gives the relative energy and angular momentum errors per frame, with the
changes made by collisions, escapes and the energy ledger's processes taken out of the numerical ones. New plots in
``swiftest.visualize`` draw a run: ``orbits``, ``conservation``, ``element_scatter`` (elements coloured by each body's
collisional origin, still or animated), ``collision_movie``, and, for Ringmoons, ``ring``, ``ring_animation`` and
``ring_mass``. Each draws into a given Matplotlib ``ax`` or a new figure.
