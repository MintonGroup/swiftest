The epoch of the ephemerides (``date`` of ``add_solar_system_body`` and ``add_external_perturbers``, and
``Simulation.ephemeris_date``) may carry a time of day, ``"2025-01-01T06:30"`` in TDB, or be an astropy ``Time`` in any
time scale, such as ``Time("2025-01-01", scale="utc")``. JPL Horizons is then queried at that instant.
