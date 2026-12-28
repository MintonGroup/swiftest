``add_solar_system_body`` (and ``add_external_perturbers``, which passes it on) can read the states of Solar System
bodies from SPICE kernels with ``source="spice"``, for a simulation set up from a particular JPL Development Ephemeris
such as DE421 rather than the current one JPL Horizons serves. Its ``kernels`` are local paths, URLs, or the bare names
of NAIF's generic kernels (``"de421.bsp"``), which are downloaded once into astropy's cache; ``body_frame`` gives a body
its attitude and instantaneous spin from a SPICE frame fixed to it, such as the lunar principal axes
(``{"Moon": "MOON_PA"}``). SPICE needs spiceypy, installed with ``pip install swiftest[spice]``; the module
:mod:`swiftest.spice` holds the functions behind it. Example 3.5 now takes its DE421 states and lunar orientation this way
instead of from tables of numbers.
