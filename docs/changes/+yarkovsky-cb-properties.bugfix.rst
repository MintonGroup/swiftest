With ``yarkovsky=True``, ``modify_body`` and ``add_body`` no longer ask the central body for an albedo, emissivity and
thermal inertia, which the force does not use: a central body from ``add_solar_system_body`` (whose id is not 0) and a
simulation that so far holds only its central body were wrongly refused.
