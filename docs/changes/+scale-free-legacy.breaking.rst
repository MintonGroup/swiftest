A Swift or Swifter run converted without ``units`` (or ``MU2KG``, ``DU2M`` and ``TU2S``) is imported scale-free: G = 1
and its numbers unchanged, as Swift and Swifter themselves treat them, instead of in units guessed from the central
body's G*M. A warning suggests units when that G*M looks like the Sun's in a common system. ``Simulation.is_scale_free``
tells such a run apart; GR, tides, Yarkovsky, YORP, radiation, Fraggle and Ringmoons refuse to run on it until
``set_unit_system`` (given all three units) attaches units, which leaves every number as it is. Giving only some of
``MU2KG``, ``DU2M`` and ``TU2S`` without a preset now raises.
