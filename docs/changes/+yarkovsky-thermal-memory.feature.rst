The VOKROUHLICKY Yarkovsky model now gives each body a thermal state: the temperature along its spin axis on radial layers
(32 by default, set with ``yarkovsky_nlayer``), which the solver advances in time with the heating of each moment. The seasonal force, its lag, eccentric
orbits, a planet's year, and the eclipses by the central body and by massive bodies all come out of the integration,
so a ring particle that passes through its planet's shadow feels the Yarkovsky-Schach effect without a separate model.
The state is saved with each frame (``thermal_state`` in ``sim.to_xarray("data")``) and carried across restarts. A new
gallery example compares ring particles around a luminous Saturn with the seasonal planetary Yarkovsky and
Yarkovsky-Schach accelerations of Vokrouhlický et al. (2007) (:issue:`218`). See :doc:`user-guide/Yarkovsky-effect`.
