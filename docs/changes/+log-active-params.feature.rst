The parameters echoed at the top of ``swiftest.log`` now leave out those that only configure a feature that is off, or
that the integrator does not use: ``TIDE_MODEL`` without tides, the Yarkovsky model settings without the Yarkovsky
effect, the shadow cut-off without radiation or the Vokrouhlicky model, ``GMTINY`` outside SyMBA, the collision model
and encounter settings for integrators that do not resolve collisions or search for encounters (WHM and Helio), and
``COARRAY`` where coarrays are not used. ``param.resolved.in`` in the output still holds every parameter.
