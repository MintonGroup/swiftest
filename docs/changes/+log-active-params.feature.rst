``swiftest.log`` starts with the parameter file of the run as nested YAML, instead of a list of classic ``KEY value``
lines. A feature that is off is shown as ``enabled: false``, without its settings, and the settings that the integrator does
not use are left out, such as ``gmtiny`` outside SyMBA and the collision model for integrators that do not resolve
collisions (WHM and Helio). ``param.resolved.in`` in the output still holds every parameter.
