Test particles can carry physical properties for the non-gravitational forces: a radius, a density, the thermal
properties (albedo, emissivity, ``rot_k`` and ``gamma``) and a spin vector. Give a test particle a ``radius`` in
:meth:`~swiftest.Simulation.add_body` or :meth:`~swiftest.Simulation.modify_body`, which now also take a ``density``.
The properties are saved in the output and read back on a restart. They give a test particle no mass or gravity and do
not change its orbit; they are for the radiation forces of :issue:`218`. Output without them is
unchanged.
