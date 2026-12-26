A central body's shape model can give its gravity (``add_body(..., shape_gravity=True)``): near the body, where its
spherical harmonics diverge, the field is the exact field of a uniform body filling the mesh (Werner and Scheeres 1997),
blended conservatively into the harmonics between ``shape_gravity_inner`` and ``shape_gravity_outer`` (new parameters
``SHAPE_GRAVITY_INNER`` and ``SHAPE_GRAVITY_OUTER``, 1.5 and 2 times the radius of the sphere that holds the mesh).
Every integrator uses it, with the central body's reflex and spin torque, and the energy of the system includes it. Its
figure can respond to its spin and the tides: the mesh is the observed shape, the frozen part of the figure is the mesh
less its response at the start, and the near field adds the degree-2 field of the change of the figure since then. See
"Gravity from the shape" in the user guide.
