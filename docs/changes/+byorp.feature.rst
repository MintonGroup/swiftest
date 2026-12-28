Illuminated rotating meshes now receive photon forces and torques automatically, including
self-shadowing, eclipses and heat conduction for positive thermal inertia. Yarkovsky, YORP and
BYORP can arise from the same calculation. Set ``facet_radiation=False`` to opt out.
``Simulation.set_shape_recoil`` generates spin YORP and orbital BYORP tables from the same surface mesh.
The orbital force follows the attitude of a massive secondary and the orbit-averaged illumination.
A prescribed ``byorp_accel`` is also available. See :ref:`byorp` and :issue:`289`.
