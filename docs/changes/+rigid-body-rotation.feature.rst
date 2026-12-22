Massive bodies, the central body included, can carry a full orientation: pass ``attitude``, a unit quaternion that turns
the body's principal frame into the inertial frame, to ``add_body`` or ``modify_body``. The body then follows rigid-body
rotation with its triaxial inertia tensor ``Ip`` instead of the orbit-averaged precession. Each step is a Lie-Poisson
splitting: torques are kicks, and between them the body rotates freely by the exact solution (Celledoni et al. 2008,
with Jacobi elliptic functions and Carlson integrals). An orbiting body takes the torques of the central body, the other
massive bodies and the external perturbers on its figure, as point masses; until the figures of orbiting bodies act on
the orbits, the changes these make are booked as modeled. A central body with an attitude carries its ``j2rp2``,
``j4rp4`` or ``c_lm`` field in its principal frame, so the field turns and tumbles with the body, and its spin takes the
reaction to the field's torque on the bodies, which keeps the total angular momentum to round-off (WHM, HELIO, SyMBA and
TU4). The rotational energy and angular momentum use the full tensor, and attitudes are saved in the output and restart
exactly. Bodies without an attitude, and runs where no body has one, are unchanged and run as fast as before. The new
example "Chaotic Rotation of Hyperion" reproduces the chaotic tumbling of Wisdom, Peale & Mignard (1984). This is part of
:issue:`291`.
