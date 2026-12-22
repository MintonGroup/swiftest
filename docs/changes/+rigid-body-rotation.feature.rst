Massive bodies can carry a full orientation: pass ``attitude``, a unit quaternion that turns the body's principal
frame into the inertial frame, to ``add_body`` or ``modify_body``. The body then follows rigid-body rotation with its
triaxial inertia tensor ``Ip`` instead of the orbit-averaged precession, in every integrator. Each step is a Lie-Poisson
splitting: the torques of the central body, the other massive bodies and the external perturbers on the body's
figure, as point masses, are kicks, and between them the body rotates freely by the exact solution (Celledoni et al.
2008, with Jacobi elliptic functions and Carlson integrals). The rotational energy and angular momentum use the full
tensor. Until the figures of orbiting bodies act on the orbits, the changes the torques make are booked as modeled.
Attitudes are saved in the output and restart exactly. Bodies without an attitude, and runs where no body has one, are
unchanged and run as fast as before. The new example "Chaotic Rotation of Hyperion" reproduces the chaotic tumbling of
Wisdom, Peale & Mignard (1984). This is part of :issue:`291`.
