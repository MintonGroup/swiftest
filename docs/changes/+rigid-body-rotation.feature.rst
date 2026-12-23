Massive bodies, the central body included, can carry a full orientation: pass ``attitude``, a unit quaternion that turns
the body's frame into the inertial frame, to ``add_body`` or ``modify_body``. The body then follows rigid-body
rotation with its triaxial inertia tensor ``Ip`` instead of the orbit-averaged precession. Each step is a Lie-Poisson
splitting: torques are kicks, and between them the body rotates freely by the exact solution (Celledoni et al. 2008,
with Jacobi elliptic functions and Carlson integrals). The figure of an orbiting body has gravity: the degree-2 field of its
inertia tensor pulls on the central body, the other massive bodies and the test particles, which torque it in return, in
a kick that brackets the orbital step of any integrator and keeps the total angular momentum, orbital and spin, to
round-off; its potential is part of the energy. The external perturbers torque the figures too, and those changes are
booked to them. A body with an attitude can have a spherical harmonic field, ``c_lm`` (from pyshtools, such as a GRAIL
model of the Moon), in its body frame; its terms of degree 3 and up act on the other bodies as well. The degree-2 terms of
a field, and ``j2rp2`` of a central body, set the inertia tensor: they give the principal frame and the differences of
the principal moments, and the largest moment of ``Ip`` is kept, so a body's figure and its rotation can no longer
disagree. A central body with an attitude carries its ``j2rp2``,
``j4rp4`` or ``c_lm`` field in its body frame, so the field turns and tumbles with the body, and its spin takes the
reaction to the field's torque on the bodies, which keeps the total angular momentum to round-off (WHM, HELIO, SyMBA and
TU4). The rotational energy and angular momentum use the full tensor, and attitudes are saved in the output and restart
exactly. Bodies without an attitude, and runs where no body has one, are unchanged and run as fast as before. The new
example "Chaotic Rotation of Hyperion" reproduces the chaotic tumbling of Wisdom, Peale & Mignard (1984). This is part of
:issue:`291`.
