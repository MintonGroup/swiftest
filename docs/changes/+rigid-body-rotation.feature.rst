Massive bodies, the central body included, can carry a full orientation: pass ``attitude``, a unit quaternion that turns
the body's frame into the inertial frame, to ``add_body`` or ``modify_body``. The body then follows rigid-body rotation
with its triaxial inertia tensor ``Ip`` instead of the orbit-averaged precession. Each step is a Lie-Poisson splitting:
torques are kicks, and between them the body rotates freely by the exact solution (Celledoni et al. 2008, with Jacobi
elliptic functions and Carlson integrals). The figure of an orbiting body has gravity: the degree-2 field of its inertia
tensor pulls on the central body, the other massive bodies and the test particles, which torque it in return, in a kick
that brackets the orbital step of any integrator and keeps the total angular momentum, orbital and spin, to round-off;
its potential is part of the energy. The external perturbers torque the figures too, and those changes are booked to
them. A body with an attitude can have a spherical harmonic field, ``c_lm`` (from pyshtools, such as a GRAIL model of
the Moon), in its body frame; its terms of degree 3 and up act on the other bodies as well. The degree-2 terms of a
field, and ``j2rp2`` of a central body, set the inertia tensor: they give the principal frame and the differences of the
principal moments, and the largest moment of ``Ip`` is kept, so a body's figure and its rotation can no longer disagree.
The figure of a massive body with an attitude can respond to its spin and the tides as a Maxwell body (Correia et al.
2014): give it ``k2_fluid``, and optionally ``k2_elastic``, ``relaxation_time`` and ``frozen_inertia``. Its inertia
tensor is then a frozen part plus a response that relaxes toward the hydrostatic shape of its spin and of the tides of
the central body, the other massive bodies and the external perturbers. A body can have several relaxation modes
instead, each with its Love number and time (``k2_mode`` and a list ``relaxation_time``): its Love number is then k(s) =
k2_elastic + sum of k2_mode / (1 + s relaxation_time), the form of any linear viscoelastic body, such as the layered
Maxwell interiors of Gevorgyan, Matsuyama & Ragazzo (2023). Each relaxation mode starts in the steady state of the
body's present spin and orbit, so a slow mode holds the mean tide in the body's frame (in a 1:1 or 3:2 spin-orbit
resonance, or averaged about the spin axis), and by default the frozen part is the observed figure less that response,
as for the fossil figure of the Moon (Keane & Matsuyama 2014). A body whose figure responds, the central body included,
can have a spherical fluid core (``core_inertia`` and ``core_friction``): only its mantle then rotates as a rigid body,
and the core, which keeps its own angular velocity (``core_rot``), is coupled to it by friction at their boundary
(Ragazzo et al. 2022), whose energy is booked to the tides. The deformation keeps the total angular momentum, the work
done on the figure is booked to the tides, and such a body is left out of the constant-time-lag tides. The central
body's figure responds in the same way: its field, carried as ``c_lm``, follows its figure, and it deforms where the
field acts within each integrator's step, so it does not lag. The fields of the bodies with an attitude, the parameters
of the figures that respond and their deformation are read back from the output, so ``init_cond_from_frame`` continues
the same figures. A central body with an attitude carries its ``j2rp2``, ``j4rp4`` or ``c_lm`` field in its body frame,
so the field turns and tumbles with the body, and its spin takes the reaction to the field's torque on the bodies, which
keeps the total angular momentum to round-off. IAS15 instead integrates the rotation with the orbits: the attitudes and
spin angular momenta of every body with an attitude, central body included, the fluid cores and the relaxation modes of
the figures that respond are first-order quantities in its equations of motion (Liouville's equations), the forces of
the figures act on the orbits at every one of its sub-steps, and the work of the tides and of the external perturbers is
booked by its quadrature. It keeps the energy of a tumbling body to round-off, so it is the accurate reference against
which the splitting of the other integrators converges as the square of the step. Every integrator follows every part of
the rotation: the attitudes, the figures, the figures that respond, the fluid cores and the oriented central body. RMVS
gives its test particles the pull of the figures, and the field of a central body with an attitude, in every one of its
encounter substeps, so a particle that passes close to a planet feels the planet's figure all along its path. The
rotational energy and angular momentum use the full tensor, and attitudes are saved in the output and restart exactly.
Bodies without an attitude, and runs where no body has one, are unchanged and run as fast as before. The new example
"Chaotic Rotation of Hyperion" reproduces the chaotic tumbling of Wisdom, Peale & Mignard (1984), and the new example
"The Moon's Physical Librations and Cassini State" gives the Moon its GRAIL field, the slow mantle modes of Gevorgyan,
Matsuyama & Ragazzo (2023) with fast modes fit to the Love number and Q from lunar laser ranging, and a fluid core, and reproduces its Cassini state, the period of its free libration and its
forced librations in longitude (Eckhardt 1981). Rubble piles have their own response: ``add_body`` and ``modify_body`` take ``rheology="rubble_pile"``, with the elastic Love number of Goldreich & Sari (2009) and the Q / k2 of binary asteroids (Nimmo & Matsuyama 2019), or ``"rubble_pile_excited"``, with the Q / k2 = 50 of Burnett et al. (2026), fit as relaxation modes with a flat Q over a band of tidal periods (``q_over_k2`` and ``tidal_band`` change them; ``swiftest.rheology.flat_q_modes`` and ``rubble_pile_modes`` give the modes). A relaxation mode can instead slip by friction (``friction_yield``): it holds while the tide sweeps less than its yield and slides beyond it, so its dissipation does not depend on the frequency and a libration below the yield is not damped; modes with a spread of yields make an Iwan model. With these presets the eccentricity of a binary of rubble piles damps as Goldreich & Sari (2009) predict, at 19/28 of the rate the primary's tide raises it. IAS15 follows the relaxation modes in its choice of sub-step. A figure that responds need not have a step that resolves its spin: over a step in which it turns by more than a hundredth of a radian, each relaxation mode is advanced exactly for a body spinning uniformly about its axis, its parts that turn with the tide in the body frame analytically, and the work done on it is integrated exactly, so a fast rotator such as the young Earth is stepped at the orbit of its satellite rather than at its spin. A body whose figure responds and that starts inside the fluid Roche limit of a body that raises a tide on it is warned, since its response is linear. The new example "Tidal Damping of a Rubble-Pile Secondary's Libration" damps the libration of a Dimorphos-like secondary with a viscous rubble pile and with friction, which leaves a libration near its smallest yield. The splitting integrators stay second order in the step for a central body whose figure has an instantaneous elastic part, which follows its spin and the tides at once rather than turning with the body: the body drifts freely in the principal frame of the part that lags, with the isotropic moment of its spin flattening solved from the angular momentum exactly, its kicks take the elastic spin flattening at the midpoint of the kick, its angular velocity is the one whose spin flattening is its own, and its attitude turns by the rest of that angular velocity in the kicks at either end of the step. The work of the tides on a figure is booked by the trapezoidal rule over the interval between deformations, so the numerical part of the energy error converges as the square of the step as well, and the external perturbers' tides on the central body, whose potential is part of the energy, are part of the work in every integrator, IAS15 included. Each relaxation mode relaxes toward the equilibrium of the spin that the new figure itself has in the middle of the kick that closes the step, found by a fixed-point iteration on the summed response of the modes, so the fast modes converge as the square of the step too, at a few percent of the step's cost. The output keeps the angular velocity a figure's response was last found with, so a restart continues it exactly. This is part of :issue:`291`.
