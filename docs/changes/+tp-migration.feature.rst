Test particles can migrate: ``add_body`` and ``modify_body`` take a per-particle migration timescale ``tau_a``, and the
particle feels the drag ``-v / (2 tau_a)`` relative to the central body, so its semimajor axis changes as
``exp(-t / tau_a)`` while its eccentricity is unchanged on average and its inclination not at all. The symplectic
integrators apply it exactly in the same half-step operator as Poynting-Robertson drag. ``tp_states.arrows`` gains a
``tau_a`` column when any test particle has one, and a restart keeps it.
