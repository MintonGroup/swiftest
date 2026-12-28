With ``rotation=True``, ``modify_body`` given a new mass (``Gmass`` or ``mass``) but no ``rot``, ``Ip`` or ``rotphase``
reset the body's spin to zero, its moments of inertia to 0.4, and its rotational phase to zero. They are now kept. This
also stopped the spin of the host that ``add_external_perturbers`` adds to the outer simulation, which takes the inner
system's total mass, and reset its moments.
