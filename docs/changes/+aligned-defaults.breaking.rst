The solver and the Python frontend now start from the same defaults, those of the parameter reference, so a parameter
file that leaves keys out runs as the Python frontend would set it up. For the solver, ``DUMP_CADENCE`` is 1,
``CHK_CLOSE``, ``GR``, ``ROTATION`` and ``ENERGY`` are on, ``COLLISION_MODEL`` is ``FRAGGLE`` and ``ISTEP_OUT`` is 1
when the file does not give them; logical parameters can now be turned off as well as on (``GR NO`` used to be the same as
leaving ``GR`` out). For the Python frontend, a new simulation has no ``rmax`` or ``eject`` (``CHK_RMAX`` and ``CHK_EJECT``
are -1, which turns the checks off) instead of 10000 AU, so a body is discarded for its distance only when one is set; an
unset bound of ``CHK_QMIN_RANGE`` leaves the range open on that side; and ``MIN_GMFRAG`` is -1, which makes Fraggle use
``GMTINY``, instead of 0. A negative ``minimum_fragment_gmass`` asks for the same.
