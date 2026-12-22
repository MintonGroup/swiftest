Ringmoons is now an add-on rather than an integrator of its own: ``ringmoons=True`` (``RINGMOONS``) puts the ring and
seeds on any integrator that resolves collisions between massive bodies, SyMBA (or one built on it) or IAS15 with
``close_encounter_check=True``, and ``ringmoons_conversions`` (``RINGMOONS_CONVERSIONS``) chooses whether seeds and
massive bodies turn into each other. Left unset, conversions are on
whenever ``minimum_fragment_gmass`` is positive. The integrator names ``ringmoons`` and ``ringmoons-symba`` still work,
in Python and on the command line, and set the switches; older runs and parameter files load and restart as before.
Add-ons are now appended to a system (``append_addon``), so that an extension's add-on and Ringmoons can be used together.
