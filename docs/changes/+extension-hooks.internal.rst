Hooks that let a code built on SyMBA change it without editing SyMBA itself. A SyMBA massive body now gives the
distance at which two bodies collide (``collision_radius``) and the mass with which one pulls on another
(``encounter_pair_gm``) through procedures of its own, and it can carry extra per-body state that is written to and
read back from the output (``nextra_state``, ``get_extra_state``, ``set_extra_state``). An add-on may get ready as soon
as the system is built, before any body is read in (``setup``), and may take a collision and resolve it in place of the
run's collision model (``generate_collision``). A new file, ``src/swiftest/swiftest_extension.f90``, holds the
extension points of the Fortran code, which do nothing in Swiftest itself: an extension can give its integrator a name
of its own that runs as a built-in one, build the system with classes of its own, and own parameters that Swiftest
keeps and writes back out unread. A run on an extension's integrator keeps the built-in integrator in
``param%integrator`` and the extension's name in ``param%extension``, which the log and ``metadata.json`` report; the
integrator is set from its name by ``param%set_integrator``.
