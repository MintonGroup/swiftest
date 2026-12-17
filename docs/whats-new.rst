.. currentmodule:: swiftest

What's New
==========

.. include:: _generated/unreleased.rst

.. towncrier release notes start

.. _whats-new.2026.12.6:

:release:`v2026.12.6`
---------------------

New Features
~~~~~~~~~~~~
- A new integrator, IAS15 (``integrator="ias15"``, :issue:`44`), the fifteenth-order integrator with adaptive step-size control of Rein & Spiegel (2015), ported from REBOUND with the step-size criterion of Pham, Rein & Spiegel (2024). The step ``dt`` of the run is the interval at which IAS15 meets the rest of Swiftest (output, spins, tides and external perturbers); IAS15 covers it with as many sub-steps as the accuracy ``ias15_epsilon`` (default 1e-9; zero for fixed sub-steps of length ``dt``) needs, and carries its choice of sub-step from one step to the next. The torques on the central body's spin, from its non-spherical field on the orbiting bodies and from the external perturbers on its figure, are integrated with the orbits, so the spin does not depend on ``dt``. The work of the non-gravitational forces and of the perturbers' torque is booked in the energy ledger by quadrature over the sub-steps. Like T+U, it applies general relativity on true velocities. Unlike WHM, Helio and T+U, it finds collisions: after each sub-step, with ``close_encounter_check=True``, it finds the bodies that touch or passed through each other, test particles that hit a massive body, and bodies that hit the central body, and resolves them at that moment with the collision model (``"merge"``, ``"bounce"`` or ``"fraggle"``) before going on with the step. IAS15 therefore tracks rotation whenever it checks for close encounters. It starts afresh at every dump of the restart files, so restarted runs are exact.
- A new integrator, T+U (``integrator="tu4"``, :issue:`45`), the fourth-order symplectic scheme of Forest & Ruth (1990) and Candy & Rozmus (1991) applied to the Hamiltonian split into kinetic and potential energy, as in the tu4 integrator of Gladman, Duncan & Candy (1991). Every body moves along a straight line between three kicks per step from the total acceleration of every force (``accel_total``). Because it does not treat the central body's pull separately, it does not need a dominant central body, but its step must resolve the shortest orbit: its error falls as the fourth power of the step. It supports non-spherical central bodies, rotation, tides, the Yarkovsky force, radiation, user-defined forces and external perturbers, and restarts exactly. General relativity is applied as the velocity-dependent acceleration of Quinn et al. (1991) on true velocities, not the pseudovelocities of the other integrators. The forces that depend on velocity (general relativity and the Yarkovsky force) are solved for at the middle of each kick, which keeps the scheme symmetric in time and fourth order, though not symplectic. The external perturbers' torque on the central body's spin is also applied in the kicks, so the spin converges at fourth order too. T+U does not detect close encounters.
- A new integrator, ringmoons-symba (``integrator="ringmoons-symba"``, :issue:`99`), joins the Ringmoons ring model to SyMBA. Seeds that grow past ``minimum_fragment_gmass`` become SyMBA massive bodies, which interact fully with each other and with the central body, collisions included, and still take up ring material and feel the ring's Lindblad torques as seeds do. A body turns back into a seed when its G m falls below half of ``minimum_fragment_gmass`` or its orbit moves inside the rigid Roche limit; the gap between the two thresholds keeps a body near the cut-off from switching back and forth. Seeds do not feel the bodies' gravity, so a seed in a body's feeding zone (10 mutual Hill radii, widened by the body's radial excursion a e) merges into it. Conversions, mergers and the ring's pull on the bodies keep the system's angular momentum to rounding error, and the energy of conversions goes to the ``ringmoons_conversions`` ledger entry. The step must resolve the orbits of the innermost bodies, so ringmoons-symba follows the start of a ring-moon cycle rather than the whole of it. See :doc:`user-guide/ringmoons` and ``examples/Ringmoons/Hesselbrock_and_Minton_2017_Mars_Ring_Cycle/ring_cycle_HM2017_symba.py``.
- One-way nested simulations (:issue:`186`). ``Simulation.add_external_perturbers`` lets a satellite system, run at its own short step, be perturbed by the bodies around it (the Sun and planets, say). Those run as a second Swiftest simulation in their own directory, at a step set by their own orbits, and hold the satellite system as a single body at its barycenter. Their positions are interpolated with cubic Hermite splines between their steps, and their tidal force is computed without loss of precision for distant perturbers. The perturbers also torque the spin of a non-spherical central body (for Mars, the Sun precesses its axis once in about 171,000 years) and the figures of the orbiting bodies, and pull on the central body's bulge. Any integrator can be the main simulation, and RMVS test particles feel the perturbers during close encounters. The ``external_perturbers`` ledger entry records the work and torques of the perturbers, and nested runs restart exactly. ``Simulation.suggest_dt`` suggests a step of 1/20 of the shortest orbital period, and ``Simulation.run`` uses it when no step was set. See :doc:`user-guide/external-perturbers` and the new gallery example 4.3 (Laplace plane).
- Ringmoons books the energy it changes in two new ledger entries: ``ringmoons`` (the ring's viscous dissipation, material and seeds that fall onto the central body or are destroyed inside the rigid Roche limit, the central body's gain in binding energy, seed mergers, and the energy moved by accretion and Lindblad torques) and, for ringmoons-symba, ``ringmoons_conversions`` (seeds and bodies turning into each other). With them the energy of a Ringmoons run closes to rounding error: over the first year of the Hesselbrock & Minton (2017) Mars ring, the reported energy error is 7e-17, where the ring's dissipation used to show as an error of several percent. A new user guide page, :doc:`user-guide/ringmoons`, describes the ring, the seeds and ringmoons-symba.
- ``examples/Fraggle/Fragmentation/visualize_fragmentation.py`` shows a Fraggle collision in 3D with PyVista. It opens just after the impact and draws the bodies as spheres that turn with their spins; ``n`` and ``b`` step forward and back through the frames, and ``a`` shows or hides the velocity arrows (work toward :issue:`88`).

Breaking Changes
~~~~~~~~~~~~~~~~
- Ringmoons no longer has a tidal model of its own. Its seeds, like the massive bodies, now migrate through Swiftest's tides (``swiftest_tides_pair``, the one tidal kernel), in the model chosen by ``tide_model`` and with the central body's ``k2`` and ``Q`` or ``tidal_time_lag``; the heat goes to the ``tides`` ledger. The old placeholder, a stripped-down constant-Q torque (Cheng et al. 2014 at zero eccentricity) that always used ``k2`` and ``Q``, is removed, and the massive bodies of ringmoons-symba no longer feel it on top of Swiftest's tides. Ringmoons requires ``tides=True``. To keep the old behavior of a run that gives the central body ``Q``, set ``tide_model="CONSTANT_Q"``: with the default constant-time-lag model and no ``tidal_time_lag``, the seeds feel no tides.
- SyMBA's encounter shells are never smaller than 6.5 Hill radii, as they were before v2026.12.4. The outermost shell is the larger of the free-fall radius, (G m)^(1/3) (30 dt)^(2/3), and 6.5 Hill radii, with the Hill radius taken at the body's distance from the central body at the start of the step. The free-fall radius shrinks with the step size, and with a step shorter than 1/20 of an orbit it fell inside the Hill sphere, where the encountered body's pull is no longer a small perturbation of the orbit about the central body. An encounter that went deep inside it was then integrated to an accuracy set by the free-fall ratio alone, so it did not improve as the step was reduced: a test particle passing 0.3 Hill radii from a moon had an error of 4e-3 at every step from 1/300 to 1/1200 of the moon's orbital period. It now falls as the square of the step (3.5e-4 to 2.3e-5 over the same range). Using the current distance instead of the semi-major axis keeps the shells of bodies on wide or nearly parabolic orbits, such as collision fragments, from growing large, which is why the free-fall shells were adopted. Runs with steps shorter than 1/20 of an orbit and close encounters change.
- User-defined forces (``swiftest_user_kick_getacch_body``) no longer take the logical argument ``lbeg``; remove it from an older ``swiftest_user.f90``. The time ``t`` says when the force acts: the massive bodies' positions at ``t`` are ``nbody_system%pl%r_at(t)`` and the central body's rotation phase is ``nbody_system%cb%rotphase_at(t)`` (see :doc:`user-guide/custom-forces`).
- WHM and RMVS: a massive body whose Kepler drift fails is now discarded, with status ``DISCARDED_DRIFTERR``, and the run goes on. Before, the run stopped. Helio and SyMBA already did this. A failed drift now leaves the body's state where it was, instead of non-finite values, so in WHM the heliocentric positions of the bodies outside it stay finite until it is removed. RMVS treats a failure in the drifts that interpolate the planets during an encounter the same way.

Bug Fixes
~~~~~~~~~
- A hyperbolic orbit given in orbital elements with a negative semimajor axis (a common convention) was turned into the reflection of the intended orbit, through the central body. Either sign now gives the same orbit; positive values, which ``xv2el`` returns, give the same results as before.
- A run that stopped on an error ended with ``ERROR STOP (/, "Terminating Swiftest (version ", A, ") due to error!")``, the format string of the message instead of the message, which is already printed just before. It now ends with a plain ``ERROR STOP 1``. The usage message now lists the ``tu4`` and ``ias15`` integrators.
- Massive bodies kept a placeholder density of 1 instead of the one their mass and radius give. Ringmoons uses the density: the bodies of ringmoons-symba took a new radius from it when the ring changed their mass, and a body that became a seed jumped in binding energy when its radius was next set from it. The density is now set from the mass and radius when the bodies are read in.
- RMVS: during a close encounter, the time passed to the test particles' inner steps was taken from the wrong loop counter, so the pericenter checks and user-defined forces saw the wrong time.
- RMVS: inside a close encounter, the substeps used the central body's rotation phases of the whole step instead of those of their own times, and the encountering test particles felt the central body's field with the spin axis, rotation phase and gravity coefficients it had when the run was set up. A test particle passing 0.3 Hill radii from a moon of a fast-spinning triaxial planet now converges at second order, with an error 50 to 160 times smaller.
- RMVS: when a close-encounter kick recomputed accelerations at the start of an inner substep (as it does when the central body's spin axis turns), the encountered planet's position from the end of the substep was used for the central body's non-spherical gravity and other heliocentric forces.
- Ringmoons: a seed destroyed inside the rigid Roche limit was spread into the ring as a Gaussian sampled on the ring's bins, and whatever the samples missed of the seed's mass was lost. With coarse bins this was up to about 1% of the seed. The distribution is now normalized over the bins, so the ring takes all of it.
- Ringmoons: the ring and seeds slowly lost angular momentum, by about :math:`10^{-10}` of the total over 20 ky of the Hesselbrock & Minton (2017) Mars setup. A seed could take more material from its ring bin than the bin held. The limiter that kept the ring's surface density non-negative then moved the overdrawn mass to the bin past the outer edge. On top of this, the Runge-Kutta step that advanced the seeds did not keep angular momentum, because a seed's angular momentum is not linear in its semimajor axis and mass. Seeds now advance their angular momentum directly, and they cannot overdraw a bin. The ring and seeds now keep the system's angular momentum and mass to rounding error (:issue:`207`).
- Rotation: the central body's spin is set from its angular momentum (its value at the start plus the change since then) in several places, among them the J2 kick, SyMBA discards and, now, tides. Each had its own copy of the formula, compiled with different floating-point rules, so the same angular momentum could give spins that differed in the last bit. When two of them alternated every step, the system's angular momentum drifted by about :math:`5\times10^{-17}` of itself per step: with a ringmoons-symba body around oblate Mars as the ring fed it, :math:`10^{-7}` over :math:`10^5` y. They now share one routine. Tides also convert only the change in a body's spin between radians and degrees, because converting the whole spin there and back raises it by about :math:`2\times10^{-17}` of itself on average. Runs with rotation and tides change in the last bits.
- Runs could stop at random with a bus error (about one run in ten on macOS for an RMVS run with a few thousand test particles). The quicksort's partition scanned the array with no bound on its index, relying on the pivot to stop it. Since reading before the array is not allowed, the optimizer was free to load one or two elements ahead of the scan, and when the array started on a page boundary those loads fell outside it. The scans now stop at the ends of the array. This never changes which elements are compared, so sorts and results are unchanged.
- Spherical harmonic gravity (``c_lm``): two factors that renormalize the associated Legendre functions in the acceleration were computed in single precision, so the field of a central body given by ``c_lm`` was accurate only to about 1e-8 of itself. For Mars's J2 given as C20 = -J2/sqrt(5), the accelerations now agree with those of ``j2rp2`` to 1e-13, where they differed by 1e-8 of the J2 term. Runs that use ``c_lm`` change at that level.
- Spherical harmonic gravity (``c_lm``): when the spin axis of the central body moved, its non-axisymmetric field turned about the axis without the torque doing work, so energy was not conserved. The rotation phase is measured from the node of the equator on the reference plane, and the node was not carried along with the body as the axis moved. Near the pole of the reference plane the node swings round quickly. With the spin along z, the moons tipped the axis by 1e-5 and the node jumped by 83 degrees, turning the field with it; the energy error, 6e-7 in SyMBA and IAS15 with a C22 of 1e-3, did not fall with the step size. The body is now turned with its axis by the shortest rotation that takes one axis to the other, and the rotation phase is corrected for the node's motion (``cb%phase_twist``). The phase stays measured from the node, as before, so outputs keep their meaning and restarts stay exact. In SyMBA that error now falls as the square of the step (5e-9 at a step of 1e-4 y), and IAS15 conserves energy to round-off. Runs with a ``c_lm`` field whose spin axis moves change; those whose axis does not move are bit-for-bit unchanged.
- SyMBA and RMVS: on a step with a close encounter, the rotation phase of a central body with a non-axisymmetric gravity field (``c_lm``) did not advance. The step without encounters advances it, but the encounter step goes through a different routine, so the field stopped turning for each such step and fell behind by the time spent in encounters. In SyMBA this was an energy error that did not fall with the step size (2e-6 of the energy with a C22 of 1e-3 in ``tests/test_cb_spin_torque.py``, now 1e-8 and second order).
- SyMBA: on a step with a close encounter, the kicks that close the step were given the time at its start instead of its end. The external perturbers and user-defined forces that depend on time were therefore evaluated at the start of the step for both of its kicks. Steps without encounters, which go through Helio's step, were not affected. With the Sun and Jupiter perturbing a satellite system, a massive moon's error over an encounter of a test particle at 0.3 Hill radii fell from 2.0e-8 to 1.4e-8 of its distance.
- SyMBA: saving encounter trajectories (``encounter_save="trajectory"`` or ``"both"``) changed the integration. The snapshot taken at the start of a step with an encounter overwrote the masks the integrator uses, so the bodies in the encounter missed that step's opening kick from the bodies outside it. Snapshots now leave the integration bit-for-bit unchanged, and the test particle velocities they record are barycentric, like those of the massive bodies.
- SyMBA: the energy of a collisional cascade was over-counted in ``E_collisions``. Each pass of the cascade booked its energy change measured from the energy before the first pass, so a cascade of N passes booked E₁ + … + E_N − N·E₀ instead of E_N − E₀, and the reported energy error grew with every pass. Trajectories are unchanged; only ``E_collisions`` and the energy error of runs with cascades change.
- WHM and RMVS: after a massive body was discarded (by ``rmin``, ``rmax``, ``qmin`` or a failed drift), the bodies kept their Jacobi masses from before. A body outside the discarded one went on drifting about the interior mass including it, which changed its mean motion: with a Jupiter-mass body discarded, Jupiter and Saturn were 17 degrees off in mean anomaly after 2000 years. The Jacobi masses are now rebuilt on every discard, and the next step rebuilds the Jacobi coordinates and accelerations.
- ``Simulation.get_parameter`` no longer raises ``KeyError: 'DT'`` when it is asked for some of the time parameters of a
    simulation whose step size has not been set yet.
- ``swiftest.core.laplace_coefficient``: near ``alpha = 1`` (``alpha >= 0.9``), the derivatives of :math:`b_s^{(0)}` never returned, because the series was started with order :math:`-1` instead of :math:`+1` (:math:`b_s^{(-j)} = b_s^{(j)}`, Murray & Dermott 1999, eq. 6.69). The series near ``alpha = 1`` also started its sum at 1e-8 instead of 0, and both series used a convergence tolerance below machine precision. The coefficients and their first two derivatives now agree with direct quadrature to about 1e-11.

Performance
~~~~~~~~~~~
- OpenMP regions now run either serially or with the full team set by ``OMP_NUM_THREADS``, never with a team size in between. The tuning (``omp_tuning_nthreads``) and the gravity pair kernels chose team sizes region by region, and libgomp destroyed and created threads every time consecutive regions asked for different sizes: a SyMBA run with 8 fully interacting bodies and about 5000 others alternated between 2 and 8 threads every step and ran at 24 ms per step on 8 threads, against 4.4 ms on one. Single-threaded runs are unchanged; threaded runs change in the last bits, where the team size sets the order of the pair kernels' sums.
- Ringmoons: the ring is advanced implicitly, together with the torques from the seeds, and one first-order step that cannot overdraw the ring replaces the seeds' adaptive Runge-Kutta step. Because the ring step is stable at any length, sub-steps can be about 8 times longer. 20 ky of the Hesselbrock & Minton (2017) Mars setup takes 11 s instead of 143 s, with the same results to within the scatter that individual seed mergers cause (:issue:`207`).
- SyMBA keeps the cube roots of the encounter radii (``symba_util_set_rhill_shell``, ``symba_util_shell_radius_pl``) between steps while the masses stay the same, instead of taking them again for every body each step and for every pair in each encounter check and kick. ``symba_util_pl_at_level`` finds the bodies at a recursion level in one pass over the encounter lists instead of two. Results are bit-for-bit unchanged. In a run of four giant planets and 2000 planetesimals, and in one of 8 embryos and 5000 planetesimals, a step is about 3% faster; ``symba_util_pl_at_level`` matters most when encounters go many levels deep.
- SyMBA's broad phase for encounters between fully and partially interacting massive bodies rebuilt its sorted envelope lists from scratch whenever any body left its cached radial shell, which with a few thousand planetesimals happened on nearly every step. It now keeps the sort orders from one rebuild to the next and updates them with an insertion sort, since only a few envelopes change per step. A SyMBA run with the giant planets and 2000 planetesimals is 34% faster (22.4 s to 14.9 s). The central-body discard check also skips the energy, and its square root, for bodies inside ``rmaxu``. Results are bit-for-bit unchanged.

Internal Changes
~~~~~~~~~~~~~~~~
- A new system procedure, ``accel_total``, gives the total acceleration of every body at a time ``t`` from its current state: the central body's and the orbiting bodies' gravity, the indirect terms, the central body's non-spherical field and its reflex, general relativity, the Yarkovsky force, radiation, user-defined forces and the external perturbers. It also returns the central body's acceleration relative to the barycenter. It is assembled from the same routines as the kicks, and integrators that integrate the equations of motion directly, rather than splitting them into drifts and kicks, will use it. ``swiftest.core.accel_total`` evaluates it for the initial conditions of a run, and ``tests/test_accel_total.py`` checks it against a direct sum for WHM, Helio and SyMBA.
- Add-ons: physics that is not part of the orbital integration can now run alongside an integrator without a system type of its own. An add-on extends ``swiftest_addon`` and overrides the hooks it needs: ``initialize`` (after the system is read in), ``before_orbits`` and ``after_orbits`` (around the orbital step, inside the spin and tide half-steps), ``add_conservation`` (its energy, angular momentum and mass) and ``prepare_snapshot``. The system keeps them in ``addons``. Ringmoons is the first: its ring and seeds are now a ``ringmoons_addon`` on a SyMBA system, and ``ringmoons_nbody_system``, ``ringmoons_cb``, ``ringmoons_pl``, ``ringmoons_tp`` and ``ringmoons_parts`` are gone. Results are bit-for-bit unchanged.
- Changes are now recorded as fragments in ``docs/changes/`` (one file per change) instead of edits to ``docs/whats-new.rst``, so that pull requests no longer conflict over the changelog. ``towncrier build`` collects them at a release, and the documentation shows them under "Unreleased" until then. See "Recording changes for the changelog" in :doc:`contributing`.
- Code that WHM, Helio, RMVS and SyMBA each repeated is now shared: the general relativity acceleration and p**4 position kick (``swiftest_gr_kick_getacch_body``, ``swiftest_gr_p4_all``), the Kepler drift of a body (``swiftest_drift_body_kepler``), the chain of radiation, user-defined forces and external perturbers (``swiftest_kick_accel_extra_pl`` and ``_tp``), and SyMBA's list of test particles at a recursion level (``symba_util_tp_at_level``) and drift of the listed bodies. Helio inherits WHM's orbital step instead of wrapping it (``helio_step_orbits`` is removed). Results are bit-for-bit unchanged, and so is the speed.
- Every integrator's step now goes through one shared routine, ``swiftest_step_system``, bound to the base system type as the non-overridable ``step``. It applies what all integrators share around the orbital step: the spin and tide half-steps, the central body's rotation phase at the start and end of the step, and the time update. Each integrator supplies only its orbital step, the deferred ``step_orbits`` (the former ``whm_step_system``, ``helio_step_system``, ``rmvs_step_system``, ``symba_step_system`` and ``ringmoons_step_system``). The main loop and the nested perturber simulation previously each repeated this sequence, and the WHM, SyMBA and RMVS steps each advanced the rotation phase themselves, which is how the encounter steps of SyMBA and RMVS came to miss it. Results are bit-for-bit unchanged, and so is the speed.
- Fortran housekeeping: the Ringmoons sources and other files follow the style guide (comma spacing, FORD documentation and ``intent`` on every procedure argument, no trailing whitespace), and the compiler warnings from ``-Wall -Wextra`` are fixed: unused variables and parameters are removed, the quadruple-precision unit conversions are rounded to double precision explicitly, and a few latent errors are corrected (the Yarkovsky-Schach ring torque read its ``intent(out)`` argument, now ``intent(inout)``; the unused ``swiftest_util_set_rhill_approximate`` wrote into an unallocated array; ``laplace`` left its result undefined for an unknown series). Results are bit-for-bit unchanged.
- Fortran housekeeping: the remaining sources follow the style guide (comma spacing, 3-space indentation, no trailing whitespace, FORD documentation and ``intent`` on every procedure argument). Among the ``-Wall -Wextra`` warnings these files raised, the unused variables, the intrinsic names shadowed by local procedures and an impure function that could be skipped are fixed. gfortran warned that the team size of one OpenMP loop in ``encounter_check`` was used uninitialized; the loop now receives it explicitly. The style guide now sets a 512-character limit on line length, matching the compiler flags, in place of the 132 characters of the Fortran standard. Results are bit-for-bit unchanged.
- Hooks that let a code built on SyMBA change it without editing SyMBA itself. A SyMBA massive body now gives the distance at which two bodies collide (``collision_radius``) and the mass with which one pulls on another (``encounter_pair_gm``) through procedures of its own, and it can carry extra per-body state that is written to and read back from the output (``nextra_state``, ``get_extra_state``, ``set_extra_state``). An add-on may get ready as soon as the system is built, before any body is read in (``setup``), and may take a collision and resolve it in place of the run's collision model (``generate_collision``). A new file, ``src/swiftest/swiftest_extension.f90``, holds the extension points of the Fortran code, which do nothing in Swiftest itself: an extension can give its integrator a name of its own that runs as a built-in one, build the system with classes of its own, and own parameters that Swiftest keeps and writes back out unread. A run on an extension's integrator keeps the built-in integrator in ``param%integrator`` and the extension's name in ``param%extension``, which the log and ``metadata.json`` report; the integrator is set from its name by ``param%set_integrator``.
- Integrators built on SyMBA outside this repository can now register themselves with the Python side through the new ``swiftest.extensions`` module, instead of editing ``simulation.py``, ``constants.py`` and ``arrow_data.py``. ``register_integrator`` makes a new integrator name accepted wherever one is (including the name the Fortran side writes to ``metadata.json``), treats it as SyMBA in the checks that apply to SyMBA, reads and writes its ``param.in`` keys, passes its prefixed keyword arguments from ``set_parameter`` and the ``Simulation`` constructor to its own setter (and ``get_parameter`` to its getter), and writes and reads its extra per-body columns of ``pl_states.arrows``. The built-in integrators are listed once, in ``swiftest.constants.IntegratorName`` and ``INTEGRATOR_NAMES``, and the SyMBA-based ones in ``SYMBA_FAMILY``. Nothing changes for the built-in integrators.
- SyMBA's step with encounters (``symba_step_interp_system``) no longer repeats Helio's step: Helio's step is split into ``helio_step_pl_begin``/``_end`` and ``helio_step_tp_begin``/``_end``, and SyMBA runs its recursion between the halves. Results are bit-for-bit unchanged.
- The Radau 15 and Bulirsch-Stoer integrators, never enabled in Swiftest, are removed with their integrator names (``RA15`` and ``BS``): IAS15 supersedes Radau 15, and the Swifter versions of both cannot be carried over for licensing reasons.
- The documentation build on Read the Docs no longer installs OpenMPI, libxml2 or libcurl, which the default build does not use, so it spends less of its time limit installing packages.
- The forces no longer depend on whether the kick is at the start or the end of the step (the ``lbeg`` flag, which was also kept on the system as ``nbody_system%lbeg``), only on the time ``t`` they are evaluated at. The state they need at that time is looked up by it: ``cb%rotphase_at(t)`` gives the central body's rotation phase, and ``pl%r_at(t)`` the massive bodies' positions for the test particles. Both return the values kept at the ends of the step (or of the substep RMVS or a planetocentric encounter is taking), which now carry their times (``cb%rotphase_t``, ``cb%rotphase_end_t``, ``pl%tbeg``, ``pl%tend``), and otherwise the current state. The central body's reflex from its non-spherical field is kept with the positions it was computed at. A non-symplectic integrator can now evaluate the forces at any time without knowing about the ends of a step. ``lbeg`` remains in the kicks, where it is part of the integration scheme. Apart from the SyMBA fix above, results are bit-for-bit unchanged for every integrator, with and without a non-spherical central body, external perturbers and close encounters.
- Typed accessors replace most of the ``select type`` boilerplate around systems. ``swiftest_parts``, ``whm_parts``, ``helio_parts``, ``rmvs_parts`` and ``symba_parts`` take a system of any class and return pointers to it and to the parts asked for (central body, massive bodies, test particles and, for SyMBA, the encounter lists) as the integrator's own types, so a routine makes one call where it used to open up to six nested ``select type`` blocks. To keep those pointers valid, every dummy argument that holds a whole system now has the ``target`` attribute; code that overrides a type-bound procedure taking a system (such as a user-defined acceleration, see ``src/user/README.md``) must declare that argument ``target`` as well. A system or part of an unexpected type now stops the run instead of silently skipping the routine. About 50 ``select type`` blocks are gone, including some that narrowed nothing. The ``select type`` blocks that remain are real dispatch on type. Results are bit-for-bit unchanged (including Fraggle collisions with a fixed seed) and so is the speed.
- ``collision_util_add_fragments_to_collider`` used the number of fragments before setting it. Nothing calls it.
- ``swiftest_pl`` has an ``accel_yarkovsky`` binding, a default that takes the heliocentric positions and velocities, and the call wrapped in the energy ledger is shared as ``swiftest_kick_accel_yarkovsky_pl`` by WHM, Helio and the integrators that use ``accel_total`` (TU4, IAS15). WHM's own binding, which was the same as the default, is removed; Helio keeps its override, which takes the barycentric velocities. Results are bit-for-bit unchanged.


.. _whats-new.2026.12.5:

:release:`v2026.12.5`
---------------------

New Features
~~~~~~~~~~~~
- Tidal dissipation between the central body and its massive orbiters, and between pairs of orbiters, works with every integrator (WHM, RMVS, Helio, SyMBA and RingMoons). Turn it on with ``tides=True`` (``TIDES``), which needs ``rotation=True`` and ``close_encounter_check=True``. Two models are available through ``tide_model`` (``TIDE_MODEL``):

  - ``"CONSTANT_TIME_LAG"``, the default, follows the dissipative force of REBOUNDx ``tides_spin`` (Lu et al. 2023). Set ``k2`` and ``tidal_time_lag`` on each body that dissipates.
  - ``"CONSTANT_Q"`` is the orbit-averaged, low-eccentricity model of Cheng, Lee & Peale (2014). Set ``k2`` and ``Q`` on each body that dissipates.

  Tides change the orbits and spins together and conserve angular momentum. With conservation tracking on, the ``tides`` energy ledger entry records the heat. ``k2``, ``Q`` and ``tidal_time_lag`` are carried through output and restarts, and a body made in a collision takes them from the larger impactor. See :doc:`user-guide/spin-evolution`.
- With ``rotation=True``, the spins of orbiting massive bodies now precess under the torques of the central body on their figures, set by the principal moments ``Ip``. The torques applied are recorded in the ``spin_precession`` ledger entry.
- ``yorp=True`` (``YORP``) applies secular YORP torques to the spins of the bodies listed in the tables of ``yorp_file`` (``YORP_FILE``). The tables can also be set from Python with ``Simulation.set_yorp_tables``.
- A body's spin can be given and read as obliquity, precession angle and rotation period relative to its osculating orbit:

  - ``add_body`` and ``modify_body`` accept ``obliquity``, ``precession_angle`` and ``rotation_period``.
  - ``sim.trajectory(..., compute_spin_elements=True)`` returns them for a body over time.
  - ``SwiftestDataset.spin_elements()`` returns them for every body.
- Swiftest now includes a catalog of the physical properties of Solar System bodies, with their published sources (``swiftest/solar_system_properties.json``). ``add_solar_system_body`` takes masses, radii, gravitational zonals and spin from it. A body's zonal or spherical harmonic field is kept, so it can be used if the body is later made the central body.
- ``add_solar_system_body`` has a new ``include_moons`` option. With ``include_moons=True``, the default, a planet that has catalogued moons is added at the barycenter of its system, with the combined GM of the planet and its moons. For Earth, Mars, the four giant planets and Pluto, the averaged torques of the moons are also included in the spin precession. With ``include_moons=False``, the planet's own position, GM and figure are used instead. A body chosen as the central body always uses its own.
- ``yarkovsky_model`` (``YARKOVSKY_MODEL``) selects the Yarkovsky force model: ``"VOKROUHLICKY"``, a linear model for a finite sphere, or ``"VERAS"``, the earlier rotation model. ``yarkovsky_rho_cp`` sets the surface volumetric heat capacity for the Vokrouhlický model.
- New gallery examples: YORP spin evolution (3.5) and Milankovitch cycles from spin precession (3.6). The scripts in ``examples/SpinBenchmarks`` compare the spin and Yarkovsky models against the RMVS3 code of Brož.
- A contribution guide, including a Fortran style guide, is in ``docs/contributing.rst``.

Breaking Changes
~~~~~~~~~~~~~~~~
- With ``rotation=True``, the spins of orbiting massive bodies now precess under the torques of the central body. Before, their spins stayed fixed. Runs of non-spherical bodies with rotation on no longer reproduce earlier versions.
- ``add_solar_system_body`` now adds a planet with moons at the barycenter of its system, with the system's combined GM. Pass ``include_moons=False`` to add the planet itself, as before.
- The default Yarkovsky model is now ``"VOKROUHLICKY"``. Set ``yarkovsky_model="VERAS"`` to use the earlier model.

Performance
~~~~~~~~~~~
- In WHM, when two spin half-kicks fall at the same point between steps, they are now applied as one kick. The spin is brought up to date before every output, restart, discard and impact. A run of the Sun and eight planets with rotation on takes 3.6 s rather than 4.1 s. The orbits are unchanged to the bit, and the saved spin poles differ by at most 2e-5 arcseconds.
- The steps of the integrators no longer allocate memory or compare strings in their inner loops. These options are now converted to integer codes once, when the parameters are read:

  - the tide model;
  - the Yarkovsky model;
  - the ``QMIN_COORD`` setting.

  Other changes:

  - Ledger ids are looked up once per run.
  - Each body's YORP table is found once rather than at every step.
  - The tide step reuses its work arrays.
  - The small-system gravity kernels use buffers on the stack.
  - The RMVS encounter kick no longer copies the whole parameter set at every substep.

  Results are unchanged, to the bit. On one thread:

  - Jupiter and the Galilean moons with tides: 15% to 32% faster.
  - Planetary systems with WHM and Helio: about 20% faster.
  - RMVS with 5000 test particles: 28% faster.
  - 1000 asteroids with YORP: 4.1 times faster.
  - 1000 asteroids with Yarkovsky: 1.5 times faster.

Internal Changes
~~~~~~~~~~~~~~~~
- The tides moved from the WHM step into the shared submodule ``s_swiftest_tides``, which the driver applies at the start and end of every orbital step with every integrator. ``mark_state_changed`` tells each integrator that the operator changed the heliocentric state. The uncompiled ``src/tides/`` directory and the unused ``atide`` arrays are removed.
- The Fortran added since December 1 follows the style guide: indentation, spacing, ``l``-prefixed logicals, FORD headers on about 300 procedures, and no ``goto`` in the YORP table reader. ``write(*,*)`` and ``read(*,*)`` stay compact, as an exception to the comma-spacing rule.
- The arrays ``aobl`` and ``agr`` are now explicit-shape ``(NDIM, n)`` dummies in ``swiftest_obl_acc`` and ``swiftest_gr_kick_getacch``.


.. _whats-new.2026.12.4:

:release:`v2026.12.4`
---------------------

New Features
~~~~~~~~~~~~
- ``swiftest.core.collision_regime`` returns the outcome regime, the remnant masses and the energy loss that Swiftest assigns to a collision between two bodies, using the same Fortran code as a run with ``collision_model="FRAGGLE"``. Use it to check where a collision falls before running it.
- Fraggle now shapes the debris by collision type. The fragments of a supercatastrophic disruption form a thin disk through the center of mass whose axis is the impact velocity, as seen in SPH simulations of catastrophic impacts. The debris of a disruption leaves the impact point in a cone with a half opening angle of 45 degrees around the target's surface normal, as impact ejecta do, while the largest remnant stays with the target. Before, both were random clouds around the impact point.
- ``coefficient_of_restitution`` (``COEFFICIENT_OF_RESTITUTION``) sets how much of the approach speed along the line of centers two bodies keep when the ``BOUNCE`` collision model bounces them, from 1 (elastic, the default) to 0.
- When the debris of a Fraggle disruption would be lighter than the minimum fragment mass, the two bodies now bounce off each other instead of breaking into fragments below that mass. The bounce removes the energy the collision would have lost, as far as the approach along the line of centers allows.
- The two bodies of a hit and run that makes no debris now leave each other on the relative orbit that the neural network of Cambioni et al. (2019) predicts from SPH giant impact simulations, starting where they just separate. The change in the angular momentum of their relative orbit goes into their spins. If the predicted orbit would gain energy or spin a body past the spin limit, the bodies are left as they were. ``swiftest.core.collision_regime`` returns the predicted orbit as ``hr_orbit``.
- Swiftest now includes the C code of the ``collresolve`` library's Cambioni et al. (2019) and Emsenhuber et al. (2020) models (Apache License 2.0) and calls it directly.
- Two controls keep collisional cascades from swamping a long Fraggle run. ``bounce_mass_ratio`` (``BOUNCE_MASS_RATIO``) resolves a disruption as a bounce when the smaller body has less than that fraction of the larger body's mass. The bodies keep their masses, and the bounce removes the energy the disruption would have lost, as far as a bounce can, so cratering impacts on planets no longer add fragments. ``nfrag_reference_mass`` (``NFRAG_REF_GMASS``, set as G*mass) and ``nfrag_max`` (``NFRAG_MAX``) make the number of fragments grow as the cube root of the mass of the debris, from 5 up to ``nfrag_max`` for debris of the reference mass or more. The logarithmic rule set by ``nfrag_reduction`` gives 10 fragments for debris of 1e14 kg and only 31 for 1e23 kg, at a minimum fragment size of 100 m. Both are off by default.

Breaking Changes
~~~~~~~~~~~~~~~~
- The remnants of a hit and run now come from the accretion efficiencies of Emsenhuber et al. (2020), the neural network trained on the SPH giant impact simulations of Cambioni et al. (2019), computed by their ``collresolve`` library. It sets the masses of both the target's and the runner's remnants, with the rest going to debris. It replaces the reverse impact of Leinhardt & Stewart (2012, Section 4.2). The network was trained on targets of 0.01 to 1 Earth mass and projectile to target mass ratios of 0.1 to 0.7, and inputs outside these ranges are clamped to them.
- Two bodies now merge when their impact speed is below the escape speed from the target plus the interacting part of the projectile (Leinhardt & Stewart 2012, Equation 53). The radius is that of a sphere with their combined volume, so the bodies may have different densities. Before, the threshold was the escape speed from a body with the total mass at a density of 1000 kg/m³, which is about 17% lower for rocky bodies. The Kokubo & Genda (2010) graze-and-merge speed and the Rufu & Aharonson (2019) planetary potential correction now use the mutual escape speed from the surfaces of the two bodies, as both papers define it, and the correction uses the mutual Hill radius of the pair.
- Where Leinhardt & Stewart (2012) give a merger or a hit and run, the support vector machine classifier of Cambioni et al. (2019), trained on SPH giant impact simulations, now chooses between them, as in ``collresolve``. A hit and run whose remnants the Cambioni et al. (2019) orbit model predicts to stay bound is a merger. This applies when both bodies are at least the minimum fragment mass and the impact is at least the mutual escape speed, and inputs outside the training range are clamped to it.
- ``swiftest.core.collision_regime`` takes the spin angular momentum of each body (``Lrot``) in place of the total angular momentum of the pair (``Ltot``).
- The energy lost in a disruption or a hit and run is now the fraction 1 - 1/c* of the kinetic energy of the impact in the center of mass frame. Before, it was (c* - 1) times the gravitational binding energy of the total mass (Leinhardt & Stewart 2012, Equation 27), which matches at the catastrophic disruption threshold of a head-on impact between equal masses but can be several times the energy of the impact when the projectile is small.
- Fraggle's fragments now lose the energy set by the regime model to within 1e-6 of it. Before, Fraggle accepted any solution that lost energy, up to three times the target, and in practice its fragments lost between 3% and 98% of it.
- Fraggle now checks its fragments against the energy of the whole system, and corrects their velocities so that the system loses the energy set by the regime model to within about 1e-8 of it. Fraggle's velocity solver works with the colliding pair alone, so the potential of the central body and of the other bodies at the fragments' positions, and the difference between the bodies as they were found and the pair it starts from, left the system's energy loss up to 1e-5 away from it. The correction adds a velocity proportional to each fragment's position about the center of mass of the fragments, which changes neither the momentum nor the angular momentum.
- Fraggle now conserves the angular momentum of a collision to round-off. Its velocity solver stops within 1e-6 of the angular momentum, and the rest used to be put into the velocity of the fragments' center of mass, which left the angular momentum about it unchanged and broke the conservation of momentum. The rest now goes into a small rigid rotation of the fragments about their center of mass, which conserves momentum and moves no body.
- SyMBA now sizes each body's encounter shell by the free-fall time, following Hernandez & Dehnen (2024, MNRAS 530, 3870): the outer shell radius is (G m)^(1/3) (30 dt)^(2/3), with the same ratio between recursion levels as before. It used to be 6.5 Hill radii, a (m/3M)^(1/3) times 6.5, which equals the new radius only for an orbit with a period of 20 steps. A body on a wide or nearly parabolic orbit, such as a fragment thrown out of a collision, had a Hill radius many times larger, so a pair that had just collided or passed by stayed inside each other's shells for up to 18 levels of recursion. Runs with close encounters no longer match Swift and Swifter to roundoff (``tests/fixtures/legacy_validation/README.md``).
- Fraggle no longer makes fragments lighter than the minimum fragment mass. When there is too little debris for the usual number of fragments, it makes fewer. A hit and run whose debris is lighter than the minimum fragment mass leaves both bodies untouched.

Bug Fixes
~~~~~~~~~
- The Yarkovsky force now uses the body's heliocentric position and velocity with every integrator. WHM and RMVS used the Jacobi ones, which are measured from the center of mass of the Sun and the bodies inside the orbit, so the force was off by about the mass of the inner bodies relative to the Sun: 2.6e-3 of the Yarkovsky drift with a companion of 0.01 solar masses at 1 AU. Helio and SyMBA used barycentric velocities, which tilt the orbit normal that orients the seasonal part of the force when the Sun's reflex motion is out of the body's orbital plane.
- The orbital period in the Yarkovsky seasonal thermal lag now comes from the osculating semi-major axis of the current state. It used the stored semi-major axis, which is only updated at setup, after collisions and when Hill radii are recomputed. A body on an unbound orbit has no seasonal lag.
- The central body's spin now takes the reaction to the torque that its J2/J4 or spherical harmonic field exerts on the massive bodies, when rotation is tracked. Without it the orbits' angular momentum drifted, linearly in time, in the components perpendicular to the spin axis: by 6e-11 of the total in 1500 years for 50 bodies of 1e-9 solar masses around the Sun. The spin axis, and with it the pole of the field, now precesses, and total angular momentum is conserved to round-off with every integrator. An oblate central body that does not spin keeps its pole on the z axis and takes no torque.
- Fixed the J2/J4 acceleration with a central body whose spin is not along the z axis. Whether the rotation into the spin frame or its inverse was used was decided by a round-off-level test, so for some spin directions (a tilt of 0.1 radians, for example) the pole of the field was mirrored to the other side of the z axis, an error of tens of percent in the J2 acceleration. The acceleration is now computed directly from the height above the equator, without rotation matrices.
- The J2/J4 potential energy now uses the height above the central body's equator rather than the z coordinate, so the energy is right when the spin is tilted.
- The spherical harmonic field (``c_lm``) is now evaluated in the central body's frame, with its pole along the spin vector and longitudes from the node of the equator. It was evaluated with the pole on the z axis whatever the spin, unlike J2/J4. With the spin along z nothing changes.
- Fixed the sign of the spherical harmonic potential energy, which was the opposite of the potential whose gradient gives the acceleration. Energy was not conserved to better than about the size of the harmonic terms' variation; now C20 = -J2/sqrt(5) gives the same energy as J2.
- The kicks at the end of a step now use the central body's rotation phase at the end of the step. They used the phase at its start, an error of first order in the step for fields that are not symmetric about the spin axis.
- Fixed the collision regime being computed with the target and projectile masses, radii and densities swapped (but not their positions and velocities) when the more massive body was the second of the colliding pair. The regime now does not depend on the order of the two bodies.
- Fixed the mass of the projectile's remnant in hit and run collisions (Leinhardt & Stewart 2012, Section 4.2). The interacting mass of the target was a volume rather than a mass and used the projectile's radius for the chord through the target, and the reverse-impact disruption energy was 4π/3 times too large. Hit and runs that should have disrupted the projectile were treated as pure hit and runs.
- The planetary potential correction to the disruption energy (Rufu & Aharonson 2019) now uses the orbit of the colliding pair's center of mass rather than that of the target, so collisions between equal-mass bodies no longer depend on which body is called the target.
- Fixed the largest remnant mass being unset when ``collision_model="MERGE"``.
- Fixed the energy lost in a merger, which used half the square of the impact speed in place of the kinetic energy of the relative motion and left out the binding energy of the two bodies before the merger. It is now the change in the kinetic energy of the relative motion, the mutual potential energy, the self-gravitational binding energy and the spin energy.
- Fixed Fraggle's energy and angular momentum budget using fragment positions from before the fragments were spread out, so the potential energy it aimed for was wrong and the angular momentum of the fragments was off by up to 8%.
- Fixed Fraggle setting the spin of a merged body in radians per unit time instead of degrees, which put almost all of the spin angular momentum into the orbit. The basic merge model now puts the angular momentum of the pair in the spin of the merged body, which sits at the center of mass, instead of adding a velocity kick.
- Fixed Fraggle's potential energy counting a different set of pairs than the system energy, because the thresholds for fully gravitating bodies were not converted to Fraggle's units.
- Fixed the collision record of a pure hit and run or a bounce keeping the energy loss of the regime, and leaving out the energy after the collision.
- Fixed the ``BOUNCE`` collision model bouncing the bodies off the barycenter of the system instead of their own center of mass, and changing only the barycentric positions and velocities, which SyMBA overwrites during a step. The bounced bodies now start from the positions at which they just touch, so they are not detected as colliding again.
- Fixed restarted runs differing from the original in the last bits when bodies have equal masses. Bodies are ordered by mass (by distance in WHM), and the order of bodies with equal masses depended on whether the body list had been rearranged in memory or read back in id order on a restart. Bodies are now sorted by id before they are sorted by mass.
- Fixed appending bodies with a mask that does not select the first bodies of the source. Only the first n entries of the source and mask were searched, where n is the number of bodies selected, so the new entries could be left uninitialized. Swiftest itself only appends with masks that select every body, so runs were not affected.
- A minimum distance (``rmin``, ``CHK_RMIN``) set by the user is now kept when bodies are added. Every ``add_body`` and ``add_solar_system_body`` call used to reset it to the radius of the central body. It now follows the central body only while it is unset, at its default, or inside the central body.
- SyMBA no longer lowers ``rmin`` to the radius of the central body when a body discarded inside ``rmin`` merges into the central body. Before, only the first body inside a user's ``rmin`` was discarded, every later one passed through, and the lowered value was written to the restart and dump parameter files. ``rmin`` still grows with a central body that grows past it.
- ``NFRAG_REDUCTION`` and ``COEFFICIENT_OF_RESTITUTION`` are now read from a parameter file as numbers. They were read as strings.

- When two colliding bodies are found overlapping, they are now moved back to the point where they first touch along their two-body orbit, keeping the energy and angular momentum of their relative motion. They used to move back along a straight line at their current relative velocity, which added the change in their mutual potential energy to the energy of the collision. A pair found separating after passing through each other within a step is now also moved back to its point of first contact, instead of being resolved as it recedes. Such a pair was resolved at the wrong impact angle and speed, so a fast cratering impact could leave the target's mass unchanged.
- The energy of the system now leaves out the central body's spin energy at the start, as it already left out its binding energy, and keeps only the change since the start, computed from the changes in the central body's mass, radius and spin angular momentum. The Sun's spin energy is about 6e-3 in solar mass, AU and year units, so it limited the precision of every energy difference to about 1e-18: Fraggle's energy check on a small collision could not do better than a few times 1e-8 of the energy it lost, and the change in the central body's binding energy when a body hit it was the difference of two numbers of about 5e3. The conservation output still holds the whole spin energy in ``KE_rot`` and ``TE``. The energies in collision records (``TE_before``, ``KE_rot_before`` and so on) leave the central body's starting spin energy out.
- Fixed SyMBA missing grazing collisions. When a pair passes its closest approach between two checks, SyMBA checks whether the pericenter of their two-body orbit was inside the sum of their radii, but only if r <= v dt (Swift's test). A grazing pass that overlaps only briefly, in a step that covers less than the sum of the radii, failed that test and went undetected. The test is now r**2 <= rlim**2 + (v dt)**2: whether the pair could have been within rlim at any time during the step.
- Fixed ``add_body`` transposing the position and velocity arrays of exactly three bodies. An array of shape (3, 3) matched both the documented (n, 3) layout and the (3, n) layout, and was read as (3, n).
- Passing ``rotation=False`` for a SyMBA run now always warns that it is ignored. SyMBA always tracks rotation, since collisions exchange orbital and spin angular momentum, and Swiftest refuses a SyMBA parameter file without it. Before, the warning needed ``verbose=True``.

Performance
~~~~~~~~~~~
- The encounter check between fully interacting and semi-interacting bodies finds which bodies' radial ranges overlap by sorting them, in O((N_full + N_semi) log N) work, instead of comparing every pair. The check redoes this whenever any body leaves its cached range, which in a disk of thousands of bodies is nearly every step, and it ran on one thread, so with many fully interacting bodies it took most of the run time and more threads did not help. On a disk of 5008 bodies, 2649 of them fully interacting, a run takes 52 s rather than 68 s on 1 thread and 13 s rather than 37 s on 8 threads. Results are unchanged, to the bit.
- With GMTINY set, the potential energy sums over pairs that include a body at or above GMTINY, since two smaller bodies never attract each other: O(nfull x N) instead of O(N²) when fewer than half of the bodies are fully interacting. Positions and energies are unchanged.
- Setting or copying a body's particle information no longer goes through formatted I/O for its strings. Every discard, addition and rearrangement copies the information of every body, and the formatted writes were most of the cost: on a run with 3000 bodies discarded at a rate of about one every other step, this takes the run from 11.6 s to 6.0 s. The stored strings are the same, except that a string starting with a NUL character is now always blank (it used to keep the NUL when it was 32 characters or longer).
- A SyMBA discard computes the energy change in O(N x the number of discarded bodies) instead of three O(N²) energy sums: the pair potential energy after the discard is the one before it without the pairs that include a discarded body, and an extra conservation report at each discard, whose results the next output step overwrote, is gone. On a run with 3000 small bodies discarded at a rate of about one every other step, this takes the run from 15.5 s to 11.6 s. Trajectories are unchanged; ``E_collisions`` differs by round-off.
- Massive bodies are kept in one order, by mass (by heliocentric distance in WHM), largest first, and by id among equal keys, and rearranging the bodies is skipped when the order would not change. Each rearray sorted by id and then by mass with a quick sort, which does not keep the order of equal masses, so every discard reshuffled all bodies of equal mass and copied every component of every body, the particle information strings included. On a run with 3000 equal-mass bodies discarded at a rate of about one every other step, this takes the run from 15.5 s to 11.6 s. Bodies of equal mass are now in id order, so trajectories differ from earlier versions in the last bits; restarts still reproduce runs bit for bit.
- SyMBA's close encounter recursion no longer scans every massive body at each substep. The drift and general relativity kicks of the massive bodies, the reset of their recursion levels, and the encounter radii are now computed only for the bodies in encounters, as the test particle drift already was. A close encounter or collision in a system of many bodies cost time in proportion to the number of bodies at every substep of the recursion, of which there are 3^n per step at depth n. A collision between two bodies among 20,000 others now takes 1.1 s rather than 6.8 s, and a Fraggle disruption 1.6 s rather than 11.1 s. Results are unchanged, to the bit.

Internal Changes
~~~~~~~~~~~~~~~~
- Removed ``collision_util_bounce_one``, replaced by ``collision_generate_bounce_pair``, and ``swiftest_gr_pv2vh_body``, whose callers went with the flat binary output (the Arrow writer converts pseudovelocities itself). Fixed ``swiftest_gr_kick_getaccb_ns_body``, kept for future non-symplectic integrators, to multiply by the body's own ``mu`` rather than the whole array.
- SyMBA reads each body's encounter shell radius through a type-bound procedure, ``symba_pl%shell_radius(i)``, which returns the free-fall radius. Integrators built on SyMBA can override it; LIPAD keeps 6.5 Hill radii this way, because it tests pebbles for capture out to the Hill radius only while the pair is in an encounter.
- The regime physics moved from two object wrappers into one routine, ``collision_regime_SI``, which takes plain SI arrays. ``tests/test_collision_regime.py`` checks it against an independent Python implementation written from the papers (``tests/collision_reference.py``) over 315 impact geometries, and checks that the result does not depend on the order of the two bodies.
- The hit and run cases in ``tests/test_fraggle.py`` are now grazing impacts between rocky bodies set up from the impact parameter and speed. The old pure hit and run case, a projectile with a density of 73 kg/m³ at 60 km/s, is disrupted under the corrected regime model.
- The impactor in ``tests/test_encounter_broadphase.py::test_symba_fraggle_creation_and_destruction`` is now faster (5 AU/y), so it still disrupts. Its bodies have a density of about 3 kg/m³, and the old Rufu & Aharonson correction compared the Hill escape speed with the escape speed of a body at 1000 kg/m³, which lowered the disruption energy of such bodies by a large factor.
- The SyMBA scenarios of the legacy validation suite with close encounters (``symba_encounters``, ``symba_merger``) no longer have to match Swift and Swifter to roundoff. They must keep the same bodies, masses and discards, with positions and velocities inside the band ``encounter_shells`` in ``scenarios.json``.
- ``tests/test_HG20_cratering.py`` now aims its impactor at Deimos and compares the mass change with the Hyodo & Genda (2020) model at the speed and angle of the impact. Before, the impactor of a 30 degree impact started out receding from Deimos and only collided because of the size of the old encounter shells.
- The encounter geometries in ``tests/test_encounter_broadphase.py`` now make the close approaches the tests rely on. The hyperbolic flyby was aimed at the target and the planetesimal on planet 1's orbit hit it, and the old encounter shells recorded those as close approaches before the collisions.
- SyMBA's collision and discard code no longer checks whether rotation is enabled, since SyMBA always enables it.
- ``tests/test_fraggle_generate.py`` checks the bodies Fraggle and the bounce model produce for conservation of mass, momentum and angular momentum, the energy lost, the minimum fragment mass, the spin limit, overlaps and determinism, over disruptions, supercatastrophic disruptions, hit and runs, mergers and bounces.

.. _whats-new.2026.12.3:

:release:`v2026.12.3`
---------------------

New Features
~~~~~~~~~~~~
- **Energy, angular momentum and mass ledger:** Changes made by processes outside the N-body problem are now booked per process: Yarkovsky drift, user-defined forces, and bodies that WHM, Helio and RMVS discard. The energy error, angular momentum error and mass check leave these booked changes out, so what remains is integration error. The ledger is saved in ``ledger.arrows`` and read with ``sim.ledger``. ``sim.data`` also shows it as one ``E_<process>``, ``L_<process>`` and ``GM_<process>`` variable per process.
- Energy and angular momentum tracking (``compute_conservation_values=True``, ``ENERGY = T``) now works with every integrator, not only SyMBA and Ringmoons.
- The mass conservation check is on again. It follows ``GMbodies``, the mass of the bodies plus the mass the central body has gained since the start, rather than the total that includes the central body's initial mass. That total hides small leaks when the central body is far more massive than everything else. A run halts if ``GMbodies``, corrected for escaped and booked mass, changes by more than 1e-8 of its starting value.
- ``swiftest-migrate --upgrade`` converts Arrow datasets written by earlier versions to the current layout. From Python, use ``swiftest.migrate.upgrade_arrow_dataset``.
- ``swiftest-migrate`` (both NetCDF migration and ``--upgrade``) now rebuilds ``GMbodies`` for output that did not record it, from the saved central body and body masses, so a restart checks the mass balance from the start of the run instead of from the restart. It fills the values only if the rebuilt balance (``GMbodies`` plus escaped mass, less booked mass) stays within the 1e-8 limit the run itself enforces in every frame, and they agree with any ``GMbodies`` already recorded. Otherwise it leaves them unrecorded and says why. Output with a Ringmoons ring is left alone, since the frames do not hold the ring's mass. From Python, use ``swiftest.migrate.rebuild_arrow_gmbodies``.
- ``sim.read_frames(start, stop, step)`` and ``sim.iter_frames(batch_size)`` (also on ``SwiftestArrowStore``, with ``nframes``) read output frames a few at a time. They copy only the frames they return, so a long run can be processed in a fixed amount of memory, and they return the same frame arrays as ``sim.frames``.

Breaking Changes
~~~~~~~~~~~~~~~~
- **Conservation values have their own files:** ``frames.arrows`` now holds only the state of the system. The energy, angular momentum and mass values (``KE_orbit``, ``KE_rot``, ``PE``, ``BE``, ``TE``, ``E_collisions``, ``E_untracked``, ``GMescape``, ``GMbodies``, ``L_orbit``, ``L_rot`` and ``L_escape``) moved to ``conservation.arrows``, with one row per output frame keyed by ``frame_id``. The per-process ledger is in ``ledger.arrows``. Read them with ``sim.conservation`` and ``sim.ledger``: ``sim.frames.TE`` becomes ``sim.conservation.TE``. The ``metadata.json`` ``format_version`` is now 3. Format 2 output from v2026.12.2 and earlier can still be read, and it can be restarted in its own layout. ``swiftest-migrate --upgrade`` converts it (see :doc:`user-guide/arrow-data-model`).

Bug Fixes
~~~~~~~~~
- Fixed reopened runs of RMVS, WHM, Helio and Ringmoons loading as SyMBA when ``Simulation`` was not given ``integrator=``. The integrator is read from ``metadata.json``, where Fortran saves its long names (such as ``"Wisdom-Holman Method"`` and ``"SyMBA-RINGMOONS"``), and only ``"SyMBA"`` matched a Python name. A reopened Ringmoons run now loads its ring again.
- Fixed the central body term of the potential energy using each body's barycentric distance instead of its heliocentric distance. With a Jupiter-mass planet this showed up as a relative energy error of about 1e-4 that was not real.
- Fixed SyMBA growing the central body's radius by the wrong amount when it accreted a body.
- Fixed ``sim.frames`` copying a run's output about 1.6 times over. The output holds one Arrow record batch per frame, and joining them copied every column more than once. It now copies once and is several times faster: a 4,046-frame, 5.4 GB run takes 3.3 s and 5.4 GiB instead of 23 s and 7.9 GiB.
- Fixed Ringmoons losing ring mass at the edges of the ring. Mass that flows in past the inner edge now goes to the innermost bin and is accreted by the central body. Mass that reaches the outermost bin, which should already have become a seed, now becomes one. A new check at the start of a run requires the ring's outer edge to be at least 1.1 times the fluid Roche limit, with at least two bins beyond the limit.
- Fixed a restart giving new bodies ids that its collision records already use. Output migrated from NetCDF registers only the bodies seen in an output frame, so a fragment made and lost between two frames appeared only in ``collision_bodies.arrows``, and a restart numbered new bodies from the largest registered id. It now also counts every id in the collision records.
- Fixed ``compute_conservation_values=True`` being reset to ``False`` for integrators other than SyMBA and Ringmoons by later calls to ``set_parameter``.

Documentation
~~~~~~~~~~~~~
- The examples and the Arrow data model guide read conservation values from ``sim.conservation``, and the guide describes ``conservation.arrows``, ``ledger.arrows`` and upgrading datasets from earlier versions.

Internal Changes
~~~~~~~~~~~~~~~~
- The potential energy, the energy split between escaping and remaining bodies, and Fraggle's impactor and fragment energies all decide which pairs of massive bodies interact with the same rule, based on their masses.
- Added an RMVS energy case to the gfortran regression fixtures, and tests for the ledger, the mass balance, and restarts and upgrades from format 2 output.
- Added fixtures of output written by Swiftest 2024.12.1 and 2026.12.0 (NetCDF) and 2026.12.2 (Arrow format 2), each a short SyMBA run with a Fraggle disruption and an escape, and a test that migrates each one to the current format and restarts it (``tests/fixtures/old_releases``).


.. _whats-new.2026.12.2:

:release:`v2026.12.2`
---------------------

New Features
~~~~~~~~~~~~
- **Orbital-motion broad phase for encounter checks:** Encounter checks between massive bodies prune pairs whose orbits cannot bring them together during the step before testing the rest (:issue:`139`, :pull:`143`).
- **Faster pairwise gravity:** The massive body acceleration kernels use a structure-of-arrays layout that the compiler vectorizes, and their OpenMP loops no longer take locks (:pull:`144`).
- **Faster, more accurate Kepler solver:** The two-body drift of every integrator now uses a vectorized solver for the universal anomaly adapted from the WHFast512 integrator of `REBOUND <https://github.com/hannorein/rebound>`__ (Javaheri, Rein & Tamayo 2023; Dagli & Rein 2026); we thank the REBOUND project for making its solvers freely available: two Halley steps and a Newton step with branch-free Stumpff series, so the compiler can drift several bodies per instruction. Bodies it cannot settle in that fixed sequence (very eccentric, hyperbolic or multi-orbit steps) fall back to the scalar solver of REBOUND's WHFast (Rein & Tamayo 2015), ported to Fortran. It replaces the Danby solver inherited from Swift and Swifter. Per body it is up to 25x more accurate than Danby's on eccentric orbits and, in bulk, 1.7-5x faster; WHM and Helio steps with 1,000-10,000 test particles are about 11% faster, and with the 8 planets 8-12% faster. ``swiftest.core.drift_kepler`` exposes it for arrays of orbits.
- **Faster planet-test particle encounter and collision checks:** The check for test particles that hit a massive body during a step, and the RMVS and SyMBA planet-test particle encounter checks, no longer test every planet-test particle pair. With ``ENCOUNTER_CHECK_PLTP = "SORTSWEEP"`` (the default) they use a new broad phase that sorts only the massive bodies by the range of heliocentric distance each covers during the step, then finds for each test particle the few bodies whose range overlaps its own, so the cost no longer depends on how the test particles are spread out. Only those pairs get the exact test. The encounters found, the bodies removed and their discard times are bit-for-bit the same as before.
- **Faster SyMBA close encounters with test particles:** During a close encounter, SyMBA's recursive substeps now kick and drift only the bodies and encounter pairs at the current recursion level, instead of scanning every test particle and every encounter pair at each substep. Results are bit-for-bit the same.
- Together, with 10,000 test particles (single thread): SyMBA steps are 2.2-2.3x faster with the test particles spread like the benchmark population, and 15-18% faster with them spread between 0.2 and 2 AU; RMVS steps are 1.3-1.8x faster with test particles spread between 0.2 and 2 AU and 15-17% faster otherwise; WHM and Helio steps are 13-16% faster.
- Added ``Simulation.h2b()`` / ``Simulation.b2h()`` and the matching ``SwiftestDataset`` methods for converting between heliocentric and barycentric coordinates, true anomaly as an orbital element input, and changing body IDs. The Sun's rotation vector is now aligned with its true spin axis in the ICRS frame (:pull:`141`).
- Revived Coarray parallelization of test particles, with CI coverage on Linux (:pull:`140`).
- Added a suite of targeted comparison simulations against the legacy Swift and Swifter codes, and conversion of legacy Swift and Swifter inputs (:pull:`147`, :pull:`150`).

Breaking Changes
~~~~~~~~~~~~~~~~
- The hyperbolic anomaly has its own ``capf`` column in Arrow outputs, next to ``cape``. Before, ``cape`` held the eccentric anomaly of elliptic orbits and the hyperbolic anomaly, in degrees, of hyperbolic ones. Now ``cape`` is NaN for orbits that are not elliptic and ``capf`` is NaN for orbits that are not hyperbolic. ``swiftest-migrate`` splits the combined legacy NetCDF ``cape`` variable the same way, and ``swiftest-migrate --split-anomalies`` splits the combined ``cape`` column of Arrow datasets written by earlier versions (:issue:`57`).

Bug Fixes
~~~~~~~~~
- Fixed the hyperbolic anomaly ``capf`` being converted to degrees. F is not an angle (r = a (e cosh F - 1)), so ``xv2el`` now returns it dimensionless. The eccentric anomaly ``cape`` is still in degrees (:issue:`57`).
- Fixed RMVS removing some test particles as planet impacts when they had not hit the planet. A test particle's pericenter distance was not carried into and out of the planetocentric frame during a close encounter.
- Fixed bodies whose Kepler drift failed staying in the integration. They were marked ``DISCARDED_DRIFTERR`` and logged, but never removed, so a body left partly advanced by the failed solve kept being integrated (SyMBA, Helio, and test particles in WHM and RMVS). They are now removed at the next discard check, with the discard time and state recorded.
- Fixed OpenMP making test particle runs slower with more threads (RMVS with 1000 test particles ran 1.7x slower on 2 threads than on 1). The thread count used to be chosen once per step from the size of the whole system and then applied to every parallel loop, including ones with only a few microseconds of work. Each parallel loop now chooses its own team size from its own work and from the cost of a thread team measured on the machine at the start of the run; ``OMP_NUM_THREADS`` is the upper limit. The massive body gravity kernels, whose sums depend on the team size, choose it from their pair count and ``OMP_NUM_THREADS`` alone, so a run gives the same result every time it is run with the same ``OMP_NUM_THREADS``.
- Fixed the central body's initial angular momentum being recomputed from its current rotation on a restart, instead of read from the saved ``cb_L0`` and ``cb_dL``, which shifted the angular momentum budget of restarted runs (:pull:`138`).
- Several smaller bugs found by the legacy Swift and Swifter comparison simulations (:pull:`150`).

Documentation
~~~~~~~~~~~~~
- Updated the documentation, examples, and ``visualize.py`` to the Arrow IPC API, and added a pre-rendered example gallery (:issue:`30`, :pull:`137`, :pull:`142`).
- Install instructions for optional extras now use ``python -m pip install`` (:pull:`136`).

Internal Changes
~~~~~~~~~~~~~~~~
- Added ``buildscripts/ci_local.sh``, which runs the CI jobs other than Windows on a Mac before pushing: lint, the test suite at several OpenMP thread counts and on an oversubscribed machine, the macOS and Linux wheels with ``cibuildwheel``, and the LLVM Flang, Coarray and sdist builds in Docker. The Flang, Coarray and sdist workflows now run their steps from scripts in ``buildscripts/ci/``, which the local runs share (see :ref:`contributing`).
- Migrated the test suite to the Arrow/Awkward API and added Ruff and Mypy checks to CI (:pull:`138`).


.. _whats-new.2026.12.1:

:release:`v2026.12.1`
---------------------

New Features
~~~~~~~~~~~~
- **Swiftest upgraded Arrow IPC & Scikit-HEP Data Model:** Replaced dense multi-unlimited NetCDF4/HDF5 defaults with a normalized Apache Arrow IPC Stream (``.arrows``) store (``data.swiftest/`` and ``init_cond.swiftest/``) written directly from Fortran 2008 via vendored ``nanoarrow`` + ``nanoarrow_ipc`` and exposed in Python via zero-copy ``Awkward Array`` + ``Vector`` views (:issue:`125`, :pull:`126`, :pull:`127`, :pull:`128`).
  - Added primary ``Simulation`` views: ``sim.frames``, ``sim.bodies``, ``sim.collision_tree``, ``sim.encounter_log`` (split ``.closest`` and ``.trajectory``), and ``sim.ring``, plus lazy vectorized ``.xv2el()`` / ``.el2xv()`` and 3D vector kinematics on body states.
  - Added persistent survivor IDs and collisional genealogy tracking (``parent_id``, ``origin_collision_id``, ``discard_collision_id``, ``discard_body_id``), zero-copy ``sim.trajectory()`` and ``sim.follow_lineage()``, and explicit ``sim.to_parquet()``, ``sim.to_root()``, and ``sim.to_xarray()`` exports.
  - Added lock-free per-image Coarray test-particle shards (``tp_states.part_000k.arrows``), optional ``ZSTD`` stream compression, and bitwise-exact ``RESTART = T`` with row-exact in-place stream truncation.
  - Changed default I/O parameters to ``IN_TYPE = "ARROW"``, ``NC_IN = "init_cond.swiftest"``, ``OUT_TYPE = "ARROW"``, ``BIN_OUT = "data.swiftest"``, and ``OUT_FORM = "XV"``. See :doc:`user-guide/arrow-data-model`.
  - Added legacy NetCDF4-to-Arrow migration tooling (``swiftest.migrate_simulation``, ``sim.migrate()``, ``swiftest.detect_legacy_simulation``, ``swiftest.find_legacy_simulations``, and the ``swiftest-migrate`` CLI) with streaming conversion, readback verification, ``param*.in`` updates for ``RESTART = T``, recursive directory-tree cleanup, and optional legacy ``.nc`` removal.

Breaking Changes & Deprecations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
- **Retired NetCDF4 / HDF5 I/O:** Removed ``src/netcdf_io/``, ``FindNETCDF_Fortran.cmake``, and the ``zlib``, ``HDF5``, ``netCDF-C``, and ``netCDF-Fortran`` native library builds from CMake, ``buildscripts/build_wheel_deps.sh``, and CI, and dropped ``netcdf4``, ``h5py``, ``h5netcdf``, ``dask``, and ``distributed`` from core Python dependencies (:issue:`125`). Install with ``python -m pip install "swiftest[legacy]"`` and run ``swiftest-migrate`` to convert legacy ``.nc`` runs to Swiftest Arrow IPC.
- Deprecated legacy ``sim.data``, ``sim.collisions``, and ``sim.encounters`` Xarray properties on Arrow-backed datasets; use ``sim.frames``, ``sim.bodies``, ``sim.collision_tree``, ``sim.encounter_log``, or call ``sim.to_xarray(...)`` explicitly.

Bug Fixes
~~~~~~~~~
- Fixed a snapshot heliocentric-to-barycentric velocity conversion bug in ``swiftest_util_snapshot_system`` that previously made ``helio`` / ``symba`` test-particle restarts and trajectories sensitive to output cadence (:pull:`127`).


.. _whats-new.2026.12.0:

:release:`v2026.12.0`
---------------------

New Features
~~~~~~~~~~~~
- Wheels: one ``cp311-abi3`` Stable ABI wheel per platform now covers CPython 3.11 and later, and free-threaded Python wheels are built as well. ``swiftest/core.pyx`` moved from the NumPy C API to Cython typed memoryviews (:issue:`102`, :pull:`123`).
- Windows wheels, built and tested with MSVC and LLVM Flang (:issue:`102`, :pull:`117`).
- Swiftest builds with LLVM Flang on Linux, with a portable floating-point environment shim and a cross-compiler regression suite (:issue:`102`, :pull:`116`).
- Refined the Yarkovsky-Schach effect for Ringmoons ring particles: an averaged planetary shadow width, handling of zero obliquity, and unit tests (:issue:`93`, :pull:`97`).

Bug Fixes
~~~~~~~~~
- Fixed severe HDF5/NetCDF4 file-size bloat and memory growth on multi-unlimited dimensions by enforcing explicit bounded ``chunksizes`` with ``shuffle`` and ``deflate_level=1`` across all Fortran and Python NetCDF4 writers (:issue:`105`, :pull:`124`).
- Fixed Democratic Heliocentric and SyMBA runs reading uninitialized central body state when the number of massive bodies drops to zero (:pull:`119`).
- Fixed empty body lists being left unallocated instead of allocated with size 0 (:issue:`107`, :pull:`114`).
- Fixed an overflow in Fraggle when ``min_mfrag`` is zero (:pull:`116`).
- Fixed memory leaks in the ``el2xv`` and ``xv2el`` Python bindings (:pull:`123`).
- Fixed a number of array allocation and OpenMP concurrency bugs (:pull:`106`).

Documentation
~~~~~~~~~~~~~
- Added a developer guide for adding new kicks, covering the Fortran side and the data I/O (:issue:`89`, :pull:`98`).

Internal Changes
~~~~~~~~~~~~~~~~
- The OpenMP thread count is scaled with the work measured empirically, and the caller's maximum thread count is restored afterwards (:issue:`104`, :pull:`115`).
- Wheel dependencies (zlib, HDF5, netCDF-C, netCDF-Fortran, FFTW, SHTOOLS) are built from pinned, checksummed sources and cached, instead of taken from Homebrew and EPEL. macOS wheels target macOS 14.0 (:pull:`110`).
- CI cleanup: faster test and build workflows, offline JPL Horizons fixtures, an sdist test, and an audit of the deployment target and rpaths of every Mach-O binary in the macOS wheels (:pull:`106`, :pull:`113`, :pull:`122`).
- macOS CI builds on ``macos-latest``, and Haumea was removed from the JPL Horizons test because Horizons no longer lists its mass and radius (:pull:`101`).


.. _whats-new.2026.7.1:

:release:`v2026.7.1`
---------------------

Internal Changes
~~~~~~~~~~~~~~~~
- macOS wheels are built on macOS 14, 15, and 26 runners instead of only ``macos-latest``.


.. _whats-new.2026.7.0:

:release:`v2026.7.0`
---------------------

New Features
~~~~~~~~~~~~
- Ringmoons, Yarkovsky, and Yarkovsky-Schach are finally here. `David Minton`_ and `Kaustub Anand`_ in :pull:`90` :pull:`95`

Bug Fixes
~~~~~~~~~
- Fixed an inconsistency in how ``plmask`` and ``plmmask`` are computed: ``plmask`` includes both fully and semi-interacting bodies, while ``plmmask`` includes only fully interacting ones.
- Fixed restarting a run on macOS failing on HDF5 file locking: ``HDF5_USE_FILE_LOCKING`` is now set to ``"False"``, and old output files are opened differently when read back in.
- Fixed an assignment to the unallocated ``seed%Torque`` array when there are no seeds.

Internal Changes
~~~~~~~~~~~~~~~~
- All examples are packaged in the sdist.
- Removed Vesta and Ceres from the JPL Horizons test, because Horizons no longer lists their mass, radius, and rotation.
- Plain ``gfortran`` is tried first among the Fortran compilers.
- Fixed typos in the README (:pull:`94`).


.. _whats-new.2025.10.1:

:release:`v2025.10.1`
---------------------

New Features
~~~~~~~~~~~~
- Improved the handling of user-defined force functions. `David Minton`_ in :pull:`85`
  - Added documentation on how to set up user-defined forces in the :doc:`user-guide/custom-forces` page.
  - Added a new structure that allows users to include untracked custom swiftest_user.f90 files into a new user folder, with the option to select a folder of their choosing.

Internal Changes
~~~~~~~~~~~~~~~~
- Moved the ``OMP_NUM_THREADS`` limiter to the Fortran side. OpenMP is now only called when the number of massive bodies is larger than 100.
- Reduced the basic-simulation time to make compiling documentation faster

.. _whats-new.2025.10.0:

:release:`v2025.10.0`
---------------------

Internal Changes
~~~~~~~~~~~~~~~~
- Updated the HDF5 build to not use parallel in order to prevent an incompatibility on MacOS systems with Homebrew. `David Minton`_ in :pull:`84`
- Restricted ``h5py`` to be less than version 3.15 because version 3.15 breaks in Linux aarch64 when using ``open_mfdataset`` in Xarray using the h5netcdf engine with the error below. `David Minton`_ in :pull:`84`
- Disabled the Windows GitHub action when deploying until it can be fixed. `David Minton`_ in :pull:`84`

:: 
  
  Failed to read in data with dask: Unspecified error in H5DSget_num_scales (return value <0)

Bug Fixes
~~~~~~~~~
- Fixed lingering issues with locked collisions.nc and encounters.nc files. `David Minton`_ in :pull:`84`

.. _whats-new.2025.9.1:

:release:`v2025.9.1`
---------------------

Bug Fixes
~~~~~~~~~
- Disabled the locality-spec statements in do concurrent loops because of errors introduced when gfortran-15 started supporting it. This is a stop-gap fix until the core issues with these are resolved. This mainly affected the MacOS builds and caused failures in RMVS and WHM integrators. by `David Minton`_ in :pull:`83`.
- Improved the speed and memory needs when reading and processing NetCDF files in the Python code.  `David Minton`_ in :pull:`83`.


.. _whats-new.2025.9.0:

:release:`v2025.9.0`
---------------------

Bug Fixes
~~~~~~~~~
- Fix bugs related to initializing fragments in Fraggle. When a fragment was ever put on a position that overlapped an existing massive body, this bug could result in placing the fragment onto unphysically large distances, which resulted in an anomalous jump in the orbit of the target body. by `David Minton`_ in :pull:`80`.

Internal Changes
~~~~~~~~~~~~~~~~
- Updated copyright blocks and added Ruff formatting to project by `David Minton`_ in :pull:`80`.


.. _whats-new.2025.8.0:

:release:`v2025.8.0`
---------------------

Bug Fixes
~~~~~~~~~
- Changed how positions are redone when fragments are overlapping. The fragment cloud is now scaled to the minimum of the overlap distance between pairs of bodies. The position code now converges on a solution much faster than before, from ~9000 loops to less than 10 in the test case. By `David Minton`_ in :pull:`78`.


Internal Changes
~~~~~~~~~~~~~~~~
- Updated versions of dependencies and modernized build process and GitHub Actions Workflows by `David Minton`_ in :pull:`78`.


.. _whats-new.2024.12.1:

:release:`v2024.12.1`
---------------------

Bug Fixes
~~~~~~~~~
- Fixed incorrect angle calculation in HG20 cratering model by `Kaustub Anand`_ in :pull:`73`

Internal Changes
~~~~~~~~~~~~~~~~
- Switched to shared library builds and/or pre built dependency builds for all dependencies by `David Minton`_ in :pull:`70`.


.. _whats-new.2024.12.0:

:release:`v2024.12.0`
---------------------

Bug Fixes
~~~~~~~~~
- Adapted Updated the cli script to make it compatible with windows by using ``pywinpty`` instead of ``pty``. 

Internal Changes
~~~~~~~~~~~~~~~~
- Updated GitHub Actions workflows to properly build the correct version of the Windows wheels.

Contributors
~~~~~~~~~~~~
- `David Minton`_


.. _whats-new.2024.11.4:

:release:`v2024.11.4`
---------------------

Internal Changes
~~~~~~~~~~~~~~~~
- We now support Windows builds using MSYS2. This is a major step forward in making Swiftest more accessible to Windows users. :pull:`69`.

Contributors
~~~~~~~~~~~~
- `David Minton`_

.. _whats-new.2024.11.3:

:release:`v2024.11.3`
---------------------

Internal Changes
~~~~~~~~~~~~~~~~
- Cleaned out lots of cruft from the repository, including obsolete Docker and Apptainer/Singularity files and folders.  
- Adjusted project files so that the complete repository, including documentation and build scripts, gets packaged into the sdist. This is necessary for the conda build process to be able to rely on the sdist tarball rather than getting it GitHub.

Contributors
~~~~~~~~~~~~
- `David Minton`_

.. _whats-new.2024.11.2:

:release:`v2024.11.2`
---------------------

Internal Changes
~~~~~~~~~~~~~~~~
- Updated the build scripts to be more friendly to being build in a conda package. This is part of an effort to generate a conda-forge package version of Swiftest. :issue:`68`.
- Removed deprecated MacOS-12 support from the GitHub Actions and added MacOS-15 support.

Contributors
~~~~~~~~~~~~
- `David Minton`_

.. _whats-new.2024.11.1:

:release:`v2024.11.1`
---------------------

Bug Fixes
~~~~~~~~~
- Some versions of Cython would raise an exception of a long double array was passed to the :meth:`~swiftest.SwiftestDataset.xv2el` or :meth:`~swiftest.SwiftestDataset.el2xv` methods. All input values are now cast to ``np.float64`` before being passed to the Cython methods. 
  (:issue:`66` :pull:`67`)
  By `David Minton`_

.. _whats-new.2024.11.0:

:release:`v2024.11.0`
---------------------

Bug Fixes
~~~~~~~~~
- Fixed impact angle calculation in the Hyodo and Genda (2020) model. Previously it was measured from the zenith rather than from the horizon. `GH61`_
- Fixed issue that was causing EL or XV inputs to get erased. When calling the clean() method, the data Dataset needs to be reset to the first time frame rather than getting overridden by the init_cond Dataset, because init_cond gets scrubbed of unneeded values. `GH63`_
- Override the rotation and compute_conservation_values options to set them to True when using SyMBA, and issue a warning if the user tries to turn them off. `GH63`_
- Added a check for SyMBA rotation and energy parameters in the Fortran side and a corresponding unit test. `GH63`_

Breaking Changes
~~~~~~~~~~~~~~~~
- Support for ``python 3.9`` has been dropped and the minimum versions of some dependencies were changed in order to allow for ``numpy>=2``.

  ===================== ========= =========
   Package                    Old       New
  ===================== ========= =========
   python                     3.8      3.10
   numpy                 ==1.26.4  >=1.26.4
   xarray                2024.2.0 2024.10.0
  ===================== ========= =========

.. _GH61: https://github.com/MintonGroup/swiftest/issues/61
.. _GH63: https://github.com/MintonGroup/swiftest/issues/63

Contributors
~~~~~~~~~~~~
- `David Minton`_
- `Kaustub Anand`_

.. _whats-new.2024.09.2:

`v2024.09.2`_
-------------
.. _v2024.09.2: https://github.com/MintonGroup/swiftest/releases/tag/v2024.09.2

Internal Changes
~~~~~~~~~~~~~~~~
- Added Python 3.13 for aarch64 Linux to the ignore list for cibuildwheel for due to incompatibility with the hdf5 python package.

.. _whats-new.2024.09.1:

`v2024.09.1`_
-------------
.. _v2024.09.1: https://github.com/MintonGroup/swiftest/releases/tag/v2024.09.1

Bug Fixes
~~~~~~~~~
-  Added a `.compute()` method call to to the the `particle_type` call in the indexer inside of the internal `_scrub_init_cond()` method to allow for proper operation when dask is turned on.

Breaking Changes
~~~~~~~~~~~~~~~~
- Removed `initial_conditions_from_data` method, as its core functionality is the same as :func:`save <swiftest.Simulation.save>` . `GH46`_


Internal Changes
~~~~~~~~~~~~~~~~
- Added support for macos-15 (Sequoia) to the build process.

.. _GH46: https://github.com/MintonGroup/swiftest/issues/46

Contributors
~~~~~~~~~~~~
- `David Minton`_

.. _whats-new.2024.09.0:

`v2024.09.0`_
-------------
.. _v2024.09.0: https://github.com/MintonGroup/swiftest/releases/tag/v2024.09.0

Bug Fixes
~~~~~~~~~
- Fixed degree/radian unit conversion problem with rotation rate vectors when returning from Fraggle. `GH58`_
- Fixed rotation distribution and direction bias problems with collision fragments generated by Fraggle. `GH58`_

Internal Changes
~~~~~~~~~~~~~~~~
- Added a new test to ``test_fraggle.py`` called ``test_rotation_direction``, which tests to ensure that the rotation state of a target in a disruptive collision is consistent with what is expected. rotation rate conversion during collisions #58

.. _GH58: https://github.com/MintonGroup/swiftest/issues/58

Contributors
~~~~~~~~~~~~
- `David Minton`_
- `Kaustub Anand`_

.. _whats-new.2024.08.0:

`v2024.08.0`_
-------------
.. _v2024.08.0: https://github.com/MintonGroup/swiftest/releases/tag/v2024.08.0

This is a major update with a number of important improvements, bug fixes, and new features.

New Features
~~~~~~~~~~~~
- The collision module has been updated to include a new model for small impacts based on `Hyodo and Genda (2020) <https://doi.org/10.3847/1538-4357/ab9897>`_. The new model is activated when the ratio of the projectile to the target body is less than 1/500. `GH53`_
- The core compiled library now stores angular quantities in degrees, just as the Python API does. This will help to prevent floating point errors from accumulating when passing values back and forth between the Python and Fortran code. `GH53`_
- Added a deep cleaning option that removes the simdir directory completely, which can be called with the :meth:`~swiftest.Simulation.clean` method by passing ``deep=True`` as an argument.
- Added a new argument to :class:`~swiftest.Simulation` called ``clean`` that, when set to ``True``, will perform a deep cleaning of the simdir directory before starting a new run. This is useful for ensuring that the simdir is completely clean before starting a new run.  

Bug Fixes
~~~~~~~~~
- Fixed several issues related to repeatability with restarted runs. A new suite of tests was added to ensure that restarted runs create output that is bit-identical with the original run. `GH53`_
- Changed the defaults and behaviors of read_data and read_init_cond to prevent an issue where bodies get added multiple times when running scripts from the same simdir without doing a deep clean inbetween.
- Fixed problems where parameters like unit conversion factors were not being set properly when reading in a parameter file. Parameter input files are now processed the same way as arguments passed to the :meth:`~swiftest.Simulation.set_parameter` method. `GH53`_
- Fixed issue where the inner radius limit was not being set based on the central body radius.
- Fixed issues getting initial conditions files build correctly when using an old data file as a source.
- Fixed problem where the energy and momentum values were computed after the dump step, causing the values to be out of sync.


Breaking Changes
~~~~~~~~~~~~~~~~
- Switched to using ``np.longdouble`` for the unit conversion attributes, which includes :attr:`~swiftest.Simulation.MU2KG`, :attr:`~swiftest.Simulation.KG2MU`, :attr:`~swiftest.Simulation.TU2S`, :attr:`~swiftest.Simulation.S2TU`, :attr:`~swiftest.Simulation.DU2M`, :attr:`~swiftest.Simulation.M2DU`, and :attr:`~swiftest.Simulation.GU`. This was done to ensure that the precise value is passed back and forth to the compiled core library, otherwise floating point conversion errors can accumulate and cause the simulation to diverge on restarts. Be aware when making use of these values, and their equivalents in :attr:`~swiftest.Simulation.param`, that not all external libraries support ``np.longdouble``, and so you may need to cast it as ``float``. `GH53`_
- Changed the default display style to ``progress`` and renamed the ``standard`` display style to ``classic``. 
- Changed the default collision model to ``Fraggle`` instead of ``Merge``.



Internal Changes
~~~~~~~~~~~~~~~~
- Switched to an automated versioning system based on git tags. This will allow us to automatically increment the version number with each new release. `GH53`_
- Updated methods for extracting and saving initial conditions from old files, including a major overhaul of the modify_body method that is more robust.
- Improved handling of initial conditions retrieval and saving from specific frames.

.. _GH53: https://github.com/MintonGroup/swiftest/issues/53

Contributors
~~~~~~~~~~~~
- `David Minton`_
- `Kaustub Anand`_

.. _whats-new.2024.07.0:

`v2024.07.0`_
-------------
.. _v2024.07.0: https://github.com/MintonGroup/swiftest/releases/tag/v2024.07.0

Bug Fixes
~~~~~~~~~
- Fixed bugs that were causing multiple failures when restarting runs with collisions. `GH48`_
- Refactored Fortran code to conform to standard line lengths, which cuts down on the number of warnings issued when compiling in debug mode. `PR52`_

.. _GH48: https://github.com/MintonGroup/swiftest/issues/48
.. _PR52: https://github.com/MintonGroup/swiftest/pull/52


Contributors
~~~~~~~~~~~~
- `David Minton`_
- `Kaustub Anand`_

.. _David Minton: https://github.com/profminton
.. _Kaustub Anand: https://github.com/kaustubanand

.. _whats-new.2024.06.1:


`v2024.06.1`_
-------------
.. _v2024.06.1: https://github.com/MintonGroup/swiftest/releases/tag/v2024.06.1

Bug Fixes
~~~~~~~~~
- Fixed bug where a user-defined parameter file name was not read correctly and overwritten.
- `set_parameter()` now handles changes to the parameter file name correctly.

Internal Changes
~~~~~~~~~~~~~~~~
- Retooled build to use OpenMPI to support upcoming Coarray Test Particle feature. `GH7`_
- Pinned Numpy version to 1.26.4 because version 2.0.0 breaks Xarray (via Pandas). `SO78634235`_
- Build dependencies as static library for better portability.

.. _GH7: https://github.com/MintonGroup/swiftest/issues/7
.. _SO78634235: https://stackoverflow.com/questions/78634235/numpy-dtype-size-changed-may-indicate-binary-incompatibility-expected-96-from


.. _whats-new.2024.06.0:

`v2024.06.0`_
-------------
.. _v2024.06.0: https://github.com/MintonGroup/swiftest/releases/tag/v2024.06.0


Bug Fixes
~~~~~~~~~
- Fixed bug that was causing some pl-tp discards to fail due to typos in the snapshot saver argument lists (pl and tp arrays were reversed in some places). `GH42`_

.. _GH42: https://github.com/MintonGroup/swiftest/issues/42

Internal Changes
~~~~~~~~~~~~~~~~
- Updated the gfortran version to 14 for Mac builds so that the homebrew libraries match the compiled libraries. Otherwise, library delocation fails due to identical fortran library names in two different locations. 

.. _whats-new.2024.04.3:

`v2024.04.3`_
-------------
.. _v2024.04.3: https://github.com/MintonGroup/swiftest/releases/tag/v2024.04.3


Bug Fixes
~~~~~~~~~
- Fixed bug that was causing discards to fail when there were more than one discard in a single step. This was due to not deallocating the `ldiscard` or ``ldiscard_tp`` / ``ldiscard_pl`` arrays after they were used. `GH40`_

.. _GH40: https://github.com/MintonGroup/swiftest/issues/40




.. _whats-new.2024.04.2:

`v2024.04.2`_
-------------
.. _v2024.04.2: https://github.com/MintonGroup/swiftest/releases/tag/v2024.04.2

Bug Fixes
~~~~~~~~~
- Fixed problems that were preventing non pl-pl collision types to be stored in the ``collisions.nc`` file (the ``collisions`` Dataset). `GH38`_
- Changed the way that mergers are handled when they would result in a merged body above the spin barrier. These are forced to always be pure hit-and-runs, rather than disruptive hit-and-run. 

Internal Changes
~~~~~~~~~~~~~~~~
- In preparation for a planned release that will use `Coarray Fortran`_ to parallelize RMVS runs, we have incorporated the `OpenMPI`_ library into the build process. All of the build scripts were overhauled in order to compile with the MPI wrappers.
- A slew of new tests were added to test that collisions were being recorded correctly.

Breaking Changes
~~~~~~~~~~~~~~~~
- We have dropped support for MacOS-11 from the official PyPI wheels, as the addition of OpenMPI to the build process prevented the wheels from being built on the GitHub runners. 
- The structure of the collisions Dataset has been altered to help improve performance in runs with large numbers of collisions and fragmentation. The ``name`` variable is no longer a dimension-coordinate, as this was causing the Dataset to become
  unreasonably large when reading in runs with a long history of fragmentation events. Instead, the names of bodies in the before and after stages of a collision are stored as regular variables that are unique to each individual collision. This will
  prevent the ``name`` variable from needing to be so large, as it only needs to be as long as the maximum number of bodies made in a single collision, rather than the total number of unique bodies every made in all collisions. This means that one cannot select bodies by name using the ``.sel`` method, but instead must use the ``.where`` method to select bodies by name. This change was made to address `GH39`_.

.. _OpenMPI: https://www.open-mpi.org/
.. _Coarray Fortran: https://gcc.gnu.org/wiki/Coarray
.. _GH38: https://github.com/MintonGroup/swiftest/issues/38
.. _GH39: https://github.com/MintonGroup/swiftest/issues/39

.. _whats-new.2024.04.1:

`v2024.04.1`_
-------------
.. _v2024.04.1: https://github.com/MintonGroup/swiftest/releases/tag/v2024.04.1

Bug Fixes
~~~~~~~~~
- Fixed problem that was causing the wrong dimensions to be added to certain variables when calling :meth:`~swiftest.SwiftestDataset.xv2el` and :meth:`~swiftest.SwiftestDataset.el2xv`. `GH31`_
- Fixed bug that was causing a failure to read in collision Datasets when ``dask=True`` was set. `GH36`_
- Fixed other minor bugs that only appeared when reading in datasets using Dask.

.. _GH31: https://github.com/MintonGroup/swiftest/issues/31
.. _GH36: https://github.com/MintonGroup/swiftest/issues/36

Internal Changes
~~~~~~~~~~~~~~~~
- Pinned the h5py package to v3.10.0 because v3.11.0 does not support aarch64 Linux wheels and the build fails on that platform.

.. _whats-new.2024.04.0:

`v2024.04.0`_
-------------
.. _v2024.04.0: https://github.com/MintonGroup/swiftest/releases/tag/v2024.04.0

Bug Fixes
~~~~~~~~~
- Fixed the `Simulation._combine_and_fix_dsnew` method so that the `name` dimension is not added where not needed. `GH33`_
- Fixed the :meth:`~Simulation.read_encounter_file` for reading encounter variables due to change in how the encounter data is indexed. `GH33`_
- Fixed bug in the Fortran collision module that was causing `max_rot` to always be set to 0 in Fraggle, causing Fraggle to fail more often due to not being able to satisfy the angular momentum constrain through fragment spin. `GH34`_
- Changed the fortran standard from *2018* to *gnu* in order to access quad precision by means of the ``c_float128`` intrinsic in ``iso_c_binding``.
- Fixed bug in Fraggle that was causing a segfault when computing the fragment SFD in Linux. The problem was due to passing a function pointer to a non-module procedure, which is a known issue in the GNU Fortran compiler. The solution was to move the function to a module procedure and pass the module procedure to the function. `SO49965980`_ `GH34`_

Internal Changes
~~~~~~~~~~~~~~~~
- Updated headers of all build scripts and improved robustness of the `MACOX_DEPLOYMENT_TARGET` versioning determination with a dedicated script
- Altered build scripts to build static libraries for all dependencies. These are now linked to the main library, which reduces the number of shared libraries to manage when installing. `GH34`_

.. _GH33: https://github.com/MintonGroup/swiftest/issues/33
.. _GH34: https://github.com/MintonGroup/swiftest/issues/34
.. _SO49965980: https://stackoverflow.com/questions/49965980/segmentation-fault-when-passing-internal-function-as-argument

.. _whats-new.2024.03.4:

`v2024.03.4`_
-------------
.. _v2024.03.4: https://github.com/MintonGroup/swiftest/releases/tag/v2024.03.4

New Features
~~~~~~~~~~~~
- Added a new :meth:`~swiftest.Simulation.modify_body` method that allows users to change the properties of a body that has already been added to the simulation. This is useful for changing the mass, radius, or other properties of a body after it has been added to the simulation. `GH27`_
- Overhauled how the :attr:`~swiftest.Simulation.init_cond` Dataset is created. It now reduces the variables and dimensions relative to the original :attr:`~swiftest.Simulation.data` Dataset, such that only the variables that are needed for the initial conditions are included. For instance, if ``init_cond_format`` (or ``param['IN_FORM']``) is set to ``EL``, it removes the ``rh`` and ``vh`` variables when creating :attr:`~swiftest.Simulation.init_cond`, but if it is instead set to ``XV`` (the default), then it removes all the orbital element variables. It also reduces the dataset's variables to either the ``j2rp2`` and ``j4rp4`` or the ``c_lm`` variables if non-spherical central bodies are being used, and retains only the value that is associated with the current central body. These are all still in the original data (though this will get overridden once the simulation is run), allowing you to swap central bodies prior to starting a run. `GH27`_
  
Bug Fixes
~~~~~~~~~
- Fixed bug that was causing the ``particle_type`` values to be incorrect in some situations. `GH28`_
- Fixed bad values for converting to ``cm`` units and other issues with unit conversions. `GH26`_

Internal Changes
~~~~~~~~~~~~~~~~
- Overhauled the build scripts used when calling cibuildwheel to make them more robust across the various platforms we build for. This includes a more robust and consistent way to obtain the paths to compilers that lets us select gfortran-13, gfortran-12, or gfortran as our compiler depending on the availability, which is useful for building in the GitHub runners. `GH25`_
- Added a more comprehensive suite of unit tests, including tests to ensure that the new :meth:`~swiftest.Simulation.modify_body` method works as expected. `GH27`_
- Upgraded SHTOOLS library version from 4.11.10 to 4.12.2.
- Upgraded to cibuildwheel v2.17.0 to fix a bug that was causing the MacOS build to fail when building on the GitHub runners.

Documentation
~~~~~~~~~~~~~
- Added IPython blocks to the the :doc:`user-guide/standalone-executable` page to demonstrate the usage of the standalone executable in a real-world scenario. 

.. _GH25: https://github.com/MintonGroup/swiftest/issues/25
.. _GH26: https://github.com/MintonGroup/swiftest/issues/26
.. _GH27: https://github.com/MintonGroup/swiftest/issues/27
.. _GH28: https://github.com/MintonGroup/swiftest/issues/27

.. _whats-new.2024.03.3:

`v2024.03.3`_
-------------
.. _v2024.03.3: https://github.com/MintonGroup/swiftest/releases/tag/v2024.03.3

New Features
~~~~~~~~~~~~
- Introduced new classes :class:`swiftest.data.SwiftestDataArray` and :class:`swiftest.data.SwiftestDataset`. These are extensions of `xarray.DataArray <https://docs.xarray.dev/en/stable/generated/xarray.DataArray.html>`__ and `xarray.Dataset <https://docs.xarray.dev/en/stable/generated/xarray.Dataset.html>`__, respectively. These are now used to define the internal data storage attributes, like :attr:`swiftest.Simulation.data`, :attr:`swiftest.Simulation.init_cond`, :attr:`swiftest.Simulation.collisions`, and :attr:`swiftest.Simulation.encounters`, as :meth:`~swiftest.SwiftestDataset.xv2el` and :meth:`~swiftest.SwiftestDataset.el2xv`. `GH24`_

- Added binding modules and started writing code to connect the Fortran el2xv and xv2el to Python and removed the Python implementation of these functions. This allows the Python code to call the same Fortran functions for converting state vectors to orbital elements and back again that the core Swiftest code uses, which are nearly identical to the original implementations of these functions written by Martin Duncan in 1992. The functions themselves are accessible via :func:`swiftest.core.el2xv` and :func:`swiftest.core.xv2el`.  

- The :meth:`swiftest.Simulation.add_solar_system_body` and :meth:`swiftest.Simulation.add_body` methods have been overhauled to make selecting the central body in a more consistent way. Central bodies are now chosen automatically to be the most massive body in the system, and the all other bodies' position and velocity vectors are translated to the central body's frame. We also include a new argument to these functions called ``align_to_central_body_rotation`` which can be used to rotate bodies into a frame that is aligned with the central body's rotation vector. This is useful for using :meth:`~swiftest.Simulation.add_solar_system_body` to set bodies other than the Sun to be the central body, as otherwise it aligns all bodies to the ecliptic. See :doc:`planetocentric initial conditions <user-guide/planetocentric-init_cond>` for details of how this works.

.. _GH24: https://github.com/MintonGroup/swiftest/issues/24

Bug Fixes
~~~~~~~~~
- Fixed problem with length check when passing ephemeris_id and name as scalars.
- Add explicit status variable when adding bodies to ensure that they get counted properly.

Internal Changes
~~~~~~~~~~~~~~~~
- Updated initial conditions generators to catch more bad or inconsistent inputs and added more tests to cover these cases.
- Updated build script environment variables to help make the MacOS build more robust.
- Improved the efficiency of the :func:`~init_cond.solar_system_horizons` function when fetching physical parameters. It can now accept a jpl HorizonsClass object as an argument so that it can re-use a previous query to look for physical parameters, and only execute a new query on an altid if they are not found.
- Switched from using `iso_fortran_env` to `iso_c_binding` for basic type definitions in order to make it easier to expose the Fortran library API to Python.

Documentation
~~~~~~~~~~~~~
- Added a new documentation page to demonstrate the use of the :doc:`standalone executable <user-guide/standalone-executable>`.
- Added a new documentation page for setting :doc:`planetocentric initial conditions <user-guide/planetocentric-init_cond>`

.. _whats-new.2024.03.2:

`v2024.03.2`_
-------------
.. _v2024.03.2: https://github.com/MintonGroup/swiftest/releases/tag/v2024.03.2

Bug Fixes
~~~~~~~~~
- Fixed issue causing the get_solar_system_body method to break when using astroquery 0.4.7. Switched to using the ephemerides_async method instead of getting the raw_response attribute. `GH19`_

.. _GH19: https://github.com/MintonGroup/swiftest/issues/19

.. _whats-new.2024.03.1:

`v2024.03.1`_
-------------
.. _v2024.03.1: https://github.com/MintonGroup/swiftest/releases/tag/v2024.03.1

Bug Fixes
~~~~~~~~~
- Fixed problem that was causing the standalone swiftest console executable to not be found on the path when installing from wheel. This has been fixed by wrapping the executable in a Python wrapper called `cli.py` that is used to generate an executable script.  
- Fixed a bug that that was causing a file read error when reading a copied initial conditions file. This was caused by the file not being closed after being read.

Breaking Changes
~~~~~~~~~~~~~~~~
- The binary executable has been refactored from `swiftest_driver` to `swiftest`

Internal Changes
~~~~~~~~~~~~~~~~
- Addressed an issue where the latest OS X update broke dependency builds, ensuring environment compatibility.
- Streamlined code structure by refactoring `simulation_class` to `simulation`.
- Refactored `_bindings` module to `core`. In a future we plan to develop a more extensive core API exposing some of the lower level integration functions from the Fortran side into the Python module.
- Removed outdated JOSS paper draft rendering workflow and specific CI/CD action on push to optimize development processes.
- Skipped building the Python 3.12 wheel for linux aarch64 in cibuildwheel due to missing h5py, addressing compatibility issues.
- Modified the dependency build scripts to skip tests when building dependent libraries (namely HDF5, NetCDF-C, and NetCDF-Fortran) in order to speed up the wheel generation on github actions.

Documentation
~~~~~~~~~~~~~
- Updated development status and primary repository location to keep the community informed. 

.. _whats-new.2024.03.0:

`v2024.03.0`_
-------------
.. _v2024.03.0: https://github.com/MintonGroup/swiftest/releases/tag/v2024.03.0

New Features
~~~~~~~~~~~~

- Incorporation of `SHTOOLS <https://shtools.github.io/SHTOOLS/>`__ for incorporating gravitational harmonics coefficients into the central body gravity field calculations.
- Introduction of rotation matrix calculations for non-z-axis central body rotation vectors, supporting more accurate precession effects.
- Enhancement of the netCDF output capabilities, including the addition of dimension-coordinates for c_lm arrays and support for spherical harmonics parameters.

Bug Fixes
~~~~~~~~~

- Fixed a bug that was causing the spin poles of massive bodies to be calculated incorrectly when pulling ephemerides from JPL/Horizons using `:py:meth:swiftest.Simulation.add_solar_system_body`.
- Correction of various typos and minor bugs across the documentation and codebase, improving clarity and accuracy.
- Fixing of floating underflow errors and adjustments to normalization calculations to reduce computational errors.

Documentation
~~~~~~~~~~~~~

- Major updates to user guides and API documentation.
  
Breaking changes
~~~~~~~~~~~~~~~~

- Support for ``python 3.8`` has been dropped and the minimum versions of some dependencies were changed.

  ===================== ========= =========
   Package                    Old       New
  ===================== ========= =========
   python                     3.8       3.9
   numpy                   1.24.3    1.26.4
   scipy                   1.10.1    1.12.0
   matplotlib               3.7.1     3.8.0
   astropy                    5.2     6.0.0
   dask                    2023.5  2024.2.1
   distributed             2023.5  2024.2.1
   h5netcdf                   1.1     1.3.0
   h5py                       3.9    3.10.0
   bottleneck               1.3.5     1.3.8
   cython                   3.0.0     3.0.8
   tqdm                      4.65    4.66.2
  ===================== ========= =========

.. _whats-new.2023.12.1:

`v2023.12.1`_
-------------
.. _v2023.12.1: https://github.com/MintonGroup/swiftest/releases/tag/v2023.12.1

Improvements to the documentation and documentation build process.

- Docstrings in the Python project files have been formatted for better rendering and numerous small inconsistencies and errors have been corrected.
- Restructured the project so that the Fortran code does not have to be compiled when generating documentation for swiftest.readthedocs.io.
- Refactored many swiftest.io functions to indicate that they are not part of the public API.
- Added a more comprehensive list of sections to the API page.


.. _whats-new.2023.12.0:

`v2023.12.0`_
-------------
.. _v2023.12.0: https://github.com/MintonGroup/swiftest/releases/tag/v2023.12.0

Minor changes aimed at building a better set of documentation pages.

- Created a new swiftest.readthedocs.io page
- Added sphinx-based documentation for the Python side and FORD-based documentation for the Fortran side
- Improved docstrings in simulation_class.py in order to conform to sphinx guidelines.

.. _whats-new.2023.11.0:

`v2023.11.0`_
-------------
.. _v2023.11.0: https://github.com/MintonGroup/swiftest/releases/tag/v2023.11.0

- Fixed a bug that was causing some runs to fail when there were no massive bodies in the system.

.. _whats-new.2023.10.2:

`v2023.10.2`_
-------------
.. _v2023.10.2: https://github.com/MintonGroup/swiftest/releases/tag/v2023.10.2

Official release for the Journal of Open Source Software.

.. _whats-new.2023.10.1:

`v2023.10.1`_
-------------
.. _v2023.10.1: https://github.com/MintonGroup/swiftest/releases/tag/v2023.10.1

Bug fixes to Fraggle and improvements to the fragmentation test movie scripts.

- Fixed issue that caused momentum convergence to be unstable due to floating point precision.
- Tweaked the Fraggle convergence loop limits to get a higher success rate in fitting angular momentum and energy constraints.
- Fixed a typo in an OpenMP reduction declaration in the subroutine swiftest_kick_getacch_int_all_tri_rad_pl

.. _whats-new.2023.10.0:

`v2023.10.0`_
-------------
.. _v2023.10.0: https://github.com/MintonGroup/swiftest/releases/tag/v2023.10.0

Minor changes and one bugfix.

- Changed the dependency build scripts from using Automake to CMake for performance and robustness.
- Fixed bug that was preventing initial conditions file from being saved when new bodies are added in multiple add_solar_system_body calls

.. _whats-new.2023.09.3:

`v2023.09.3`_ Pre-release
-------------------------
.. _v2023.09.3: https://github.com/MintonGroup/swiftest/releases/tag/v2023.09.3

This release will become the first full release of Swiftest. Any previous releases contained a major bug that resulted in incorrect G*Mass values being used for bodies pulled from JPL Horizons. As the code is still undergoing review and testing, this will be set as a pre-release.

.. _whats-new.2023.09.2:

`v2023.09.2`_
-------------
.. _v2023.09.2: https://github.com/MintonGroup/swiftest/releases/tag/v2023.09.2

Packaging changes.

- The ``swiftest_driver`` executable is now packaged in the wheel, and the version is controlled by ``pyproject.toml``.
- Wheels are built only on release.
- Fixed the rpath and shared library resolution in the Linux wheels, and the install path of the bindings library.

.. _whats-new.2023.09.1:

`v2023.09.1`_
-------------
.. _v2023.09.1: https://github.com/MintonGroup/swiftest/releases/tag/v2023.09.1

First tagged release of Swiftest.
