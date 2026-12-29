.. currentmodule:: swiftest

#####################################
External Perturbers: Nested Systems
#####################################

A satellite system needs a step of a fraction of its innermost orbit: Phobos goes around Mars in 7.7 hours, so a
simulation of the Mars system takes steps of about 20 minutes. The Sun and the planets also perturb the satellites,
but integrating the whole Solar System at a 20-minute step wastes almost all of the work on bodies whose orbits take
months or years.

With :meth:`Simulation.add_external_perturbers`, the satellite system stays the main simulation, at its own short step,
and the bodies around it run alongside as a second, ordinary Swiftest simulation (the *child*) at a step set by their
own orbits. The child holds the satellite system as a single body, the *host*, placed at the system's barycenter with
its total mass. The child's bodies exert a tidal force on the satellite system, and the satellites do not act back on
the child: the nesting is one way.

Setting up a nested simulation
==============================

Add the central body and its satellites first, then the external perturbers. Here Mars, Phobos and Deimos are perturbed
by the Sun and the planets, with all states from JPL Horizons:

.. code-block:: python

    import swiftest

    sim = swiftest.Simulation(simdir="mars", integrator="symba", DU2M=1e3, TU="d", MU="kg", tstop=3650.0,
                              tstep_out=10.0, rotation=True)
    sim.add_solar_system_body(["Mars", "Phobos", "Deimos"])
    sim.add_external_perturbers(["Sun", "Mercury", "Venus", "Earth", "Jupiter", "Saturn", "Uranus", "Neptune"])
    sim.run()

    perturbers = sim.external_perturbers   # the child, a Simulation of its own

The child lives in its own directory, ``mars/external_perturbers``, with its own ``param.yaml``, output
(``data.swiftest``) and log (``swiftest.log``). Its log has a status table like the main one, with the wall time
of its own steps but without the elapsed time and time left, which are the main simulation's. The child reports with
the main simulation's output frames, and only after it has taken a step since it last reported: when the frames are
farther apart than its step, every frame has a child report; when they are closer together, only the first frame after
each child step does. The child runs up to one of its steps ahead, so its report shows its state at or a little after
the time of the frame. When the main simulation runs from the terminal with the ``classic`` display style, the child's
reports are also shown there, each as a block headed ``external perturbers``, indented under the main block of its frame. It uses the same units as the
main simulation. The host is added to the child when the main simulation is run, so bodies can be added to the
returned child before then:

.. code-block:: python

    child = sim.add_external_perturbers(host_rh=mars_rh, host_vh=mars_vh)
    child.add_body(name="Sun", mass=1.0, rh=[0, 0, 0], vh=[0, 0, 0])
    child.add_body(name="Jupiter", mass=9.5479e-4, a=5.2, e=0.048, inc=1.3, capom=100, omega=273, capm=20)

``host_rh`` and ``host_vh`` are the position and velocity of the main simulation's central body relative to the child's
central body. Without them, they come from JPL Horizons for ``host_name`` (by default the name of the main simulation's
central body).

The two simulations must share their coordinate axes. When the states come from Horizons, both are in the ecliptic
frame, so the main simulation must not be rotated into its central body's equator
(``align_to_central_body_rotation``). An oblate central body may still have any spin axis.

A subsatellite around Iapetus
-----------------------------

Call :meth:`~Simulation.add_external_perturbers` on the simulation it returns to add another level. Start at the
shortest orbital period and work outward. Here the subsatellite is hypothetical, and the masses, orbital elements
and steps chosen for it are illustrative.

.. code-block:: python

    import swiftest

    iapetus = swiftest.Simulation(simdir="iapetus", integrator="whm", MU="kg", DU2M=1e3, TU="d",
                                  dt=0.01, tstop=365.0, tstep_out=1.0)
    iapetus.add_solar_system_body("Iapetus")
    iapetus.add_body(name="Subsatellite", mass=1e18, radius=60.0, a=4000.0, e=0.01,
                     inc=2.0, capom=0.0, omega=0.0, capm=0.0)
    saturn = iapetus.add_external_perturbers(["Saturn", "Titan"], simdir="saturn", step_multiplier=20)
    solar = saturn.add_external_perturbers(["Sun", "Jupiter"], simdir="solar", step_multiplier=10)
    iapetus.run()

The three steps are 0.01, 0.2 and 2 days. Each multiplier applies to the preceding step. The three output
directories are ``iapetus/data.swiftest``, ``iapetus/saturn/data.swiftest`` and ``iapetus/saturn/solar/data.swiftest``.
After reopening the innermost simulation, follow ``iapetus.external_perturbers.external_perturbers`` to get
the solar simulation. Repeat the same construction for additional levels.

Swiftest adds the Iapetus system to the Saturn simulation, then adds the combined Saturn system to the solar
simulation. Each host includes all the mass and barycentric offsets of the systems inside it. Leave Iapetus out
of the Saturn body list and Saturn out of the solar body list to avoid duplicating the hosts.

The subsatellite feels direct tides from Saturn, Titan, the Sun and Jupiter. At each step Swiftest translates
the more distant perturbers from the system barycenter to the next host, including the velocity offset for
Hermite interpolation. Each level's ``to_xarray("perturbers")`` includes all direct perturbers acting there.
Immediate perturbers keep their original body IDs. Inherited perturbers have negative IDs to distinguish
bodies from different simulations with the same local ID.

Direct and indirect perturbers
------------------------------

Every body of the child moves the host, and so the main system. By default every one also pulls on the main system
directly, through its tidal field, its torques on the spins, and the reflex of its pull on the central body's figure.
``direct`` names the ones that do; the others only move the host:

.. code-block:: python

    child = sim.add_external_perturbers(name=["Sun", "Earth", "Jupiter", "Ceres"], direct=["Sun"])

Each ``direct`` list selects bodies from that child alone. The selection applies to every finer level.
For example, after adding the Moon and its orbiters to ``lunar``, use

.. code-block:: python

    earth = lunar.add_external_perturbers("Earth", direct=["Earth"])
    solar = earth.add_external_perturbers(
        ["Sun", "Mercury", "Venus", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"], direct=["Sun"]
    )
    lunar.run()

Earth and the Sun both exert direct tides on lunar orbiters. The other planets affect the orbit of the
Earth-Moon barycenter, but their tides are excluded at both finer levels. Swiftest adds Earth as the host
in the solar simulation, completing the eight planets.

The cost of each step of the main simulation grows with the number of direct perturbers, while the child's own steps
cost little. For satellites the Sun's tidal field outweighs the others' by orders of magnitude (Jupiter's at Mars is
about 1e-4 of the Sun's), and the planets matter mainly by moving the planet, which the child still does. A Mars and
Deimos run with the Sun, the other seven planets and eight asteroids in the child runs nearly twice as fast with only
the Sun direct. A body that is not direct is no light source for radiation or YORP either.

Choosing the steps
------------------

If ``dt`` is not set, :meth:`Simulation.run` sets it from :meth:`Simulation.suggest_dt`: 1/20 of the shortest orbital
period around the central body. The child takes one step for every ``step_multiplier`` (K) steps of the main simulation.
By default K is chosen so that the child's step is about 1/20 of the shortest orbital period among its bodies:

.. math::

    K = \max\left(1, \left\lfloor \frac{P_{\min,\,\text{child}} / 20}{\Delta t} \right\rfloor\right).

For Phobos (:math:`\Delta t \approx 23` minutes) and Mercury (:math:`P \approx 88` days), K is about 275. The child's
step is exactly K times the main step, and the child runs one step past the main simulation's end.

How it works
============

At the start of each of its steps, the child records the positions and velocities of its bodies relative to the host,
takes the step, and records them again. The main simulation then takes K steps across that interval, and at each force
evaluation it interpolates the perturbers' positions with a cubic Hermite spline that matches the positions and
velocities at both ends. The paths are continuous and smooth from one child step to the next. Linear interpolation
(``interpolation="linear"``) is available for comparison: it leaves a kink at every child step.

The acceleration on body :math:`i` at :math:`\mathbf{r}_i` from perturber :math:`k` at :math:`\mathbf{R}_k`, both
relative to the central body, is the difference between the perturber's pull on the body and on the central body:

.. math::

    \mathbf{a}_i = G M_k \left( \frac{\mathbf{R}_k - \mathbf{r}_i}{|\mathbf{R}_k - \mathbf{r}_i|^3}
    - \frac{\mathbf{R}_k}{R_k^3} \right).

For a satellite and a distant perturber the two terms nearly cancel, and computing them directly loses about
:math:`\log_{10}(R_k / r_i)` significant digits. Swiftest uses the :math:`f(q)` form of Encke's method (Battin 1987)
instead:

.. math::

    \mathbf{a}_i = -\frac{G M_k}{R_k^3} \left[ \mathbf{r}_i + \frac{f}{1 + f} (\mathbf{R}_k - \mathbf{r}_i) \right],
    \qquad q = \frac{\mathbf{r}_i \cdot (\mathbf{r}_i - 2 \mathbf{R}_k)}{R_k^2},
    \qquad f = (1 + q)^{3/2} - 1 = \frac{q (3 + 3q + q^2)}{1 + (1 + q)^{3/2}},

which keeps full precision. (The :math:`1 / (1 + f)` factor is needed: without it the force is wrong at first order
in :math:`q`.)

The child holds the host at the satellite system's barycenter, while the main simulation's coordinates are centered
on the central body. The perturbers' positions are shifted by the offset between the two before the force is computed.
The Helio and SyMBA integrators kick barycentric velocities, so for them the mass-weighted mean of the tidal
acceleration over the massive bodies is taken away from every body's acceleration; it would otherwise move the
barycenter, which the child already moves.

Non-spherical bodies and spins
------------------------------

When the central body is not spherical (``j2rp2``, ``j4rp4`` or ``c_lm``), each perturber pulls on its figure, and its
figure pulls back. Both effects are included, with the same field the satellites feel:

- **The torque on the central body's spin.** Perturber :math:`k` exerts the torque
  :math:`-m_k \mathbf{R}_k \times \mathbf{a}_{\text{fig}}(\mathbf{R}_k)` on the central body, where
  :math:`\mathbf{a}_{\text{fig}}` is the acceleration its figure gives a body at :math:`\mathbf{R}_k`. With
  ``rotation=True`` this turns the spin, and with it the axis of the field, in the spin half-steps that bracket each
  orbital step. The part of the torque across the spin rotates it without changing its length. For Mars, the Sun makes
  its spin axis precess once in about 171,000 years.
- **The force on the central body.** The same pull moves the central body, so every body takes the reflex
  acceleration :math:`(G m_k / G M_{\text{cb}})\, \mathbf{a}_{\text{fig}}(\mathbf{R}_k)` relative to it. This is
  the reflex the central body already takes from the main simulation's own massive bodies.

The perturbers also torque the figures of the orbiting bodies with ``Ip`` set. Their instantaneous torque,
:math:`3 G m_k (C - A)(\hat s \cdot \hat d)(\hat d \times \hat s) / d^3` with :math:`\mathbf{d}` the perturber's
position relative to the body, precesses each spin about :math:`\hat d` alongside the central body's orbit-averaged
torque.

Close encounters in RMVS
------------------------

During a close encounter, RMVS integrates a test particle relative to the planet it is encountering. The perturbers'
positions relative to that planet are stored at each inner substep, and the test particle takes the tidal acceleration
about the planet, :math:`G m_k [(\mathbf{R}_k - \mathbf{r}) / |\mathbf{R}_k - \mathbf{r}|^3 - \mathbf{R}_k / R_k^3]`
with every position relative to the planet. This is the difference between the perturbers' pull on the test particle
and on the planet, computed in the same precise form as the main force.

Integrators
-----------

Choose each level's integrator independently. WHM, RMVS, Helio, SyMBA, TU4 and IAS15 can all run as
children. RingMoons can run in the innermost simulation. For a comparison of WHM and IAS15 in a lunar
orbiter, Earth–Moon and Solar System hierarchy, see
:ref:`sphx_glr_auto_examples_03-rotation_and_tides_3.4-lunar_frozen_orbit.py`.
For a 180-day comparison with a published polar orbit, see
:ref:`sphx_glr_auto_examples_03-rotation_and_tides_3.5-lunar_perilune_sequence.py`.

Energy and angular momentum
---------------------------

The perturbers do work on the satellite system and torque it, so its energy and angular momentum change. With
``compute_conservation_values=True``, the ``external_perturbers`` ledger entry records those changes, and the
conservation errors reported in the log have them taken out. The entry includes the changes to the spins: when the
central body's axis turns, the energy booked is the change in its rotational energy and in the potential energy of the
massive bodies in its non-spherical field.

Output and restarts
-------------------

Each simulation writes its own output in its own directory, at its own output interval (``tstep_out`` of
:meth:`~Simulation.add_external_perturbers`, which defaults to the main simulation's, rounded to whole child steps). The
two intervals are independent of each other; only the child's step must be a whole number K of the main simulation's.

With each of its output frames, the main simulation also records the perturbers' masses, radii, and positions and
velocities relative to its central body at that frame's time. Between the child's steps they are interpolated, as they
are for the forces. Read them with ``sim.to_xarray("perturbers")``, which has the same ``name``, ``time`` and ``space``
dimensions as the main dataset. Post-processing in the main simulation's frame then needs no interpolation of the
child's output.

That record is for analysis only. A restart reads the child's own frames, so that it is bit-for-bit identical to a run
that was not interrupted. A run restarts from any of the main simulation's frames, not only from its last: when a frame
of the main simulation falls inside a child step, the child takes an extra frame of its state at the start of that
step, and a restart from that frame takes the child's step again from there. A frame at the end of a child step has
the child take a frame there. Each such frame in turn requires a restart frame at the next level.
Because these extra frames are chosen from the main simulation's output times alone, the
files do not depend on when the frames are written (``dump_cadence``).

A restart may change the step, ``dt``. The child's step stays ``step_multiplier`` times the new one, and both grids of
steps start afresh at the restart time: the child takes one shorter step, from the start of its step that holds the
restart time to the restart time, and goes on from there. Such a run is not the same as one that kept the old step,
but a later restart with the new step repeats it bit for bit.

Upgrading a run saved before per-frame step sizes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Older fixed-step Arrow runs keep the original step and epoch in ``metadata.json``. Before changing the step,
close the run and upgrade both datasets. From the run directory with the default child directory, use

.. code-block:: bash

   swiftest-migrate --upgrade --dry-run data.swiftest external_perturbers/data.swiftest
   swiftest-migrate --upgrade data.swiftest external_perturbers/data.swiftest

The upgrade checks the frame times against the original grid before adding ``dt`` and ``tgrid`` to
``run_state.arrows``. It preserves the saved random number states. If a run already has those columns,
the step-grid upgrade leaves it alone. Once upgraded, reopen the simulation and specify the new step, for
example in a run saved at time 0.5 with an original step of 0.004:

.. code-block:: python

   import swiftest

   sim = swiftest.Simulation(simdir=".", read_data=True)
   sim.run(restart_from=-1, dt=0.003, tstop=1.1, tstep_out=0.099)

Parameters
----------

The main simulation's ``param.yaml`` gains these settings, in its section ``external_perturbers``.
:meth:`~Simulation.add_external_perturbers` sets all of them.

=========================  ==================================================================================
Setting                    Meaning
=========================  ==================================================================================
``dir``                    Directory of the child simulation, relative to the main one. Turns nesting on.
``integrator``             Integrator of the child (see Integrators above).
``host_id``                Id of the host in the child simulation.
``nsub``                   Steps of the main simulation per step of the child (K).
``interp``                 ``HERMITE`` (default) or ``LINEAR``.
``direct``                 Ids, in the child, of the bodies that act on the main system directly (all if unset).
=========================  ==================================================================================

Limitations
===========

- The nesting is one way: the satellites do not perturb the child's bodies, and the host moves as a single point mass.
  The child's bodies feel neither the host's oblateness nor its satellites individually.
- YORP is available only in the innermost simulation.
- A nested run can spread its test particles over Coarray images (``coarray=True``). Every image steps its own copy of
  the child, which is cheap next to the test particles, and the first image alone writes the child's files.

Verification
============

Three benchmarks check the method; the first and third are in the test suite (``tests/test_external_perturbers.py``),
along with these checks:

- The Sun's torque precesses Mars's spin axis at the analytic rate to within :math:`10^{-4}` (period 171,000 years),
  with the field given either as J2 or as spherical harmonics. The spin's length and obliquity stay fixed.
- The Sun's torque on the figure of a distant moon adds the expected precession to that from Mars.
- A test particle passing 0.3 Hill radii from a massive moon in RMVS follows a direct integration to :math:`10^{-7}`
  to :math:`10^{-6}`, converging with the step. Without the tidal acceleration during the encounter, the error stalls
  at :math:`3 \times 10^{-6}`.
- With an oblate, spinning Mars, the ledger closes the total energy to :math:`10^{-12}` and angular momentum to
  :math:`10^{-14}`.

1. **Agreement with a full integration.** Mars, Phobos, Deimos and a test particle, perturbed by the Sun and Jupiter,
   are compared over 50 days with a direct integration of all six bodies (DOP853, relative tolerance
   :math:`10^{-13}`). With a main step of 0.004 days, the relative position errors are about :math:`4 \times 10^{-7}`
   with every integrator, whatever K is. Without the perturbers they are :math:`2 \times 10^{-4}` to :math:`10^{-3}`. The remaining error
   is the main integrator's own, and shrinks as :math:`\Delta t^2`.
2. **The Laplace plane.** Test particles started on their local Laplace planes around an oblate, tilted Mars stay
   within a tenth of a degree of them for :math:`10^5` orbits, and a particle tilted 5 degrees from its Laplace plane
   precesses about it at a constant tilt. See the gallery example
   :doc:`../auto_examples/03-rotation_and_tides/3.2-laplace_plane_external_perturbers`.
3. **Hermite and linear interpolation.** With K = 2000 (a child step of 8 days), the positions of the run with Hermite
   interpolation stay within :math:`10^{-9}` of a run whose child steps with the main simulation (K = 1). Linear
   interpolation strays more than a hundred times as far.
