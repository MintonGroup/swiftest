######################
Secular spin evolution
######################

Swiftest can evolve the rotation vector of an orbiting massive body with
gravitational precession and tabulated YORP torques. Both options default
to off. They use the same ``rot`` field as :doc:`Yarkovsky <Yarkovsky-effect>`.
The spin update brackets each outer orbital step. The orbital integrator
supplies the heliocentric position and velocity at each endpoint.

Spin elements in Python
=======================

For an orbiting massive body, specify its spin axis and period through
``add_body`` or ``modify_body``. Swiftest uses the body's osculating
orbit for the reference plane. These inputs enable rotation and store
the equivalent angular velocity vector in ``rot``.

* **Obliquity** :math:`\epsilon` is the angle between the spin axis and the
  orbit normal, from 0° to 180°. An angle above 90° describes retrograde spin.
* **Precession angle** is the azimuth of the spin pole in the orbital plane.
  Swiftest measures it from the ascending node of that plane on the simulation
  xy plane, positive in the direction of orbital motion. For a coplanar orbit
  the simulation's positive x axis is the reference. Output is wrapped to
  the interval [0°, 360°).
* **Rotation period** is positive and expressed in simulation time units.
  ``rotphase`` is the central body's rotational phase about its own spin axis.

.. code-block:: python

    # For a simulation with TU="d", a period of 0.25 means six hours.
    sim.add_body(
        name="Asteroid", a=2.5, e=0.02, inc=10, capom=30, omega=0, capm=0,
        mass=1e-15, radius=1e-8,
        obliquity=60, precession_angle=25, rotation_period=0.25,
    )
    sim.modify_body(name="Asteroid", obliquity=75)

When adding a body, omitted angles default to zero. When editing a body,
omitted spin elements keep their current values relative to the updated
orbital plane. Supply a period when initializing a body without spin.

Use either output view to get the elements after running the simulation.

.. code-block:: python

    traj = sim.trajectory("Asteroid", compute_spin_elements=True)
    elements = sim.to_xarray("data").swiftest.spin_elements()

The dense method also works on ``sim.init_cond``. Obliquity and precession
angle are undefined for the central body, a radial orbit, or a body without
spin. Precession angle is also undefined at 0° and 180° obliquity. Swiftest
returns NaN for undefined values.

.. _gravitational-spin-precession:

Gravitational precession
========================

``rotation=True`` in Python or ``enabled: true`` (under ``physics``, ``rotation``) in ``param.yaml`` enables
gravitational spin precession for massive orbiting bodies. Supply ``rot`` in
degrees per time unit and the normalized principal moments ``Ip=[A, B, C]``,
with spin along the third principal axis. For a sphere with equal moments
the precession torque vanishes. A run that tracks both rotation and
conservation values records the secular spin impulse in the
``spin_precession`` ledger channel.

When restarting an older run, the rotation setting controls precession.
Swiftest accepts legacy ``SPIN_PRECESSION`` entries in ``param.in`` files
and uses the rotation setting (``ROTATION`` there).

Let :math:`\boldsymbol{s}` be the spin direction and :math:`\boldsymbol{n}`
the instantaneous osculating orbit normal. The obliquity is the angle
between those vectors. The secular equation follows the central point-mass
term in
`Zeebe (2022), equations 1 to 5 <https://doi.org/10.3847/1538-3881/ac80f8>`__.

.. math::

    \dot{\boldsymbol{s}} = \alpha (\boldsymbol{n}\cdot\boldsymbol{s})
        (\boldsymbol{s}\times\boldsymbol{n}),\qquad
    \alpha = \frac{3GM_c}{2\omega a^3(1-e^2)^{3/2}}
              \frac{C-(A+B)/2}{C}.

An acute spin tilt therefore precesses in the retrograde direction around a
fixed orbit normal. With a moving orbit normal the spin can also change its
obliquity. For each spin substep the code integrates precession exactly at
fixed orbital elements and angular speed. The osculating orbit can include
any :doc:`central gravity harmonics <gravitational-harmonics>` supported by
Swiftest. These harmonics change the orbit driving the secular spin. The
direct torque uses the central monopole and prescribes the orbit without a
reaction term. The :ref:`averaged satellite model <averaged-satellite-torques>`
can augment this torque for a heliocentric planet.

WHM can combine consecutive precession half-kicks at a shared orbital
endpoint. The spin is synchronized at saved frames, restarts, and before
a body is discarded or an impact is recorded. Runs with YORP or
spin-dependent force options, coarray runs, and other integrators use
the split spin updates.


.. _tabulated-yorp:

Tabulated YORP
==============

Set ``yorp=True`` and ``yorp_file="yorp.in"`` in Python. Relative paths
resolve from the simulation directory. Python enables rotation with either
spin option. A ``param.yaml`` written by hand must also enable rotation, and
the check for close encounters, which retains the body radii:

.. code-block:: yaml

   checks:
     close: true
   physics:
     rotation:
       enabled: true
     radiation:
       enabled: true
       sphere_bodies:
         yorp:
           enabled: true
           file: yorp.in

Supply mass, radius, a nonzero spin and a positive polar moment for each
target.

The light comes from every body with a luminosity (``luminosity`` in
``add_body`` or ``modify_body``; ``add_solar_system_body("Sun")`` gives the Sun
its luminosity), in this simulation or in its
:meth:`external perturbers <swiftest.Simulation.add_external_perturbers>`, and
``run`` refuses YORP without one. Nothing in the tables refers to the Sun or to
a particular orbit, so the same table serves a satellite lit by its star, a body
around an M dwarf or a faint young Sun, or one lit by a luminous planet.

Each table gives, against obliquity, the dimensionless axial and obliquity
torque coefficients :math:`C_\omega` and :math:`C_\epsilon`: the torques in
units of :math:`F R^3 / c`, with :math:`R` the body's radius, :math:`c` the speed
of light, and

.. math::

    F = \frac{L}{4 \pi a^2 \sqrt{1 - e^2}}

the flux of a source of luminosity :math:`L` averaged over the orbit along which
the source's direction turns, of semimajor axis :math:`a` and eccentricity
:math:`e`. That is the body's own orbit when the source is the central body,
and the central body's orbit about the source otherwise, as for the seasons of
the :doc:`Yarkovsky <Yarkovsky-effect>` force; the obliquity is measured from
that orbit's normal. With the polar moment :math:`C M R^2` the angular
accelerations are

.. math::

    \dot\omega = \eta \frac{F R}{c\, C M} C_\omega, \qquad
    \omega \dot\epsilon = \eta \frac{F R}{c\, C M} C_\epsilon,

with :math:`\eta` the table's efficiency multiplier. Several sources act one
after another. In Python, supply the tables as arrays to create and select the
input file directly. The keys are the names used in ``add_body``.

.. code-block:: python

    sim.set_yorp_tables(
        {"Example asteroid": [[0, 1e-3, 0], [60, 1e-3, -1e-2], [180, 1e-3, 0]]},
        efficiency={"Example asteroid": 0.33},
    )

A scalar efficiency applies to every supplied table. Use
``sim.set_parameter(yorp=False)`` to disable YORP and retain the tables.
The generated ``yorp.python.in`` file belongs with the restart parameters.

Published tables often give angular accelerations of a reference body (a
radius, density and moment of inertia, at a distance from the Sun) instead.
:func:`swiftest.tool.yorp_torque_coefficients` converts them, with every
reference value stated:

.. code-block:: python

    # Rates in rad/s^2 for a 1 km, 2500 kg/m^3 body with C = 0.4 at 2.5 au from the modern Sun
    coefficients = swiftest.tool.yorp_torque_coefficients(
        rates, radius=1e3, density=2500, polar_moment=0.4,
        distance=2.5 * swiftest.AU2M, luminosity=swiftest.L_SUN,
    )

The YORP file begins with the number of tables. Each table starts with a body
name, an efficiency multiplier and the number of rows. Quote names that
contain spaces. Each row contains obliquity in degrees and the signed axial and
obliquity torque coefficients. Rows must increase strictly from 0° to 180°. A
positive obliquity torque increases obliquity. Swiftest takes the obliquity
torque to be zero at the two poles. Untabulated bodies receive zero YORP torque.

This illustrative file gives a 60° prograde asteroid a positive spin
acceleration and a negative tilt acceleration. The numbers illustrate the
file format. Use coefficients for the actual shape and thermal properties
when interpreting a physical run.

.. code-block:: text

    1
    "Example asteroid" 0.33 5
      0  1.0e-3  0.0
     30  1.0e-3 -1.0e-2
     60  1.0e-3 -1.0e-2
     90  1.0e-3 -1.0e-2
    180  1.0e-3  0.0

Swiftest uses cubic Hermite interpolation in obliquity, with slopes estimated
from neighboring nodes. The midpoint update evolves the angular speed with the
axial acceleration and the tilt with the obliquity acceleration divided by the
angular speed. It is centered between precession half steps when both options
are enabled. Choose a step that resolves the spin changes in addition to the
orbital dynamics. A spin that reaches zero stalls and stays zero. Tumbling,
fission and new post-collision shapes require physical inputs beyond the
tabulated law. Tables are associated by body name, so any remnant carrying a
tabulated name uses that table with its current size and mass.

Both models act on bound orbits. Save the YORP file with the simulation. A
restart uses the saved spin and reopens the table path from the restart
parameters. With conservation tracking active, ``yorp`` records rotational
work and spin angular impulse. ``spin_precession`` records the spin impulse
from the prescribed-orbit torque. In both cases the mass change is zero.

See the `Brož RMVS3 reference <https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp>`__
for reference torque coefficients.


.. _byorp:

Binary YORP
===========

For a synchronously rotating satellite, recoil from sunlight can change the mutual orbit. Give the massive
secondary an attitude, its principal moments and a signed acceleration in DU per TU squared. For example, in
a metre-second simulation with a secondary already set up, enable the force with

.. code-block:: python

    sim.modify_body(name="Secondary", byorp_accel=8.0e-13)

The force acts along the secondary's body-frame +y axis. For a prograde orbit starting on the inertial +x
axis with velocity along +y, the identity attitude makes a positive acceleration increase the semimajor axis.
A half turn about +z reverses the drift. Set the acceleration to zero to disable it. The saved body property
continues on restart. The energy and angular momentum ledger entry is ``byorp``.

With the long axis along body x, the short axis along z, and planar libration angle :math:`\psi` measured from
the outward radius to body +x, the radial and transverse components are

.. math::

    a_R = -\bar B_Y \sin\psi, \qquad a_T = \bar B_Y \cos\psi.

This is the prescribed acceleration of `Ćuk & Nesvorný (2010) <https://doi.org/10.1016/j.icarus.2009.12.005>`_.
The attitude evolves through libration and loss of lock. The applied acceleration rotates with it even when
the body tumbles. Its magnitude already includes the average illumination. It does not vary with distance
to a light source or during eclipses. No light source or spin YORP table is needed.

For a mesh in the same body frame, ``mesh.byorp_coefficients(inc)`` returns two dimensionless numbers
:math:`B_T, B_i` for a circular synchronous orbit inclined by ``inc`` degrees to the heliocentric orbit.
With incident flux :math:`F`, volume-equivalent radius :math:`R`, mass :math:`m` and orbital speed :math:`v`,

.. math::

    \bar B_Y = B_T \frac{F R^2}{m c}, \qquad
    \left\langle \frac{di}{dt} \right\rangle = B_i \frac{F R^2}{m c v}.

Recoil from a shape model
-------------------------

YORP and BYORP are two moments of the same radiation forces. Let :math:`\mathbf f_j` be the recoil of facet
:math:`j`, :math:`\boldsymbol\rho_j` its position relative to the secondary's center of mass, and
:math:`\mathbf r_s` the secondary's position relative to the binary barycenter. Its contributions to the
spin and orbital torques are

.. math::

   \boldsymbol\tau_{\rm spin} = \sum_j \boldsymbol\rho_j \times \mathbf f_j, \qquad
   \boldsymbol\tau_{\rm orbit} = \mathbf r_s \times \sum_j \mathbf f_j.

Tides can establish synchronous rotation. Once the leading and trailing hemispheres stay correlated with
the direction of motion, even a rigid secondary with zero thermal inertia can experience secular orbital
torque. A spherical Yarkovsky model has no leading or trailing surface asymmetry. A spin torque table by
itself does not specify the net force.

.. _mesh-radiation:

Radiation on meshes
~~~~~~~~~~~~~~~~~~~

Use the same ``shape=`` argument as in the Ida ejecta example (2.5). With rotation enabled, a massive
body with a triangle mesh and a light source in the system receives radiation automatically. A source
can be the central body, another luminous body or a direct external perturber. Ida's original ejecta
example has no light source, so that calculation is unchanged. For instance, in a simulation using
metres, kilograms and seconds with a luminous Sun at the origin, add an asteroid with

.. code-block:: python

    sim.add_body(
        name="Asteroid", shape=mesh, density=2200.0,
        rh=[1.496e11, 0.0, 0.0], vh=[0.0, 29785.0, 0.0],
        rot=[0.0, 0.0, 360.0 / (5 * 3600)],
        albedo=0.12, emissivity=0.9, gamma=250.0,
    )
    sim.run()

The mesh can also belong to the central body of a satellite simulation. Its acceleration then
enters every relative orbit with the opposite sign. The solver uses the current attitude and
positions, with no test for a binary, resonance or libration angle. The ``facet_radiation`` ledger
records the combined work and angular momentum supplied to the spins and orbits.

For each source, let :math:`\hat{\mathbf s}` point toward the source in body coordinates. A face of
area :math:`A` and outward normal :math:`\hat{\mathbf n}` receives irradiance
:math:`q=F\max(0,\hat{\mathbf n}\cdot\hat{\mathbf s})`. With Bond albedo :math:`p`, emissivity
:math:`\epsilon` and surface temperature :math:`T`, its force for one source is

.. math::

   \mathbf f = -\frac{A}{c}\left[q\hat{\mathbf s} +
   \frac{2}{3}(p q + \epsilon\sigma T^4)\hat{\mathbf n}\right].

Incoming momentum and diffuse reflection are summed over sources. Thermal emission occurs once,
including on the night side. A ray from each face centroid tests self-shadowing. Eclipses by other
bodies use the visible fraction of the source at the target center. This approximation uses parallel
rays across a body and omits partial shadowing within triangles, lateral conduction and
velocity-dependent radiation drag. The expression above holds for a face with an open sky. The next
section covers faces that see each other.

Positive thermal inertia ``gamma`` gives each face a separate 32-layer heat column with an insulated
lower boundary. In depth divided by the square root of diffusivity, the first cell is half the
square root of the initial time step and widths grow by a factor of 1.35. Backward Euler advances
the column with nonlinear radiative cooling. The initial temperature is uniform, using a quarter of
the unprojected absorbed flux. Allow a thermal transient before measuring drift. Native restart
frames store the depth scale and all temperatures, which can substantially increase output size.
Resolve the spin, eclipses and mutual orbit with the outer step even with IAS15. Check convergence
by reducing the step and refining the mesh.

Missing ``gamma`` or zero means instantaneous reradiation, so there is no thermal lag. The defaults
for missing albedo and emissivity are zero and one. Supply physical thermal properties for a
diurnal Yarkovsky calculation. Mesh illumination is independent of collision and gravity settings.
When spherical radiation or Yarkovsky is enabled, those models apply to the remaining bodies.
Set ``mesh_radiation=False`` for a control run. Selecting prescribed YORP or BYORP disables automatic
mesh radiation for the whole simulation to avoid counting the same momentum twice. The solver reads
``physics.radiation.mesh_bodies.enabled`` by the same rule, so a parameter file that leaves it out, or sets
it where it cannot apply, runs from the command line as it does from Python.

Light exchanged between facets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

On a concave or rough body, some of the light that leaves one face lands on another. The fraction from
face :math:`i` to face :math:`j` is the view factor

.. math::

   F_{ij} = \frac{1}{\pi A_i} \int_{A_i} \int_{A_j} V \frac{\cos\theta_i \cos\theta_j}{r^2} \, dA_j \, dA_i,

with :math:`V` one where the line between the two points is clear and zero elsewhere. It is constant for a
rigid body, so Swiftest finds it once, when the light first falls on the mesh, by tracing ``mesh_view_rays``
rays from each face (256 by default) with a fixed low-discrepancy sequence. Only pairs of faces that see each
other are stored. Reciprocity, :math:`A_i F_{ij} = A_j F_{ji}`, holds to rounding.

``mesh_self_interaction`` chooses what the faces do to each other's light. Each choice adds to the one before:

``"NONE"``
   Nothing, as if every face had an open sky.
``"SHADOW"``
   They block the sunlight.
``"RECAPTURE"``
   They also take back the momentum of the light they catch. A photon that leaves one face and is absorbed by
   another pushes them equally and in opposite directions along the same line, so it gives the body no net
   force or torque. Only light that escapes to space does (`Rozitis and Green 2013
   <https://doi.org/10.1093/mnras/stt750>`__).
``"HEATING"`` (default)
   They also absorb, scatter and re-emit that light, through every bounce. Sunlight is scattered with the Bond
   albedo and thermal radiation with :math:`1 - \epsilon`. With thermal inertia, the surface temperatures are
   solved together with the exchange.

Use the first three for comparison only. Shadows without heating discard the energy that lands on the shading
faces, and a body in light that is the same from every direction would then accelerate by itself. The error can
exceed the effect: on the DART shape models of Dimorphos, shadows alone reverse the sign of the BYORP
coefficient, and self-heating restores it to within about 10 to 20% of its value without shadows. A convex
body gives the same result under every choice.

``mesh_mutual_heating=True`` also lights each mesh with what every other mesh scatters and radiates toward it.
The other body is treated as a distant source whose brightness depends on direction, summed over its faces, so its
day side is brighter than its night side. The light it receives in return is not passed back again. Bodies
without a mesh do not take part. This traces another set of shadow rays for each pair of meshes, and is off by
default.

To study a mesh without a simulation, use :meth:`ShapeModel.radiation_recoil <swiftest.shape.ShapeModel.radiation_recoil>`
with ``self_interaction=``.

Averaged coefficients
~~~~~~~~~~~~~~~~~~~~~

The averaged coefficients treat every face as if it had an open sky, like ``mesh_self_interaction="NONE"``.

After adding a massive secondary with ``shape=``, ``rotation=True`` and a luminous external perturber,
compute both tables from its stored mesh with

.. code-block:: python

    sim.set_shape_recoil("Secondary", yorp=True, byorp=True, efficiency=2 / 3)
    sim.run()

Use ``yorp=False, byorp=True`` to generate just the orbital table. Each selected effect replaces its
generated file for the full simulation, so pass all its targets together. Keep ``yorp.python.in`` and
``byorp.python.in`` for restarts. Recompute the tables after changing the shape. The automatic setup uses
the principal frame with increasing moments along x, y and z. For a mesh in another frame, rotate it to
its principal axes first. With the default ``shape_lmax=0``, Swiftest does this on input.

For an independent calculation in the mesh's own axes, use

.. code-block:: python

    force, torque = mesh.radiation_recoil(direction)  # body to light, in the mesh frame
    spin, orbit = mesh.recoil_tables()               # angles 0, 5, ..., 180 degrees
    cw, ce = mesh.yorp_coefficients(35)
    bt, bi = mesh.byorp_coefficients(35)

The first call gives instantaneous normal recoil in units of :math:`F R^2/c` and spin torque in
:math:`F R^3/c`. The tables average over solar longitude analytically and over 72 equally spaced
rotation phases by default. The first table holds obliquity, :math:`C_\omega` and :math:`C_\epsilon`.
The second holds inclination, :math:`B_T` and :math:`B_i`. The unit recoil convention follows
`Ćuk & Burns (2005) <https://doi.org/10.1016/j.icarus.2005.02.001>`_.
The model neglects thermal lag, shadows and incoming photon momentum. Apply the Lambertian factor
of 2/3 once, through the efficiency. All four coefficients use the volume-equivalent mesh radius.
The automatic setup rescales them if the simulation uses a different reference radius.

For tabulated BYORP the solver updates the mean flux and orbital pole of each bound light source
relative to the primary, excluding the primary and the target. It interpolates at the angle between
the body's +z axis and the source orbit pole. In synchronous rotation aligned with the orbit this is
the mutual inclination. With :math:`S = F R^2/(m c)` it applies :math:`S B_T` along body +y and
:math:`-2 S B_i \cos f` along body +z, before multiplying by efficiency. Here :math:`f` is the phase
of the long axis from the ascending node of the apparent solar orbit. The normal force retains the
first harmonic needed to give :math:`\langle di/dt\rangle = S B_i/v` for a circular locked orbit.
These are averaged approximations. Large librations, tumbling and loss of lock can invalidate them.
Only the averaged mode skips the individual facet calculations.

Use ``sim.set_byorp_tables({"Secondary": orbit})`` to supply the orbital table directly, or
``sim.set_byorp_tables(None)`` to disable it. A given secondary can have a table or a prescribed
``byorp_accel``. The latter uses only the transverse coefficient and no light source.
The gallery example *Binary YORP and the Leading Hemisphere* compares both torque arms.

.. _averaged-satellite-torques:

Averaged satellite torques
--------------------------

For orbiting Solar System bodies, ``include_moons=True`` loads the system
barycenter and GM wherever they are available in the catalog. The averaged
model covers Earth, Mars, the four giant planets, and Pluto. For small-body
binaries with only a system ephemeris and GM available, the catalog provides
those values in the default mode. The body-center mode requires a separate
ephemeris and GM for the primary.

These torques contribute to spin evolution when ``rotation=True``. The
integrator uses effective equatorial moments to represent the solar torque on
the unresolved moon orbits and their orbital angular momentum. The polar
moment represents the primary's spin inertia, and the gravitational zonals
describe the primary's figure. The central body initializes with its own mass,
figure, and body-center state.

Earth uses a constant effective ellipticity calibrated to the J2000 lunisolar
precession rate in `Zeebe and Lantink (2024)
<https://doi.org/10.1029/2024PA004861>`__. Other supported systems use mean
satellite orbits and the secular averaging in `Ćuk et al. (2024)
<https://doi.org/10.1007/s11214-024-01049-2>`__, with an inclined-ring
average for Triton and a shared spin and orbit pole for Pluto–Charon.
The averaged model describes secular precession for the modern satellite
configuration. Changes in lunar distance due to tides and satellite-driven
short-period nutations require a time-dependent or explicitly resolved model.


Constant-time-lag tides
-----------------------

Set ``tides=True`` with ``rotation=True`` and
``close_encounter_check=True``. Tides work with every integrator. Set ``k2`` and ``tidal_time_lag`` on each
massive body that dissipates. The lag is in the simulation's time unit. Use
``lag_seconds / sim.TU2S`` if the physical input is in seconds. The body
also needs a radius and a positive axial moment-of-inertia coefficient
``Ip[2]``. A zero or omitted lag gives zero tidal dissipation in that body.

.. code-block:: python

    sim.set_parameter(tides=True, rotation=True, close_encounter_check=True)
    sim.modify_body(name="Primary", k2=0.3, tidal_time_lag=600 / sim.TU2S)

Tides raised on each dissipating body by the other massive bodies change the
orbit and spin together. Swiftest uses the dissipative force and lag
normalization of `REBOUNDx tides_spin <https://arxiv.org/abs/2303.00006>`_.
The update applies equal and opposite linear impulses and transfers angular
momentum between the orbit and spin. With conservation tracking active, the
negative of the ``tides`` energy ledger entry is the accumulated heat.

Swiftest uses constant time lag by default when tides are enabled.
Swiftest's gravity field and precession settings control conservative spin
dynamics. The lag is stored in the Arrow body table and carried through
restarts.

Like the spin update, the tidal update brackets each outer orbital step, so
it uses the positions at the start and end of the step. In SyMBA, this means
the constant-time-lag tide between two massive bodies is not resolved during
their close encounters. The tidal acceleration falls off as :math:`r^{-8}`, so
choose a step that resolves the closest approach of any dissipating pair whose
encounter tides matter. Bodies made in a collision take ``k2``, ``Q``, and
``tidal_time_lag`` from the larger impactor.


Constant-Q tides
----------------

Select ``tide_model="CONSTANT_Q"`` to use the orbit-averaged
constant-phase-lag model. Set the dimensionless quality factor ``Q``
and Love number ``k2`` on each dissipating body. A zero or omitted ``Q``
gives zero dissipation. The model reads ``Q`` and ``k2`` independently for
the central body and each massive orbiter.

.. code-block:: python

    sim.set_parameter(tides=True, tide_model="CONSTANT_Q", rotation=True, close_encounter_check=True)
    sim.modify_body(name="Primary", k2=0.3, Q=100)

The model follows the low-eccentricity expansion of
`Cheng, Lee & Peale (2014) <https://doi.org/10.1016/j.icarus.2014.01.046>`_
for bound pairs (central body and orbiter by default). The tidal operator updates
eccentricity and exchanges orbital and spin angular momentum along the orbital
normal. It derives the new semimajor axis from angular momentum and
eccentricity. The axial approximation uses the spin projected on the orbit
normal and omits transverse tidal torques. Use it for nearly aligned spins
and eccentricities well below 0.36. The integrator stops if an active bound
tidal pair reaches eccentricity 0.36 or higher.

Swiftest smooths the phase sign of each harmonic within a frequency interval
of one percent of the mean motion on either side of the 1:2, 1:1, and 3:2
commensurabilities. Resolve this interval with the timestep when modeling
passage through synchronization. The ``tides`` ledger records the change in
Kepler orbital energy plus spin work from each pair update. The selected
tidal model and per-body ``Q`` values are saved for restarts.


Selecting tidal pairs
~~~~~~~~~~~~~~~~~~~~~

After adding the bodies, select equilibrium tides by ordered pairs of names. The first body
dissipates and supplies its own positive ``k2``. The second raises the tide. Both must be
massive bodies in the same integration. For example, with a central star and two orbiters,

.. code-block:: python

    sim.set_parameter(tides=True, tide_model="CONSTANT_Q", rotation=True, close_encounter_check=True)
    sim.set_tidal_pairs({("Planet", "Moon"): 100, ("Moon", "Planet"): 20})

The values are dimensionless quality factors for ``CONSTANT_Q`` or lags in simulation time units
for ``CONSTANT_TIME_LAG``. Each companion can have a different value. For constant Q the
relative orbit must be bound and satisfy the eccentricity and spin assumptions above.
Only listed directions contribute equilibrium tides. The method writes the pairs to a file in the simulation directory,
``tide_pairs.python.in``, which ``param.yaml`` names as ``physics.tides.pairs_file``. Its first line is the tidal model and
the number of pairs, and each other line the id of the responding body, the id of the tide raiser, and the Q or the lag in
seconds. Keep it with the restart files. Call ``sim.set_tidal_pairs(None)`` to restore per-body defaults
(all interacting pairs for constant lag, central pairs for constant Q).

A rheological figure such as ``rheology="rubble_pile"`` already responds to the combined
tidal field. It can raise equilibrium tides on another body, but cannot also be selected as
an equilibrium dissipator. Gravitational perturbations from a nested parent simulation
are independent of this selection.
