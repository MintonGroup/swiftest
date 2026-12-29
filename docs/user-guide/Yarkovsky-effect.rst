####################
The Yarkovsky effect
####################

.. rubric:: by Kaustub Anand

Thermal recoil changes the orbit of a rotating asteroid. Swiftest applies
the force to active massive bodies with radii up to 25 km, and to test
particles of that size that have a radius and a density (see
:doc:`radiation-forces`), which give them the mass the force acts on. The
force is off by default.

Light sources
=============

The light comes from every body with a luminosity: the central body,
massive bodies such as a companion star, and the luminous bodies of an
external perturber simulation. The Sun from ``add_solar_system_body``
has the solar luminosity; give any other body one with ``luminosity`` in
``add_body`` or ``modify_body``. A run with ``yarkovsky=True`` and no
luminous body stops with an error. The force no longer assumes that the
central body shines with one solar luminosity, so a central body built
with ``add_body`` needs a ``luminosity`` to light the force.

Each source's light is dimmed by the bodies that block it: the central
body and the massive bodies with a radius (see :doc:`radiation-forces`).
A ring particle that passes through its planet's shadow cools there, and
the force follows from that history of heating, so eclipses give the
Yarkovsky-Schach effect without a separate model.

Choose a model
==============

* **VOKROUHLICKY** is the default when you enable Yarkovsky. It treats
  the body as a conducting sphere (`Vokrouhlický 1998
  <https://astro.mff.cuni.cz/davok/papers/v98_aaI.pdf>`__), with
  emission linearized about its mean temperature, and splits the
  temperature into two parts (see :ref:`yarkovsky-thermal-state`):

  - *Across the spin axis* (the diurnal effect), the body answers each
    source's light of the moment at its spin frequency, which is much
    faster than any change of the light along the orbit.
  - *Along the spin axis* (the seasonal effect), each body carries a
    radial profile of its temperature that the solver advances with the
    heating of each moment. The seasons, eccentric orbits, a planet's
    year, and eclipses all come out of the integration, with their lag.
* **VERAS** retains the original Swiftest rotation model described by
  `Ferich et al. (2022) <https://doi.org/10.3847/1538-4365/ac8d60>`__.
  Specify the dimensionless efficiency ``rot_k`` for each body, typically
  in the range 0 to 0.25.

To reproduce an earlier calculation, set ``yarkovsky_model="VERAS"``
explicitly. This also applies when restarting from an older parameter
file without a model selector. New parameter files record the model.
Choosing a model alone leaves the on/off switch unchanged. In a
``param.yaml`` written by hand, the force needs rotation as well:

.. code-block:: yaml

   physics:
     rotation:
       enabled: true
     radiation:
       enabled: true
       sphere_bodies:
         yarkovsky:
           enabled: true
           model: VOKROUHLICKY

``radiation=False`` in Python (``physics.radiation.enabled: false``) keeps
the force off whatever its own switch says; see :ref:`radiation-switches`.

Set the physical inputs
=======================

Supply the spin vector in degrees per time unit, Bond albedo, thermal
emissivity and thermal inertia. The spin vector points along the spin
axis. Its angle with the orbit normal gives the obliquity. A zero spin
or zero thermal inertia gives no Yarkovsky kick.

Thermal inertia ``gamma`` is the square root of conductivity times
volumetric heat capacity, in J m⁻² K⁻¹ s⁻¹ᐟ². The Vokrouhlický model also
needs each body's specific heat capacity, ``heat_capacity``, in J/(kg K).
Pass either as an astropy Quantity in those units, or as a number in
simulation units. With the body's bulk density the heat capacity gives
its volumetric heat capacity :math:`\rho C`, and with the thermal
inertia its conductivity :math:`K = \Gamma^2/(\rho C)`. For a surface
less dense than the body, scale the heat capacity by the ratio of the
densities.

A body without a heat capacity of its own takes the simulation's
volumetric heat capacity, ``yarkovsky_rho_cp``, in **SI** (default
1.02 million J/(m³ K), a density of 1500 kg/m³ and a specific heat of
680 J/(kg K)). That setting is deprecated.

.. _yarkovsky-thermal-state:

The thermal state
=================

For the VOKROUHLICKY model each body carries the part of its temperature
that varies along its spin axis, :math:`T(r, \theta) = u(r)\cos\theta`,
on radial layers, 32 by default. The surface layer is half the depth to which heat
diffuses in a step, and the layers thicken toward the centre. The solver
advances them by an L-stable second-order method (TR-BDF2), once a step,
with the heating at the positions of the step. The mean temperature,
about which the emission is linearized, comes from the absorbed flux
averaged over the last eight orbital periods, which smooths out each
orbit and its eclipses but follows the slower seasons of a planet's
year.

``yarkovsky_nlayer`` sets the number of layers. The default resolves the
phase of the seasonal temperature wave to about 0.3%, which sets the
error of a seasonal drift that is mostly out of phase, such as that of a
body spinning in its orbital plane: 64 layers bring it to 0.08% and 128
to 0.04%. The cost of the Yarkovsky force grows in proportion to the
number. A restart keeps the number its run started with:

.. code-block:: python

    sim = swiftest.Simulation(yarkovsky=True, yarkovsky_nlayer=64)

A new body, or one in a run started from initial conditions, starts with
the same temperature throughout, so the seasonal force settles over its
first few seasons. The state is saved with every frame
(``thermal_state`` in ``sim.to_xarray("data")``), and a restart carries
it on. Backward integration does not support the Yarkovsky force,
because heat conduction does not run backward.

The gallery example
:ref:`sphx_glr_auto_examples_05-ringmoons_5.4-yarkovsky_schach_saturn_rings.py`
compares the model with the seasonal planetary Yarkovsky and
Yarkovsky-Schach accelerations of Saturn's ring particles from
Vokrouhlický et al. (2007).

Worked example
==============

This example assumes a six-hour spin period for asteroid 11470 Davidminton.
The thermal properties and pole direction are illustrative.

.. code-block:: python

    import astropy.units as u
    import swiftest

    sim = swiftest.Simulation(
        tstop=1000, dt=0.01, istep_out=100, DU="AU", TU="y", MU="kg",
        yarkovsky=True,
    )
    sim.add_solar_system_body(name=["Sun"])
    sim.add_body(
        name="11470 Davidminton", radius=2007 * u.m, mass=4.4022e13 * u.kg,
        obliquity=0.0, rotation_period=6 * u.h,
        a=2.556363849, e=0.2087687, inc=6.007875886,
        capom=0, omega=0, capm=0,
        albedo=0.07, emissivity=0.9,
        gamma=100 * u.J / u.m**2 / u.K / u.s**0.5,
        heat_capacity=680 * u.J / u.kg / u.K,
    )
    sim.run()

For a Veras comparison, use a separate simulation directory, add
``yarkovsky_model="VERAS"`` to the constructor and ``rot_k=0.25`` to
``add_body``. The energy ledger records either model under ``yarkovsky``.
The force depends on the velocity through the orbit, so the symplectic
integrators apply it apart from their kicks, for half a step at each end
of the step by the implicit midpoint rule (see :doc:`radiation-forces`).
See :doc:`spin-evolution` for gravitational precession and YORP.

See `Vokrouhlický (1998) <https://astro.mff.cuni.cz/davok/papers/v98_aaI.pdf>`__
and the `Brož RMVS3 implementation <https://github.com/miroslavbroz/swift_rmvs3_fp_ye_yorp>`__
for the linear model and reference calculations.
