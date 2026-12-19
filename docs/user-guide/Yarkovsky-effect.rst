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

The diurnal term follows the body's direction from each source. The
seasonal term follows the orbit along which that direction turns. For the
central body this is the body's own orbit. For any other source it is the
orbit of the central body about the source, as a planet's year sets the
seasons of a moon lit by the Sun. Shadows are left out, because the
thermal emission lags the light.

Choose a model
==============

* **VOKROUHLICKY** is the default when you enable Yarkovsky. The linear
  conducting sphere responds to rotation and seasonal heating. Its thermal
  inertia, spin rate and finite radius affect both amplitude and phase.
  The seasonal term uses seven orbital harmonics for bound orbits.
  Treat strongly eccentric orbits with caution because higher harmonics
  can be important.
* **VERAS** retains the original Swiftest rotation model described by
  `Ferich et al. (2022) <https://doi.org/10.3847/1538-4365/ac8d60>`__.
  Specify the dimensionless efficiency ``rot_k`` for each body, typically
  in the range 0 to 0.25.

To reproduce an earlier calculation, set ``yarkovsky_model="VERAS"``
explicitly. This also applies when restarting from an older parameter
file without a model selector. New parameter files record both
``YARKOVSKY_MODEL`` and ``YARKOVSKY_RHO_CP``. Choosing a model alone
leaves the on/off switch unchanged. In a native input file, set
``YARKOVSKY YES`` and ``ROTATION YES`` to enable the force.

Set the physical inputs
=======================

Supply the spin vector in degrees per time unit, Bond albedo, thermal
emissivity and thermal inertia. The spin vector points along the spin
axis. Its angle with the orbit normal gives the obliquity. A zero spin
or zero thermal inertia gives no Yarkovsky kick.

Thermal inertia in SI is the square root of conductivity times surface
volumetric heat capacity, in J m⁻² K⁻¹ s⁻¹ᐟ². Convert it to simulation
units as shown below. The Vokrouhlický model also uses a common surface
volumetric heat capacity, ``yarkovsky_rho_cp``, supplied in **SI** even
when the simulation uses other units. Its default of 1.02 million
J/(m³ K) corresponds to a surface density of 1500 kg/m³ and specific
heat of 680 J/(kg K). The bulk density used to calculate mass can differ.

Worked example
==============

This example assumes a six-hour spin period for asteroid 11470 Davidminton.
The thermal properties and pole direction are illustrative.

.. code-block:: python

    import swiftest

    sim = swiftest.Simulation(
        tstop=1000, dt=0.01, istep_out=100, DU="AU", TU="y", MU="kg",
        yarkovsky=True, yarkovsky_rho_cp=1.02e6,
    )
    sim.add_solar_system_body(name=["Sun"])
    sim.add_body(
        name="11470 Davidminton", radius=2007 / sim.DU2M, mass=4.4022e13,
        rot=[0, 0, 360 * sim.TU2S / (6 * 3600)],
        a=2.556363849, e=0.2087687, inc=6.007875886,
        capom=0, omega=0, capm=0,
        albedo=0.07, emissivity=0.9,
        gamma=100 * sim.TU2S**2.5 / sim.MU2KG,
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
