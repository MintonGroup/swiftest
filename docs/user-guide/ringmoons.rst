####################
Rings and satellites
####################

Swiftest can model a planetary ring that spreads, spawns satellites at its edge and exchanges mass and angular momentum
with them. The model follows Hesselbrock & Minton (2017), https://doi.org/10.1038/ngeo2916, who used it for the
ring-moon cycle of Mars. The ring is a one-dimensional disk of circular, equatorial orbits, divided into radial bins.
Its viscosity depends on its surface density, particle size and self-gravity. The satellites that form from it are
called *seeds*.

Ringmoons is an extension of an integrator that resolves collisions between massive bodies:
``extensions=["ringmoons"]`` (or ``sim.add_extension("ringmoons")``) puts the ring and its seeds on a SyMBA simulation,
or on an IAS15 simulation with ``close_encounter_check=True``, and turns on tides. Its settings are made with
``sim.ringmoons.set_parameter``. It runs in one of two ways, chosen with the setting ``conversions``:

``conversions=False``
    Every satellite is a seed. Seeds move only in semimajor axis and mass. This is the model of Hesselbrock & Minton
    (2017). It is cheap enough to follow a ring for billions of years.

``conversions=True``
    Seeds that grow past a cut-off mass become massive bodies of the integrator. These bodies interact fully with each other and
    with the central body, collisions included. They still feel the ring through the same accretion and resonant torques
    as seeds. The step has to resolve the orbits of the innermost bodies. With a step of 1/20 of the orbital period at
    the fluid Roche limit, the step for Mars is a few hours. So this mode follows the start of a ring-moon cycle, not
    the whole cycle.

Left unset, ``conversions`` is on whenever ``minimum_fragment_gmass`` is positive.

In the parameter file, the extension and its settings are listed together under ``extensions``:

.. code-block:: yaml

    extensions:
      ringmoons:
        conversions: true
        nbins: 256
        particle_radius: 7.37571913261543e-08
        particle_density: 0.09102472314372924
        r_inner: 0.99
        r_outer: 4.06

Setting up a simulation
=======================

Both modes take a central body, a ring and, optionally, massive bodies. The ring's domain and particles are settings of
the extension, which hold for the whole run:

``nbins``
    The number of radial bins, evenly spaced in :math:`\sqrt{r}`.
``r_inner``, ``r_outer``
    The edges of the grid at the start of the run. Left unset, they are 0.99 times the central body's radius and 1.2
    times the fluid Roche limit, set when the ring is added. During the run the edges follow the central body as it
    takes up ring material.
``particle_radius``, ``particle_density``
    The size and bulk density of the ring particles.
``albedo``, ``emissivity``, ``rot_k``, ``gamma``
    The thermal properties of the particles, for the Yarkovsky–Schach torque.

:meth:`~swiftest.Simulation.add_ring` then fills the grid with the ring's initial surface density. The solver checks that
the ring it reads matches the settings: after changing the grid or the particles, add the ring again. Bodies inside the
rigid Roche limit are broken up into ring material at the end of the first step.

.. code-block:: python

    import astropy.units as u
    import swiftest

    cb = swiftest.get_solar_system_body("Mars")
    mars_mass = u.def_unit("M_Mars", cb["mass"] * u.kg)
    mars_radius = u.def_unit("R_Mars", cb["radius"] * u.m)
    sim = swiftest.Simulation(
        integrator="symba", extensions={"ringmoons": {"conversions": True}},
        MU=mars_mass, DU=mars_radius, TU="yr", tide_model="CONSTANT_Q",
    )
    sim.add_solar_system_body("Mars", align_to_central_body_rotation=True)
    sim.modify_body(name="Mars", k2=0.164, Q=99.5)

    sim.ringmoons.set_parameter(
        nbins=256,
        r_outer=8,                                       # Outer edge of the grid (DU, here the radius of Mars)
        particle_radius=0.25 * u.m,
        particle_density=1500.0 * u.kg / u.m**3,
    )
    sim.add_ring(
        mass_distribution={
            "type": "powerlaw",
            "sigma0": 1.05e7 * u.kg / u.m**2,            # At the surface of Mars
            "alpha": -8.0,
            "edge": 8,                                   # The power law reaches the outer edge of the grid
        },
    )

    gm_frag = sim.GU * (1e15 * u.kg).to_value(mars_mass)  # Seeds heavier than 1e15 kg become SyMBA bodies
    sim.set_parameter(tstop=100.0, dt=5.9e-5, tstep_out=1.0, minimum_fragment_gmass=gm_frag, gmtiny=gm_frag)
    sim.run()

The gallery examples :doc:`../auto_examples/05-ringmoons/5.2-mars_ring_cycle` and
:doc:`../auto_examples/05-ringmoons/5.3-origin_of_miranda` follow the Mars ring-moon cycle and the formation of Miranda
around Uranus.

The ring
========

The ring evolves by viscous spreading. Material that spreads inward past the central body's surface lands on it. The
central body takes the material's mass and angular momentum, and its radius grows at constant density. Two radii matter:

* the **fluid Roche limit**, :math:`2.456\,R\,(\rho/\rho_p)^{1/3}`, outside which ring material can collapse into
  satellites. :math:`R` and :math:`\rho` are the central body's radius and density and :math:`\rho_p` is the ring
  particle density.
* the **rigid Roche limit**, :math:`1.44\,R\,(\rho/\rho_p)^{1/3}`, inside which a satellite is torn apart.

Seeds
=====

A seed is a satellite on a circular, prograde, equatorial orbit. It is described only by its semimajor axis :math:`a`,
mass :math:`m`, density and radius. Its angular momentum is :math:`m\sqrt{\mu a}`, with :math:`\mu = G(M + m)`.

* **Formation.** A seed of one ring particle's mass forms in each ring bin outside the fluid Roche limit whose surface
  density is above 0.1 kg/m² and which has no seed already.
* **Growth and migration.** A seed takes up ring material in its feeding zone. It exchanges angular momentum with the
  ring through Lindblad resonances, and with the central body through tides.
* **Mergers.** Two seeds merge when their semimajor axes are within 10 mutual Hill radii of each other. The merged seed
  keeps their total mass and angular momentum.
* **Destruction.** A seed whose orbit decays inside the rigid Roche limit is spread back into the ring. The ring keeps its
  mass and angular momentum.

How the ring and seeds are advanced
===================================

Each step of the integrator is split into sub-steps, and each sub-step advances the seeds, then the ring:

* **Seeds, and bodies in the ring.** The Lindblad torques on them are found once, at the start of the sub-step. The
  integrator advances a seed's angular momentum rather than its semimajor axis, so the angular momentum a seed gains is
  exactly what the ring loses. Growth uses an exponential update, so a seed never takes more material than its ring bin
  holds, however long the sub-step.
* **The ring.** Viscous spreading and the torques from the seeds are solved together, implicitly (backward Euler, with
  the torques upwinded), as a single tridiagonal system. The surface density stays non-negative whatever the sub-step
  length. When the ring cannot deliver all of the torque a seed asks for, the seed gives back the part not delivered,
  and angular momentum still balances.
* **Other torques on the ring**, such as the Yarkovsky–Schach effect, are applied explicitly. A sub-step on which they
  would make the surface density negative is repeated with a shorter one.

A sub-step lasts at most the integrator's step, at most about half the time viscosity takes to spread material across a bin,
and at most the time in which any seed's mass or angular momentum changes by about 30%. The ring is stable at any
sub-step length, so these limits are there only for accuracy.

The Yarkovsky–Schach torque
===========================

A ring particle that passes through the planet's shadow cools on one side of its orbit and not the other. Its thermal
emission then gives it a net torque, the Yarkovsky–Schach effect. Switch it on with ``yarkovsky_schach=True``, and give
the ring particles their thermal properties with ``sim.ringmoons.set_parameter(albedo=..., emissivity=..., gamma=...,
rot_k=...)``.

The light comes from the bodies in the simulation that have a ``luminosity``. The central body does not count. For a
planet's ring, put the Sun in an external perturber simulation and give it the solar luminosity:

.. code-block:: python

    sim = swiftest.Simulation(integrator="symba", extensions=["ringmoons"], ..., yarkovsky_schach=True)
    # ... the planet and its ring, as above ...
    import astropy.units as u

    # The planet's orbit around the Sun, in the planet's equatorial frame: tilting it sets the obliquity
    child = sim.add_external_perturbers(host_rh=host_rh, host_vh=host_vh)
    child.add_body(
        name="Sun",
        mass=1.0 * u.M_sun,
        radius=1.0 * u.R_sun,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        luminosity=1.0 * u.L_sun,
    )

Each step, the solver takes the positions of the light sources relative to the planet. From them it finds each source's
distance, its declination above the ring plane (which gives the planet's obliquity), and each ring bin's shadow and
seasonal thermal lag. Each source is a uniform disk of its own radius, so the shadow has a penumbra. Its edge is found
from the overlap of two circles on a flat sky, which is accurate while the source looks small. The obliquity changes
during the run if the planet's spin or orbit does. A run with the torque switched on, a ring and no light source stops
with an error.

:meth:`~swiftest.Simulation.calc_planet_shadow_width` and
:meth:`~swiftest.Simulation.calc_Yarkovsky_direction_matrix_Y_21` give the orbit-averaged shadow and the seasonal lag
term from the same code as the solver, for plots and checks.

.. note::

   Ringmoons assumes that the ring lies in the reference plane, so set the simulation up in the planet's equatorial
   frame. The declination of each light source is measured from the central body's spin axis.

Tides
=====

Seeds and massive bodies feel the same tides, from Swiftest's tide model (see :doc:`Secular spin evolution
<spin-evolution>`). Choose the model with ``tide_model`` and give the central body ``k2`` and either ``Q``
(``CONSTANT_Q``) or ``tidal_time_lag`` (``CONSTANT_TIME_LAG``). Tides are always on in these integrators, and Python
turns them on for you. A seed enters the tide model as a body on its circular, equatorial orbit. Seeds are assumed to
rotate synchronously, so the tide raised on a seed is left out, and the tide it raises on the central body is kept.

Seeds and massive bodies with conversions
=========================================

With ``conversions=True``, seeds and SyMBA bodies turn into each other at the end of each step. At that point the ring,
seeds and bodies are all at the same time.

* **Seed to body.** A seed becomes a SyMBA body when :math:`Gm` is at least ``minimum_fragment_gmass`` and it is outside
  the rigid Roche limit. The body starts on an equatorial orbit with a random node, argument of pericenter and mean
  anomaly. Its eccentricity is random, between 0 and the ratio of its surface escape speed to its orbital speed
  (Salmon & Canup 2019, https://doi.org/10.3847/1538-4357/ab2b96). The seed's radius becomes the body's semi-latus
  rectum, so the body keeps the seed's angular momentum.
* **Body to seed.** A body becomes a seed when :math:`Gm` falls below half of ``minimum_fragment_gmass``, or when its
  semimajor axis is inside the rigid Roche limit. A seed in the rigid Roche limit is then spread into the ring. The
  gap between the two mass thresholds keeps a body near the cut-off from switching back and forth. Its eccentricity,
  inclination and spin are lost. Unbound and retrograde bodies are left to SyMBA.
* **Seeds that meet bodies.** Seeds do not feel the bodies' gravity, so a seed in a body's feeding zone merges into it.
  This uses the rule for two seeds, with the zone widened by :math:`ae` for an eccentric body. The body keeps its
  density and spin angular momentum.
* **Bodies and the ring.** Bound, prograde bodies take up ring material and feel the ring's Lindblad torques, as seeds
  do. These change only the body's semimajor axis and mass. Its eccentricity, inclination and orbital angles are kept.
* **Swarms.** A body that stands for many smaller bodies, such as a LIPAD tracer of many planetesimals, is light by
  design, so the mass threshold does not apply to it. It is handed to Ringmoons once its semimajor axis is inside the
  outer edge of the ring's grid, by the size of its members: where they are no larger than the ring particles, or
  inside the rigid Roche limit, its mass becomes ring material; otherwise it becomes one seed with its total mass, as if
  its members had gathered into one body. Outside the ring a swarm does not feel the ring as one body.

Set ``gmtiny`` to ``minimum_fragment_gmass`` to make every SyMBA body interact fully with the others. A smaller
``gmtiny`` makes the lighter bodies semi-interacting, as in SyMBA.

Energy, angular momentum and mass
=================================

The ring, seeds and bodies together keep the system's angular momentum and mass to rounding error. A seed's angular
momentum :math:`m\sqrt{\mu a}` differs from a body's share of the system's angular momentum, measured about the
barycenter, by a fraction of order :math:`m/M`. Whenever the two meet, the bodies involved get a small velocity change
along their direction of motion that keeps the system's :math:`L_z`. The two meet when seeds and bodies convert, when a
seed merges into a body, and when the ring moves a body.

The ring and seeds lie in the central body's equatorial plane, so they hold no :math:`x` or :math:`y` angular momentum.
What an inclined body gives up of it, when it becomes a seed or ring material or when the ring moves it in semimajor
axis, is booked to the ledger entries below, with the energy, so the total angular momentum less the ledger also stays
constant.

The energy the ring and satellites change is booked to the energy ledger, so the total energy, less the ledger, stays
constant:

``ringmoons``
    The ring's viscous dissipation. It also has the energy of material that lands on the central body, including the
    central body's gain in binding energy, and of seeds destroyed inside the rigid Roche limit. Seed mergers, mergers
    of seeds into bodies, and the transfer of energy by accretion and Lindblad torques also go here.

``ringmoons_conversions``
    The energy changed when seeds and bodies turn into each other (only with ``conversions=True``). It comes mostly
    from the eccentricity a new body is given, and from the eccentricity, inclination and spin a body loses when it
    becomes a seed.

``tides``
    The tidal heat, as in any other run with tides.

Output
======

The ring and seeds are written to ``ring_states.arrows`` and ``seed_states.arrows`` in the run's data directory, one
batch per output frame. In Python, ``sim.ring`` holds the ring, and seeds appear in ``sim.to_xarray()`` by name and
particle type. A seed that becomes a SyMBA body keeps its id and name, so its history continues in ``sim.to_xarray()``.
Runs restart from their last dump like any other run.
