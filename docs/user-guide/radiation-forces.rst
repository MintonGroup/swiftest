##############################################
Radiation pressure and Poynting-Robertson drag
##############################################

Sunlight pushes on dust and small bodies. Swiftest computes the push from every body that has a luminosity, so a
binary star, or the Sun seen from a planet's satellite system, lights the bodies from where it actually is. The bodies
in the way cast shadows. The force is off by default; turn it on with ``poynting_robertson=True`` (``enabled: true`` under
``physics``, ``radiation``, ``sphere_bodies``, ``poynting-robertson`` in ``param.yaml``).

.. _radiation-switches:

The switches of radiation
=========================

Radiation pressure and drag are one of several effects of light, each with its own switch:

.. list-table::
   :header-rows: 1
   :widths: 34 26 40

   * - Effect
     - Argument
     - Group under ``physics.radiation``
   * - Radiation pressure and Poynting-Robertson drag
     - ``poynting_robertson``
     - ``sphere_bodies.poynting-robertson``
   * - :doc:`Yarkovsky <Yarkovsky-effect>`
     - ``yarkovsky``
     - ``sphere_bodies.yarkovsky``
   * - :ref:`YORP from tables <tabulated-yorp>`
     - ``yorp``
     - ``sphere_bodies.yorp``
   * - BYORP from tables
     - :meth:`~swiftest.Simulation.set_byorp_tables`
     - ``sphere_bodies.byorp``
   * - :ref:`All of these from the facets of a mesh <mesh-radiation>`
     - ``mesh_radiation`` (on unless switched off)
     - ``mesh_bodies``

``radiation`` (``physics.radiation.enabled``) is the master switch over all of them. Leave it unset, and radiation is on
if any of its effects is. ``radiation=False`` turns every effect off, whatever its own switch says, for a control run.
``radiation=True`` does not choose an effect: a run in which none applies stops with an error.

Which bodies shine, and which feel it
=====================================

A body is a light source if it has a positive ``luminosity`` (in MU DU² TU⁻³). ``add_solar_system_body("Sun")`` gives
the Sun its luminosity; give any other body one with ``add_body`` or ``modify_body``. A luminous body of an
:doc:`external perturber <external-perturbers>` simulation also lights the inner system, so a planet's ring is lit by
the Sun of the outer simulation. A run with ``poynting_robertson=True`` and no light source stops with an error.

The force acts on

* massive bodies with a positive mass and radius, and
* test particles with a radius and a density (see ``add_body``), which give them the mass the force needs.

A body is not pushed by its own light.

The force
=========

On a sphere of radius R and mass m, a source of luminosity L at distance d gives (Burns, Lamy & Soter 1979, Eq. 5)

.. math::

   \mathbf{a} = \frac{L Q_{pr} R^2}{4 d^2 m c} \left[ \left( 1 - \frac{\dot d}{c} \right) \hat{\mathbf{d}}
   - \frac{\mathbf{v}}{c} \right],

with the position and velocity relative to the source. The first term is the radiation pressure; it is the source's
gravity reduced by the factor β, the ratio of the two forces. The terms in 1/c come from the Doppler shift and the
aberration of the light: they make up the Poynting-Robertson drag, which takes energy and angular momentum from an orbit
and makes dust spiral into its star.

The efficiency is that of a sphere that scatters light like a Lambertian surface, :math:`Q_{pr} = 1 + 4A/9`, from the
body's Bond ``albedo`` A. It assumes geometric optics, which holds for bodies much larger than the wavelength of the light
(a few micrometres for sunlight). Smaller grains need Mie theory, which Swiftest does not include.

Shadows
=======

Each source's light is dimmed by the bodies between it and the lit body: the central body, and the massive bodies with a
radius. A body in a penumbra sees the part of the source's disk that is not hidden. To keep the search short in a run with
many small massive bodies, ``radiation_shadow_min_radius`` (in DU) lets only massive bodies at least that large cast
shadows. The central body always casts one.

How the force is integrated
===========================

The radiation pressure depends only on position, so the symplectic integrators (WHM, RMVS, HELIO and SyMBA) apply it in
their kicks like any other force, and the gravitational part of the step stays symplectic. The drag depends on the
velocity, which a kick cannot. It is applied on its own for half a step at each end of the step, with the positions held
fixed, by the implicit midpoint rule. The drag is linear in the velocity, so the rule is solved exactly, and the step stays
time-symmetric and second order. The :doc:`Yarkovsky force <Yarkovsky-effect>` is applied the same way. T+U and IAS15 are
not symplectic and evaluate the whole force with the others.

The energy ledger records the work the force does under ``radiation``.

Limitations
===========

* RMVS test particles feel neither radiation nor the Yarkovsky force during the inner substeps of a close encounter with
  a planet, which follow the particle about the planet and do not have the light sources.
* A luminous massive body moves the drag it gives a test particle with its velocity at the end of the step, not where it
  was in the step. This matters only for a luminous massive body, such as a companion star.

Example
=======

A 10 µm grain at 1 AU, with β about 0.06:

.. code-block:: python

    import swiftest

    sim = swiftest.Simulation(DU="AU", TU="y", MU="Msun", tstop=1000, dt=0.005, tstep_out=10, poynting_robertson=True)
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name="grain", a=1.0, e=0.0,
        radius=10e-6 / sim.DU2M, density=1000 * sim.DU2M**3 / sim.MU2KG, albedo=0.1,
    )
    sim.run()

Its orbit shrinks at the Poynting-Robertson rate, :math:`da/dt = -2 \beta G M / (c a)` (Wyatt & Whipple 1950).
