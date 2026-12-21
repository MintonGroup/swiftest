#########################
Detailed simulation setup
#########################

.. rubric:: by Kaustub Anand and David A. Minton

Here, we will walk you through the basic features of Swiftest and using them in Python.
The gallery example :ref:`sphx_glr_auto_examples_01-basic_simulations_1.1-solar_system_simulation.py` runs a similar
simulation.

Start by importing Swiftest and NumPy:

.. code-block:: python

   import swiftest
   import numpy as np

Initial Simulation Setup
===========================

Create a Swiftest ``Simulation`` object. Outputs are stored in the ``./simdata`` directory by default:

.. code-block:: python

   sim = swiftest.Simulation()

An optional argument can be passed to specify the simulation directory:

.. code-block:: python

   sim = swiftest.Simulation(simdir="/path/to/simdata")

The argument to ``simdir`` can either be a relative path or an absolute path. Now that we have a simulation object set up (with default parameters), we can add bodies to the simulation. The most massive body in the simulation is taken as the central body.

Solar System Bodies
=========================

We can add solar system bodies to the simulation using the :meth:`add_solar_system_body <swiftest.Simulation.add_solar_system_body>` method.
Swiftest gets the initial position and velocity from JPL Horizons and loads physical properties from its bundled catalog.
Set ``date`` to choose the Horizons epoch.

.. code-block:: python

   # Add the modern planets and the Sun using the JPL Horizons Database.
   sim.add_solar_system_body(
       ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"],
       date="2000-01-01",
   )

We can add other small bodies too:

.. code-block:: python

   # Add in some main belt asteroids
   sim.add_solar_system_body(name=["Ceres", "Vesta", "Pallas", "Hygiea"], id_type="smallbody")

   # Add in some big KBOs
   sim.add_solar_system_body(name=["Pluto", "Eris", "Haumea", "Quaoar"])

   # Add in some Centaurs: they are not in the catalogue, so they come in as test particles
   sim.add_solar_system_body(name=["Chiron", "Chariklo"])

At the default date (``"MBCL"``), the bodies in Swiftest's catalogue are added from states stored with it, with no
network access. Any other date, and any body outside the catalogue, is looked up in JPL Horizons, which needs
``pip install swiftest[horizons]``. Horizons supplies only the state: masses, radii, spins and gravity fields come from
the catalogue.

Satellite systems
-----------------

With ``include_moons=True`` (the default), an orbiting planet with a cataloged
satellite system uses the system barycenter and combined GM. For example,
``"Earth"`` in a Sun-centered simulation uses the Earth–Moon barycenter
(Horizons 3), and ``"Pluto"`` uses the Pluto system barycenter (Horizons 9).
Turn on ``rotation=True`` to apply the :ref:`averaged satellite torques
<averaged-satellite-torques>` where the catalog supports them.

.. code-block:: python

   sim = swiftest.Simulation(rotation=True)
   sim.add_solar_system_body(["Sun", "Earth", "Pluto"], include_moons=True)

Use ``include_moons=False`` to load the individual body's center, GM, and
physical figure. The option applies to the whole call. It also selects the
representation when you pass an explicit ``ephemeris_id`` for a cataloged
planet or its barycenter. For example, use ID 399 with ``include_moons=False``
to load Earth alone.

When adding a moon explicitly, load its primary with ``include_moons=False``
so that each body contributes its own mass.

.. code-block:: python

   sim = swiftest.Simulation()
   sim.add_solar_system_body(["Sun", "Earth", "Moon"], include_moons=False)

The body selected as central at initialization always uses its individual
state, GM, and figure. For example, Mars uses its body center when it is the
central body in a Mars–Phobos simulation. A small-body binary with only a
published system ephemeris and GM can be initialized as an orbiting system.
Body-center mode requires an individual ephemeris and GM.

The catalog includes the Sun, planets, selected satellites and small bodies. The available properties vary by body.
Use :func:`~swiftest.get_physical_properties` to inspect the physical body, its SI values, and its references offline.

.. code-block:: python

   earth = swiftest.get_physical_properties("Earth")
   print(earth.gm, earth.mean_radius, earth.gravity_radius)
   print(earth.sources["j2"]["citation"], earth.sources["j2"]["url"])

   earth_moon = swiftest.get_physical_properties(3)
   print(earth_moon.gm)

If the catalog has no GM, Swiftest warns and adds the body as a test particle. To use a published GM of your own,
set ``Gmass`` with :meth:`~swiftest.Simulation.modify_body` in simulation units. (Swiftest no longer reads physical
properties from the text of a Horizons response: that text is not standardized, and its parser was fragile.
``horizons_physical_fallback`` is retired and ignored.)

When available, Swiftest loads zonals into ``j2rp2`` and ``j4rp4``. Use ``gravity_model="shtools"`` to store
their equivalent spherical harmonics. The integrator applies the central body's field.

Values with units
=========================

Numbers given to Swiftest are in the simulation's units (by default solar masses, AU and years). You can instead give
any value an `astropy <https://docs.astropy.org/en/stable/units/>`__ unit, and Swiftest converts it to the
simulation's units. This works for parameters, for :meth:`~swiftest.Simulation.add_body` and for
:meth:`~swiftest.Simulation.modify_body`:

.. code-block:: python

   import astropy.units as u

   sim.set_parameter(tstop=1e4 * u.yr, dt=5 * u.day, mtiny=1 * u.Mearth)
   sim.add_body(name="Pebble", a=2.5 * u.au, inc=0.1 * u.rad, mass=1e18 * u.kg, radius=50 * u.km)

A value whose unit is the wrong kind, such as a radius in seconds, raises an error. Angles take any angular unit;
plain numbers are in degrees, as before.

The datasets Swiftest hands out (``sim.init_cond`` and ``sim.to_xarray()``) record their units: each
variable has a ``units`` attribute, and the dataset's attributes hold the unit system. To get a copy in other units,
use :meth:`ds.swiftest.to_units <swiftest.data.SwiftestDatasetAccessor.to_units>`. The dataset itself is not
changed:

.. code-block:: python

   ds_si = sim.init_cond.swiftest.to_units(MU="kg", DU="m", TU="s")

User-defined bodies
=========================

You can add a user-defined body with arbitrary initial conditions using :meth:`sim.add_body <swiftest.Simulation.add_body>`. This method contains a number of optional arguments, and different combinations of arguments can result in different kinds of bodies:

- ``name``: A unique, string name for the body. If you do not pass this, then the name will be set to ``"Body{id}"``.

Swiftest gives each body an integer id in the order bodies are added. The most massive body is the central body and
always has id 0. If you add a body more massive than the current central body, the new body takes id 0 and the old
central body takes the id the new one would have had (a central body named ``Body0`` is renamed to match).

- ``rh``, ``vh``: The position and velocity vectors of the body in Cartesian coordinates.

- ``a``, ``e``, ``inc``, ``capom``, ``omega``, ``capm``: The initial osculating orbital elements for the body.

We will randomize the initial conditions and therefore import the `numpy.random <https://numpy.org/doc/stable/reference/random/index.html#module-numpy.random>`__ module:

.. code-block:: python

   from numpy.random import default_rng

   rng = default_rng(seed=123)

Starting with **massive bodies:**

.. code-block:: python

   npl = 5  # number of massive bodies
   density_pl = 3000.0 / (sim.param["MU2KG"] / sim.param["DU2M"] ** 3)
   name_pl = ["SemiBody_01", "SemiBody_02", "SemiBody_03", "SemiBody_04", "SemiBody_05"]

   M_pl = np.array([6e20, 8e20, 1e21, 3e21, 5e21]) * sim.KG2MU  # mass in simulation units
   R_pl = np.full(npl, (3 * M_pl / (4 * np.pi * density_pl)) ** (1.0 / 3.0))  # radius
   Ip_pl = np.full((npl, 3), 0.4)  # moment of inertia
   rot_pl = np.zeros((npl, 3))  # initial rotation vector in degrees/TU
   mtiny = 1.1 * np.max(M_pl)  # threshold mass for semi-interacting bodies in SyMBA.

Depending on the simulation parameters, we can add bodies with Orbital Elements or Cartesian Coordinates.

Orbital Elements
-------------------

Initialize orbital elements and then add the bodies:

.. code-block:: python

   a_pl = rng.uniform(0.3, 1.5, npl)  # semi-major axis
   e_pl = rng.uniform(0.0, 0.2, npl)  # eccentricity
   inc_pl = rng.uniform(0.0, 10, npl)  # inclination (degrees)
   capom_pl = rng.uniform(0.0, 360.0, npl)  # longitude of the ascending node
   omega_pl = rng.uniform(0.0, 360.0, npl)  # argument of periapsis
   capm_pl = rng.uniform(0.0, 360.0, npl)  # mean anomaly

   sim.add_body(
       name=name_pl,
       a=a_pl,
       e=e_pl,
       inc=inc_pl,
       capom=capom_pl,
       omega=omega_pl,
       capm=capm_pl,
       mass=M_pl,
       radius=R_pl,
       Ip=Ip_pl,
       rot=rot_pl,
   )

Cartesian Coordinates
----------------------

The process is similar for adding bodies with Cartesian coordinates. Start by defining the position and velocity vectors:

.. code-block:: python

   # position vectors
   rh_pl = rng.uniform(-5, 5, (npl, 3))
   rh_pl_mag = np.linalg.norm(rh_pl, axis=1)  # magnitudes of the position vector

   # define the velocity magnitudes
   velocity_scale = rng.uniform(0.5, 1.5, npl)
   vh_pl_mag = velocity_scale * np.sqrt(sim.GU * M_pl / rh_pl_mag)

   # initialize the vectors using the position vectors
   vx = rh_pl.T[0] * vh_pl_mag / rh_pl_mag
   vy = rh_pl.T[1] * vh_pl_mag / rh_pl_mag
   vz = rh_pl.T[2] * vh_pl_mag / rh_pl_mag

   # rotate the velocity vectors to the XY plane for orbital motion
   vh_pl = np.array([vx, vy, vz]).T
   vh_pl = np.cross(vh_pl, np.array([0, 0, 1]))

   sim.add_body(name=name_pl, rh=rh_pl, vh=vh_pl, mass=M_pl, radius=R_pl, Ip=Ip_pl, rot=rot_pl)

The process is similar for **test particles**. They only need the orbital elements or the Cartesian coordinates.
Here is an example with orbital elements:

.. code-block:: python

   # Add 10 user-defined test particles.
   ntp = 10

   name_tp = [f"TestParticle_{i:02d}" for i in range(1, ntp + 1)]
   a_tp = rng.uniform(0.3, 1.5, ntp)
   e_tp = rng.uniform(0.0, 0.2, ntp)
   inc_tp = rng.uniform(0.0, 10, ntp)
   capom_tp = rng.uniform(0.0, 360.0, ntp)
   omega_tp = rng.uniform(0.0, 360.0, ntp)
   capm_tp = rng.uniform(0.0, 360.0, ntp)

   sim.add_body(
       name=name_tp,
       a=a_tp,
       e=e_tp,
       inc=inc_tp,
       capom=capom_tp,
       omega=omega_tp,
       capm=capm_tp,
   )

A test particle can also carry physical properties, for the non-gravitational forces that act on small bodies: give
it a ``radius`` and, with it, a ``density``, and the thermal properties (``albedo``, ``emissivity``, ``rot_k`` and
``gamma``) and spin (``rot``) as for a massive body. These never give it mass or gravity, and they do not change its
encounters, collisions or discards: a sized test particle follows the same orbit as a point until a force that uses
them acts on it. Once one test particle has a radius, the others are points with a radius of zero.

.. code-block:: python

   sim.add_body(name="Grain", a=1.2, e=0.05, radius=1e-12, density=1.7e6, albedo=0.1)

A test particle can also migrate: give it a migration timescale ``tau_a``, in time units, and it feels the drag
``-v / (2 tau_a)`` relative to the central body. Its semimajor axis then shrinks as ``exp(-t / tau_a)`` (or grows, for a
negative ``tau_a``). Averaged over an orbit, the drag leaves the eccentricity unchanged, and it lies in the orbit plane,
so it never tilts the orbit; a drifting orbit has a small osculating eccentricity of about ``1 / (n tau_a)`` from its
radial drift. Each test particle has its own timescale, so one run can follow a range of migration rates; a timescale
of zero (or none) leaves a particle alone. The symplectic integrators apply the drag exactly, for half a step at each
end of the step (see :doc:`radiation-forces`), and RMVS leaves it out of the inner substeps of a close encounter.

.. code-block:: python

   sim.add_body(name=["Slow", "Fast"], a=[2.2, 2.2], tau_a=[5e5, 5e4])

The random part of the test particles' orbits can also be damped, an approximation of the collisional damping of a
ring's random velocities. The test particles are binned into annuli of equal width by their distance from the central
body, and each annulus has a mean plane, normal to the summed angular momenta of its test particles, and a mean
eccentricity vector :math:`\mathbf{e}_m`. Each test particle feels the drags (after Papaloizou & Larwood 2000)

.. math::

   \mathbf{a} = -\frac{2 (v_r - v_f) \hat{\mathbf{r}}}{\tau_e}
                - \frac{2 (\mathbf{v} \cdot \hat{\mathbf{n}}) \hat{\mathbf{n}}}{\tau_i},

relative to the central body, where :math:`v_r = \mathbf{v} \cdot \hat{\mathbf{r}}` is its radial velocity,
:math:`\hat{\mathbf{n}}` the normal of its annulus's plane, and
:math:`v_f = (\mu / h) (\mathbf{e}_m \times \hat{\mathbf{r}}) \cdot \hat{\mathbf{h}}` the radial velocity it
would have at its position on an orbit of its angular momentum :math:`\mathbf{h}` with the mean eccentricity vector.
Over an orbit, the difference between its eccentricity vector and :math:`\mathbf{e}_m` shrinks as ``exp(-t / tau_e)``
and its inclination to the plane as ``exp(-t / tau_i)``. The means follow whatever orbit the particles share, so the
equator, the Laplace plane, or an eccentricity and a plane forced by a resonance are left alone, and a test particle
alone in its annulus is not damped at all. The means are updated every ``tp_damping_plane_steps`` steps (100 by
default) and after every output frame, so a run restarted from a frame continues as it would have; in a Coarray run
they cover the test particles of every image. Test particles outside the annuli are not damped, and RMVS leaves the
damping out of the inner substeps of a close encounter.

.. code-block:: python

   # Damp the random e and i (relative to the means of each of 20 annuli between 1.5 and 4 Mars radii) in 1000 years
   R_mars = 3.3895e6 / sim.param["DU2M"]
   sim.set_parameter(tp_damping_tau_e=1e3, tp_damping_tau_i=1e3, tp_damping_nbin=20,
                     tp_damping_rmin=1.5 * R_mars, tp_damping_rmax=4 * R_mars)


Customizing Simulation Parameters
==================================

Now that we have added the bodies, we can set the simulation parameters. ``tstop`` and ``dt`` need to be set before running the simulation.
This can be done in multiple ways:

- When creating the initial Swiftest simulation object:

.. code-block:: python

   sim = swiftest.Simulation(
       integrator="symba",
       tstart=0.0,
       tstop=1.0e3,
       dt=0.01,
       tstep_out=1.0,
       dump_cadence=0,
       compute_conservation_values=True,
       mtiny=mtiny,
   )

- Via :meth:`sim.set_parameter <swiftest.Simulation.set_parameter>`, setting one or multiple parameters at a time:

.. code-block:: python

   sim.set_parameter(
       tstart=0.0,
       tstop=1.0e3,
       dt=0.01,
       tstep_out=1.0,
       dump_cadence=0,
       compute_conservation_values=True,
       mtiny=mtiny,
   )
   sim.set_parameter(rmin=0.05)

The timestep should be less than or equal to 1/20 of the orbital period of the innermost body.

You can write the parameters to ``param.yaml`` by using :meth:`write_param <swiftest.Simulation.write_param>`,
and inspect current settings using :meth:`sim.get_parameter <swiftest.Simulation.get_parameter>`.

Running the Simulation
========================

Once everything is set up, run the simulation:

.. code-block:: python

   sim.run()

.. ipython:: python
   :okwarning:
   :suppress:

   import os
   import tempfile
   import matplotlib.pyplot as plt
   import numpy as np
   from numpy.random import default_rng
   import swiftest

   tmpdir = tempfile.TemporaryDirectory()
   os.environ["OMP_NUM_THREADS"] = "1"
   sim = swiftest.Simulation(simdir=tmpdir.name)
   sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
   sim.add_solar_system_body(name=["Ceres", "Vesta", "Pallas", "Hygiea"], id_type="smallbody")
   sim.add_solar_system_body(name=["Pluto", "Eris", "Haumea", "Quaoar"])
   sim.add_solar_system_body(name=["Chiron", "Chariklo"])

   rng = default_rng(seed=123)
   npl = 5
   density_pl = 3000.0 / (sim.param["MU2KG"] / sim.param["DU2M"] ** 3)
   name_pl = [f"SemiBody_{i:02d}" for i in range(1, npl + 1)]
   M_pl = np.array([6e20, 8e20, 1e21, 3e21, 5e21]) * sim.KG2MU
   R_pl = np.full(npl, (3 * M_pl / (4 * np.pi * density_pl)) ** (1.0 / 3.0))
   Ip_pl = np.full((npl, 3), 0.4)
   rot_pl = np.zeros((npl, 3))
   mtiny = 1.1 * np.max(M_pl)
   sim.add_body(name=name_pl, a=rng.uniform(0.3, 1.5, npl), e=rng.uniform(0.0, 0.2, npl), inc=rng.uniform(0.0, 10, npl), capom=rng.uniform(0.0, 360.0, npl), omega=rng.uniform(0.0, 360.0, npl), capm=rng.uniform(0.0, 360.0, npl), mass=M_pl, radius=R_pl, Ip=Ip_pl, rot=rot_pl)

   ntp = 10
   name_tp = [f"TestParticle_{i:02d}" for i in range(1, ntp + 1)]
   sim.add_body(name=name_tp, a=rng.uniform(0.3, 1.5, ntp), e=rng.uniform(0.0, 0.2, ntp), inc=rng.uniform(0.0, 10, ntp), capom=rng.uniform(0.0, 360.0, ntp), omega=rng.uniform(0.0, 360.0, ntp), capm=rng.uniform(0.0, 360.0, ntp))

   sim.set_parameter(tstart=0.0, tstop=1.0e3, dt=0.01, tstep_out=1.0, dump_cadence=0, compute_conservation_values=True, mtiny=mtiny, rmin=0.05)
   sim.run()

Once finished, access the Arrow IPC output via :attr:`~swiftest.Simulation.frames`, :attr:`~swiftest.Simulation.bodies`,
and :meth:`~swiftest.Simulation.trajectory` (see :doc:`arrow-data-model`):

.. ipython:: python
   :okwarning:

   len(sim.frames), len(sim.bodies)

For example, plot the eccentricity history of just the test particles:

.. ipython:: python
   :okwarning:

   fig, ax = plt.subplots(figsize=(8, 4))
   tp_names = sim.bodies[sim.bodies.particle_type == "Test Particle"].name.to_list()
   for name in tp_names:
       traj = sim.trajectory(name, compute_elements=True)
       ax.plot(traj.time, traj.e, label=name)
   ax.set_xlabel("Time (y)")
   ax.set_ylabel("Eccentricity")
   ax.legend(ncol=2, frameon=False, fontsize="small")
   @savefig detailed_simulation_e_vs_t_tp.png width=800px
   plt.tight_layout()

.. ipython:: python
   :okwarning:
   :suppress:

   plt.close(fig)
   tmpdir.cleanup()


Modifying and Removing Bodies
==============================

Modifying the properties of initial conditions bodies and removing them is easily done with :meth:`~swiftest.Simulation.modify_body` and :meth:`~swiftest.Simulation.remove_body`:

.. code-block:: python

   sim.modify_body(name="TestParticle_01", a=1.0, e=0.1, inc=0.0, capom=0.0, omega=0.0, capm=0.0)

Removing bodies is also straightforward:

.. code-block:: python

   sim.remove_body(name="TestParticle_02")

You can also alter the central body. For instance, if you wanted to use a set of coefficients from the `SHTOOLS library <https://shtools.github.io/SHTOOLS/>`__, you could do the following:

.. code-block:: python

   import swiftest
   import pyshtools as pysh

   sim = swiftest.Simulation()
   c_lm = pysh.datasets.Mars.GMM3(lmax=6).coeffs
   sim.add_solar_system_body(["Mars", "Phobos", "Deimos"])
   sim.modify_body(name="Mars", c_lm=c_lm)

.. toctree::
   :maxdepth: 2
   :hidden:
