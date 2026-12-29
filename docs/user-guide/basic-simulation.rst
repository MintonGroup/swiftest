#################
Basic simulation
#################

.. rubric:: by David A. Minton

Here we will walk you through the basic features of Swiftest and using them in Python.

Start by importing Swiftest:

.. code-block:: python

    import swiftest


Initial Simulation Setup
===========================

Create a Swiftest :class:`~swiftest.Simulation` object.
Outputs are stored in the ``./simdata`` directory by default:

.. code-block:: python

    sim = swiftest.Simulation()

Now that we have a simulation object set up (with default parameters), we can add bodies to the simulation.
The biggest body in the simulation is taken as the central body.

Solar System Bodies
=========================

We can add solar system bodies to the simulation using the :meth:`~swiftest.Simulation.add_solar_system_body`
method. This method uses JPL Horizons to extract the parameters:

.. code-block:: python

    # Add the modern planets and the Sun using the JPL Horizons Database.
    sim.add_solar_system_body(
        ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
    )

At the default date the states come from Swiftest's own catalogue, without a network connection. Give ``date`` for
another epoch: a date (``"2025-01-01"``, at 00:00 TDB, as Horizons takes it), a date and time in TDB
(``"2025-01-01T06:30"``), or an astropy ``Time`` in any time scale, such as ``Time("2025-01-01", scale="utc")``.

Horizons serves the current JPL Development Ephemeris. To set a simulation up from another ephemeris, as when
reproducing a published calculation, read the states from SPICE kernels instead (``pip install swiftest[spice]``).
A kernel is a local file, a URL, or the bare name of one of NAIF's `generic kernels
<https://naif.jpl.nasa.gov/pub/naif/generic_kernels/>`__, which is downloaded once and cached. With ``body_frame``,
a body's attitude and instantaneous spin come from a SPICE frame fixed to it:

.. code-block:: python

    from astropy.time import Time

    sim.add_solar_system_body(
        ["Earth", "Moon"],
        date=Time("2025-01-01", scale="utc"),
        include_moons=False,
        source="spice",
        kernels=["de421.bsp", "moon_pa_de421_1900-2050.bpc", "moon_080317.tf"],
        body_frame={"Moon": "MOON_PA"},
    )


Running the Simulation
========================

Before we run the simulation, we need to set some parameters to control the total length and step size of an integration. Swiftest
sets a Simulation object up with a set of default parameters, including a default unit system of AU, y, and solar masses. However,
you are required to set the ``tstop`` and ``dt`` parameters before running the simulation. These control the total time of the
simulation and the time step size, respectively.

.. note::
    The symplectic integrators used in Swiftest are not adaptive, so the time step size is fixed throughout the simulation.
    Typically you want to choose a step size that is no more than 1/20th of the shortest orbital period in the system. So for the
    solar system, a step size of 0.01 y is a good choice in order to accurately model Mercury's orbit.

Another important consideration is the number of steps you wish to save and how often the output is saved to file (the output
cadence). By default, Swiftest will save every output step to disk. However, Swiftest is designed to simulate systems for long
periods of time, so it is often not practical to save every single time step to disk. There are three ways to control how many
steps are saved to file: ``tstep_out``, ``istep_out``, and ``nstep_out``.

- ``istep_out``: This is the integer number of time steps between output saves to file, which can be used to control the output
  cadence. For example, if you set ``istep_out=1000``, then the simulation will save the system every 1000 time steps. This is
  useful if you want to save the system every N time steps, regardless of the time interval between steps.

- ``tstep_out``: This is the approximate time interval between output steps. This is the most intuitive way to control the output
  cadence. It is the time interval between each output step in the simulation. For example, if you set ``tstep_out=1e3``, then the
  simulation will save the system every 1000 y. Internally, Swiftest uses the integer value ``istep_out`` to control the output
  cadence, which is computed as::

    istep_out = floor(tstep_out/dt)

  Only one of either ``tstep_out`` or ``istep_out`` should be set.

- ``nstep_out``: The total number of times that outputs are written to file. Passing this allows for a geometric progression of
  output steps, given by the following formula::

        TSTART, f**0 * TSTEP_OUT, f**1 * TSTEP_OUT, f**2 * TSTEP_OUT, ..., f**(nstep_out-1) * TSTEP_OUT

  where ``f`` is a factor that can stretch (or shrink) the time between outputs. Setting::

        nstep_out = int((tstart - tstop) / (tstep_out))

  is equivalent to the standard linear output (i.e. ``f==1``) and is the same as not passing anything for this argument.

Simulation data is stored as a normalized Apache Arrow IPC dataset directory (``data.swiftest/`` by default), which streams
active-body records contiguously and supports zero-copy memory-mapped reads in Python. Swiftest keeps the output frames in
memory as it takes them and writes them to disk from time to time. By default it chooses when: it writes the frames it holds
once ``dump_interval`` seconds of wall time (60 by default) have passed since the last write, or sooner if they grow large. A
run whose frames are cheap writes them in batches, which keeps the disk from slowing it down, and one whose frames take longer
than that writes each as it is taken, so the files are never far behind the run and can be read while it goes on.

To look at a run that is still going, read its output as usual, for example with
``swiftest.Simulation(simdir=..., read_data=True)``. It gives the frames written so far. If the read catches a write in
progress, the frames that are not yet complete on disk are left out, with a warning, and the next read picks them up.

The ``dump_cadence`` parameter sets it instead: ``dump_cadence=1`` writes each frame as it is taken, ``dump_cadence=n`` keeps
``n`` frames in memory and then writes them together, and ``dump_cadence=0`` keeps all of them in memory until the end of the
run. Writing only at the end is the fastest for short runs, but uses the most memory, and nothing is on disk if the run is
stopped before it ends.

.. note::
  When the frames are written does not change them: the files a run writes are the same, bit for bit, whichever is chosen. The
  frames themselves are set by ``tstep_out`` (or ``istep_out``) and ``nstep_out``. The steps between output frames are not
  saved to disk, and cannot be recovered after the simulation has finished.

We can set these simulation parameters using the :func:`set_parameter <swiftest.Simulation.set_parameter>` method.
Here we run a simulation for 10,000 y with a step size of 0.01 y, saving outputs every 100 y and buffering in memory until the
end with ``dump_cadence=0``:

.. code-block:: python

    sim.set_parameter(tstop=1.0e4, tstep_out=100.0, dt=0.01, dump_cadence=0)

Once everything is set up, call the :func:`run <swiftest.Simulation.run>` method to integrate the system forward in time:

.. code-block:: python

    sim.run()

Swiftest is relatively flexible with arguments. You can pass the parameters when initializing the simulation object, or later when running.
So the following are all equivalent:

.. code-block:: python

    sim = swiftest.Simulation(tstop=1.0e4, tstep_out=100.0, dt=0.01, dump_cadence=0)
    sim.add_solar_system_body(
        ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
    )
    sim.run()

    sim = swiftest.Simulation()
    sim.add_solar_system_body(
        ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
    )
    sim.set_parameter(tstop=1.0e4, tstep_out=100.0, dt=0.01, dump_cadence=0)
    sim.run()

    sim = swiftest.Simulation()
    sim.add_solar_system_body(
        ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
    )
    sim.run(tstop=1.0e4, tstep_out=100.0, dt=0.01, dump_cadence=0)

.. note::
    Swiftest uses OpenMP parallelization to help speed up the integration, however the parallelization is most effective when there
    are large numbers of bodies in the simulation. For small numbers of bodies, the overhead of parallelization can actually slow
    the simulation down. Swiftest therefore decides separately for every parallel loop how many threads to use: at the start of a
    run it measures how long a team of threads takes to start and finish on your machine, and a loop only runs in parallel, on as
    many threads as pay for themselves, when it has enough work. The ``OMP_NUM_THREADS`` environment variable sets the most
    threads any loop may use. For example, to allow up to 4 threads, set the environment variable in a Unix-like shell::

        export OMP_NUM_THREADS=4

    Setting ``SWIFTEST_OMP_DEBUG=1`` writes a summary of the parallel loops and the threads they used to ``swiftest.log``.

.. note::
    A WHM, RMVS, Helio or SyMBA run of up to 16 massive bodies, such as the Sun and the planets, takes many steps at a
    time between output frames on a small-system fast path, which gives the results of the normal path to roundoff in
    about half the time. It takes test particles along, unless the run also has tides or external perturbers. SyMBA
    leaves each step with a close encounter (between planets, or of a test particle with a planet) to the normal path,
    and RMVS each step in which a test particle comes near a planet. It covers GR, the central body's J2 and J4, the spin precession of oblate bodies,
    tides, and external perturbers. Runs with other forces (radiation, Yarkovsky, YORP, extra forces or spherical
    harmonics) take the normal path. ``swiftest.log`` reports how many steps the fast path took, and setting ``SWIFTEST_FAST_PATH=0``
    turns it off.

Initial Conditions, Saving, and Continuing a Run
================================================

The bodies that a run starts from are the simulation's initial conditions, :attr:`~swiftest.Simulation.init_cond`, an
xarray dataset. :meth:`~swiftest.Simulation.add_body`, :meth:`~swiftest.Simulation.add_solar_system_body`,
:meth:`~swiftest.Simulation.modify_body` and :meth:`~swiftest.Simulation.remove_body` edit it in memory. Nothing is
written to the simulation directory until :meth:`~swiftest.Simulation.save` is called, or
:meth:`~swiftest.Simulation.run`, which saves first. Call ``sim.save()`` to write the input files for the
:doc:`standalone executable <standalone-executable>`.

A run does not change the initial conditions, so running again repeats the run. To continue from where a run stopped,
or from any other output frame, make that frame the initial conditions and set a later ``tstop``:

.. code-block:: python

    sim.init_cond_from_frame(-1)  # the last frame; tstart becomes its time
    sim.run(tstop=2.0e4)

The next run replaces the output of the previous one, so copy the simulation directory first if you need to keep it.

Running Backward in Time
------------------------

A negative ``dt`` with a ``tstop`` before ``tstart`` integrates backward in time. The WHM, HELIO and TU4 integrators
can do this, because their steps are symmetric in time, for runs with conservative forces only: a backward run stops with
an error if it has tides, radiation forces, the Yarkovsky effect, YORP, or test particle migration or damping, and the
other integrators, which handle collisions and close encounters, cannot run backward. ``tstep_out`` can be given with
either sign. The frames are written in the order of the run, so their times decrease, and a backward run can be
restarted like any other. To turn around at its earliest frame and run forward again:

.. code-block:: python

    sim.run(tstop=-1.0e4, dt=-0.01, tstep_out=100.0)
    sim.init_cond_from_frame(-1)  # the earliest frame, at t = -1e4
    sim.run(tstop=1.0e4, dt=0.01)

Analyzing Simulation Output
=============================

Once a simulation has been run, its output data is stored in the ``./simdata/data.swiftest/`` Arrow IPC dataset directory.
Swiftest exposes zero-copy views directly on the ``Simulation`` object—:attr:`~swiftest.Simulation.frames` (an
`Awkward Array <https://awkward-array.org/>`__ with 3D `Vector <https://vector.readthedocs.io/>`__ kinematics and lazy
``.xv2el()`` orbital-element conversion) and :attr:`~swiftest.Simulation.bodies` (a `PyArrow Table <https://arrow.apache.org/docs/python/>`__
of body metadata)—as well as :meth:`~swiftest.Simulation.trajectory` for single-body time series and
:meth:`~swiftest.Simulation.to_xarray` when you want a dense Xarray view. See :doc:`arrow-data-model` for a full tour.

.. ipython:: python
    :okwarning:
    :suppress:

    import os
    import tempfile
    import matplotlib.pyplot as plt
    import swiftest

    tmpdir = tempfile.TemporaryDirectory()
    os.environ["OMP_NUM_THREADS"] = "1"
    sim = swiftest.Simulation(simdir=tmpdir.name)
    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
    sim.run(tstop=1.0e4, tstep_out=100.0, dt=0.01, dump_cadence=0)

Here is what the body catalog (``sim.bodies``) looks like after running the simulation above:

.. ipython:: python
    :okwarning:

    sim.bodies[["id", "name", "particle_type", "status"]].to_list()

And here is a simple plot of the semimajor axis vs. time history of all planets computed directly via :meth:`~swiftest.Simulation.trajectory`:

.. ipython:: python
    :okwarning:

    fig, ax = plt.subplots(figsize=(8, 4))
    for name in sim.bodies.name.to_list():
        if name == "Sun":
            continue
        traj = sim.trajectory(name, compute_elements=True)
        ax.plot(traj.time, traj.a, label=name)
    ax.set_xlabel("Time (y)")
    ax.set_ylabel("Semimajor Axis (AU)")
    ax.legend(ncol=2, frameon=False)
    @savefig basic_simulation_a_vs_t_plot.png width=800px
    plt.tight_layout()

:meth:`~swiftest.Simulation.body` looks up one body's record in ``sim.bodies`` by name or id:

.. ipython:: python
    :okwarning:

    sim.body("Mars")

``swiftest.visualize`` draws common plots of a run: the paths of bodies (:func:`~swiftest.visualize.orbits`), the
conservation errors (:func:`~swiftest.visualize.conservation`), the bodies' orbital elements
(:func:`~swiftest.visualize.element_scatter`), a collision (:func:`~swiftest.visualize.collision_movie`) and a
Ringmoons ring (:func:`~swiftest.visualize.ring`, :func:`~swiftest.visualize.ring_animation`). Each draws into the
Matplotlib ``ax`` it is given, or a new figure, and returns the Axes (or the Animation), to be adjusted further:

.. ipython:: python
    :okwarning:

    ax = swiftest.visualize.orbits(sim, ["Jupiter", "Saturn", "Uranus", "Neptune"])
    @savefig basic_simulation_orbits_plot.png width=500px
    ax.set_title("The giant planets")

:func:`~swiftest.visualize.view3d` opens an interactive 3D view of any run, with PyVista. Bodies are drawn to scale, with
their shape models or ellipsoids in the attitudes the run recorded, and otherwise as spheres that turn with their spin.
Drag to turn the view, step through time with ``n`` and ``b``, and go to the first collision with ``c``:

.. code-block:: python

    # Two bodies and their fragments, or a binary, about their centre of mass
    swiftest.visualize.view3d(sim).show()

    # Planets on their orbits, enlarged
    swiftest.visualize.view3d(sim, center="Sun", scale=1000, tracks=True, velocities=False).show()

    # A movie, without a window (needs imageio)
    swiftest.visualize.view3d(sim, times=200, off_screen=True).movie("run.gif")

.. ipython:: python
    :okwarning:
    :suppress:

    plt.close("all")
    tmpdir.cleanup()
