###############################
Using the standalone executable
###############################

.. rubric:: by David A. Minton

For many users, it may be desirable to separate the generation of initial conditions from the actual simulation. In such cases,
users may find it useful to use the standalone executable that is built with Swiftest. The standalone executable is a command-line
tool that can be used to run simulations from a set of initial conditions and a configuration file. The configuration file is a
simple text file that contains the parameters for the simulation, such as the total time of the simulation, the time step size, and
the output cadence. By default this file is called ``param.yaml`` (see :ref:`parameter-reference`). Running the executable is similar to using the older
`Swift <https://www.boulder.swri.edu/~hal/swift.html>`_ and `Swifter <https://www.boulder.swri.edu/swifter/>`_ packages.


Select an integrator in YAML
============================

A new Swiftest YAML file records the integrator in the ``algorithms`` section. From the simulation directory run
``swiftest param.yaml`` or ``swiftest param.yaml quiet``. The executable reads the selections itself. Supplying a name
first, as in ``swiftest whm param.yaml``, overrides the saved integrator. Supply a name for older files that omit it.
A TU composition is valid only with the TU integrator.

The three T+U compositions
--------------------------

For a smooth system without a natural central hierarchy, try the fixed-step T+U family. Each drift moves all bodies
along straight lines. Each kick updates their velocities from the mutual forces. Choose a step small enough to resolve
the shortest dynamical timescale, even when it occurs only briefly at periapsis.

.. code-block:: python

   import swiftest

   sim = swiftest.Simulation(
       integrator="tu", composition="PEFRL", general_relativity=False,
       close_encounter_check=False, rotation=False,
   )
   # Add bodies and set the integration times before calling sim.save().

The corresponding entries in ``param.yaml`` are shown below. Edit the existing sections of a complete input file.

.. code-block:: yaml

   algorithms:
     integrator: TU
     composition: PEFRL
   physics:
     gr: false
     rotation: false
   checks:
     chk_close: false

Use ``sim.set_parameter(composition="CHIN4")`` to change the method and ``sim.composition`` to inspect it.
Python and the standalone driver accept either case. Python retains ``tu4`` as the internal integrator name.
The composition is also recorded in the log and the Arrow dataset metadata.

* ``FOREST_RUTH`` is the default, including for older ``tu4`` runs. It retains the original three kicks, including
  a negative middle kick, and the existing force options.
* ``PEFRL`` uses the four kicks of
  `Omelyan, Mryglod & Folk (2002) <https://doi.org/10.1016/S0010-4655(02)00451-4>`_.
  Its optimized coefficients include backward stages.
* ``CHIN4`` uses the forward fourth-order 4A scheme. The middle of its three kicks includes the directional
  derivative of the Newtonian acceleration along the acceleration vector, including the central body's recoil.
  See `Chin & Kidwell (2000) <https://doi.org/10.1103/PhysRevE.62.8746>`_ and
  `Rantala et al. (2021) <https://doi.org/10.1093/mnras/stab057>`_.
  This CPU implementation uses one global step. The hierarchical scheduling and GPU implementation in FROST
  are outside its scope.

PEFRL and CHIN4 currently accept Newtonian point-mass gravity with massive bodies and passive test particles.
Turn off general relativity explicitly. The driver rejects gravity harmonics, tides, external perturbers, custom
forces, radiation, thermal recoil, YORP, migration and swarm damping. The existing TU collision limits apply.
Fourth-order convergence assumes smooth motion without impacts or discards.

Run ``examples/01-basic_simulations/1.5-figure_eight.py`` to compare the methods on three equal masses. It
compares position errors at equal step size. Timing at matched error is a separate experiment.


Create a basic solar system simulation
=======================================

First we will create a basic solar system simulation:

.. code-block:: python

   import swiftest

   sim = swiftest.Simulation(tstop=1.0, dt=0.01, tstep_out=0.1)
   sim.add_solar_system_body(
       ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
   )

Instead of running it from Python, we will simply save the initial conditions and parameter file to disk:

.. code-block:: python

   sim.save()

Outputs are stored in the ``./simdata`` directory by default. There should be a parameter file ``param.yaml`` and an Arrow IPC
initial-conditions dataset directory ``init_cond.swiftest/``.
These contain the parameters and initial conditions of the simulation. To run the simulation
from the terminal, navigate to the ``simdata`` directory and run the executable:

.. code-block:: bash

   cd simdata
   swiftest whm param.yaml classic

This will execute the simulation using the basic Wisdom-Holman symplectic map integrator and report its progress to the
terminal, frame by frame. Whatever the style, the run also writes its log, with the parameters it read and a table of
its progress, to a file called ``swiftest.log``. For a more streamlined terminal that shows only a progress bar you can
instead run:

.. code-block:: bash

   cd simdata
   swiftest whm param.yaml progress

The default output style is ``progress``, so this is identical:

.. code-block:: bash

   swiftest whm param.yaml

If you prefer no output be printed on the terminal at all, you can use the ``quiet`` style:

.. code-block:: bash

   swiftest whm param.yaml quiet

The run reports its state at the start, at every output frame and at the end: the time, the number of each kind of
body, the energy, angular momentum and mass changes when ``compute_conservation_values`` is on, the wall time per step,
the time elapsed, and an estimate of the time left (also shown next to the progress bar). The ``classic`` style shows
one labelled block per frame on the terminal, each count followed by its change since the frame before:

.. code-block:: text

   --- step 12500000 of 100000000 | t = 1.25000E+05 y of 1.00000E+06 y (12.5%) ---
      bodies     pl: 4001 (-3)   plm: 1   tp: 0
      energy     numerical dE/|E0|: +4.87E-09   modeled dE/|E0|: -2.13E-05
      conserved  dL/L0: -3.21E-12   dM/M0: -1.10E-16
      wall       interval: 2m00s (12.0ms/step)   elapsed: 1d00h   ETA: 6d01h

``swiftest.log`` holds the same report, whatever the style, as a table with one row per frame and the header repeated
every 40 rows, so that a column can be read down to follow a quantity through the run (and the file read with
``pandas.read_fwf``):

.. code-block:: text

       time (y)    done       pl      plm       tp  dE_num/|E0|  dE_mod/|E0|      dL/L0      dM/M0  wall/step    elapsed        ETA
     1.2500E+05   12.5%     4001        1        0    +4.87E-09    -2.13E-05  -3.21E-12  -1.10E-16     12.0ms      1d00h      6d01h
     1.3000E+05   13.0%     3998        1        0    +4.91E-09    -2.14E-05  -3.19E-12  -1.10E-16     11.9ms      1d00h      6d01h

The energy change is shown in two parts, both relative to the energy at the start (without the central body's spin
energy, which would hide the rest). ``dE_num`` is the numerical error: the change of the total energy that no modeled
process accounts for. ``dE_mod`` is the change made by the modeled sources and sinks of energy: collisions, losses the
run does not track, the energy ledger's processes (tides, radiation, Yarkovsky, YORP, spin precession, discards, external
perturbers and a user force), and the change of the central body's binding energy. Together they are the change of the
total energy.

An add-on adds columns for the bodies it keeps track of, such as ``seeds`` for Ringmoons. The time unit is named when it
is a year, day, hour or second, and is ``TU`` otherwise.

Once the simulation is done, the Arrow IPC results in ``simdata/data.swiftest/`` can be opened from Python:

.. code-block:: python

   import swiftest

   sim = swiftest.Simulation(read_data=True)
   frames = sim.frames
   bodies = sim.bodies

Passing the argument ``read_data=True`` informs the ``Simulation`` class to open an existing dataset rather than starting a new simulation.
