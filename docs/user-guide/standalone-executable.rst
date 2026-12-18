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

This will execute the simulation using the basic Wisdom-Holman symplectic map integrator and report the progress to the terminal.
For a more streamlined output that shows a progress bar and saves the terminal output to a file called ``swiftest.log`` you can instead run:

.. code-block:: bash

   cd simdata
   swiftest whm param.yaml progress

The default output style is ``progress``, so this is identical:

.. code-block:: bash

   swiftest whm param.yaml

If you prefer no output be printed on the terminal at all, you can use the ``quiet`` style:

.. code-block:: bash

   swiftest whm param.yaml quiet

Once the simulation is done, the Arrow IPC results in ``simdata/data.swiftest/`` can be opened from Python:

.. code-block:: python

   import swiftest

   sim = swiftest.Simulation(read_data=True)
   frames = sim.frames
   bodies = sim.bodies

Passing the argument ``read_data=True`` informs the ``Simulation`` class to open an existing dataset rather than starting a new simulation.
