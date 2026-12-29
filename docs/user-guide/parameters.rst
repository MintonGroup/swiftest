.. _parameter-reference:

###################
Parameter Reference
###################

Every run parameter, by its place in the parameter file (the setting) and as :class:`~swiftest.Simulation` and
:meth:`~swiftest.Simulation.set_parameter` take it (the argument). The classic key is its name in the deprecated ``param.in``,
in ``sim.param`` and in the solver's messages. The default is the value a new simulation starts
with, and the units are those of the simulation's unit system. This page is generated from the parameter schema,
``swiftest/parameters.yaml``, the one table that the Python frontend and the Fortran reader share.

Settings without an argument are set by Swiftest itself while it sets up a run (the input file names of ASCII initial
conditions, the external perturber simulation and the ring), or written back by the solver as it runs.

The parameter file
==================

The parameter file of a simulation is ``param.yaml``, written in YAML. The solver reads it when the file's name ends in
``.yaml`` or ``.yml``, and otherwise reads the classic form of earlier versions, ``param.in``, of one ``KEY value`` line
per parameter, which is deprecated and will be removed two releases from now. The settings are grouped in the sections of
the tables below, and a section may hold groups of its own. The tables write the groups of a setting before its name, with
dots: ``tides.model`` of the section ``physics`` is

.. code-block:: yaml

   physics:
     tides:
       model: CONSTANT_TIME_LAG

A feature with settings of its own is switched on by the ``enabled`` of its group:

.. code-block:: yaml

   # Swiftest parameters (schema 1)
   track_energy_and_momentum: true
   time:
     tstop: 1000.0
     dt: 0.01
     istep_out: 100
   physics:
     gr: true
     rotation:
       enabled: true
       rigid: false
     collisions:
       model: FRAGGLE
       fragments: {min_gmass: 1.0e-12, max: 100}
     tides:
       enabled: true
       model: CONSTANT_TIME_LAG
     radiation:
       enabled: true
       sphere_bodies:
         poynting-robertson:
           enabled: true
         yarkovsky:
           enabled: true
           model: VOKROUHLICKY
   checks: {rmin: 0.005, qmin_range: [0.005, 1000.0]}
   random:
     seed: [1, 2, 3]

``track_energy_and_momentum`` is not in a section: it makes the run compute and report how well energy, angular momentum
and mass are conserved, and does not change the motion.

``physics.radiation.enabled`` (``radiation`` in Python) is the master switch of radiation: ``false`` turns every effect
off, whatever the switches under it say (see :ref:`radiation-switches`). ``sphere_bodies`` holds the effects computed for a body as a sphere, each with a switch: radiation pressure with
Poynting-Robertson drag, the Yarkovsky effect, and the YORP and BYORP effects from tables of coefficients.
``mesh_bodies`` holds the settings of the bodies with a triangle mesh, whose facets feel the light directly. They do so
whenever radiation is on, unless ``mesh_bodies`` has ``enabled: false`` or YORP or BYORP is on.

``physics.tides.pairs_file`` is there only after :meth:`~swiftest.Simulation.set_tidal_pairs`, which writes that file: the
time lag or quality factor of each selected pair of a responding body and a tide raiser, in place of one value per body.

The solver records the parameter file at the top of ``swiftest.log`` in the same layout. A switch that is off is recorded as
``false``, without the settings that go with it, and the settings that the integrator does not use are left out.
``param.resolved.in`` in ``data.swiftest`` holds the value of every parameter, by its classic key.

To convert an existing ``param.in``, run ``swiftest-migrate --param path/to/simdir`` (or name the file), which writes
``param.yaml`` beside it and keeps the original; ``--to-classic`` converts back. The same command rewrites a
``param.yaml`` of a development version from before the sections had groups, keeping the old file as ``param.flat.yaml``.
Give ``param_file="param.yaml"`` to :class:`~swiftest.Simulation` to have it write and read this form;
:func:`swiftest.io.write_yaml_param` and :func:`swiftest.io.read_yaml_param` convert a parameter dictionary on their own.

The solver reads the part of YAML that is enough for a parameter file: ``key: value`` pairs in the
sections and their groups, each written as an indented block or as a flow mapping on one line; plain or quoted scalars;
flow sequences on one line (``[1, 2, 3]``); ``true`` and ``false``; and ``#`` comments. Indent with spaces, not tabs.
Anchors, tags, block sequences, multi-line values and multiple documents are refused, with an error that names the line.
An unknown setting, or one that is not in its place, is an error. Any other section belongs to an integrator extension,
whose keys are passed on to it as they are in ``param.in``.

.. include:: ../_generated/parameters.rst
