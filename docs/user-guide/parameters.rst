.. _parameter-reference:

###################
Parameter Reference
###################

Every run parameter, as the parameter file names it (the key) and as :class:`~swiftest.Simulation` and
:meth:`~swiftest.Simulation.set_parameter` take it (the argument). The default is the value a new simulation starts
with, and the units are those of the simulation's unit system. This page is generated from the parameter schema,
``swiftest/parameters.yaml``, the one table that the Python frontend and the Fortran reader share.

Keys without an argument are set by Swiftest itself while it sets up a run (the input file names of ASCII initial
conditions, the external perturber simulation and the ring), or written back by the solver as it runs.

The parameter file
==================

The parameter file of a simulation is ``param.yaml``, written in YAML. The solver reads it when the file's name ends in
``.yaml`` or ``.yml``, and otherwise reads the classic form of earlier versions, ``param.in``, of one ``KEY value`` line
per parameter, which is deprecated and will be removed two releases from now. The keys are those of the tables below,
in lower case, grouped in the sections of the tables:

.. code-block:: yaml

   # Swiftest parameters (schema 1)
   time:
     tstop: 1000.0
     dt: 0.01
     istep_out: 100
   physics:
     gr: true
     rotation: false
   checks: {chk_rmin: 0.005, chk_qmin_range: [0.005, 1000.0]}
   random:
     seed: [1, 2, 3]

To convert an existing ``param.in``, run ``swiftest-migrate --param path/to/simdir`` (or name the file), which writes
``param.yaml`` beside it and keeps the original; ``--to-classic`` converts back. Give ``param_file="param.yaml"`` to :class:`~swiftest.Simulation` to have it write and read this form;
:func:`swiftest.io.write_yaml_param` and :func:`swiftest.io.read_yaml_param` convert a parameter dictionary on their own.

The solver reads the part of YAML that is enough for a parameter file: ``key: value`` pairs, either at the top level or in
a section one level deep, written as an indented block or as a flow mapping on one line; plain or quoted scalars;
flow sequences on one line (``[1, 2, 3]``); ``true`` and ``false``; and ``#`` comments. Indent with spaces, not tabs.
Anchors, tags, block sequences, multi-line values and multiple documents are refused, with an error that names the line.
An unknown key in one of the sections below is an error. Any other section belongs to an integrator extension, whose
keys are passed on to it as they are in ``param.in``.

.. include:: ../_generated/parameters.rst
