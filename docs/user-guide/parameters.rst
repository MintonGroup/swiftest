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

.. include:: ../_generated/parameters.rst
