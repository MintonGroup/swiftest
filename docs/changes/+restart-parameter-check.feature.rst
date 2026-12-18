A restart warns when it runs with other parameters than the run segment it continues, naming each one that changed
(``GR: T -> F``); the times, input source, output cadence and run state are left out. :meth:`Simulation.run` raises
the solver's warnings, from its output and from ``swiftest.log``, again as :class:`swiftest.SolverWarning`, so quiet and
progress-bar runs no longer hide them.
