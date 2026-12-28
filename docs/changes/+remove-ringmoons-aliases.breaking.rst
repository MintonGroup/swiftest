The solver no longer accepts the integrator names ``ringmoons`` and ``ringmoons-symba``, which the Python API already
refused: it stops with a message saying to use ``symba`` with ``RINGMOONS = T`` (and ``RINGMOONS_CONVERSIONS = T`` for
``ringmoons-symba``). Old parameter files still open: :class:`swiftest.Simulation` reads either name as ``symba`` with
the Ringmoons extension, with a ``DeprecationWarning``, and saving the simulation writes the new form; ``swiftest
migrate`` rewrites a legacy parameter file the same way. This finishes the plumbing of :issue:`216`.
