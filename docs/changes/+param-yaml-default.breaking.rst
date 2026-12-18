A new simulation's parameter file is ``param.yaml``, not ``param.in``. ``Simulation()`` without ``param_file`` still finds
the ``param.in`` of an existing run when there is no ``param.yaml`` beside it. Reading or writing a classic Swiftest
``param.in`` emits a ``FutureWarning``: it works for two more releases, and ``swiftest-migrate --param`` converts it. Converting a Swift or Swifter run
(``Simulation.from_legacy``, ``convert``) writes ``param.yaml``, while ``save(codename="Swifter")`` still writes
``param.in``.
