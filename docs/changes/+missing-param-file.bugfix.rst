The solver stops with an error when it cannot open or read its parameter file. Before, it printed
``Error reading param file`` and went on with the default parameters, running no steps. The wheel benchmark in CI
passed the old ``param.in`` name, so it had been timing these empty runs; it now runs ``param.yaml``.
