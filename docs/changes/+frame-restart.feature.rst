:meth:`Simulation.run` takes ``restart_from``, the index of the output frame to restart from (``-1`` for the last).
A restart from an earlier frame drops the output after it and writes it again, bit-for-bit as the uninterrupted run
did, Fraggle's random draws included. The solver also records the parameters each run segment was made with, every
default filled in, in ``data.swiftest/param.resolved.in``.
