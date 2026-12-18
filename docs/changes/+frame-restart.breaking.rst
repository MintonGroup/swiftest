The solver no longer writes ``param.restart.in`` or the ``param.<step>.in`` snapshot at every dump. A run restarts
from its output: ``RESTART`` in the run's own parameter file continues from the last frame, or from the frame at
``TSTART`` when that is later than ``T0``, reading from ``BIN_OUT``. What a restart needs beyond the bodies' state
(``FIRSTKICK``, ``FIRSTENERGY`` and the random number generator's state) is kept per frame in
``data.swiftest/run_state.arrows``. ``param.restart.in`` and ``param.<step>.in`` files left by older runs are still
read during the deprecation window of ``param.in``.
