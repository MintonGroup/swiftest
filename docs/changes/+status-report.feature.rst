The run's status report is easier to read and to follow. Each count is named (``pl: 4001, plm: 1, tp: 0``), and an
add-on can add its own (Ringmoons adds ``seeds``) through the new ``body_counts`` hook. With the ``classic`` style each
frame is a labelled block on the terminal, with the change of each count since the frame before; the other styles write
``swiftest.log`` as a table, one row per frame. The energy, angular momentum and mass errors, the wall time per step,
the time elapsed and an estimate of the time left are part of the same report, and the progress bar shows the time left.
An external perturber simulation writes the same table to its own log, reporting with the main simulation's frames but
never more often than it steps, and with the ``classic`` style each of its reports is shown on the terminal indented
under the main block of its frame.
