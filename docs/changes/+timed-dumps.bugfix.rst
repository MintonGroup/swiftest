Writing the output frames to file no longer changes the run. IAS15 used to start afresh, and a nested external perturber
simulation used to take an extra frame of its state, only when the frames were written, so their results depended on
``dump_cadence``. Both now happen at every output frame, so the files are the same, bit for bit, whatever
``dump_cadence`` is, and a run restarts exactly from any frame. A test checks this for every integrator.
