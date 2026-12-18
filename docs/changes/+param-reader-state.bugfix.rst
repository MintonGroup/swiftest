The parameter reader no longer keeps its "time step set", "stop time set" and "seed set" flags from one call to the next,
which let the parameter file of a nested external perturber simulation skip those checks. TSTART may be left out of a
parameter file; a new run then starts at T0. The progress bar redraws only when it changes.
