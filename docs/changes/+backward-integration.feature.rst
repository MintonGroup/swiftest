Runs can go backward in time: a negative ``dt`` with a ``tstop`` before ``tstart``. The WHM, HELIO and TU4 integrators
run backward with conservative forces (gravity, general relativity, non-spherical fields, spin precession and external
perturbers), and a backward run with tides, radiation forces, the Yarkovsky effect, YORP, test particle migration or
damping, or with another integrator stops with an error. Restarts, the restart from any frame, the test particle
impact check and the pericenter check follow the direction of the run, and ``tstep_out`` can be given with either sign.
