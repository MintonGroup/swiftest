The per-body physics that the normal path and the small-system fast path of WHM share (the central body's zonal field,
the GR position kick and acceleration, spin precession and its orbit normal, pericenter-passage tracking and the
constant-time-lag tide) is written once, in include files that both compile in, so the fast path keeps it inline
without a second copy. The GR acceleration is evaluated as c r / r^4 with c = -2 mu^2 / c^2, which changes results
only in the last bits.
