The spherical harmonic field of the central body is about twice as fast. Its acceleration at a set of points (the
bodies, or the external perturbers) now comes from one routine that sets up the recurrence tables once and gives each
thread its own work arrays, where before each point allocated them. The sum over degrees stops once (R/r)**l is below
the machine epsilon, so a distant perturber costs only the first few degrees.
