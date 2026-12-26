IAS15 no longer stops with "the sub-step is too short to advance the time" for a body that has an attitude but does not
spin. The rate of such an attitude is zero or round-off, and the coefficients of round-off look like a timescale of a
few sub-steps however short they are, so each sub-step came out shorter than the last. An attitude now takes part in
choosing the sub-step only when it turns through at least 1e-3 rad in it; the error of a smaller turn is below
round-off. A rate of exactly zero also no longer counts, because Fortran's ``ieee_is_normal`` is true for zero where
REBOUND's C ``isnormal`` is not.
