The ``external_perturbers`` energy ledger no longer drifts away from the energy the perturbers actually put into a nested
run. The ledger booked the central body's rotational energy as the difference of two large, nearly equal numbers, so under
a torque too small to turn the spin it booked the same last bit at every step. Over many steps that added up to an energy
error that wasn't there, which ``dE/|E0|`` in the log reported. The small-system fast path also dropped the perturbers'
share of the first kick of every stretch of steps between output frames, whenever that kick reused the accelerations of
the step before. Over long runs, the energy and angular momentum less the ledger now stay at the integrator's own error
(:issue:`279`).
