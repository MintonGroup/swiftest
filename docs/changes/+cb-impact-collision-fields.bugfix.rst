A central-body impact or an ejection wrote whatever memory held to ``Qloss`` in ``collisions.arrows``, and an impact
recorded as a particle discard (RMVS and the other integrators without SyMBA's before/after snapshots, and every test
particle) did the same to its energy and angular momentum columns, so these changed from run to run. A discard now
records a ``Qloss`` of 0, and a particle discard, which does not measure the system's energy, records its energies and
angular momenta as NaN.
