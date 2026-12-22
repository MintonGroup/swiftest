In a run with external perturbers, the potential energy in their field is now part of the total energy, saved in a
``PE_external_perturbers`` column of ``conservation.arrows`` (``PE`` stays the system's own), and the
``external_perturbers`` ledger entry books only its change with the perturbers' motion. Before, the ledger summed the
work of the perturbers' forces kick by kick, which counted the integrator's error in their part of each kick as work done
by the perturbers, so the energy error left over was too small. The numerical error the log reports now includes it: a
bounded error that falls as the square of the step (:issue:`288`).
