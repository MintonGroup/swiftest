The log reports the change of the energy in two parts: ``dE_num/|E0|``, the numerical error, and ``dE_mod/|E0|``, the
change made by the modeled sources and sinks of energy (collisions, untracked losses, the energy ledger's processes and
the central body's binding energy). They add up to the change of the total energy. The single ``dE/|E0|`` column is gone
(:issue:`288`).
``conservation.arrows`` has the same two parts, as energies, in the ``dE_numerical`` and ``dE_modeled`` columns. They are
computed without the central body's spin energy at the start, which ``TE`` and ``KE_rot`` hold, so they stay precise when
that energy is large: for Mars it is millions of times the energy of its satellites' orbits, and ``TE`` cannot show a
change smaller than about 1e-9 of theirs.
