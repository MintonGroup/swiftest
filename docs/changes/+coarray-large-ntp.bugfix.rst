Runs with a million test particles no longer spend hours on bookkeeping. The body registry finds a body through a hash
index rather than a search of every entry, which made each of setup, every output dump and every Coarray image's
bodies_tp shard take a time in proportion to the square of the number of test particles. Each image's bodies_tp shard
now holds only its own test particles and those discarded on it, not a copy of every test particle in the run. After
discards, the encounter list finds its test particles by bisection in their sorted ids.
