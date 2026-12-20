The central body's spherical harmonic gravity is evaluated at eight points at a time, one per SIMD lane, and its
recurrence tables are built once for each degree instead of at every step. Runs dominated by it take half the time or
less: one with 10,000 test particles around a body with harmonic gravity took 7.3 s instead of 14.3 s on an AMD Zen 3.
The tidal accelerations of external perturbers and the post-Newtonian position kick now vectorize over the bodies too.
The results are unchanged to the last bit.
