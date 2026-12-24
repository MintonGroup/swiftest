The small-system fast path checks every pair of a test particle and a body for a possible hit each step. That loop now
vectorizes under the default compiler flags, so the fast path no longer runs slower than the normal path with many test
particles: a WHM run of 4 planets and 5000 test particles takes 4.3 s instead of 5.7 s (the normal path takes 4.8 s).
