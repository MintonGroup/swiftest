A SyMBA run that saves encounter trajectories no longer runs out of memory between output dumps. Deep recursion near an
impact takes millions of trajectory snapshots in a few steps, and they were all held until the next dump (11.9 GB for a
100-step run with 16 test particles hitting Jupiter). The encounter history is now written once it holds 16384 snapshots,
which caps it at about 200 MB, with the same rows in the output as before.
