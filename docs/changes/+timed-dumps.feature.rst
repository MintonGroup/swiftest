When ``dump_cadence`` is not set, Swiftest now chooses when to write the output frames it holds in memory: once
``dump_interval`` seconds of wall time (60 by default) have passed since the last write, or sooner if they grow large.
Runs with cheap frames write them in batches instead of one at a time, which is much faster on parallel file systems, and
runs with costly frames still write each as it is taken. New simulations leave ``dump_cadence`` unset; set it to 1, ``n``
or 0 to write each frame, every ``n`` frames, or only at the end, as before.
