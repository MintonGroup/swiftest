Call ``add_external_perturbers`` on the returned simulation to nest additional systems, each with its own integer
step multiplier, output directory and restart frames.
Each level passes its selected direct perturbers to every finer simulation.
