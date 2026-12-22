``Simulation.add_external_perturbers(direct=[...])`` names the child's bodies that act on the nested system directly.
The others are still integrated in the child, and so still move the host, but exert no tidal field or torques on the
nested system, which makes each of its steps cheaper. A Mars and Deimos run with the Sun, seven planets and eight
asteroids in the child runs nearly twice as fast with only the Sun direct. The ids go in the new ``EXT_PERT_DIRECT``
parameter.
