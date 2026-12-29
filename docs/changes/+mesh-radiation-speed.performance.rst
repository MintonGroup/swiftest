Runs with ``mesh_radiation`` are several times faster. A pair of bodies with 49152 facets each, thermal inertia, self-heating
and mutual heating takes about a fifth of the time per step on four threads. The shadows on a mesh are found by sorting its
facets across the beam instead of tracing each ray through the mesh, and are kept while the direction of the light stays the
same; the kick that ends a step and the one that starts the next share one evaluation; and the heat columns, the surface
temperatures and the exchange between facets take fewer and vectorized operations. The rays for the view factors trace
faster too. Results change only by rounding.
