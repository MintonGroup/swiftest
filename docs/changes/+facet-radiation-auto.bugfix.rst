The solver now reads ``FACET_RADIATION`` as Python does: on wherever it applies, that is with rigid rotation, a body
with a mesh and a light source, and neither prescribed YORP nor BYORP, and off elsewhere. A parameter file that leaves
it out gets the schema's default of on, and one that sets it where it cannot apply runs without it rather than
stopping, so the file runs the same from the command line as from Python.
