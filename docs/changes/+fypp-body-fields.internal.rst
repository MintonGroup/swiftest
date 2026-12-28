The deallocation and reordering statements of ``swiftest_body``, ``swiftest_pl`` and ``swiftest_tp`` are now generated at
build time by fypp (vendored in ``buildscripts/fypp``) from one field table, ``src/swiftest/swiftest_body_fields.fypp``,
instead of being listed by hand in each method. The body types' ``resize`` methods, unused since bodies are added and
removed with append, fill and spill, are removed. Results are bit-identical. Building the solver now needs a Python 3
interpreter, which every supported build already has. See "Adding a field to a body type" in the contributing guide.
