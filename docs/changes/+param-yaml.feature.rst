The solver and the Python frontend read and write a parameter file in YAML, ``param.yaml``, with the parameters grouped in
the sections of the parameter schema (``time``, ``output``, ``physics``, ...). The solver takes either form, choosing by
the file name; ``Simulation(param_file="param.yaml")`` writes and reads the new one, and
:func:`swiftest.io.write_yaml_param` and :func:`swiftest.io.read_yaml_param` convert a parameter dictionary. ``param.in``
stays the default for now.
