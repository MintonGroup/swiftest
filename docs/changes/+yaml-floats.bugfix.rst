``param.yaml`` writes every float with a decimal point (``1.0e-09``, not ``1e-09``), which YAML 1.1 readers like
PyYAML would read back as a string.
