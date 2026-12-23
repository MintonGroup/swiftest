Choose ``integrator="tu"`` with ``composition="PEFRL"`` (default) or ``"FOREST_RUTH"`` (:issue:`293`).
The original ``tu4`` remains available as ``"FOREST_RUTH"``.
New YAML files include ``algorithms.integrator`` and, for TU, ``algorithms.composition``.
Run them with ``swiftest param.yaml``. The positional integrator argument still works.
