Choose ``integrator="tu"`` with ``composition="FOREST_RUTH"``, ``"PEFRL"`` or ``"CHIN4"`` (:issue:`293`).
The latter two are Newtonian point-mass schemes. The original ``tu4`` remains available.
New YAML files include ``algorithms.integrator`` and, for TU, ``algorithms.composition``.
Run them with ``swiftest param.yaml``. The positional integrator argument still works.
