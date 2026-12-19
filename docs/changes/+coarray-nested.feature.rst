Nested runs (external perturbers) can now spread their test particles over Coarray images. Every image steps its own
copy of the external perturber simulation, and only the first writes its files. ``Simulation.save()`` now writes the
external perturber simulation and sets ``EXT_PERT_HOST_ID`` and ``EXT_PERT_NSUB``, so a saved nested run can be started
from the command line or with ``cafrun``, not only with ``Simulation.run()``.
