A unit name of the user's own, such as ``MU_name="MMars"`` for a mass unit given by ``MU2KG``, is now kept with the run
(the ``MU_NAME``, ``DU_NAME`` and ``TU_NAME`` parameters, and the output's ``metadata.json``), read back with it, passed
on to the external perturber simulation, and shown wherever a standard name such as ``kg`` is. Before, a run read back
from disk named any unit that is not a standard one ``MU``, ``DU`` or ``TU``. Closes #286.
