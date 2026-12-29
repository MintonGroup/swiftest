Radiation pressure and Poynting-Robertson drag (``poynting_robertson=True``, ``RADIATION``) now work, for :issue:`218`. Every body
with a luminosity lights the system from where it is: the central body, massive bodies such as a companion star, and the
luminous bodies of an external perturber simulation. The bodies in the way cast shadows, with penumbrae;
``radiation_shadow_min_radius`` (``RADIATION_SHADOW_MIN_RADIUS``) limits which massive bodies cast them. The force acts on
massive bodies and on test particles with a radius and density, with the efficiency of a Lambertian sphere, ``1 + 4A/9``,
from the Bond albedo. Its work is recorded in the energy ledger under ``radiation``. A run with ``poynting_robertson=True`` and no
light source stops with an error. See :doc:`user-guide/radiation-forces`.
