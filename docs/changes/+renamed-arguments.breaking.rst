Arguments of :class:`~swiftest.Simulation` and :meth:`~swiftest.Simulation.set_parameter` are renamed to match the groups of
``param.yaml``. An old name raises ``TypeError`` with the new one.

* ``radiation`` is now the master switch of all the effects of radiation: ``False`` turns them all off, and unset it is on if
  any of them is. Radiation pressure and Poynting-Robertson drag, which it used to switch on, are ``poynting_robertson``.
  A run with ``radiation=True`` and no effect to apply raises ``ValueError``.
* ``facet_radiation``, ``facet_self_interaction``, ``facet_view_rays`` and ``facet_mutual_heating`` are ``mesh_radiation``,
  ``mesh_self_interaction``, ``mesh_view_rays`` and ``mesh_mutual_heating``.
* ``minimum_fragment_gmass`` and ``minimum_fragment_mass`` are ``fragment_min_gmass`` and ``fragment_min_mass``.
* ``nfrag_reduction``, ``nfrag_max``, ``nfrag_reference_gmass`` and ``nfrag_reference_mass`` are ``fragment_reduction``,
  ``fragment_max``, ``fragment_reference_gmass`` and ``fragment_reference_mass``.
