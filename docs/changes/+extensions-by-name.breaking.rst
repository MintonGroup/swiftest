Add-ons are extensions, enabled by name on a compatible integrator (:issue:`216`):
``Simulation(integrator="symba", extensions=["ringmoons"])``, or ``sim.add_extension("ringmoons")``, and
``sim.remove_extension`` switches one off.
``extensions`` also takes a dict of names to settings, and each extension is reached as ``sim.<name>``, with its own
``set_parameter`` and ``get_parameter``. This replaces ``ringmoons=True``, ``ringmoons_conversions`` and the Python
integrator names ``ringmoons`` and ``ringmoons-symba``. In the YAML parameter file, the switched-on extensions and their
settings are listed together in an ``extensions`` block (``extensions: {ringmoons: {nbins: 256}}``), which the solver
reads itself. ``swiftest.extensions.register_integrator`` is replaced by the :class:`~swiftest.extensions.Extension`
registry.

The Ringmoons grid and particles are now settings, made with ``sim.ringmoons.set_parameter`` (``nbins``, ``r_inner``,
``r_outer``, ``particle_radius``, ``particle_density``, and ``albedo``, ``emissivity``, ``rot_k`` and ``gamma`` for the
Yarkovsky-Schach torque; keys ``RINGMOONS_*``), and :meth:`~swiftest.Simulation.add_ring` takes only the
``mass_distribution`` that fills the grid. It no longer takes ``r_p``, ``m_p`` or the thermal properties (``TypeError``),
nor ``nbins``, ``r_inner`` or ``r_outer`` in the distribution (``ValueError``); a power law's outer cutoff is the
distribution key ``edge``. Edges that are not set are resolved by ``add_ring`` and stored in the settings. The solver
stops if the ring it reads does not match the settings, and the configured thermal properties replace those stored with
the ring. ``add_ring`` needs the Ringmoons extension.
