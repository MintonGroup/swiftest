``swiftest.visualize.element_scatter`` colors the bodies by any per-body column of the frames with ``color_by``
(``radius``, ``density``, or a column an extension adds), or by an orbital element, instead of only by their
``origin_type``. A column of numbers is drawn with a colormap (``cmap``, ``norm="log"``) and a colorbar on the same
scale in every frame of an animation; a column of names, or of numbers given ``colors``, gets a legend. ``x`` and ``y``
take such columns too, so that ``element_scatter(sim, "a", "radius")`` plots size against distance. Values are
plotted in standard units whatever the units of the simulation: radii in km and densities in g/cm³ by default, and
``units`` (as in ``{"a": "km", "radius_ps": "m"}``) chooses the unit of any quantity that has one.
