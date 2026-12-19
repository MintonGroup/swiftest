The Yarkovsky force no longer assumes that the central body shines with one solar luminosity. Its light comes from the
bodies that have a ``luminosity``, and a run with ``yarkovsky=True`` and no luminous body stops with an error. The Sun from
``add_solar_system_body`` already has the solar luminosity. A central body built with ``add_body``, and a restart from an
older run without a ``luminosity`` column, need a ``luminosity`` given with ``add_body`` or ``modify_body`` (:issue:`218`).
