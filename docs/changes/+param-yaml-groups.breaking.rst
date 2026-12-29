The settings of ``param.yaml`` are grouped by what they do: ``physics`` now holds the groups ``rotation``, ``collisions`` (with
``fragments``), ``tides``, ``radiation`` and ``tp_damping``. The switch of a feature that has settings of its own is the
``enabled`` of its group, and the names no longer repeat the group (``physics.tides.model``, ``checks.rmin``).
``physics.radiation.enabled`` is a master switch for the effects under it: ``sphere_bodies`` (Poynting-Robertson drag with
radiation pressure, Yarkovsky, and YORP and BYORP from tables) and ``mesh_bodies`` (the facets of a shape). The switch of the
conservation report is ``track_energy_and_momentum``, outside ``physics``. A setting that is not in its place is an error
that names the right one, and ``swiftest-migrate --param`` rewrites a file of an earlier development version. The keys of
``param.in`` are unchanged.
