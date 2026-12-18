Swiftest's xarray methods are on a ``swiftest`` accessor that every ``xarray.Dataset`` and ``xarray.DataArray`` has once
swiftest is imported: ``ds.swiftest.xv2el()``, ``ds.swiftest.el2xv()``, ``ds.swiftest.h2b()``, ``ds.swiftest.b2h()``,
``ds.swiftest.rotate()``, ``ds.swiftest.spin_elements()`` and ``da.swiftest.magnitude()``. They work on any dataset,
not only on those a ``Simulation`` made, and return plain xarray objects.
