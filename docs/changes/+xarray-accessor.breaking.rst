``SwiftestDataset`` and ``SwiftestDataArray`` are deprecated in favour of plain xarray objects and the ``swiftest``
accessor. Their methods still work, with a ``DeprecationWarning`` naming the accessor method, and the datasets a
``Simulation`` holds are still of these classes for the deprecation period. They no longer override xarray's private
methods, and ``SwiftestDataset.from_dict`` and ``from_dataframe``, which built an ``index`` dimension unlike xarray's own
methods of those names, are gone: xarray's are used.
