Parameters, :meth:`~swiftest.Simulation.add_body` and :meth:`~swiftest.Simulation.modify_body` accept astropy
Quantities and convert them to the simulation's units; a value whose unit is the wrong kind raises an error. The
datasets from ``sim.init_cond`` and ``sim.to_xarray()`` record their units (a ``units`` attribute on each variable
and the unit system in the dataset's attributes), and ``ds.swiftest.to_units()`` returns a copy in other units.
