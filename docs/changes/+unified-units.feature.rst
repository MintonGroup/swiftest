Units are handled by one system for the core and every extension. :mod:`swiftest.units` keeps the units of the run
parameters, the dataset variables and the arguments of ``add_body``, and an extension adds its own with
``units.register_units``, which ``Extension.register`` calls with the units it declares for its settings (now entries of
the parameter schema, made with ``swiftest.extensions.setting``, or of ``parameters.yaml`` for a built-in extension)
and for its body columns (``pl_state_columns`` may map each column to its units). The base ``Extension`` class sets,
gets and types its settings from them, converting astropy Quantities, so Ringmoons no longer converts its own. A mass
Quantity is also accepted wherever a G*mass is asked for, as in ``set_parameter(gmtiny=1e-9 * u.Msun)``.
