``set_unit_system`` now converts the settings of extensions, such as ``RINGMOONS_R_OUTER``, which kept their old values
in the new units, and ``to_units`` and ``units.convert_dataset`` convert the body columns of extensions instead of
refusing them.
