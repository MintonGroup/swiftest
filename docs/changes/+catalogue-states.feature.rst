The catalogue (``solar_system_properties.json``, now version 2) holds the states of its 55 bodies at the MBCL epoch,
so ``add_solar_system_body`` at the default date needs no network for them; they reproduce what JPL Horizons gives.
Any other date, or a body outside the catalogue, still queries Horizons. :func:`swiftest.get_catalogue_state` returns
a body's stored barycentric state. ``tools/generate_catalogue_states.py`` regenerates the table. Bodies whose Horizons
SPK id is out of range (Eris, Haumea, Makemake and other dwarf planets) can now be added at the default date.
