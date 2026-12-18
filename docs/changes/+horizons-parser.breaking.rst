Physical properties come only from Swiftest's catalogue. The parser that read masses, radii and spins from the text of
a JPL Horizons response is removed, and ``horizons_physical_fallback`` is ignored with a ``FutureWarning``. A body
outside the catalogue is added as a test particle, with a warning; set its mass with ``modify_body``.
