The examples use the current API: astropy Quantities, catalogue bodies, ``obliquity`` and ``rotation_period``, per-body
``heat_capacity``, ``set_yorp_tables`` and ``add_external_perturbers``, without the ``dump_cadence`` and default ``Ip`` or
``rot`` settings that no longer change results. The Laplace-plane gallery example is rewritten around catalogue Mars and
the Sun as an external perturber. The ``Basic``, ``GR`` and ``SHTOOLS`` examples, which repeated gallery examples, and the
old multibody Fraggle example are retired; the Fraggle movie script gains a four-body supercatastrophic style. The
Swifter comparison examples convert their inputs with ``from_legacy``. The HM2017 ring cut-off compares radii in the
same units.
