``yarkovsky_rho_cp``, the volumetric heat capacity shared by all bodies, is deprecated in favour of each body's
``heat_capacity``, and passing it gives a ``FutureWarning``. A body without a heat capacity still takes it, so runs
that use it are unchanged.
