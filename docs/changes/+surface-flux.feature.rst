``add_body`` and ``modify_body`` take ``surface_flux``, the power a body emits per unit area of its surface, as an
alternative to ``luminosity``, which they set to 4 pi R**2 times it from the body's radius. The thermal inertia
``gamma`` can now be given as an astropy Quantity in its usual units, J m^-2 K^-1 s^-1/2 (Swiftest stores it without
the kelvin), and a Quantity in the wrong units names the units it should have.
