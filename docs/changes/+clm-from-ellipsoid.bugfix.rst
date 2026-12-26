:func:`~swiftest.clm_from_ellipsoid` and :func:`~swiftest.clm_from_relief` now return :math:`C_{00} = 1`, where they
returned only the mass of the shape's relief about its mean sphere. ``ref_radius`` now applies whether or not
``lref_radius`` is set; ``lref_radius`` only returns the radius as well. Both now sum the expansion of the shape's
relief to the order that makes it exact (``nmax = lmax + 3``), where pyshtools' default truncated it from degree 5 up
(by 2% at degree 8 for an ellipsoid of axes 3:2:1.2), and the ellipsoid's shape is sampled on a finer grid, so its
coefficients agree with the exact ones of a homogeneous ellipsoid to about :math:`10^{-13}` at any degree. The
ellipsoid's ``density`` is now optional (mass / volume by default), and a density inconsistent with the mass and axes,
usually one in other units of length, is reported with a warning.
