YORP tables hold dimensionless torque coefficients instead of angular accelerations in rad/s² for a 1 km, 2500 kg/m³
body at 2.5 au from the modern Sun (:issue:`268`). A coefficient is the torque in units of :math:`F R^3 / c`, with
:math:`F = L / (4 \pi a^2 \sqrt{1 - e^2})` the orbit-averaged flux of a light source, :math:`R` the body's radius and
:math:`c` the speed of light, and the body's own polar moment of inertia turns it into an angular acceleration, so a
table refers to no particular star, orbit or body. :func:`swiftest.tool.yorp_torque_coefficients` converts tables in
the old convention (or any other reference body and star) into coefficients. ``calc_Yarkovsky_direction_matrix_Y_21``
requires ``luminosity`` instead of defaulting to the Sun's.
