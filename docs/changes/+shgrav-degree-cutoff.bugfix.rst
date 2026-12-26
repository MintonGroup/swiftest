The spherical harmonic gravity field no longer stops summing degrees too early for bodies whose coefficients grow with
the degree, such as elongated bodies with the mean radius as their reference radius. The sum at a point used to stop at
the first degree with ``(r_0 / r)**l`` below the machine epsilon, which ignored the size of the coefficients: for Eros
at 1.5 Brillouin radii the field stopped at degree 31 and was wrong by 1e-8 at any degree past that. The cut now comes
from a bound on all the remaining terms that takes the coefficients into account, and inside ``r_0`` every degree is
summed. Fields with degree 24 and up are now right to 2e-12 at 1.5 Brillouin radii and 2e-13 at 2. ``shgrav_pot_one``
also no longer reads its optional ``Mpl`` when it is absent: it then gives the potential per unit mass.
