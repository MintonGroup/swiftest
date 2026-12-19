Test particles can have the random part of their orbits damped, an approximation of collisional damping in a ring. The
test particles are binned into ``tp_damping_nbin`` annuli between ``tp_damping_rmin`` and ``tp_damping_rmax``, each
with a mean plane and a mean eccentricity vector (over every Coarray image, updated every ``tp_damping_plane_steps``
steps and after every frame). A test particle's eccentricity vector relaxes toward its annulus's mean in
``tp_damping_tau_e``, and its inclination to the annulus's plane in ``tp_damping_tau_i``, so forced eccentricities and
planes are kept.
