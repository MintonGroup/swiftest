Test particles can be damped toward circular orbits in the mean plane of their annulus, an approximation of collisional
damping in a ring. ``tp_damping_tau_e`` and ``tp_damping_tau_i`` set the e-folding times of the eccentricity and of the
inclination under the drags ``-2 (v . rhat) rhat / tau_e`` and ``-2 (v . n) n / tau_i`` (Papaloizou & Larwood 2000).
``n`` is the normal of the mean plane of the test particles in each of ``tp_damping_nbin`` annuli between
``tp_damping_rmin`` and ``tp_damping_rmax``, summed over every Coarray image and updated every
``tp_damping_plane_steps`` steps and after every frame.
