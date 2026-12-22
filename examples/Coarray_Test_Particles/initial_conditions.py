#!/usr/bin/env python3

"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

"""
Sets up a Solar System with 100 test particles in the asteroid belt for the RMVS integrator with coarrays, which
spread the test particles over the images. The inputs are saved in simdata/; run them with the coarray build of
Swiftest (``swiftest_caf rmvs param.yaml`` in simdata/).
"""

from numpy.random import default_rng

import swiftest

sim = swiftest.Simulation(
    simdir="simdata", integrator="rmvs", coarray=True, tstop=1.0e2, dt=0.01, tstep_out=1.0, clean=True
)

# Add the modern planets, Pluto and the Sun from the JPL Horizons Database
sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune", "Pluto"])

# Add 100 test particles in the asteroid belt
ntp = 100
rng = default_rng()
sim.add_body(
    a=rng.uniform(2.0, 4.0, ntp),
    e=rng.uniform(0.0, 0.3, ntp),
    inc=rng.uniform(0.0, 45.0, ntp),
    capom=rng.uniform(0.0, 360.0, ntp),
    omega=rng.uniform(0.0, 360.0, ntp),
    capm=rng.uniform(0.0, 360.0, ntp),
)
sim.save()
