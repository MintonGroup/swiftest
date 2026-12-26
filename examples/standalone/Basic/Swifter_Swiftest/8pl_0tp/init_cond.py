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
Initial conditions for a SyMBA comparison between Swifter and Swiftest: the Sun, the eight planets and a pair of test
particles at each planet, one on its way in and one on its way out, both starting two planetary radii away at 1.5
times the escape speed. The same system is written for both codes.

Outputs
-------
swiftest/ : The Swiftest simulation (param.yaml and its initial conditions). Run it with ``swiftest symba param.yaml``
            in that directory, or with ``Simulation(simdir="swiftest", read_init_cond=True).run()``.
swifter/  : The Swifter inputs (param.in, pl.in, tp.in). Run Swifter's SyMBA there, giving it the same GMTINY (1e-12)
            when it asks.

Then compare the two runs with compare.py.
"""

import numpy as np

import swiftest

planets = ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]

sim = swiftest.Simulation(
    simdir="swiftest",
    integrator="symba",
    MU="MSun",
    DU="AU",
    TU="d",
    tstop=3652.5,
    dt=1.0,
    istep_out=10,
    gmtiny=1e-12,
    general_relativity=False,
    clean=True,
)
sim.add_solar_system_body(["Sun", *planets])

pl = sim.init_cond.sel(name=planets).isel(time=0)
r_start = 2 * pl.radius.values
v_start = 1.5 * np.sqrt(2 * pl.Gmass.values / r_start)
dr = r_start[:, None] * np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0)
dv = v_start[:, None] * np.array([1.0, 0.0, 0.0])
# Interleave the pair at each planet: the one on its way out, then the one on its way in
rh = np.stack([pl.rh.values + dr, pl.rh.values - dr], axis=1).reshape(-1, 3)
vh = np.stack([pl.vh.values + dv, pl.vh.values - dv], axis=1).reshape(-1, 3)
sim.add_body(name=[f"SmallBody{i}" for i in range(1, len(rh) + 1)], rh=rh, vh=vh)
sim.save()

sim.simdir = "swifter"
sim.save(codename="Swifter")
