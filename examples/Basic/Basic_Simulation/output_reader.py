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
Reads and processes a Swiftest output dataset.

Input
------
data.swiftest/ : An Apache Arrow IPC dataset directory containing the simulation output.

Output
------
output.eps : Encapsulated PostScript file depicting the eccentricity vs. semi-major axis for all bodies at the start
             of the simulation.
"""

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# Open the Arrow IPC simulation output.
sim = swiftest.Simulation(read_data=True)
f0 = sim.frames[0]
mu_cb = float(f0.cb.Gmass)

# Plot massive bodies and test particles at t=0.
fig, ax = plt.subplots(nrows=1, ncols=1, figsize=(5, 3))
ax.set(xlabel="Semimajor Axis (AU)", ylabel="Eccentricity", title="Simulation Initial Conditions (t=0)")
if len(f0.pl) > 0:
    pl_el = f0.pl.xv2el(mu_cb)
    ax.scatter(np.asarray(pl_el.a), np.asarray(pl_el.e), c="white", s=100, edgecolor="black", label="Massive Body")
if len(f0.tp) > 0:
    tp_el = f0.tp.xv2el(mu_cb)
    ax.scatter(np.asarray(tp_el.a), np.asarray(tp_el.e), c="black", s=10, edgecolor="black", label="Test Particle")
ax.set_xlim(0, 2.0)
ax.set_ylim(0, 0.25)
ax.text(1.5, 0.2, f"t = {float(f0.time)} years", size=10, ha="left")
plt.tight_layout()
fig.savefig("../examples/Basic_Simulation/output.eps", dpi=300, facecolor="white", transparent=False, bbox_inches="tight")
