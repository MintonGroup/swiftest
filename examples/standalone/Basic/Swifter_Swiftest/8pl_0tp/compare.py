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
Compares the Swiftest and Swifter runs set up by init_cond.py: the differences of the heliocentric positions and
velocities of the planets and of the test particles, by body id.

Outputs
-------
symba_swifter_comparison-*.png : The differences over time.
"""

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# Swifter's output is converted to Swiftest's format; its SyMBA read GMTINY from the terminal, not from param.in
swifter = swiftest.Simulation.from_legacy(
    "swifter", "swifter_converted", codename="Swifter", integrator="symba", gmtiny=1e-12, units="MSun-AU-day", verbose=False
)
swiftest_sim = swiftest.Simulation(simdir="swiftest", read_data=True, verbose=False)

a, b = (s.to_xarray("data").swap_dims(name="id")[["rh", "vh"]] for s in (swiftest_sim, swifter))
diff = a - b.reindex_like(a)
diff["rmag"] = np.sqrt((diff.rh**2).sum("space"))
diff["vmag"] = np.sqrt((diff.vh**2).sum("space"))

groups = {"planets": diff.id[(diff.id > 0) & (diff.id <= 8)], "testparticles": diff.id[diff.id > 8]}
labels = {"rmag": r"$|\mathbf{r}_{swiftest} - \mathbf{r}_{swifter}|$", "vmag": r"$|\mathbf{v}_{swiftest} - \mathbf{v}_{swifter}|$"}
for group, ids in groups.items():
    for var, label in labels.items():
        fig, ax = plt.subplots()
        diff[var].sel(id=ids).plot.line(ax=ax, x="time", add_legend=False)
        ax.set_ylabel(label)
        ax.set_title(f"Heliocentric {'position' if var == 'rmag' else 'velocity'} differences\n{group}")
        fig.savefig(f"symba_swifter_comparison-8pl-16tp-{group}-{var}.png", dpi=300)
plt.show()
