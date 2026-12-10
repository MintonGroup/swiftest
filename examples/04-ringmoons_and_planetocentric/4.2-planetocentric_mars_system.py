"""
Planetocentric Frame Alignment: Mars, Phobos, and Deimos
========================================================

When modeling planetary satellite systems, JPL Horizons returns state vectors in the ecliptic
frame where a planet's equatorial moons appear artificially inclined by the planet's obliquity.
Passing ``align_to_central_body_rotation=True`` to ``add_solar_system_body()`` automatically
rotates the entire system into the central body's equatorial plane so its oblateness (:math:`J_2`,
:math:`J_4`) aligns with the :math:`z`-axis.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Initialize Mars, Phobos, and Deimos in Mars's Equatorial Frame
# --------------------------------------------------------------
# We use Mars-centric units of kilometers, days, and kilograms (``DU2M=1e3``, ``TU="d"``,
# ``MU="kg"``) and integrate for 30 days (~94 orbits of Phobos).

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        DU2M=1e3,
        TU="d",
        MU="kg",
        verbose=False,
    )
    sim.add_solar_system_body(["Mars", "Phobos", "Deimos"], align_to_central_body_rotation=True)
    sim.run(tstart=0.0, tstop=30.0, dt=0.005, tstep_out=0.05, dump_cadence=0)

    r_mars_km = float(sim.frames.cb.radius[0])

    tr_phobos = sim.trajectory("Phobos", compute_elements=True)
    tr_deimos = sim.trajectory("Deimos", compute_elements=True)

    t_d = ak.to_numpy(tr_phobos.time)
    px, py = ak.to_numpy(tr_phobos.rh.x) / r_mars_km, ak.to_numpy(tr_phobos.rh.y) / r_mars_km
    dx, dy = ak.to_numpy(tr_deimos.rh.x) / r_mars_km, ak.to_numpy(tr_deimos.rh.y) / r_mars_km

    inc_phobos = ak.to_numpy(tr_phobos.inc)
    inc_deimos = ak.to_numpy(tr_deimos.inc)
    capom_phobos = np.rad2deg(np.unwrap(np.deg2rad(ak.to_numpy(tr_phobos.capom))))
    capom_deimos = np.rad2deg(np.unwrap(np.deg2rad(ak.to_numpy(tr_deimos.capom))))

    print(f"Mars radius       : {r_mars_km:.1f} km")
    print(f"Phobos mean inc   : {np.mean(inc_phobos):.2f} deg (equatorial frame)")
    print(f"Deimos mean inc   : {np.mean(inc_deimos):.2f} deg (equatorial frame)")
    print(f"Phobos nodal drift: {capom_phobos[-1] - capom_phobos[0]:+.2f} deg over 30 days")

# %%
# Visualize the Equatorial Orbits and :math:`J_2`-Driven Nodal Precession
# -----------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6), constrained_layout=True)

# Panel 1: Equatorial x-y plane in Mars radii
ax = axes[0]
theta = np.linspace(0.0, 2.0 * np.pi, 200)
ax.fill(np.cos(theta), np.sin(theta), color="#c1440e", edgecolor="black", lw=0.8, zorder=5, label="Mars ($1\\,R_{\\rm Mars}$)")
ax.plot(px, py, color="#1f77b4", lw=1.4, label=r"Phobos ($a \approx 2.76\,R_{\rm Mars}$)")
ax.plot(dx, dy, color="#2ca02c", lw=1.4, label=r"Deimos ($a \approx 6.92\,R_{\rm Mars}$)")
ax.set_aspect("equal")
ax.set_xlim(-8.0, 8.0)
ax.set_ylim(-8.0, 8.0)
ax.set_xlabel(r"$x$ ($R_{\rm Mars}$)")
ax.set_ylabel(r"$y$ ($R_{\rm Mars}$)")
ax.set_title("Martian System in Mars's Equatorial Plane")
ax.legend(fontsize=8.5, loc="upper right", frameon=True)
ax.grid(alpha=0.25)

# Panel 2: J2-driven nodal regression of Phobos and Deimos
ax = axes[1]
ax.plot(t_d, capom_phobos - capom_phobos[0], color="#1f77b4", lw=2.0, label="Phobos ($\\Delta\\Omega$)")
ax.plot(t_d, capom_deimos - capom_deimos[0], color="#2ca02c", lw=2.0, label="Deimos ($\\Delta\\Omega$)")
ax.set_xlabel("Time (days)")
ax.set_ylabel(r"Ascending Node Shift $\Delta\Omega$ (deg)")
ax.set_title("Oblateness-Driven Nodal Regression ($J_2$)")
ax.legend(fontsize=9.0, loc="lower left", frameon=True)
ax.grid(alpha=0.25)

plt.show()
