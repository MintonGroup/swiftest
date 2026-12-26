"""
Tracking a Solar Impact (Sundiver) and Body Discards
====================================================

This example demonstrates how Swiftest detects and records central-body impacts for both a massive
body and a massless test particle on grazing sundiving orbits. When a body crosses inside the
central body's radius, Swiftest removes it from the active integration and logs its fate in the
persistent ``sim.bodies`` registry (including ``discard_time`` and ``discard_body_id``).
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Configure Massive and Massless Sundivers
# ----------------------------------------
# Both sundivers start at aphelion (``capm = 180`` deg) on a high-eccentricity orbit with
# semi-major axis :math:`a = 0.1\;\mathrm{AU}` and perihelion :math:`q = 0.01\,R_\odot` (deep
# inside the solar photosphere).

with tempfile.TemporaryDirectory() as tmpdir:
    sim_pl = swiftest.Simulation(
        simdir=f"{tmpdir}/massive_sundiver",
        integrator="rmvs",
        compute_conservation_values=True,
        rotation=True,
        verbose=False,
    )
    sim_pl.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter"])

    r_sun_au = (1.0 * u.R_sun).to_value(u.au)
    a = 0.1
    e = 1.0 - 0.01 * r_sun_au / a

    sim_pl.add_body(
        name="Sundiver",
        a=a,
        e=e,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=180.0,
        mass=2.0 * u.M_earth,
        density=3000.0 * u.kg / u.m**3,  # the radius follows from the mass and density
        rotation_period=1.0 * u.day,  # spinning about its orbit normal
    )
    sim_pl.run(tstart=0.0, tstop=0.025, dt=1e-4, istep_out=1)

    # Massless test-particle sundiver on the identical initial orbit
    sim_tp = swiftest.Simulation(
        simdir=f"{tmpdir}/massless_sundiver",
        integrator="rmvs",
        compute_conservation_values=False,
        verbose=False,
    )
    sim_tp.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter"])
    sim_tp.add_body(name="Sundiver", a=a, e=e, inc=0.0, capom=0.0, omega=0.0, capm=180.0)
    sim_tp.run(tstart=0.0, tstop=0.025, dt=1e-4, istep_out=1)

    # %%
    # Inspect Trajectories and Discard Metadata
    # -----------------------------------------
    tr_pl = sim_pl.trajectory("Sundiver")
    tr_tp = sim_tp.trajectory("Sundiver")

    t_pl = (ak.to_numpy(tr_pl.time) * u.yr).to_value(u.day)
    r_pl = ak.to_numpy(tr_pl.rh.mag)
    x_pl, y_pl = ak.to_numpy(tr_pl.rh.x), ak.to_numpy(tr_pl.rh.y)

    t_tp = (ak.to_numpy(tr_tp.time) * u.yr).to_value(u.day)
    r_tp = ak.to_numpy(tr_tp.rh.mag)

    # Extract discard records from the body registry
    b_pl = sim_pl.bodies[sim_pl.bodies.name == "Sundiver"][0]
    b_tp = sim_tp.bodies[sim_tp.bodies.name == "Sundiver"][0]

    t_impact = (float(b_pl.discard_time) * u.yr).to_value(u.day)
    print(f"Massive sundiver  : status={b_pl.status}, discard_time={t_impact:.3f} d")
    print(f"Massless sundiver : status={b_tp.status}, discard_time={(float(b_tp.discard_time) * u.yr).to(u.day):.3f}")
    print(f"Solar radius      : {r_sun_au:.5f} AU")

# %%
# Plot the Plunging Trajectory and Heliocentric Distance to Impact
# ----------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)

# Panel 1: Heliocentric x-y plunging orbit
ax = axes[0]
theta = np.linspace(0.0, 2.0 * np.pi, 200)
ax.fill(r_sun_au * np.cos(theta), r_sun_au * np.sin(theta), color="gold", edgecolor="darkorange", zorder=5, label="Sun ($R_\\odot$)")
ax.plot(x_pl, y_pl, color="#d62728", lw=1.8, label="Massive sundiver")
ax.scatter([x_pl[0]], [y_pl[0]], color="#1f77b4", s=50, zorder=6, label="Aphelion start")
ax.scatter([x_pl[-1]], [y_pl[-1]], color="#d62728", marker="x", s=70, zorder=6, label="Last active frame")
ax.set_xlabel("Heliocentric $x$ (AU)")
ax.set_ylabel("Heliocentric $y$ (AU)")
ax.set_title("Sundiving Trajectory in the Ecliptic Plane")
ax.legend(fontsize=8.5, loc="upper left", frameon=True)
ax.grid(alpha=0.25)

# Panel 2: Heliocentric radial distance r(t) vs time
ax = axes[1]
ax.plot(t_pl, r_pl, color="#d62728", lw=2.0, label="Massive sundiver ($2\\,M_\\oplus$)")
ax.plot(t_tp, r_tp, color="#1f77b4", lw=1.6, ls="--", label="Massless test particle")
ax.axhline(r_sun_au, color="darkorange", ls=":", lw=1.5, label=r"Solar photosphere ($R_\odot$)")
ax.axvline(t_impact, color="#d62728", ls="-.", lw=1.1, alpha=0.7, label="Impact discard time")
ax.set_xlabel("Time (days)")
ax.set_ylabel("Heliocentric Distance $r$ (AU)")
ax.set_title("Radial Infall to Solar Impact")
ax.legend(fontsize=8.5, loc="upper right", frameon=True)
ax.grid(alpha=0.25)

plt.show()
