"""
Hyperbolic Escape and Conservation Diagnostics
==============================================

This example initializes a hyperbolic body (:math:`e = 1.1`) in the outer Solar System and tracks
its outbound trajectory until it crosses the outer heliocentric discard boundary ``rmax``. With
``compute_conservation_values=True``, Swiftest accounts for the energy and angular momentum carried
away by escaped bodies, preserving global conservation across the discard event.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Set Up the Outer Solar System and Hyperbolic Escapee
# ----------------------------------------------------
# We set ``rmax = 50.0`` AU so the unbound body crosses the outer boundary well within the 20-year
# integration window.

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        compute_conservation_values=True,
        rotation=True,
        verbose=False,
    )
    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"])

    density = 3000.0 * sim.KG2MU / sim.M2DU**3
    mass = 1e-4 * swiftest.MEarth * sim.KG2MU
    radius = (3.0 * mass / (4.0 * np.pi * density)) ** (1.0 / 3.0)

    # Hyperbolic orbit with perihelion q = 1.0 AU (semi-major axis a = q / (e - 1) = 10 AU for e = 1.1)
    e_hyp = 1.1
    q_hyp = 1.0
    a_hyp = q_hyp / (e_hyp - 1.0)
    sim.add_body(
        name="Escapee",
        a=a_hyp,
        e=e_hyp,
        inc=5.0,
        capom=30.0,
        omega=0.0,
        capm=0.0,
        mass=mass,
        radius=radius,
        Ip=[0.4, 0.4, 0.4],
        rot=[0.0, 0.0, 1.0e5],
    )

    sim.run(
        tstart=0.0,
        tstop=20.0,
        dt=0.02,
        tstep_out=0.1,
        dump_cadence=0,
        rmax=50.0,
        mtiny=2.0 * mass,
    )

    # %%
    # Read Trajectory, Discard Record, and Conservation Quantities
    # ------------------------------------------------------------
    frames = sim.frames
    times = ak.to_numpy(frames.time)
    cons = sim.conservation
    energy = ak.to_numpy(cons.TE)
    l_total = ak.to_numpy((cons.L_orbit + cons.L_rot + cons.L_escape).mag)

    rel_dE = np.abs((energy - energy[0]) / energy[0])
    rel_dL = np.abs((l_total - l_total[0]) / l_total[0])

    tr_esc = sim.trajectory("Escapee")
    x_esc, y_esc = ak.to_numpy(tr_esc.rh.x), ak.to_numpy(tr_esc.rh.y)
    t_esc = ak.to_numpy(tr_esc.time)
    r_esc = ak.to_numpy(tr_esc.rh.mag)

    giant_tracks = {}
    for pname in ["Jupiter", "Saturn", "Uranus", "Neptune"]:
        tr = sim.trajectory(pname)
        giant_tracks[pname] = (ak.to_numpy(tr.rh.x), ak.to_numpy(tr.rh.y))

    b_esc = sim.bodies[sim.bodies.name == "Escapee"][0]
    discard_t = float(b_esc.discard_time)
    print(f"Escapee status       : {b_esc.status}")
    print(f"Escape discard time  : {discard_t:.2f} yr (last active r = {r_esc[-1]:.2f} AU)")
    print(f"Max |dE / E0|        : {np.max(rel_dE):.3e}")
    print(f"Max |dL / L0|        : {np.max(rel_dL):.3e}")

# %%
# Visualize the Hyperbolic Escape and Conservation Across Discard
# ---------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)

# Panel 1: Heliocentric x-y view with outer discard boundary
ax = axes[0]
theta = np.linspace(0.0, 2.0 * np.pi, 300)
ax.plot(50.0 * np.cos(theta), 50.0 * np.sin(theta), color="0.5", ls="--", lw=1.1, label="Discard boundary ($r_{\\max}=50$ AU)")
ax.scatter([0.0], [0.0], color="gold", edgecolor="darkorange", s=70, zorder=5)
for pname, (gx, gy) in giant_tracks.items():
    ax.plot(gx, gy, lw=1.2, alpha=0.85, label=pname)
ax.plot(x_esc, y_esc, color="#d62728", lw=2.0, label="Hyperbolic Escapee")
ax.scatter([x_esc[-1]], [y_esc[-1]], color="#d62728", marker="x", s=70, zorder=6)
ax.set_aspect("equal")
ax.set_xlim(-55.0, 55.0)
ax.set_ylim(-55.0, 55.0)
ax.set_xlabel("Heliocentric $x$ (AU)")
ax.set_ylabel("Heliocentric $y$ (AU)")
ax.set_title("Hyperbolic Ejection Past $r_{\\max}$")
ax.legend(fontsize=8.0, loc="lower left", frameon=True)
ax.grid(alpha=0.25)

# Panel 2: Relative energy and angular momentum error across the discard event
ax = axes[1]
ax.semilogy(times[1:], np.maximum(rel_dE[1:], 1e-16), color="#1f77b4", lw=1.5, label=r"$|\Delta E / E_0|$")
ax.semilogy(times[1:], np.maximum(rel_dL[1:], 1e-16), color="#2ca02c", lw=1.5, label=r"$|\Delta L / L_0|$")
ax.axvline(discard_t, color="#d62728", ls=":", lw=1.4, label=f"Escape discard ($t={discard_t:.1f}$ yr)")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("Relative Conservation Error")
ax.set_title("Global Energy & Angular Momentum Conservation")
ax.legend(fontsize=8.5, loc="best", frameon=True)
ax.grid(alpha=0.25, which="both")

plt.show()
