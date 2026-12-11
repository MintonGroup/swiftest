"""
Fragmenting Collision with SyMBA and Fraggle
============================================

This example simulates an off-axis disruptive impact between two massive bodies orbiting the Sun
using the ``symba`` integrator and Swiftest's ``fraggle`` fragmentation engine. After the impact,
we inspect the jagged collision record in ``sim.collision_tree``, trace the surviving target's
collisional genealogy via ``sim.follow_lineage("Target")``, and visualize the expanding debris
cloud and its orbital dispersion.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Configure an Off-Axis Disruptive Impact
# ---------------------------------------
# The two bodies begin near 1 AU on converging trajectories engineered to produce an off-axis
# disruptive collision with ``collision_model="fraggle"``.

density = 3000.0 * swiftest.AU2M**3 / swiftest.MSun
gu = swiftest.GMSun * swiftest.YR2S**2 / swiftest.AU2M**3
body_gmass = [1e-7, 1e-9]
body_radius = [((gm / gu) / (4.0 / 3.0 * np.pi * density)) ** (1.0 / 3.0) for gm in body_gmass]

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        rotation=True,
        init_cond_format="XV",
        compute_conservation_values=True,
        collision_model="fraggle",
        encounter_save="both",
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=["Target", "Projectile"],
        Gmass=body_gmass,
        radius=body_radius,
        rh=[np.array([1.0, -5.0e-5, 0.0]), np.array([1.0, 5.0e-5, 0.0])],
        vh=[np.array([0.00, 6.280005, 0.0]), np.array([0.05, 3.90, 0.0])],
        rot=[np.zeros(3), np.zeros(3)],
    )

    sim.run(
        tstart=0.0,
        tstop=2.0e-3,
        dt=5.0e-4,
        istep_out=1,
        dump_cadence=0,
        gmtiny=0.50 * body_gmass[1],
        minimum_fragment_gmass=0.01 * body_gmass[1],
        nfrag_reduction=10.0,
    )

    # %%
    # Inspect ``sim.collision_tree`` and ``sim.follow_lineage()``
    # -----------------------------------------------------------
    # ``sim.collision_tree`` stores jagged ``before`` and ``after`` participant arrays for every
    # collision event, while ``sim.follow_lineage("Target")`` traverses the full family tree of
    # descendants generated from the target body.

    ctree = sim.collision_tree
    lineage = sim.follow_lineage("Target")
    frames = sim.frames

    n_coll = len(ctree)
    print(f"Collisions recorded      : {n_coll}")
    if n_coll > 0:
        ev = ctree[0]
        print(f"First collision regime   : {ev.regime}")
        print(f"Collision time           : {float(ev.time) * 365.25:.4f} days")
        print(f"Participants before/after: {len(ev.before)} -> {len(ev.after)}")
        print(f"Target lineage descendants: {len(lineage.descendant_ids)}")

    # Extract final-frame positions, masses, radii, and orbital elements of all surviving bodies
    final_pl = frames.pl[-1]
    x_f = ak.to_numpy(final_pl.rh.x)
    y_f = ak.to_numpy(final_pl.rh.y)
    gm_f = ak.to_numpy(final_pl.Gmass)
    rad_f = ak.to_numpy(final_pl.radius)
    ids_f = ak.to_numpy(final_pl.id)

    el_f = final_pl.xv2el()
    a_f = ak.to_numpy(el_f.a)
    e_f = ak.to_numpy(el_f.e)

    # Center coordinates on the center of mass of the debris cloud
    x_com = np.sum(gm_f * x_f) / np.sum(gm_f)
    y_com = np.sum(gm_f * y_f) / np.sum(gm_f)
    dx_au = (x_f - x_com) * 1e4  # 10^-4 AU
    dy_au = (y_f - y_com) * 1e4

    # Resolve Target ID from the persistent body registry
    target_id = int(sim.bodies[sim.bodies.name == "Target"].id[0])

# %%
# Visualize the Debris Cloud, Size Distribution, and Orbital Dispersion
# ---------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3), constrained_layout=True)

is_target = ids_f == target_id
sizes = np.clip((rad_f / np.max(rad_f)) ** 2 * 260.0, 12.0, 280.0)

# Panel 1: Center-of-mass snapshot of fragments
ax = axes[0]
ax.scatter(dx_au[~is_target], dy_au[~is_target], s=sizes[~is_target], color="#1f77b4", alpha=0.8, edgecolor="navy", lw=0.6, label="Fragments")
ax.scatter(dx_au[is_target], dy_au[is_target], s=sizes[is_target], color="#d62728", edgecolor="black", lw=0.8, zorder=5, label="Target remnant")
ax.set_aspect("equal")
ax.set_xlabel(r"$\Delta x$ ($10^{-4}$ AU)")
ax.set_ylabel(r"$\Delta y$ ($10^{-4}$ AU)")
ax.set_title("Post-Impact Debris Field (COM Frame)")
ax.legend(fontsize=8.5, loc="best", frameon=True)
ax.grid(alpha=0.25)

# Panel 2: Cumulative mass distribution of fragments
ax = axes[1]
frag_masses_kg = np.sort((gm_f[~is_target] / gu) * swiftest.MSun)[::-1]
if len(frag_masses_kg) > 0:
    cum_n = np.arange(1, len(frag_masses_kg) + 1)
    ax.loglog(frag_masses_kg, cum_n, "o-", color="#2ca02c", ms=4.5, lw=1.5)
ax.set_xlabel("Fragment Mass $M$ (kg)")
ax.set_ylabel(r"Cumulative Count $N(\geq M)$")
ax.set_title("Fragment Mass Distribution")
ax.grid(alpha=0.25, which="both")

# Panel 3: Orbital (a, e) dispersion of fragments
ax = axes[2]
ax.scatter(a_f[~is_target], e_f[~is_target], s=sizes[~is_target], color="#1f77b4", alpha=0.8, edgecolor="navy", lw=0.6, label="Fragments")
ax.scatter(a_f[is_target], e_f[is_target], s=sizes[is_target], color="#d62728", edgecolor="black", lw=0.8, zorder=5, label="Target remnant")
ax.set_xlabel("Semi-major Axis $a$ (AU)")
ax.set_ylabel("Eccentricity $e$")
ax.set_title("Orbital Dispersion of Collisional Family")
ax.legend(fontsize=8.5, loc="best", frameon=True)
ax.grid(alpha=0.25)

plt.show()
