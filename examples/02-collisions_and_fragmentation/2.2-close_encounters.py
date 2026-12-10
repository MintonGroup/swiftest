"""
High-Cadence Close Encounter Logging
====================================

When ``encounter_save="BOTH"`` is enabled in ``symba``, Swiftest records two complementary
structures inside ``data.swiftest/``:

1. ``sim.encounter_log.closest`` — exact pairwise minimum-separation records (``d_min``, ``time``,
   positions, and velocities).
2. ``sim.encounter_log.trajectory`` — ragged, active-only substep snapshots during close passages.

Calling ``sim.trajectory(name, include_encounters=True)`` automatically splices these substep
encounter snapshots into the body's regular output trajectory, tagging each point with
``source="frame"`` or ``source="encounter"``.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Engineer a Close Approach Between a Planet and an Asteroid
# ----------------------------------------------------------
# We initialize the Sun, a Jupiter-mass planet on a circular orbit at 5.2 AU, and a small massive
# body aimed to pass deep inside Jupiter's Hill sphere while sampling regular output frames only
# coarsely (every 0.25 yr).

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        init_cond_format="XV",
        encounter_save="BOTH",
        verbose=False,
    )

    sim.add_body(
        name="Sun",
        mass=1.0,
        radius=swiftest.RSun * sim.M2DU,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
    )

    # Circular Jupiter at 5.2 AU along +x
    a_jup = 5.2
    m_jup = 1.89813e27 * sim.KG2MU
    r_jup = 6.9911e7 * sim.M2DU
    v_jup = np.sqrt(sim.GU * (1.0 + m_jup) / a_jup)
    sim.add_body(
        name="Jupiter",
        mass=m_jup,
        radius=r_jup,
        rh=[a_jup, 0.0, 0.0],
        vh=[0.0, v_jup, 0.0],
    )

    # Small body approaching Jupiter from slightly inside its orbit on a flyby trajectory
    m_ast = 1e-10
    r_ast = 1e-6
    sim.add_body(
        name="FlybyBody",
        mass=m_ast,
        radius=r_ast,
        rh=[a_jup - 0.35, -0.55, 0.02],
        vh=[0.25, v_jup + 0.55, -0.02],
    )

    sim.run(
        tstart=0.0,
        tstop=3.0,
        dt=0.02,
        tstep_out=0.25,
        dump_cadence=0,
        mtiny=0.5 * m_ast,
    )

    # %%
    # Inspect ``sim.encounter_log`` and Spliced Trajectories
    # ------------------------------------------------------
    closest = sim.encounter_log.closest
    tr_jup = sim.trajectory("Jupiter", include_encounters=True)
    tr_ast = sim.trajectory("FlybyBody", include_encounters=True)

    t_ast = ak.to_numpy(tr_ast.time)
    src_ast = np.asarray(ak.to_list(tr_ast.source))
    t_jup = ak.to_numpy(tr_jup.time)

    # Interpolate Jupiter onto FlybyBody's full timestamp grid (frames + encounter substeps)
    jx = np.interp(t_ast, t_jup, ak.to_numpy(tr_jup.rh.x))
    jy = np.interp(t_ast, t_jup, ak.to_numpy(tr_jup.rh.y))
    jz = np.interp(t_ast, t_jup, ak.to_numpy(tr_jup.rh.z))

    dx = ak.to_numpy(tr_ast.rh.x) - jx
    dy = ak.to_numpy(tr_ast.rh.y) - jy
    dz = ak.to_numpy(tr_ast.rh.z) - jz
    dist = np.sqrt(dx**2 + dy**2 + dz**2)

    is_enc = src_ast == "encounter"
    is_frm = src_ast == "frame"
    r_hill_jup = a_jup * (m_jup / 3.0) ** (1.0 / 3.0)

    print(f"Regular output frames      : {int(np.sum(is_frm))}")
    print(f"Spliced encounter substeps : {int(np.sum(is_enc))}")
    print(f"Closest-approach records   : {len(closest)}")
    if len(closest) > 0:
        idx_min = int(np.argmin(ak.to_numpy(closest.d_min)))
        t_cmin = float(closest.time[idx_min])
        d_cmin = float(closest.d_min[idx_min])
        print(f"Minimum separation d_min   : {d_cmin:.4f} AU ({d_cmin / r_hill_jup:.2f} R_Hill) at t = {t_cmin:.4f} yr")
    else:
        idx_min = int(np.argmin(dist))
        t_cmin = float(t_ast[idx_min])
        d_cmin = float(dist[idx_min])

# %%
# Compare Coarse Output Frames vs High-Cadence Encounter Trajectory
# -----------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)

# Panel 1: Flyby in Jupiter-centered coordinates
ax = axes[0]
theta = np.linspace(0.0, 2.0 * np.pi, 200)
ax.plot(r_hill_jup * np.cos(theta), r_hill_jup * np.sin(theta), color="0.5", ls="--", lw=1.1, label="Jupiter Hill sphere ($R_H$)")
ax.scatter([0.0], [0.0], color="#e67e22", edgecolor="black", s=110, zorder=6, label="Jupiter")
ax.plot(dx, dy, color="#1f77b4", lw=1.4, alpha=0.85, label="Full spliced path")
ax.scatter(dx[is_frm], dy[is_frm], color="black", s=38, zorder=5, label="Regular frames")
ax.scatter(dx[is_enc], dy[is_enc], color="#d62728", s=16, alpha=0.85, zorder=5, label="Encounter substeps")
lim = max(1.3 * r_hill_jup, 0.8)
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_aspect("equal")
ax.set_xlabel(r"$x - x_{\rm Jup}$ (AU)")
ax.set_ylabel(r"$y - y_{\rm Jup}$ (AU)")
ax.set_title("Flyby Geometry in Jupiter's Frame")
ax.legend(fontsize=8.0, loc="best", frameon=True)
ax.grid(alpha=0.25)

# Panel 2: Pairwise separation distance vs time
ax = axes[1]
ax.plot(t_ast, dist, color="#1f77b4", lw=1.4, label="Spliced separation $d(t)$")
ax.scatter(t_ast[is_frm], dist[is_frm], color="black", s=34, zorder=5, label="Regular frames")
ax.scatter(t_ast[is_enc], dist[is_enc], color="#d62728", s=16, zorder=5, label="Encounter substeps")
ax.axhline(r_hill_jup, color="0.5", ls="--", lw=1.1, label=r"$R_{\rm Hill}$")
ax.scatter([t_cmin], [d_cmin], color="#2ca02c", marker="*", s=140, zorder=7, label=f"Closest approach ({d_cmin:.3f} AU)")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("Jupiter–FlybyBody Separation $d$ (AU)")
ax.set_title("Close Approach Separation History")
ax.legend(fontsize=8.0, loc="upper right", frameon=True)
ax.grid(alpha=0.25)

plt.show()
