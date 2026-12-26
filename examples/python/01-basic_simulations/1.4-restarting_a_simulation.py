"""
Checkpointing and Restarting a Simulation
=========================================

Long N-body integrations are routinely broken into stages or resumed after a wall-time limit.
Every frame Swiftest writes to ``data.swiftest/`` holds the whole state of the run, so a run
continues bit-for-bit from its last frame with ``restart=True``, or from an earlier frame with
``restart_from``. This example runs a two-stage integration and verifies seamless trajectory
continuity across the restart epoch.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt

import swiftest

# %%
# Stage 1: Initial 50-Year Integration
# ------------------------------------
# The frames are written to disk as the run goes, so a later session can continue from the last of them.

with tempfile.TemporaryDirectory() as tmpdir:
    sim_stage1 = swiftest.Simulation(simdir=tmpdir, integrator="symba", verbose=False)
    sim_stage1.add_solar_system_body(["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"])

    # Add a resonant eccentric asteroid perturbed by Jupiter
    sim_stage1.add_body(
        name="TrojanPerturbed",
        a=3.97,
        e=0.18,
        inc=8.0,
        capom=45.0,
        omega=120.0,
        capm=10.0,
    )

    sim_stage1.run(tstart=0.0, tstop=50.0, dt=0.05, tstep_out=0.5)
    t_stage1 = ak.to_numpy(sim_stage1.frames.time)
    print(f"Stage 1 frames : {len(t_stage1)} (t = {t_stage1[0]:.1f} -> {t_stage1[-1]:.1f} yr)")

    # %%
    # Stage 2: Reopen from Disk and Continue to 100 Years
    # ---------------------------------------------------
    # Instantiating a fresh ``Simulation`` pointing at the same ``simdir`` with ``read_param=True``
    # and calling ``run(tstop=100.0, restart=True)`` resumes seamlessly from the last frame and
    # appends new frames to the Arrow IPC streams.

    sim_stage2 = swiftest.Simulation(simdir=tmpdir, read_param=True, verbose=False)
    sim_stage2.run(tstop=100.0, restart=True)

    t_all = ak.to_numpy(sim_stage2.frames.time)
    tr_ast = sim_stage2.trajectory("TrojanPerturbed", compute_elements=True)
    t_ast = ak.to_numpy(tr_ast.time)
    a_ast = ak.to_numpy(tr_ast.a)
    e_ast = ak.to_numpy(tr_ast.e)

    tr_jup = sim_stage2.trajectory("Jupiter", compute_elements=True)
    t_jup = ak.to_numpy(tr_jup.time)
    e_jup = ak.to_numpy(tr_jup.e)

    print(f"Combined frames: {len(t_all)} (t = {t_all[0]:.1f} -> {t_all[-1]:.1f} yr)")

# %%
# Verify Continuous Orbital Evolution Across the Restart Epoch
# ------------------------------------------------------------
fig, axes = plt.subplots(2, 1, figsize=(9.5, 5.8), sharex=True, constrained_layout=True)

ax = axes[0]
ax.plot(t_ast, a_ast, color="#1f77b4", lw=1.6, label="Outer-belt test particle ($a$)")
ax.axvline(50.0, color="#d62728", ls="--", lw=1.4, label="Restart checkpoint ($t = 50$ yr)")
ax.axvspan(50.0, 100.0, color="#d62728", alpha=0.06)
ax.set_ylabel("Semi-major Axis $a$ (AU)")
ax.set_title("Seamless Orbital Continuation Across a Restart Checkpoint")
ax.legend(loc="best", frameon=True)
ax.grid(alpha=0.25)

ax = axes[1]
ax.plot(t_ast, e_ast, color="#1f77b4", lw=1.6, label="Test particle ($e$)")
ax.plot(t_jup, e_jup, color="#e67e22", lw=1.5, label="Jupiter ($e$)")
ax.axvline(50.0, color="#d62728", ls="--", lw=1.4)
ax.axvspan(50.0, 100.0, color="#d62728", alpha=0.06, label="Stage 2 (restarted)")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("Osculating Eccentricity $e$")
ax.legend(loc="best", frameon=True)
ax.grid(alpha=0.25)

plt.show()
