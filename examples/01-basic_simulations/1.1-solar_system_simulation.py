"""
Solar System Simulation and Arrow/Awkward Data Analysis
=======================================================

This example sets up a complete Solar System simulation using JPL Horizons ephemerides alongside
user-defined massive asteroids and massless test particles, integrates the system with the
``symba`` integrator, and analyzes the resulting Arrow IPC dataset via Swiftest's zero-copy
Awkward Array and Vector API (``sim.frames``, ``sim.bodies``, and ``sim.trajectory()``).
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Initialize the Solar System and Custom Populations
# --------------------------------------------------
# We place the simulation inside a temporary working directory so the example leaves no residual
# files behind. We add the Sun, the eight planets, and three large main-belt asteroids from JPL
# Horizons, plus 5 synthetic massive planetesimals and 10 massless test particles.

rng = np.random.default_rng(seed=123)

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(simdir=tmpdir, integrator="symba", verbose=False)

    sim.add_solar_system_body(
        ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
    )
    sim.add_solar_system_body(["Ceres", "Vesta", "Pallas"], id_type="smallbody")

    # Add 5 user-defined massive planetesimals in the inner Solar System
    npl = 5
    density_pl = 3000.0 * sim.KG2MU / sim.M2DU**3
    m_pl = np.array([6e20, 8e20, 1e21, 3e21, 5e21]) * sim.KG2MU
    r_pl = (3.0 * m_pl / (4.0 * np.pi * density_pl)) ** (1.0 / 3.0)

    sim.add_body(
        name=[f"SemiBody_{i + 1:02d}" for i in range(npl)],
        a=rng.uniform(0.6, 1.8, npl),
        e=rng.uniform(0.0, 0.15, npl),
        inc=rng.uniform(0.0, 8.0, npl),
        capom=rng.uniform(0.0, 360.0, npl),
        omega=rng.uniform(0.0, 360.0, npl),
        capm=rng.uniform(0.0, 360.0, npl),
        mass=m_pl,
        radius=r_pl,
        Ip=np.full((npl, 3), 0.4),
        rot=np.zeros((npl, 3)),
    )

    # Add 10 massless test particles in the main asteroid belt
    ntp = 10
    tp_names = [f"TestParticle_{i + 1:02d}" for i in range(ntp)]
    sim.add_body(
        name=tp_names,
        a=rng.uniform(2.1, 3.2, ntp),
        e=rng.uniform(0.0, 0.2, ntp),
        inc=rng.uniform(0.0, 10.0, ntp),
        capom=rng.uniform(0.0, 360.0, ntp),
        omega=rng.uniform(0.0, 360.0, ntp),
        capm=rng.uniform(0.0, 360.0, ntp),
    )

    sim.run(
        tstart=0.0,
        tstop=200.0,
        dt=0.01,
        tstep_out=0.5,
        dump_cadence=0,
        compute_conservation_values=True,
        mtiny=1.1 * float(np.max(m_pl)),
    )

    # %%
    # Inspect the Dataset via ``sim.bodies``, ``sim.frames``, ``sim.conservation``, and ``sim.trajectory()``
    # ------------------------------------------------------------------------------------------------------
    # ``sim.bodies`` holds the persistent body registry, ``sim.frames`` exposes ragged frame-by-frame
    # Awkward Arrays of the system state, ``sim.conservation`` holds one row of energy, angular momentum
    # and mass diagnostics per frame, and ``sim.trajectory()`` extracts a single body's time history with
    # on-demand orbital elements.

    bodies = sim.bodies
    frames = sim.frames
    times = ak.to_numpy(frames.time)
    energy = ak.to_numpy(sim.conservation.TE)
    rel_dE = np.abs((energy - energy[0]) / energy[0])

    print(f"Total registered bodies : {len(bodies)}")
    print(f"Output frames recorded  : {len(times)} (t = {times[0]:.1f} to {times[-1]:.1f} yr)")
    print(f"Max |dE / E0|           : {np.max(rel_dE):.3e}")

    planet_tracks = {}
    for pname in ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn"]:
        tr = sim.trajectory(pname)
        planet_tracks[pname] = (ak.to_numpy(tr.rh.x), ak.to_numpy(tr.rh.y))

    tp_orbits = {}
    for tname in tp_names[:5]:
        tr = sim.trajectory(tname, compute_elements=True)
        tp_orbits[tname] = (ak.to_numpy(tr.time), ak.to_numpy(tr.a), ak.to_numpy(tr.e))

# %%
# Visualize Orbits, Test-Particle Evolution, and Energy Conservation
# ------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)

# Panel 1: Heliocentric x-y orbital tracks (Sun through Saturn)
ax = axes[0]
ax.scatter([0.0], [0.0], color="gold", edgecolor="darkorange", s=90, zorder=5, label="Sun")
colors = ["#8c8c8c", "#d4a017", "#1f77b4", "#d62728", "#e67e22", "#8e44ad"]
for pname, col in zip(planet_tracks, colors, strict=True):
    x, y = planet_tracks[pname]
    ax.plot(x, y, lw=0.9, alpha=0.85, color=col, label=pname)
ax.set_aspect("equal")
ax.set_xlim(-11.0, 11.0)
ax.set_ylim(-11.0, 11.0)
ax.set_xlabel("Heliocentric $x$ (AU)")
ax.set_ylabel("Heliocentric $y$ (AU)")
ax.set_title("Solar System Orbits (200 yr)")
ax.legend(fontsize=7.5, ncol=2, loc="upper right", frameon=True)
ax.grid(alpha=0.25)

# Panel 2: Eccentricity evolution of sample belt test particles
ax = axes[1]
for tname, (t_tp, a_tp, e_tp) in tp_orbits.items():
    ax.plot(t_tp, e_tp, lw=1.2, label=f"{tname} ($a_0={a_tp[0]:.2f}$ AU)")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("Osculating Eccentricity $e$")
ax.set_title("Main-Belt Test Particle Eccentricity")
ax.legend(fontsize=7.5, loc="best", frameon=True)
ax.grid(alpha=0.25)

# Panel 3: Symplectic relative energy error
ax = axes[2]
ax.semilogy(times[1:], np.maximum(rel_dE[1:], 1e-16), color="#1f77b4", lw=1.2)
ax.set_xlabel("Time (yr)")
ax.set_ylabel(r"Relative Energy Error $|\Delta E / E_0|$")
ax.set_title("Symplectic Energy Conservation")
ax.grid(alpha=0.25, which="both")

plt.show()
