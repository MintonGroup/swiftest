"""
Solar System Simulation and Arrow/Awkward Data Analysis
=======================================================

This example sets up a complete Solar System simulation using JPL Horizons ephemerides alongside
user-defined massive asteroids and massless test particles, integrates the system with the
``symba`` integrator, and analyzes the resulting Arrow IPC dataset via Swiftest's zero-copy
Awkward Array and Vector API (``sim.frames``, ``sim.bodies``, and ``sim.trajectory()``).
"""

import tempfile

import astropy.units as u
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

    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
    sim.add_solar_system_body(["Ceres", "Vesta", "Pallas"], id_type="smallbody")

    # Add 5 user-defined massive planetesimals in the inner Solar System
    npl = 5
    m_pl = np.array([6e20, 8e20, 1e21, 3e21, 5e21]) * u.kg

    sim.add_body(
        name=[f"SemiBody_{i + 1:02d}" for i in range(npl)],
        a=rng.uniform(0.6, 1.8, npl),
        e=rng.uniform(0.0, 0.15, npl),
        inc=rng.uniform(0.0, 8.0, npl),
        capom=rng.uniform(0.0, 360.0, npl),
        omega=rng.uniform(0.0, 360.0, npl),
        capm=rng.uniform(0.0, 360.0, npl),
        mass=m_pl,
        density=np.full(npl, 3000.0) * u.kg / u.m**3,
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
        compute_conservation_values=True,
        mtiny=1.1 * m_pl.max(),
    )

    # %%
    # Inspect the Dataset via ``sim.bodies``, ``sim.frames``, ``sim.conservation``, and ``sim.trajectory()``
    # ------------------------------------------------------------------------------------------------------
    # ``sim.bodies`` holds the persistent body registry, ``sim.frames`` exposes ragged frame-by-frame
    # Awkward Arrays of the system state, ``sim.conservation`` holds one row of energy, angular momentum
    # and mass diagnostics per frame, and ``sim.trajectory()`` extracts a single body's time history with
    # on-demand orbital elements. ``sim.body()`` looks up one body's registry record by name or id, and
    # ``sim.conservation_errors()`` gives the relative energy and angular momentum errors.

    bodies = sim.bodies
    times = ak.to_numpy(sim.frames.time)
    errors = sim.conservation_errors()

    print(f"Total registered bodies : {len(bodies)}")
    print(f"Output frames recorded  : {len(times)} (t = {times[0]:.1f} to {times[-1]:.1f} yr)")
    print(f"Max |dE / E0|           : {np.abs(errors.energy_numerical).max().item():.3e}")
    print(f"Ceres                   : {sim.body('Ceres').particle_type}, id {sim.body('Ceres').id}")

    # %%
    # Plot the orbits, the test particles' eccentricities and the conservation errors
    # ------------------------------------------------------------------------------
    # :mod:`swiftest.visualize` draws common plots of a run. They read the output, so they are drawn before the
    # temporary directory is removed.
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), constrained_layout=True)

    swiftest.visualize.orbits(sim, ["Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn"], ax=axes[0])
    axes[0].set_title("Solar System Orbits (200 yr)")

    ax = axes[1]
    for tname in tp_names[:5]:
        tr = sim.trajectory(tname, compute_elements=True)
        a_tp = ak.to_numpy(tr.a)
        ax.plot(ak.to_numpy(tr.time), ak.to_numpy(tr.e), lw=1.2, label=f"{tname} ($a_0={a_tp[0]:.2f}$ AU)")
    ax.set_xlabel("Time (yr)")
    ax.set_ylabel("Osculating Eccentricity $e$")
    ax.set_title("Main-Belt Test Particle Eccentricity")
    ax.legend(fontsize=7.5, loc="best", frameon=True)
    ax.grid(alpha=0.25)

    swiftest.visualize.conservation(sim, ax=axes[2])
    axes[2].set_title("Conservation")

plt.show()
