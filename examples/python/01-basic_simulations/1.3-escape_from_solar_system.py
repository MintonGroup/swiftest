"""
Hyperbolic Escape and Conservation Diagnostics
==============================================

This example initializes a hyperbolic body (:math:`e = 1.1`) in the outer Solar System and tracks
its outbound trajectory until it crosses the outer heliocentric discard boundary ``rmax``. With
``compute_conservation_values=True``, Swiftest accounts for the energy and angular momentum carried
away by escaped bodies, preserving global conservation across the discard event.
"""

import tempfile

import astropy.units as u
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
        mass=1e-4 * u.M_earth,
        density=3000.0 * u.kg / u.m**3,
        rot=[0.0, 0.0, 1.0e5],
    )

    sim.run(
        tstart=0.0,
        tstop=20.0,
        dt=0.02,
        tstep_out=0.1,
        rmax=50.0,
        mtiny=(2e-4 * u.M_earth).to_value(u.M_sun),
    )

    # %%
    # Read the Discard Record and the Conservation Errors
    # ---------------------------------------------------
    # ``sim.body()`` gives the escapee's entry in the body registry, with its discard record. In
    # ``sim.conservation_errors()``, the energy and angular momentum that the escapee carries away are taken out of the
    # errors, which then measure the integration error alone.
    b_esc = sim.body("Escapee")
    discard_t = float(b_esc.discard_time)
    r_esc = ak.to_numpy(sim.trajectory("Escapee").rh.mag)
    errors = sim.conservation_errors()
    print(f"Escapee status       : {b_esc.status}")
    print(f"Escape discard time  : {discard_t:.2f} yr (last active r = {r_esc[-1]:.2f} AU)")
    print(f"Max |dE / E0|        : {np.abs(errors.energy_numerical).max().item():.3e}")
    print(f"Max |dL / L0|        : {errors.angular_momentum.max().item():.3e}")

    # %%
    # Visualize the Hyperbolic Escape and Conservation Across Discard
    # ---------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)

    # Panel 1: the orbits, with the outer discard boundary
    ax = swiftest.visualize.orbits(
        sim,
        ["Jupiter", "Saturn", "Uranus", "Neptune", "Escapee"],
        colors=["C0", "C1", "C2", "C4", "#d62728"],
        legend=False,
        ax=axes[0],
    )
    theta = np.linspace(0.0, 2.0 * np.pi, 300)
    ax.plot(50.0 * np.cos(theta), 50.0 * np.sin(theta), color="0.5", ls="--", lw=1.1, label="Discard boundary")
    ax.set(xlim=(-55.0, 55.0), ylim=(-55.0, 55.0), title="Hyperbolic Ejection Past $r_{\\max}$")
    ax.legend(fontsize=8.0, loc="lower left", frameon=True)

    # Panel 2: relative energy and angular momentum errors across the discard event
    ax = swiftest.visualize.conservation(sim, ax=axes[1])
    ax.axvline(discard_t, color="#d62728", ls=":", lw=1.4, label=f"Escape discard ($t={discard_t:.1f}$ yr)")
    ax.set_title("Global Energy & Angular Momentum Conservation")
    ax.legend(fontsize=8.5, loc="best", frameon=True)

plt.show()
