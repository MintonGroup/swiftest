"""
Viscous Spreading of a Gaussian Ring Around Saturn
==================================================

This example reproduces the viscous ring-spreading benchmark of Salmon et al. (2010) using
Swiftest's Ringmoons extension. A narrow Gaussian ring centered at 110,000 km around Saturn
spreads radially over 100,000 years under its own effective viscosity. The resulting radial surface
density history is read directly from the 2D Xarray dataset ``sim.ring``.
"""

import tempfile

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Initialize Saturn and the Gaussian Ring Profile
# -----------------------------------------------
# We use SI length and mass units (``DU="m"``, ``MU="kg"``) with time in years (``TU="yr"``), and
# align the coordinate frame to Saturn's rotation axis.

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        extensions=["ringmoons"],
        MU="kg",
        DU="m",
        TU="yr",
        verbose=False,
    )
    sim.add_solar_system_body(["Saturn"], align_to_central_body_rotation=True)

    # The ring's grid and particles are settings of the Ringmoons extension
    sim.ringmoons.set_parameter(nbins=1024, particle_radius=1.0 * u.cm, particle_density=900.0 * u.kg / u.m**3)

    # The ring's initial surface density fills that grid
    sim.add_ring(
        mass_distribution={
            "type": "gaussian",
            "mu": 110.0e3 * u.km,  # ring center
            "dev": 360.0 * u.km,  # Gaussian width
            "sigma0": 6.15e4 * u.kg / u.m**2,  # peak surface mass density
        },
    )

    sim.run(tstart=0.0, tstop=1.0e5, dt=100.0, istep_out=2)  # a frame every 200 years

    sigma = sim.ring["sigma"].values  # kg/m^2, the simulation's units
    print(f"Ring grid shape : {sigma.shape} (time x radial bins)")
    print(f"Peak Sigma(t=0) : {sigma[0].max():.3g} kg/m^2")
    print(f"Peak Sigma(end) : {sigma[-1].max():.3g} kg/m^2")

    # %%
    # Visualize Radial Spreading Snapshots and Space-Time Evolution
    # -------------------------------------------------------------
    # :func:`swiftest.visualize.ring` draws profiles of the surface density at a few times, or a map of it against
    # radius and time, whose colour scale is a power law that brings out the faint wings of the late ring.
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), constrained_layout=True)
    swiftest.visualize.ring(sim, "profile", distance_unit=u.Mm, time_unit=u.kyr, ax=axes[0])
    axes[0].set(xlim=(102.0, 118.0), title="Viscous Diffusion of a Gaussian Ring")
    axes[0].grid(alpha=0.25)
    swiftest.visualize.ring(sim, "spacetime", distance_unit=u.Mm, time_unit=u.kyr, ax=axes[1])
    axes[1].set(xlim=(102.0, 118.0), title="Space-Time Ring Spreading Map")

    # %%
    # The spreading ring in motion
    # ----------------------------
    # :func:`swiftest.visualize.ring_animation` animates the profile, here on a linear scale, a frame every 200 years.
    fig_anim, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    animation = swiftest.visualize.ring_animation(
        sim,
        yscale="linear",
        distance_unit=u.Mm,
        sigma_unit=1e4 * u.kg / u.m**2,
        time_unit=u.kyr,
        xlim=(100.0, 120.0),
        ylim=(0.0, 7.0),
        interval=1000 / 30,
        ax=ax,
    )
    ax.set_ylabel(r"Surface density $\Sigma$ ($10^4$ kg m$^{-2}$)")

plt.show()
