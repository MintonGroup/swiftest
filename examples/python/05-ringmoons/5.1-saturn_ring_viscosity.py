"""
Viscous Spreading of a Gaussian Ring Around Saturn
==================================================

This example reproduces the viscous ring-spreading benchmark of Salmon et al. (2010) using
Swiftest's ``ringmoons`` add-on. A narrow Gaussian ring centered at 110,000 km around Saturn
spreads radially over 100,000 years under its own effective viscosity. The resulting radial surface
density history is read directly from the 2D Xarray dataset ``sim.ring``.
"""

import tempfile

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import PowerNorm

import swiftest

# %%
# Initialize Saturn and the Gaussian Ring Profile
# -----------------------------------------------
# We use SI length and mass units (``DU="m"``, ``MU="kg"``) with time in years (``TU="yr"``), and
# align the coordinate frame to Saturn's rotation axis.

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        ringmoons=True,
        MU="kg",
        DU="m",
        TU="yr",
        verbose=False,
    )
    sim.add_solar_system_body(["Saturn"], align_to_central_body_rotation=True)

    r_p = (1.0 * u.cm).to_value(u.m)  # ring particle radius
    rho_p = 900.0  # ring particle density (kg/m^3)
    m_p = (4.0 / 3.0) * np.pi * r_p**3 * rho_p

    sim.add_ring(
        r_p=r_p,
        m_p=m_p,
        mass_distribution={
            "type": "gaussian",
            "mu": 110.0e6,  # ring center (m)
            "dev": 360.0e3,  # Gaussian width (m)
            "sigma0": 6.15e4,  # peak surface mass density (kg/m^2)
            "nbins": 1024,
        },
    )

    sim.run(tstart=0.0, tstop=1.0e5, dt=100.0, istep_out=10)

    ring = sim.ring
    t_kyr = (ring["time"].values * u.yr).to_value(u.kyr)
    r_1000km = (ring.r.isel(time=0).values * u.m).to_value(1000 * u.km)  # bin radii at the start
    sigma_1e4 = ring["sigma"].values * 1e-4  # 10^4 kg/m^2

    print(f"Ring grid shape : {sigma_1e4.shape} (time x radial bins)")
    print(f"Peak Sigma(t=0) : {np.max(sigma_1e4[0]):.2f} x 10^4 kg/m^2")
    print(f"Peak Sigma(end) : {np.max(sigma_1e4[-1]):.2f} x 10^4 kg/m^2")

# %%
# Visualize Radial Spreading Snapshots and Space-Time Evolution
# -------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), constrained_layout=True)

# Panel 1: Selected surface density profiles over time
ax = axes[0]
epoch_indices = np.linspace(0, len(t_kyr) - 1, 6, dtype=int)
cmap = plt.get_cmap("viridis")
for k, idx in enumerate(epoch_indices):
    col = cmap(k / (len(epoch_indices) - 1))
    ax.plot(r_1000km, sigma_1e4[idx], color=col, lw=1.8, label=f"$t = {t_kyr[idx]:.0f}$ kyr")

ax.set_xlim(102.0, 118.0)
ax.set_ylim(0.0, 6.8)
ax.set_xlabel("Distance from Saturn ($10^3$ km)")
ax.set_ylabel(r"Surface Mass Density $\Sigma$ ($10^4\;\mathrm{kg\,m}^{-2}$)")
ax.set_title("Viscous Diffusion of a Gaussian Ring")
ax.legend(loc="upper right", fontsize=8.5, frameon=True)
ax.grid(alpha=0.25)

# Panel 2: Space-time heatmap of surface density (gamma-scaled to reveal late-time wings)
ax = axes[1]
zoom = (r_1000km >= 102.0) & (r_1000km <= 118.0)
pcm = ax.pcolormesh(
    r_1000km[zoom],
    t_kyr,
    sigma_1e4[:, zoom],
    shading="auto",
    cmap="inferno",
    norm=PowerNorm(gamma=0.4, vmin=0.0, vmax=float(np.max(sigma_1e4))),
)
fig.colorbar(pcm, ax=ax, label=r"$\Sigma$ ($10^4\;\mathrm{kg\,m}^{-2}$)")
ax.set_xlabel("Distance from Saturn ($10^3$ km)")
ax.set_ylabel("Time (kyr)")
ax.set_title("Space-Time Ring Spreading Map")

plt.show()
