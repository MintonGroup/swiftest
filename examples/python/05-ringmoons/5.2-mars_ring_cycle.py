r"""
The Mars Ring-Moon Cycle
========================

Hesselbrock & Minton (2017) [#hm2017]_ proposed that Phobos is the latest of several generations of moons that formed
from a ring around Mars and fell back into it. A massive ring spreads viscously. The material that spreads past the
fluid Roche limit gathers into moons, which the ring pushes outward. Mars's tides pull every moon inside synchronous
orbit back toward the planet, and a moon that crosses the rigid Roche limit is torn apart into a new, less massive ring.
Each cycle loses mass to Mars, so each generation of moons is smaller than the last.

This example follows the start of that cycle with the ``ringmoons`` add-on, using the initial ring of Hesselbrock &
Minton: 0.25 m particles of density 1500 kg/m³, with a surface density falling as :math:`r^{-8}` from
:math:`1.05 \times 10^7` kg/m² at Mars's surface. The ring extends to the fluid Roche limit, the default of
:meth:`~swiftest.Simulation.add_ring`, rather than to the orbit of Deimos. Satellites are tracked as *seeds*, which
move only in semimajor axis and mass. The full setup, which follows the cycle for 300 Myr, is in
``examples/standalone/Ringmoons/Hesselbrock_and_Minton_2017_Mars_Ring_Cycle``.

.. [#hm2017] Hesselbrock, A. J. & Minton, D. A. (2017). An ongoing satellite-ring cycle of Mars and the origins of
   Phobos and Deimos. Nature Geoscience 10, 266-269. `doi:10.1038/ngeo2916 <https://doi.org/10.1038/ngeo2916>`_
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation

import swiftest

# %%
# Mars and its ring
# -----------------
# Mars's mass and radius, defined as astropy units, are the units of mass and distance, so the ring's radii read in Mars
# radii. Mars comes from the catalogue with its spin axis along :math:`z`, and the tidal Love number and quality factor
# of Hesselbrock & Minton.
mars = swiftest.get_solar_system_body("Mars")
mars_mass = u.def_unit("M_Mars", mars["mass"] * u.kg)
mars_radius = u.def_unit("R_Mars", mars["radius"] * u.m)
workdir = tempfile.TemporaryDirectory()
sim = swiftest.Simulation(
    simdir=workdir.name,
    ringmoons=True,
    MU=mars_mass,
    DU=mars_radius,
    TU="y",
    tide_model="CONSTANT_Q",
    verbose=False,
)
sim.add_solar_system_body("Mars", align_to_central_body_rotation=True)
sim.modify_body(name="Mars", k2=0.164, Q=99.5)

r_p = (0.25 * u.m).to_value(mars_radius)  # ring particle radius
rho_p = (1500.0 * u.kg / u.m**3).to_value(mars_mass / mars_radius**3)  # ring particle density
sim.add_ring(
    r_p=r_p,
    m_p=4.0 / 3.0 * np.pi * r_p**3 * rho_p,
    mass_distribution={
        "type": "powerlaw",
        "sigma0": (1.05e7 * u.kg / u.m**2).to_value(mars_mass / mars_radius**2),  # surface density at Mars's surface
        "alpha": -8.0,
        "nbins": 256,
    },
)

# %%
# The three radii that govern the cycle: the rigid and fluid Roche limits, which depend on the density of Mars
# relative to that of the ring particles, and synchronous orbit, where a moon's orbital period equals Mars's day.
rho_mars = 1.0 / (4.0 / 3.0 * np.pi)  # Mars's density in these units
rigid_roche = 1.44 * (rho_mars / rho_p) ** (1 / 3)
fluid_roche = 2.456 * (rho_mars / rho_p) ** (1 / 3)
spin_rate = np.deg2rad(np.linalg.norm(sim.init_cond.rot.sel(name="Mars").squeeze().values))  # rad/y
synchronous = (sim.GU / spin_rate**2) ** (1 / 3)
print(f"Rigid Roche limit {rigid_roche:.2f}, fluid Roche limit {fluid_roche:.2f}, synchronous orbit {synchronous:.2f}")

# %%
# The first 100 Myr
# -----------------
# A step of 100 years, as in the original setup; the ring and seeds take their own substeps within it. The run takes
# about a minute.
sim.run(tstop=1.0e8, dt=100.0, tstep_out=2.5e5)

# %%
# Satellites are in ``sim.frames.seed``, a ragged record per frame of each seed's semimajor axis and mass, and the ring
# is in ``sim.ring``, with the radius and surface density of each bin at each frame. Seeds that hold no more than a few
# ring particles are left out of the plots. Masses are given in units of the mass of Phobos.
m_phobos = (1.0659e16 * u.kg).to_value(mars_mass)
frames = sim.frames
ring = sim.ring
time = (ak.to_numpy(frames.time) * u.yr).to_value(u.Myr)
seeds = frames.seed[frames.seed.mass > 1e-6 * m_phobos]

r_bin = ring.r.values
sigma = ring.sigma.values
sigma_si = (sigma * mars_mass / mars_radius**2).to_value(u.kg / u.m**2)
ring_mass = np.sum(2 * np.pi * r_bin * np.gradient(r_bin, axis=1) * sigma, axis=1)
moon_mass = ak.to_numpy(ak.sum(seeds.mass, axis=1))
largest = ak.to_numpy(ak.fill_none(ak.max(seeds.mass, axis=1), 0.0))  # zero in frames without moons
lost = time[1:][np.diff(largest) < -0.5 * largest[:-1]]
print(f"Ring mass: {ring_mass[0] / m_phobos:.0f} Phobos masses at the start, {ring_mass[-1] / m_phobos:.0f} at 100 Myr")
print(f"Largest moon: {largest.max() / m_phobos:.0f} Phobos masses")
print(f"The largest moon was torn apart at {', '.join(f'{t:.1f}' for t in lost)} Myr")

# %%
# Two cycles
# ----------
# The ring loses most of its mass to Mars in the first few million years, while the moons that form at its edge grow
# and move out. Tides then pull them back in, and when the largest crosses the rigid Roche limit it becomes a new
# ring. The ring that a moon leaves behind spreads again and builds a smaller generation of moons.
fig, (ax_mass, ax_orbit) = plt.subplots(2, 1, figsize=(8, 7), sharex=True, layout="constrained")
ax_mass.semilogy(time, ring_mass / m_phobos, color="#c1440e", lw=2, label="Ring")
ax_mass.semilogy(time, moon_mass / m_phobos, color="#257de0", lw=2, label="Moons")
ax_mass.set_ylabel("Mass (Phobos masses)")
ax_mass.set_ylim(1e-2, None)
ax_mass.legend(frameon=False)

t_seed = np.repeat(time, ak.to_numpy(ak.num(seeds)))
dots = ax_orbit.scatter(
    t_seed,
    ak.to_numpy(ak.flatten(seeds.a)),
    c=np.log10(ak.to_numpy(ak.flatten(seeds.mass)) / m_phobos),
    s=4,
    cmap="viridis",
    vmin=-4,
    vmax=3,
)
fig.colorbar(dots, ax=ax_orbit, label="log$_{10}$ mass (Phobos masses)")
limits = {"rigid Roche limit": rigid_roche, "fluid Roche limit": fluid_roche, "synchronous orbit": synchronous}
for name, radius in limits.items():
    ax_orbit.axhline(radius, color="0.4", ls="--", lw=1, zorder=0)
    ax_orbit.text(1, radius, name, va="bottom", color="0.3", fontsize=8, bbox={"fc": "white", "ec": "none", "pad": 1})
ax_orbit.set(xlabel="Time (Myr)", ylabel="Semimajor axis (Mars radii)", ylim=(1.5, 6.6), xlim=(0, 100))
for ax in (ax_mass, ax_orbit):
    ax.spines[["top", "right"]].set_visible(False)

# %%
# The cycle in motion
# -------------------
# The surface density of the ring and the moons above it, each frame 250,000 years apart. A moon's dot has an area
# proportional to its mass.
fig_anim, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
(profile,) = ax.semilogy(r_bin[0], sigma_si[0], color="#c1440e", lw=2)
moons = ax.scatter([], [], s=[], color="#257de0", edgecolor="#142a43", zorder=3)
label = ax.text(0.98, 0.5, "", transform=ax.transAxes, ha="right", va="center", fontsize=12)
for name, radius in limits.items():
    ax.axvline(radius, color="0.4", ls="--", lw=1)
    ax.text(radius, 2e7, name.replace(" ", "\n", 1), ha="center", va="bottom", color="0.3", fontsize=8)
ax.set(xlabel="Distance from Mars (Mars radii)", ylabel="Surface density (kg/m²)", xlim=(1, 6.6), ylim=(1e-1, 1e9))
moon_height = 3e6  # where the moons are drawn, above the ring
seed_a = [ak.to_numpy(a) for a in seeds.a]
seed_mass = [ak.to_numpy(m) / m_phobos for m in seeds.mass]


def draw(k):
    profile.set_data(r_bin[k], np.maximum(sigma_si[k], 1e-3))
    moons.set_offsets(np.column_stack([seed_a[k], np.full_like(seed_a[k], moon_height)]))
    moons.set_sizes(np.clip(20 * seed_mass[k], 2, 400))
    label.set_text(f"{time[k]:5.1f} Myr")
    return profile, moons, label


animation = FuncAnimation(fig_anim, draw, frames=len(time), interval=50, blit=True)
plt.show()
workdir.cleanup()
