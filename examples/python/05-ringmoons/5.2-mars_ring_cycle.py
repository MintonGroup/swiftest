r"""
The Mars Ring-Moon Cycle
========================

Hesselbrock & Minton (2017) [#hm2017]_ proposed that Phobos is the latest of several generations of moons that formed
from a ring around Mars and fell back into it. A massive ring spreads viscously. The material that spreads past the
fluid Roche limit gathers into moons, which the ring pushes outward. Mars's tides pull every moon inside synchronous
orbit back toward the planet, and a moon that crosses the rigid Roche limit is torn apart into a new, less massive ring.
Each cycle loses mass to Mars, so each generation of moons is smaller than the last.

This example follows the start of that cycle with the Ringmoons extension, using the initial ring of Hesselbrock &
Minton: 0.25 m particles of density 1500 kg/m³, with a surface density falling as :math:`r^{-8}` from
:math:`1.05 \times 10^7` kg/m² at Mars's surface. The ring extends to the fluid Roche limit, the default of
:meth:`~swiftest.Simulation.add_ring`, rather than to the orbit of Deimos. Satellites are tracked as *seeds*, which
move only in semimajor axis and mass.

.. [#hm2017] Hesselbrock, A. J. & Minton, D. A. (2017). An ongoing satellite-ring cycle of Mars and the origins of
   Phobos and Deimos. Nature Geoscience 10, 266-269. `doi:10.1038/ngeo2916 <https://doi.org/10.1038/ngeo2916>`_
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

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
    extensions=["ringmoons"],
    MU=mars_mass,
    DU=mars_radius,
    TU="y",
    tide_model="CONSTANT_Q",
    verbose=False,
)
sim.add_solar_system_body("Mars", align_to_central_body_rotation=True)
sim.modify_body(name="Mars", k2=0.164, Q=99.5)

# The ring's grid and particles are settings of the Ringmoons extension; add_ring fills the grid with the ring's initial
# surface density. Left unset, the grid runs from just inside Mars's surface to 1.2 times the fluid Roche limit.
sim.ringmoons.set_parameter(nbins=256, particle_radius=0.25 * u.m, particle_density=1500.0 * u.kg / u.m**3)
sim.add_ring(
    mass_distribution={
        "type": "powerlaw",
        "sigma0": 1.05e7 * u.kg / u.m**2,  # surface density at Mars's surface
        "alpha": -8.0,
    },
)
rho_p = sim.ringmoons.get_parameter("particle_density")["RINGMOONS_PARTICLE_DENSITY"]  # in Mars masses / Mars radii^3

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
time = (ak.to_numpy(frames.time) * u.yr).to_value(u.Myr)
seeds = frames.seed[frames.seed.mass > 1e-6 * m_phobos]

ring_mass = swiftest.visualize.ring_mass(sim)  # in the simulation's mass unit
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
# :func:`swiftest.visualize.ring_animation` draws the surface density of the ring and, against the right-hand axis,
# the mass of each moon at its semimajor axis, each frame 250,000 years apart.
phobos_mass = u.def_unit("M_Phobos", 1.0659e16 * u.kg)
animation = swiftest.visualize.ring_animation(
    sim,
    markers=limits,
    seed_min_mass=1e-6 * m_phobos,
    mass_unit=phobos_mass,
    mass_ylim=(1e-4, 2e3),
    xlim=(1, 6.6),
    ylim=(1e-1, 1e9),
    time_unit=u.Myr,
)
plt.show()
workdir.cleanup()
