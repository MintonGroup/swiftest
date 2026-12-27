r"""
A Ring Origin for Miranda
=========================

Hesselbrock & Minton (2019) [#hm2019]_ found that a ring-satellite system evolves in one of three regimes, depending on
where the fluid Roche limit lies relative to synchronous orbit and on the strength of the planet's tides. Around Mars
(:doc:`5.2-mars_ring_cycle`) the Roche limit is inside synchronous orbit, so tides pull the moons that form at the
ring's edge back toward the planet. Around Uranus the two radii almost coincide. Moons that form at the ring's edge can
cross synchronous orbit, and tides then push them outward instead. Hesselbrock & Minton proposed that Miranda formed in
this way from an ancient ring, which is why it is the innermost of the major moons of Uranus and the least massive.

This example uses their ring: particles with Miranda's density of 1200 kg/m³, holding :math:`3 \times 10^{20}` kg, with
a surface density falling as :math:`r^{-3}` from the top of Uranus's atmosphere to the fluid Roche limit (the default
of :meth:`~swiftest.Simulation.add_ring`). Uranus's tides use :math:`k_2 = 0.104` and :math:`Q = 3000`.

.. [#hm2019] Hesselbrock, A. J. & Minton, D. A. (2019). Three dynamical evolution regimes for coupled ring-satellite
   systems and implications for the formation of the Uranian satellite Miranda. The Astronomical Journal 157, 30.
   `doi:10.3847/1538-3881/aaf23a <https://doi.org/10.3847/1538-3881/aaf23a>`_
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Uranus and its ring
# -------------------
# Uranus's mass and radius are the units of mass and distance. The catalogue gives Uranus's spin axis, which
# ``align_to_central_body_rotation`` turns to :math:`z`, so that the ring lies in Uranus's equator.
uranus = swiftest.get_solar_system_body("Uranus")
uranus_mass = u.def_unit("M_Uranus", uranus["mass"] * u.kg)
uranus_radius = u.def_unit("R_Uranus", uranus["radius"] * u.m)
workdir = tempfile.TemporaryDirectory()
sim = swiftest.Simulation(
    simdir=workdir.name,
    extensions=["ringmoons"],
    MU=uranus_mass,
    DU=uranus_radius,
    TU="y",
    tide_model="CONSTANT_Q",
    verbose=False,
)
sim.add_solar_system_body("Uranus", align_to_central_body_rotation=True)
sim.modify_body(name="Uranus", k2=0.104, Q=3000.0)

# %%
# The rigid and fluid Roche limits depend on the density of Uranus relative to that of the ring particles. Synchronous
# orbit is where a moon's orbital period equals Uranus's day.
# The ring's grid and particles are settings of the Ringmoons extension
sim.ringmoons.set_parameter(nbins=256, particle_radius=100.0 * u.m, particle_density=1200.0 * u.kg / u.m**3)
rho_p = sim.ringmoons.get_parameter("particle_density")["RINGMOONS_PARTICLE_DENSITY"]  # in Uranus units
rho_uranus = 1.0 / (4.0 / 3.0 * np.pi)  # Uranus's density in these units
rigid_roche = 1.44 * (rho_uranus / rho_p) ** (1 / 3)
fluid_roche = 2.456 * (rho_uranus / rho_p) ** (1 / 3)
spin_rate = np.deg2rad(np.linalg.norm(sim.init_cond.rot.sel(name="Uranus").squeeze().values))  # rad/y
synchronous = (sim.GU / spin_rate**2) ** (1 / 3)
a_miranda = 5.13  # Miranda's semimajor axis (Uranus radii)
print(f"Rigid Roche limit {rigid_roche:.2f}, fluid Roche limit {fluid_roche:.2f}, synchronous orbit {synchronous:.2f}")

# %%
# The surface density :math:`\sigma_0 (r / R_U)^{-3}` holds the ring's mass between its inner edge, at 0.99 Uranus
# radii, and the fluid Roche limit.
r_inner = 0.99
ring_mass0 = (3.0e20 * u.kg).to_value(uranus_mass)
sigma0 = ring_mass0 / (2 * np.pi * (1 / r_inner - 1 / fluid_roche))
sim.add_ring(mass_distribution={"type": "powerlaw", "sigma0": sigma0, "alpha": -3.0})

# %%
# The age of the Solar System
# ---------------------------
# A step of :math:`10^5` years and 256 radial bins, with a frame every million years. The run to 4.5 billion years takes
# about five minutes.
sim.run(tstop=4.5e9, dt=1.0e5, tstep_out=1.0e6)

# %%
# Masses are given in units of the mass of Miranda.
m_miranda = (6.59e19 * u.kg).to_value(uranus_mass)
frames = sim.frames
time = (ak.to_numpy(frames.time) * u.yr).to_value(u.Myr)
seeds = frames.seed[frames.seed.mass > 1e-4 * m_miranda]

ring_mass = swiftest.visualize.ring_mass(sim)  # in the simulation's mass unit
moon_mass = ak.to_numpy(ak.sum(seeds.mass, axis=1))
final = np.argmax(ak.to_numpy(seeds.mass[-1]))
print(f"Ring mass: {ring_mass[0] / m_miranda:.2f} Miranda masses at the start, {ring_mass[-1] / m_miranda:.2g} at the end")
print(f"Largest moon at 4.5 Gyr: {seeds.mass[-1][final] / m_miranda:.2f} Miranda masses at {seeds.a[-1][final]:.2f} Uranus radii")

# %%
# Moons that escape
# -----------------
# Within a few million years the ring has built a crowd of small moons at its edge. The ones that grow fastest cross
# synchronous orbit, where Uranus's tides begin to push them outward, and the largest of them merge into a single moon
# of nearly Miranda's mass. The moons left inside synchronous orbit are held between the ring and synchronous orbit,
# where the ring's push and Uranus's tides nearly balance, and the ring keeps feeding small moons at its edge, but none
# of them escapes. Over billions of years the escaped moon spirals out toward Miranda's orbit. A logarithmic time axis shows both the rapid early evolution and the slow tidal
# migration.
fig, (ax_mass, ax_orbit) = plt.subplots(2, 1, figsize=(8, 7), sharex=True, layout="constrained")
show = time > 0
ax_mass.loglog(time[show], ring_mass[show] / m_miranda, color="#c1440e", lw=2, label="Ring")
ax_mass.loglog(time[show], moon_mass[show] / m_miranda, color="#257de0", lw=2, label="Moons")
ax_mass.set_ylabel("Mass (Miranda masses)")
ax_mass.set_ylim(1e-3, 10)
ax_mass.legend(frameon=False)

t_seed = np.repeat(time, ak.to_numpy(ak.num(seeds)))
dots = ax_orbit.scatter(
    t_seed,
    ak.to_numpy(ak.flatten(seeds.a)),
    c=np.log10(ak.to_numpy(ak.flatten(seeds.mass)) / m_miranda),
    s=4,
    cmap="viridis",
    vmin=-4,
    vmax=0,
)
fig.colorbar(dots, ax=ax_orbit, label="log$_{10}$ mass (Miranda masses)")
limits = {
    "rigid Roche limit": rigid_roche,
    "fluid Roche limit": fluid_roche,
    "synchronous orbit": synchronous,
    "Miranda": a_miranda,
}
for name, radius in limits.items():
    ax_orbit.axhline(radius, color="0.4", ls="--", lw=1, zorder=0)
    ax_orbit.text(time[1], radius, name, va="bottom", color="0.3", fontsize=8, bbox={"fc": "white", "ec": "none", "pad": 1})
ax_orbit.set(xlabel="Time (Myr)", ylabel="Semimajor axis (Uranus radii)", ylim=(1.0, 5.6), xlim=(time[1], time[-1]))
ax_orbit.set_xscale("log")
for ax in (ax_mass, ax_orbit):
    ax.spines[["top", "right"]].set_visible(False)

# %%
# The ring and its moons in motion
# --------------------------------
# The surface density of the ring and, against the right-hand axis, the mass of each moon at its semimajor axis, from
# :func:`swiftest.visualize.ring_animation`. Frames are spaced evenly in the logarithm of time, so the first million
# years move as fast as the last billion.
miranda_mass = u.def_unit("M_Miranda", 6.59e19 * u.kg)
animation = swiftest.visualize.ring_animation(
    sim,
    frames=np.unique(np.geomspace(1, len(time) - 1, 240).astype(int)),
    markers=limits,
    seed_min_mass=1e-4 * m_miranda,
    mass_unit=miranda_mass,
    mass_ylim=(1e-4, 3.0),
    xlim=(1, 5.6),
    ylim=(1e-1, 1e8),
    time_unit=u.Myr,
)
plt.show()
workdir.cleanup()
