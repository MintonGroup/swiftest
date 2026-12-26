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
of :meth:`~swiftest.Simulation.add_ring`). Uranus's tides use :math:`k_2 = 0.104` and :math:`Q = 3000`. The full setup
is in ``examples/standalone/Ringmoons/Hesselbrock_and_Minton_2019_Origin_of_Miranda``.

.. [#hm2019] Hesselbrock, A. J. & Minton, D. A. (2019). Three dynamical evolution regimes for coupled ring-satellite
   systems and implications for the formation of the Uranian satellite Miranda. The Astronomical Journal 157, 30.
   `doi:10.3847/1538-3881/aaf23a <https://doi.org/10.3847/1538-3881/aaf23a>`_
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation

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
    ringmoons=True,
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
r_p = (100.0 * u.m).to_value(uranus_radius)  # ring particle radius
rho_p = (1200.0 * u.kg / u.m**3).to_value(uranus_mass / uranus_radius**3)  # ring particle density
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
sim.add_ring(
    r_p=r_p,
    m_p=4.0 / 3.0 * np.pi * r_p**3 * rho_p,
    mass_distribution={"type": "powerlaw", "sigma0": sigma0, "alpha": -3.0, "nbins": 256},
)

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
ring = sim.ring
time = (ak.to_numpy(frames.time) * u.yr).to_value(u.Myr)
seeds = frames.seed[frames.seed.mass > 1e-4 * m_miranda]

r_bin = ring.r.values
sigma = ring.sigma.values
sigma_si = (sigma * uranus_mass / uranus_radius**2).to_value(u.kg / u.m**2)
ring_mass = np.sum(2 * np.pi * r_bin * np.gradient(r_bin, axis=1) * sigma, axis=1)
moon_mass = ak.to_numpy(ak.sum(seeds.mass, axis=1))
final = np.argmax(ak.to_numpy(seeds.mass[-1]))
print(f"Ring mass: {ring_mass[0] / m_miranda:.2f} Miranda masses at the start, {ring_mass[-1] / m_miranda:.2g} at the end")
print(
    f"Largest moon at 4.5 Gyr: {seeds.mass[-1][final] / m_miranda:.2f} Miranda masses at "
    f"{seeds.a[-1][final]:.2f} Uranus radii"
)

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
# The surface density of the ring and the moons above it. Frames are spaced evenly in the logarithm of time, so the
# first million years move as fast as the last billion. A moon's dot has an area proportional to its mass.
fig_anim, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
(profile,) = ax.semilogy(r_bin[0], sigma_si[0], color="#c1440e", lw=2)
moons = ax.scatter([], [], s=[], color="#257de0", edgecolor="#142a43", zorder=3)
label = ax.text(0.98, 0.5, "", transform=ax.transAxes, ha="right", va="center", fontsize=12)
for name, radius in limits.items():
    ax.axvline(radius, color="0.4", ls="--", lw=1)
    ax.text(radius, 3e6, name.replace(" ", "\n", 1), ha="center", va="bottom", color="0.3", fontsize=8)
ax.set(xlabel="Distance from Uranus (Uranus radii)", ylabel="Surface density (kg/m²)", xlim=(1, 5.6), ylim=(1e-1, 1e8))
moon_height = 5e5  # where the moons are drawn, above the ring
seed_a = [ak.to_numpy(a) for a in seeds.a]
seed_mass = [ak.to_numpy(m) / m_miranda for m in seeds.mass]
steps = np.unique(np.geomspace(1, len(time) - 1, 240).astype(int))


def draw(k):
    profile.set_data(r_bin[k], np.maximum(sigma_si[k], 1e-3))
    moons.set_offsets(np.column_stack([seed_a[k], np.full_like(seed_a[k], moon_height)]))
    moons.set_sizes(np.clip(300 * seed_mass[k], 2, 400))
    label.set_text(f"{time[k]:6.0f} Myr")
    return profile, moons, label


animation = FuncAnimation(fig_anim, draw, frames=steps, interval=50, blit=True)
plt.show()
workdir.cleanup()
