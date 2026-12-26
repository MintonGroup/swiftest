"""
Terrestrial Accretion Disk with SyMBA and Fraggle (Chambers 2013)
=================================================================

This example builds the classic terrestrial planet formation disk from Chambers (2013) — 14
Mars-sized planetary embryos and 140 smaller planetesimals distributed across 0.3–2.0 AU with a
broken power-law surface density profile alongside the giant planets — and follows the first 200,000 years of its
dynamical excitation and collisional evolution using ``symba`` with ``collision_model="fraggle"``. Chambers followed
the disk for 300 million years, until the planets had finished growing.
"""

import tempfile

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation

import swiftest

# %%
# Generate the Chambers (2013) Broken Power-Law Disk Profile
# ----------------------------------------------------------
# Following Chambers (2013) Section 2.1, the solid surface density declines linearly inward from
# 0.7 AU to 0 at 0.3 AU and falls as :math:`a^{-3/2}` from 0.7 AU to 2.0 AU.

rng = np.random.default_rng(seed=3031179)


def sample_chambers_a(n_bodies: int, rng: np.random.Generator) -> np.ndarray:
    """Rejection-sample semi-major axes from the Chambers (2013) 2-slope surface density profile."""
    r_inner, r_break, r_outer = 0.3, 0.7, 2.0
    slope1, slope2 = 1.0, -1.5
    y = np.ones(n_bodies)
    pdf = np.zeros(n_bodies)
    x = np.empty_like(y)
    while np.any(y > pdf):
        mask = y > pdf
        x = np.where(mask, rng.uniform(r_inner, r_outer, size=n_bodies), x)
        scale = np.where(x < r_break, 1.0, r_break ** (slope1 - slope2))
        slope = np.where(x < r_break, slope1 + 1.0, slope2 + 1.0)
        y = np.where(mask, rng.uniform(0.0, scale * r_break**slope, size=n_bodies), y)
        pdf = np.where(mask, scale * x**slope, pdf)
    return x


with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        compute_conservation_values=True,
        rotation=True,
        init_cond_format="EL",
        collision_model="fraggle",
        encounter_save="none",
        verbose=False,
    )

    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn", "Uranus", "Neptune"])

    nb, ns = 14, 140
    mb, ms = 2.8e-7, 2.8e-8  # Solar masses
    density = 3000.0  # kg/m^3

    esigma = 0.01
    isigma = np.rad2deg(0.5 * esigma)

    # Planetary embryos
    m_b = mb * (1.0 + rng.uniform(-1e-6, 1e-6, nb))
    sim.add_body(
        name=[f"Embryo_{i:02d}" for i in range(nb)],
        a=sample_chambers_a(nb, rng),
        e=rng.rayleigh(scale=esigma, size=nb),
        inc=rng.rayleigh(scale=isigma, size=nb),
        capom=rng.uniform(0.0, 360.0, nb),
        omega=rng.uniform(0.0, 360.0, nb),
        capm=rng.uniform(0.0, 360.0, nb),
        mass=m_b,
        density=np.full(nb, density) * u.kg / u.m**3,
    )

    # Planetesimals
    m_s = ms * (1.0 + rng.uniform(-1e-6, 1e-6, ns))
    sim.add_body(
        name=[f"Planetesimal_{i:03d}" for i in range(ns)],
        a=sample_chambers_a(ns, rng),
        e=rng.rayleigh(scale=esigma, size=ns),
        inc=rng.rayleigh(scale=isigma, size=ns),
        capom=rng.uniform(0.0, 360.0, ns),
        omega=rng.uniform(0.0, 360.0, ns),
        capm=rng.uniform(0.0, 360.0, ns),
        mass=m_s,
        density=np.full(ns, density) * u.kg / u.m**3,
    )

    # %%
    # Integrate the disk
    # ------------------
    # The step is Chambers's, 1/60 of a year (about 6 days), and a frame is saved every thousand years. Bodies lighter
    # than half a planetesimal do not interact with each other, and Fraggle makes no fragment smaller than
    # :math:`10^{-4}` of a planetesimal. The run takes about ten minutes.

    sim.run(
        tstart=0.0,
        tstop=2.0e5,
        dt=1.0 / 60.0,
        tstep_out=1000.0,
        mtiny=0.5 * ms,
        minimum_fragment_mass=1e-4 * ms,
        nfrag_reduction=30.0,
    )

    # %%
    # Each frame's bodies, with their osculating elements, and the origin of each body (initial conditions or the
    # outcome of the collision that made it) from the body registry, ``sim.bodies``.
    frames = sim.frames
    origin = dict(zip(ak.to_list(sim.bodies.id), ak.to_list(sim.bodies.origin_type), strict=True))
    time = (ak.to_numpy(frames.time) * u.yr).to_value(u.kyr)
    disk = []
    for pl in frames.pl:
        el = pl.xv2el()
        a, e, inc = ak.to_numpy(el.a), ak.to_numpy(el.e), ak.to_numpy(el.inc)
        keep = (a > 0) & (a < 3.0)  # the terrestrial zone, without the Sun and the giant planets
        kinds = np.array([origin[i] for i in ak.to_list(pl.id)])
        disk.append({"a": a[keep], "e": e[keep], "inc": inc[keep], "mass": ak.to_numpy(pl.mass)[keep], "origin": kinds[keep]})

    print(f"Initial disk bodies (a < 3 AU) : {len(disk[0]['a'])}, RMS e = {np.sqrt(np.mean(disk[0]['e'] ** 2)):.4f}")
    print(f"Final disk bodies   (a < 3 AU) : {len(disk[-1]['a'])}, RMS e = {np.sqrt(np.mean(disk[-1]['e'] ** 2)):.4f}")
    print(f"Collisions recorded            : {len(sim.collision_tree)}")

# %%
# The stirred disk
# ----------------
# The embryos stir the planetesimals, and Jupiter and Saturn excite the outer disk through their secular and mean-motion
# resonances. Collisions merge bodies and break some of them up; the colours give each body's origin. Marker areas are
# proportional to mass.
colors = {
    "Initial conditions": "0.25",
    "Merger": "#257de0",
    "Disruption": "#e0a100",
    "Supercatastrophic": "#e0247d",
    "Hit and run fragmentation": "#2ca02c",
}
m_scale = 60.0 / mb  # marker area of an embryo


def scatter_disk(ax, d, y):
    for kind, color in colors.items():
        sel = d["origin"] == kind
        ax.scatter(d["a"][sel], d[y][sel], s=np.maximum(m_scale * d["mass"][sel], 2.0), color=color, alpha=0.8, label=kind)


fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2), sharex=True, sharey="row", layout="constrained")
for col, (k, label) in enumerate([(0, "Initial disk"), (-1, f"After {time[-1]:.0f} kyr")]):
    scatter_disk(axes[0, col], disk[k], "e")
    scatter_disk(axes[1, col], disk[k], "inc")
    axes[0, col].set_title(label)
    axes[1, col].set_xlabel("Semimajor axis (AU)")
axes[0, 0].set(ylabel="Eccentricity", ylim=(0.0, 0.25))
axes[1, 0].set(ylabel="Inclination (deg)", ylim=(0.0, 8.0), xlim=(0.2, 2.6))
axes[0, 1].legend(loc="upper right", fontsize=8, markerscale=0.6)
for ax in axes.flat:
    ax.grid(alpha=0.25)

# %%
# The disk in motion
# ------------------
# Eccentricity against semimajor axis, a frame every thousand years.
fig_anim, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
artists = {kind: ax.scatter([], [], s=[], color=color, alpha=0.8, label=kind) for kind, color in colors.items()}
label = ax.text(0.5, 1.02, "", transform=ax.transAxes, ha="center", fontsize=11)
ax.set(xlabel="Semimajor axis (AU)", ylabel="Eccentricity", xlim=(0.2, 2.6), ylim=(0.0, 0.25))
ax.legend(loc="upper left", fontsize=8, markerscale=0.6)
ax.grid(alpha=0.25)


def draw(k):
    d = disk[k]
    for kind, scatter in artists.items():
        sel = d["origin"] == kind
        scatter.set_offsets(np.column_stack([d["a"][sel], d["e"][sel]]))
        scatter.set_sizes(np.maximum(m_scale * d["mass"][sel], 2.0))
    label.set_text(f"{time[k]:5.0f} kyr, {len(d['a'])} bodies")
    return (*artists.values(), label)


animation = FuncAnimation(fig_anim, draw, frames=len(time), interval=80, blit=True)
plt.show()
