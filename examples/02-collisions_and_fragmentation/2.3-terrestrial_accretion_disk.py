"""
Terrestrial Accretion Disk with SyMBA and Fraggle (Chambers 2013)
=================================================================

This example builds the classic terrestrial planet formation disk from Chambers (2013) — 14
Mars-sized planetary embryos and 140 smaller planetesimals distributed across 0.3–2.0 AU with a
broken power-law surface density profile alongside the giant planets — and integrates the early
dynamical excitation and collisional evolution using ``symba`` with ``collision_model="fraggle"``.
"""

import tempfile

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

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
    dens = 3000.0 * sim.KG2MU / sim.M2DU**3
    rot0 = 1e-6 / sim.TU2S

    esigma = 0.01
    isigma = np.rad2deg(0.5 * esigma)

    # Planetary embryos
    m_b = mb * (1.0 + rng.uniform(-1e-6, 1e-6, nb))
    r_b = (3.0 * m_b / (4.0 * np.pi * dens)) ** (1.0 / 3.0)
    sim.add_body(
        name=[f"Embryo_{i:02d}" for i in range(nb)],
        a=sample_chambers_a(nb, rng),
        e=rng.rayleigh(scale=esigma, size=nb),
        inc=rng.rayleigh(scale=isigma, size=nb),
        capom=rng.uniform(0.0, 360.0, nb),
        omega=rng.uniform(0.0, 360.0, nb),
        capm=rng.uniform(0.0, 360.0, nb),
        mass=m_b,
        radius=r_b,
        Ip=np.full((nb, 3), 0.4),
        rot=np.full((nb, 3), rot0),
    )

    # Planetesimals
    m_s = ms * (1.0 + rng.uniform(-1e-6, 1e-6, ns))
    r_s = (3.0 * m_s / (4.0 * np.pi * dens)) ** (1.0 / 3.0)
    sim.add_body(
        name=[f"Planetesimal_{i:03d}" for i in range(ns)],
        a=sample_chambers_a(ns, rng),
        e=rng.rayleigh(scale=esigma, size=ns),
        inc=rng.rayleigh(scale=isigma, size=ns),
        capom=rng.uniform(0.0, 360.0, ns),
        omega=rng.uniform(0.0, 360.0, ns),
        capm=rng.uniform(0.0, 360.0, ns),
        mass=m_s,
        radius=r_s,
        Ip=np.full((ns, 3), 0.4),
        rot=np.full((ns, 3), rot0),
    )

    # %%
    # Integrate the Early Dynamical Excitation Phase
    # ----------------------------------------------
    # For gallery speed we integrate 500 years (dt ~ 6 days), enough to observe gravitational
    # stirring of the planetesimal swarm by embryos and Jupiter.

    sim.run(
        tstart=0.0,
        tstop=500.0,
        dt=6.0 / 365.25,
        tstep_out=50.0,
        dump_cadence=0,
        mtiny=0.5 * ms,
        minimum_fragment_mass=1e-4 * ms,
        nfrag_reduction=30.0,
    )

    frames = sim.frames
    el_init = frames.pl[0].xv2el()
    el_final = frames.pl[-1].xv2el()

    a0, e0, inc0 = ak.to_numpy(el_init.a), ak.to_numpy(el_init.e), ak.to_numpy(el_init.inc)
    r0 = ak.to_numpy(frames.pl[0].radius)

    a1, e1, inc1 = ak.to_numpy(el_final.a), ak.to_numpy(el_final.e), ak.to_numpy(el_final.inc)
    r1 = ak.to_numpy(frames.pl[-1].radius)

    # Restrict to the terrestrial zone (a < 3 AU)
    m0 = a0 < 3.0
    m1 = a1 < 3.0
    a0, e0, inc0, r0 = a0[m0], e0[m0], inc0[m0], r0[m0]
    a1, e1, inc1, r1 = a1[m1], e1[m1], inc1[m1], r1[m1]

    print(f"Initial disk bodies (a < 3 AU) : {len(a0)}, RMS e = {np.sqrt(np.mean(e0**2)):.4f}")
    print(f"Final disk bodies   (a < 3 AU) : {len(a1)}, RMS e = {np.sqrt(np.mean(e1**2)):.4f}")
    print(f"Collisions recorded            : {len(sim.collision_tree)}")

# %%
# Compare Initial vs. Stirred Planetesimal Disk
# ---------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2), sharex=True, constrained_layout=True)

r_thresh = 2.0e-5  # AU separates embryos from planetesimals


def plot_disk(ax_e, ax_i, a_arr, e_arr, i_arr, r_arr, title_prefix):
    is_emb = r_arr >= r_thresh
    s_plan = np.clip(r_arr[~is_emb] * 1.4e6, 8.0, 45.0)
    s_emb = np.clip(r_arr[is_emb] * 3.5e6, 55.0, 180.0)

    ax_e.scatter(a_arr[~is_emb], e_arr[~is_emb], s=s_plan, color="#1f77b4", alpha=0.65, label="Planetesimals")
    ax_e.scatter(a_arr[is_emb], e_arr[is_emb], s=s_emb, color="#d62728", edgecolor="black", lw=0.7, zorder=5, label="Embryos")
    ax_e.set_ylim(0.0, 0.065)
    ax_e.set_title(f"{title_prefix}: Eccentricity")
    ax_e.grid(alpha=0.25)

    ax_i.scatter(a_arr[~is_emb], i_arr[~is_emb], s=s_plan, color="#1f77b4", alpha=0.65)
    ax_i.scatter(a_arr[is_emb], i_arr[is_emb], s=s_emb, color="#d62728", edgecolor="black", lw=0.7, zorder=5)
    ax_i.set_xlim(0.2, 2.3)
    ax_i.set_ylim(0.0, 1.8)
    ax_i.set_xlabel("Semi-major Axis $a$ (AU)")
    ax_i.set_title(f"{title_prefix}: Inclination")
    ax_i.grid(alpha=0.25)


plot_disk(axes[0, 0], axes[1, 0], a0, e0, inc0, r0, "Initial Disk ($t = 0$ yr)")
plot_disk(axes[0, 1], axes[1, 1], a1, e1, inc1, r1, "Evolved Disk ($t = 500$ yr)")

axes[0, 0].set_ylabel("Eccentricity $e$")
axes[1, 0].set_ylabel("Inclination $i$ (deg)")
axes[0, 0].legend(loc="upper right", frameon=True)

plt.show()
