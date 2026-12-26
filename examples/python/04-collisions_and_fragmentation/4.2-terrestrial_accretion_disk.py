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
    # :func:`swiftest.visualize.element_scatter` plots two orbital elements of the massive bodies at a frame, coloured by
    # each body's origin (initial conditions, or the regime of the collision that made it, from the body registry
    # ``sim.bodies``) and with marker areas proportional to mass. Frame 0 is the initial disk.
    final = sim.frames[-1]
    el = final.pl.xv2el()
    a = ak.to_numpy(el.a)
    e = ak.to_numpy(el.e)
    disk = (a > 0) & (a < 3.0)  # the terrestrial zone, without the Sun and the giant planets
    el0 = sim.frames[0].pl.xv2el()
    a0, e0 = ak.to_numpy(el0.a), ak.to_numpy(el0.e)
    disk0 = (a0 > 0) & (a0 < 3.0)
    t_end = (float(final.time) * u.yr).to(u.kyr)
    print(f"Initial disk bodies (a < 3 AU) : {disk0.sum()}, RMS e = {np.sqrt(np.mean(e0[disk0] ** 2)):.4f}")
    print(f"Final disk bodies   (a < 3 AU) : {disk.sum()}, RMS e = {np.sqrt(np.mean(e[disk] ** 2)):.4f}")
    print(f"Collisions recorded            : {len(sim.collision_tree)}")

    # %%
    # The stirred disk
    # ----------------
    # The embryos stir the planetesimals, and Jupiter and Saturn excite the outer disk through their secular and
    # mean-motion resonances. Collisions merge bodies and break some of them up.
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2), sharex=True, sharey="row", layout="constrained")
    limits = {"e": (0.0, 0.25), "inc": (0.0, 8.0)}
    for col, (frame, label) in enumerate([(0, "Initial disk"), (-1, f"After {t_end:.0f}")]):
        for row, y in enumerate(("e", "inc")):
            swiftest.visualize.element_scatter(
                sim, "a", y, frame=frame, xlim=(0.2, 2.6), ylim=limits[y], legend=(row, col) == (0, 1), ax=axes[row, col]
            )
        axes[0, col].set_title(label)
    for ax in axes.flat:
        ax.label_outer()
        ax.grid(alpha=0.25)

    # %%
    # The disk in motion
    # ------------------
    # Eccentricity against semimajor axis, a frame every thousand years. The animation holds the data it draws, so it
    # can be shown after the run's directory is gone.
    fig_anim, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    ax.grid(alpha=0.25)
    animation = swiftest.visualize.element_scatter(
        sim, "a", "e", animate=True, xlim=(0.2, 2.6), ylim=(0.0, 0.25), time_unit=u.kyr, ax=ax
    )

plt.show()
