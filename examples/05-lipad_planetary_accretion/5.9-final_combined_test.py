r"""
The Final Combined Test
=======================

This example repeats the last test of Levison, Duncan & Thommes (2012, Section 3.7), which is the final test of the
Eulerian coagulation code of Morbidelli et al. (2009, MBNL09). :math:`8.3 \times 10^8` planetesimals of
:math:`4.8 \times 10^{18}` g, about 0.67 Earth masses in all, lie between 0.915 and 1.085 AU, inside a gas disk with
midplane density :math:`1.18 \times 10^{-9}` g/cm\ :sup:`3` at 1 AU falling off as :math:`r^{-2.25}` and scale height
0.05 AU at 1 AU. As in the paper, 1000 tracers stand for the planetesimals, there are 20 size bins, and the smallest
fragment is 10 m in radius. Every process is on (gas drag, collisional damping, viscous stirring, dynamical friction,
growth and fragmentation, promotion to sub-embryos, and their accretion of tracers) except the migration of
sub-embryos, which the paper also turned off.

The paper gives neither the density of the planetesimals nor their initial eccentricities and inclinations. Here the
density is 2 g/cm\ :sup:`3`, and the rms eccentricity is twice the rms inclination and equal to twice the reduced Hill
radius of a planetesimal, as in Kokubo & Ida (2000).

The cumulative number of planetesimals, :math:`N(>m)`, is compared with Figure 14 of the paper. That figure shows
both the result of MBNL09's code and that of the original LIPAD. A tracer counts the planetesimals it stands for, and
a sub-embryo counts one. The run takes about an hour.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Units and the Planetesimals
# ---------------------------
# Units are AU, solar masses and years.

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 2.0 * AU_CM**3 / MSUN_G  # 2 g/cm^3
NREAL, MPS, NTRACER = 8.3e8, 4.8e18 / MSUN_G, 1000
SNAPSHOTS = [1000, 5000, 10000, 50000]
MTOT = NREAL * MPS
MTR = MTOT / NTRACER
print(f"Total mass {MTOT / 3.0034896e-6:.3f} Earth masses; each tracer stands for {NREAL / NTRACER:.2e} planetesimals")

# %%
# The LIPAD Run
# -------------
# Tracers sit just below ``gmtiny``, so a tracer whose planetesimals reach its whole mass is promoted to a sub-embryo.
# ``mass_embryo`` is set high so that every body that grows stays a sub-embryo, as in the paper.

rng = np.random.default_rng(1)
hill = (2 * MPS / 3) ** (1 / 3)  # reduced Hill radius of a planetesimal
with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=SNAPSHOTS[-1],
        dt=0.02,
        tstep_out=1000.0,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[1, 2],  # the statistical processes are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_parameter(gmtiny=sim.GU * MTR * (1 + 1e-7))
    sim.set_lipad(
        mass_embryo=1e-3,
        density_ps=RHO,
        radius_frag_min=10e2 / AU_CM,  # 10 m
        migration=False,
        gas_density0=1.18e-9 * AU_CM**3 / MSUN_G,
        gas_density_index=2.25,
        gas_scale_height0=0.05,
        gas_flare=1.25,
        rmin_disk=0.8,
        rmax_disk=1.2,
        nbin_r=40,
        nbin_s=20,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{i:04d}" for i in range(NTRACER)],
        a=rng.uniform(0.915, 1.085, NTRACER),
        e=rng.rayleigh(2 * hill / np.sqrt(2), NTRACER),
        inc=np.rad2deg(rng.rayleigh(hill / np.sqrt(2), NTRACER)),
        capom=rng.uniform(0, 360, NTRACER),
        omega=rng.uniform(0, 360, NTRACER),
        capm=rng.uniform(0, 360, NTRACER),
        mass=np.full(NTRACER, MTR),
        radius=np.full(NTRACER, (3 * MTR / (4 * np.pi * RHO)) ** (1 / 3)),
        mass_ps=np.full(NTRACER, MPS),
    )
    sim.run()
    data = sim.to_xarray("data")
    t_out = data.time.values
    mass_out = data.mass.values
    mps_out = data.mass_ps.values
    gm_out = data.Gmass.values
    gmtiny = sim.param["GMTINY"]
    is_cb = data.particle_type.values == "Central Body"


def cumulative(k):
    """Cumulative number of bodies N(>m) in output frame k: a tracer counts the planetesimals it stands for, and a
    sub-embryo counts one. The central body is left out.
    """
    ok = np.isfinite(mass_out[:, k]) & (mass_out[:, k] > 0) & ~is_cb
    sub = ok & (gm_out[:, k] >= gmtiny)
    m = np.where(sub, mass_out[:, k], mps_out[:, k])[ok] * MSUN_G
    num = np.where(sub, 1.0, mass_out[:, k] / mps_out[:, k])[ok]
    order = np.argsort(-m)
    return m[order], np.cumsum(num[order]), sub[ok][order]


# %%
# The Published Results
# ---------------------
# The cumulative distributions of MBNL09's code and of the original LIPAD, the red and black curves of Figure 14 of
# Levison et al. (2012), digitized from the figure (good to about 5% in m and N). Below the initial planetesimal mass
# only the main part of each curve was digitized.
# fmt: off
MBNL09_FIG14 = {
    1000: (
        [1.1e13, 1.7e13, 7.88e13, 2.59e14, 8.79e14, 2.63e15, 7.16e15, 1.78e16, 2.59e16, 3.77e16, 5.49e16, 7.99e16,
         1.16e17, 1.69e17, 2.47e17, 3.59e17, 5.23e17, 7.62e17, 1.11e18, 1.61e18, 2.35e18, 3.42e18, 6.02e18, 8.76e18,
         1.24e19, 1.64e19, 2.04e19, 2.54e19, 3.26e19, 4.06e19, 7.37e19, 8.89e19, 1.04e20, 1.18e20, 1.42e20, 1.56e20,
         1.72e20, 1.89e20, 2.07e20, 2.21e20, 2.5e20, 2.66e20, 3.02e20, 3.21e20, 3.31e20],
        [1.13e10, 7.02e9, 1.41e9, 5.57e8, 5.34e8, 5.57e8, 5.57e8, 5.45e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8,
         5.57e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8, 5.57e8, 1.72e8, 1.16e8,
         5.2e7, 2.92e7, 1.57e7, 8.66e6, 4.86e6, 2.62e6, 1.8e5, 7.11e4, 3.53e4, 1.75e4, 7.21e3, 3.58e3,
         1.64e3, 702, 278, 80.7, 20.3, 7.38, 2.75, 1.42, 1.33],
    ),
    5000: (
        [1.13e13, 1.64e13, 2.39e13, 3.48e13, 5.07e13, 7.39e13, 1.08e14, 1.57e14, 2.28e14, 3.32e14, 4.84e14, 7.04e14,
         1.06e15, 1.59e15, 2.32e15, 3.37e15, 4.91e15, 7.15e15, 1.04e16, 1.52e16, 2.21e16, 3.21e16, 4.68e16, 6.82e16,
         9.92e16, 1.45e17, 2.1e17, 3.06e17, 4.46e17, 6.5e17, 9.46e17, 1.38e18, 2.01e18, 2.92e18, 4.25e18, 6e18,
         8.74e18, 1.27e19, 1.85e19, 2.54e19, 3.69e19, 5.21e19, 7.59e19, 1.07e20, 1.56e20, 2.2e20, 3.11e20, 4.52e20,
         7.01e20, 1.12e21, 1.63e21, 2.38e21, 3.46e21, 5.04e21, 7.58e21, 1.1e22, 1.61e22, 2.41e22, 3.51e22, 5.28e22,
         7.69e22, 1.12e23, 1.68e23, 2.45e23, 3.25e23, 3.8e23, 4.17e23, 4.58e23, 4.88e23, 5.19e23],
        [3.73e10, 2.85e10, 2.05e10, 1.36e10, 8.99e9, 6.21e9, 4.28e9, 2.67e9, 1.92e9, 1.3e9, 8.94e8, 6.04e8,
         4.35e8, 3.39e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.39e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8,
         3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 3.46e8, 1.65e8,
         1.16e8, 6.94e7, 3.9e7, 2.1e7, 1.33e7, 7.04e6, 3.96e6, 2.18e6, 1.2e6, 6.45e5, 3.62e5, 2.16e5,
         9.68e4, 5.9e4, 3.75e4, 2.7e4, 1.86e4, 1.13e4, 7.52e3, 5.29e3, 3.58e3, 2.37e3, 1.78e3, 1.11e3,
         779, 537, 386, 236, 105, 47.2, 23.9, 5.89, 1.89, 1.48],
    ),
    10000: (
        [1.13e13, 1.75e13, 2.55e13, 3.84e13, 5.76e13, 8.39e13, 1.26e14, 1.84e14, 2.67e14, 3.89e14, 5.67e14, 8.26e14,
         1.2e15, 1.81e15, 2.63e15, 4.77e15, 8.65e15, 1.26e16, 2.14e16, 3.12e16, 4.55e16, 1.4e17, 2.04e17, 2.98e17,
         4.33e17, 6.31e17, 9.19e17, 1.34e18, 1.95e18, 2.84e18, 4.13e18, 6.21e18, 9.04e18, 1.32e19, 1.92e19, 2.79e19,
         4.06e19, 6.11e19, 8.35e19, 1.18e20, 1.72e20, 2.46e21, 3.58e21, 5.55e21, 8.88e21, 1.29e22, 1.88e22, 2.74e22,
         4.12e22, 6e22, 8.73e22, 2.17e23, 3.15e23, 4.59e23, 6.69e23, 9.74e23, 1.42e24, 2.06e24, 3.1e24, 4.38e24,
         4.81e24, 5.28e24],
        [1.71e11, 1.16e11, 8.5e10, 6.12e10, 4.31e10, 2.91e10, 2.09e10, 1.48e10, 1.11e10, 7.79e9, 5.48e9, 4.2e9,
         2.89e9, 2.04e9, 1.47e9, 6.56e8, 3.84e8, 2.94e8, 2.34e8, 2.34e8, 2.29e8, 2.39e8, 2.39e8, 2.39e8,
         2.39e8, 2.34e8, 2.39e8, 2.39e8, 2.39e8, 2.39e8, 2.39e8, 9.26e7, 8.89e7, 5.53e7, 3.11e7, 1.93e7,
         1.04e7, 5.85e6, 3.29e6, 1.84e6, 1.01e6, 2.29e4, 1.37e4, 7.52e3, 4.13e3, 2.91e3, 1.93e3, 1.2e3,
         863, 596, 465, 231, 177, 138, 110, 85.8, 84.1, 61.7, 40, 15.2, 4.32, 1.93],
    ),
    50000: (
        [1.15e14, 8.24e14, 1.2e15, 1.75e15, 2.54e15, 4.2e15, 6.11e15, 8.9e15, 1.3e16, 1.89e16, 2.84e16, 4.54e16,
         6.61e16, 9.62e16, 1.4e17, 2.04e17, 2.97e17, 4.32e17, 6.3e17, 9.17e17, 1.34e18, 1.94e18, 2.83e18, 4.12e18,
         6e18, 8.74e18, 1.27e19, 1.91e19, 2.79e19, 4.06e19, 6.29e19, 9.16e19, 6.58e20, 9.59e20, 1.4e21, 2.03e21, 1e22,
         1.51e22, 2.2e22, 3.2e22, 4.66e22, 6.78e22, 9.88e22, 1.85e23, 8.31e23, 1.21e24, 1.76e24, 2.57e24, 4.51e24,
         6.56e24, 9.56e24, 1.23e25, 1.31e25],
        [9.24e10, 1.7e10, 1.25e10, 7.95e9, 6.08e9, 3.41e9, 2.13e9, 1.44e9, 8.76e8, 5.57e8, 3.39e8, 2.54e8,
         2.07e8, 1.87e8, 1.65e8, 1.68e8, 1.65e8, 1.68e8, 1.65e8, 1.65e8, 1.65e8, 1.68e8, 1.68e8, 1.68e8,
         1.14e8, 7.23e7, 5.42e7, 3.11e7, 2.1e7, 1.33e7, 6.1e6, 3.64e6, 1.01e5, 6.03e4, 3.75e4, 2.48e4,
         4.05e3, 2.32e3, 1.42e3, 997, 674, 475, 348, 177, 63, 54.5, 52.3, 47.2, 41.7, 32.6, 21.6, 11.2, 10.7],
    ),
}
LIPAD_FIG14 = {
    1000: (
        [4.26e18, 6.02e18, 7.73e18, 1.13e19, 1.49e19, 1.86e19, 2.31e19, 3.16e19, 3.94e19, 4.75e19, 6.11e19, 8.89e19,
         1.14e20, 1.51e20, 2.21e20, 2.66e20, 3.11e20],
        [1.68e8, 8.36e7, 5.1e7, 2.86e7, 1.51e7, 8.48e6, 4.3e6, 2.13e6, 1.15e6, 6.19e5, 2.95e5, 2.08e5,
         8.92e4, 3.12e4, 2.11e4, 1.75e4, 9.82e3],
    ),
    5000: (
        [3.75e18, 5.13e18, 7.71e18, 1.12e19, 1.54e19, 2.24e19, 3.26e19, 4.46e19, 6.09e19, 8.33e19, 1.21e20, 1.51e20,
         2.13e20, 2.66e20, 3.2e20, 3.87e20, 5.63e20, 7.23e20, 1.05e21, 1.53e21, 2.23e21, 3.05e21, 4.45e21, 6.48e21,
         9.14e21, 1.33e22, 1.94e22, 2.82e22, 4.11e22, 5.98e22, 8.71e22, 1.23e23, 1.39e23, 1.79e23, 2.03e23, 2.53e23,
         3.57e23],
        [2.03e8, 1.07e8, 5.89e7, 4.5e7, 2.33e7, 1.28e7, 7.04e6, 3.96e6, 2.67e6, 1.47e6, 8.26e5, 6.45e5,
         3.62e5, 3.62e5, 2.03e5, 1.59e5, 9.1e4, 6.41e4, 3.53e4, 2.24e4, 1.26e4, 6.78e3, 4.05e3, 2.32e3,
         1.25e3, 828, 747, 634, 526, 403, 272, 141, 79, 43.5, 24.4, 10.9, 7.85],
    ),
    10000: (
        [6.84e14, 9.96e14, 1.45e15, 2.11e15, 3.08e15, 5.4e15, 7.87e15, 1.15e16, 1.67e16, 9.95e16, 1.45e17, 2.11e17,
         3.07e17, 4.47e17, 6.51e17, 9.48e17, 1.38e18, 2.01e18, 2.67e18, 3.88e18, 5.65e18, 8.23e18, 1.2e19, 1.75e19,
         2.39e19, 3.48e19, 5.06e19, 7.37e19, 1.07e20, 1.56e20, 2.28e20, 3.31e20, 4.68e20, 6.81e20, 9.92e20, 1.44e21,
         1.91e21, 2.7e21, 3.69e21, 5.05e21, 7.36e21, 1.04e22, 1.51e22, 2.2e22, 3.21e22, 4.67e22, 6.8e22, 9.9e22,
         1.44e23, 2.1e23, 3.06e23, 4.45e23, 6.48e23, 9.44e23, 1.37e24, 2e24, 2.65e24, 3.3e24, 4.81e24, 7e24, 9.28e24],
        [2.78e9, 2.61e9, 1.96e9, 1.41e9, 1.03e9, 7.13e8, 5.45e8, 3.84e8, 2.39e8, 2.16e8, 2.11e8, 2.07e8,
         1.99e8, 1.91e8, 1.83e8, 1.79e8, 1.68e8, 1.62e8, 1.68e8, 9.46e7, 6.94e7, 4.06e7, 2.92e7, 1.89e7,
         1.06e7, 5.85e6, 3.57e6, 2.05e6, 1.17e6, 6.58e5, 3.62e5, 2.16e5, 1.19e5, 8.21e4, 6.68e4, 3.6e4,
         1.94e4, 1.05e4, 5.87e3, 3.3e3, 1.89e3, 957, 660, 572, 505, 428, 356, 302, 221, 144, 95.1, 51.3, 33.9,
         24.9, 15.5, 9.07, 4.99, 2.69, 1.39, 1.25, 1.2],
    ),
    50000: (
        [4.07e13, 5.93e13, 8.64e13, 1.38e14, 2.01e14, 2.93e14, 4.27e14, 6.21e14, 9.05e14, 1.32e15, 1.92e15, 2.79e15,
         4.07e15, 5.92e15, 8.63e15, 1.26e16, 1.83e16, 2.66e16, 3.88e16, 5.65e16, 8.22e16, 4e18, 5.82e18, 8.47e18,
         1.23e19, 1.8e19, 2.62e19, 3.81e19, 5.55e19, 8.08e19, 1.18e20, 1.71e20, 2.49e20, 3.63e20, 5.29e20, 7.23e20,
         1.05e21, 1.53e21, 2.23e21, 3.25e21, 4.18e21, 5.37e21, 6.9e21, 8.86e21, 1.14e22, 1.37e22, 2e22, 2.91e22,
         4.24e22, 6.18e22, 8.99e22, 1.31e23, 1.91e23, 2.69e23, 3.92e23, 5.71e23, 8.31e23, 1.21e24, 1.76e24, 2.57e24,
         4.37e24, 6.36e24, 9.26e24, 1.35e25, 1.96e25, 2.86e25, 4.04e25, 5.52e25],
        [1.79e11, 1.61e11, 8.86e10, 6.12e10, 6.12e10, 4.78e10, 2.57e10, 1.6e10, 1.04e10, 6.88e9, 4.75e9, 2.84e9,
         1.73e9, 1.3e9, 8.76e8, 4.92e8, 3.32e8, 2.82e8, 1.91e8, 1.4e8, 1.07e8, 5.1e7, 4.15e7, 2.43e7,
         1.71e7, 1.36e7, 9.21e6, 5.85e6, 4.04e6, 2.36e6, 1.5e6, 9.15e5, 7.76e5, 4.93e5, 2.89e5, 1.56e5,
         9.48e4, 5.55e4, 3.91e4, 2.59e4, 1.45e4, 8.16e3, 4.13e3, 2.27e3, 1.2e3, 647, 485, 428, 371, 302, 261,
         204, 204, 112, 80.7, 56.8, 38.4, 27.1, 21.6, 17.2, 10.9, 6.52, 6.52, 4.79, 3.44, 2.33, 1.25, 1.2],
    ),
}
# fmt: on

# %%
# Results
# -------

fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex=True, sharey=True, constrained_layout=True)
for ax, t in zip(axes.flat, SNAPSHOTS, strict=True):
    k = int(np.argmin(np.abs(t_out - t)))
    m, n, sub = cumulative(k)
    ax.plot(*MBNL09_FIG14[t], "-", color="#d62728", lw=1.5, label="MBNL09 (LDT12 Fig. 14)")
    ax.plot(*LIPAD_FIG14[t], "--", color="0.45", lw=1.5, label="original LIPAD (LDT12 Fig. 14)")
    ax.step(m, n, where="post", color="k", lw=1.5, label="Swiftest LIPAD")
    ax.plot(m[sub], n[sub], "o", color="k", ms=4, label="sub-embryos")
    ax.axvline(MTR * MSUN_G, color="#17becf", lw=1.5, label="tracer mass (promotion)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e13, 1e27)
    ax.set_ylim(1, 1e12)
    ax.set_title(f"t = {t:,.0f} yr")
    ax.grid(alpha=0.25)
for ax in axes[1]:
    ax.set_xlabel("Mass (g)")
for ax in axes[:, 0]:
    ax.set_ylabel("N(>m)")
axes[0, 1].legend(loc="upper right")

for t in SNAPSHOTS:
    k = int(np.argmin(np.abs(t_out - t)))
    m, n, sub = cumulative(k)
    big = n[m >= 1e23][-1] if (m >= 1e23).any() else 0
    print(f"t = {t:6.0f} yr  sub-embryos {sub.sum():3d}  N(>1e23 g) {big:6.1f}  largest {m[0]:.2e} g")

# %%
# From 5000 years on the run follows the original LIPAD closely, including its departures from MBNL09: like the
# original, it has fewer bodies of :math:`10^{23}` to :math:`10^{24}` g than MBNL09 at 5000 and 10,000 years, and at
# 50,000 years its largest bodies, like the original's, are 4 to 5 times as massive as MBNL09's. In the first thousand
# years both LIPADs grow a tail of large planetesimals that MBNL09 does not, which the paper puts down to LIPAD's better
# velocity evolution; here the tail holds several times more bodies above :math:`10^{20}` g and reaches about four
# times higher in mass than in the original. The unstated initial eccentricities and inclinations are not the cause:
# stirring, collisional damping and gas drag bring the rms eccentricity to the same value within the first thousand
# years from starts twice as cold or four times as hot. The unstated density accounts for part of it (at
# 3 g/cm\ :sup:`3` the largest body at 1000 yr is half as massive), and the rest is not yet understood. The curves of
# a single run are noisy at the top, where they count a few bodies.
#
# References:
#
# - Kokubo, E., Ida, S., 2000. Formation of protoplanets from planetesimals in the solar nebula. Icarus 143, 15-27.
# - Levison, H. F., Duncan, M. J., Thommes, E., 2012. A Lagrangian integrator for planetary accretion and dynamics
#   (LIPAD). AJ 144, 119.
# - Morbidelli, A., Bottke, W. F., Nesvorny, D., Levison, H. F., 2009. Asteroids were born big. Icarus 204, 558-573.

plt.show()
