r"""
Accretion with Velocity Evolution
=================================

This example repeats the accretion test of Levison, Duncan & Thommes (2012, Section 3.6), which follows Kokubo & Ida
(2000): 4000 bodies with masses between :math:`2 \times 10^{23}` and :math:`2 \times 10^{24}` g, in a narrow ring from
0.99 to 1.01 AU, grow by colliding with each other. Their number distribution in mass is a power law,
:math:`dN/dm \propto m^{-2.6}`, and their density is 2 g/cm\ :sup:`3`, so their radii run from 290 to 620 km as in the
paper's Figure 1. Here, as in the paper, 425 tracers of equal mass stand for the 4000 bodies, so each tracer stands for
2 to 20 of them, and everything is on: collisional damping, viscous stirring, dynamical friction and growth.

At these impact speeds the specific impact energy is a few thousandths of the disruption threshold :math:`Q^*_D`, so
collisions merge the bodies almost perfectly, as in the paper, where fragmentation was turned off. The paper does not
give the initial eccentricities and inclinations; here they follow Kokubo & Ida, with rms eccentricity twice the rms
inclination and equal to twice the reduced Hill radius of a body of the mean mass.

Growth goes through two phases. At first all the bodies are tracers, and the statistical routines alone evolve their
sizes and velocities. When the planetesimals of a tracer reach the tracer's whole mass, about
:math:`4 \times 10^{24}` g, the tracer stands for a single body and is promoted to a sub-embryo, which from then on
moves under SyMBA. A sub-embryo grows only by sweeping up whole tracers, so its mass is a multiple of the tracer mass,
and it no longer collides statistically with the tracers' planetesimals (Levison et al. 2012). Its velocities still feel
the tracers through dynamical friction and planetesimal-driven migration, and its own gravity stirs them.

The cumulative mass distribution is compared with the direct SyMBA integration of the 4000 bodies shown in Figure 12 of
the paper. The run takes about ten minutes.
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
MMIN, MMAX, SLOPE = 2e23 / MSUN_G, 2e24 / MSUN_G, 2.6  # mass range and dN/dm ~ m^-SLOPE
NBODY, NTRACER = 4000, 425
SNAPSHOTS = [0, 500, 5000, 10000]


def body_masses():
    """The masses of the 4000 bodies: the midpoints of 4000 equal steps in the cumulative number distribution."""
    u = (np.arange(NBODY) + 0.5) / NBODY
    p = 1 - SLOPE
    return (MMIN**p + u * (MMAX**p - MMIN**p)) ** (1 / p)


def tracer_planetesimals():
    """The planetesimal mass of each tracer: the midpoints of NTRACER equal steps in the cumulative mass distribution,
    so that each tracer carries the same mass.
    """
    u = (np.arange(NTRACER) + 0.5) / NTRACER
    p = 2 - SLOPE
    return (MMIN**p + u * (MMAX**p - MMIN**p)) ** (1 / p)


MTOT = body_masses().sum()
MTR = MTOT / NTRACER
print(f"Total mass {MTOT / 3.0034896e-6:.3f} Earth masses; tracer mass {MTR * MSUN_G:.2e} g")

# %%
# The LIPAD Run
# -------------
# Tracers sit just below ``gmtiny``, so a tracer whose planetesimals reach its whole mass is promoted to a sub-embryo.
# ``mass_embryo`` is set high so that, as in the paper, every body that grows stays a sub-embryo.

rng = np.random.default_rng(1)
hill = (2 * MTOT / NBODY / 3) ** (1 / 3)  # reduced Hill radius of a body of the mean mass
with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=SNAPSHOTS[-1],
        dt=0.01,
        tstep_out=100.0,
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
        rmin_disk=0.95,
        rmax_disk=1.05,
        nbin_r=20,
        nbin_s=20,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=[f"T{i:03d}" for i in range(NTRACER)],
        a=rng.uniform(0.99, 1.01, NTRACER),
        e=rng.rayleigh(2 * hill / np.sqrt(2), NTRACER),
        inc=np.rad2deg(rng.rayleigh(hill / np.sqrt(2), NTRACER)),
        capom=rng.uniform(0, 360, NTRACER),
        omega=rng.uniform(0, 360, NTRACER),
        capm=rng.uniform(0, 360, NTRACER),
        mass=np.full(NTRACER, MTR),
        radius=np.full(NTRACER, (3 * MTR / (4 * np.pi * RHO)) ** (1 / 3)),
        mass_ps=rng.permutation(tracer_planetesimals()),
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
# The Direct N-body Integration
# -----------------------------
# The cumulative mass distributions of the direct SyMBA integration of the 4000 bodies, the red curves of Figure 12 of
# Levison et al. (2012), digitized from the figure (good to about 5% in m and N).
# fmt: off
SYMBA_FIG12 = {
    500: (
        [2.00e23, 2.15e23, 2.31e23, 2.48e23, 2.66e23, 2.86e23, 3.08e23, 3.31e23, 3.56e23, 3.82e23, 4.11e23, 4.41e23,
         4.75e23, 5.10e23, 5.48e23, 5.89e23, 6.33e23, 6.81e23, 7.32e23, 7.86e23, 8.45e23, 9.08e23, 9.76e23, 1.05e24,
         1.13e24, 1.21e24, 1.29e24, 1.38e24, 1.46e24, 1.52e24, 1.59e24, 1.65e24, 1.73e24, 1.79e24, 1.84e24, 1.87e24,
         1.91e24, 1.95e24, 2.00e24, 2.07e24, 2.22e24, 2.39e24, 2.51e24, 2.62e24, 2.81e24, 3.02e24, 3.15e24, 3.23e24,
         3.33e24, 3.47e24, 3.66e24, 3.84e24, 4.08e24],
        [3910, 3540, 3210, 2860, 2550, 2280, 2020, 1820, 1600, 1430, 1270, 1140, 1000, 894, 798, 702, 609, 540, 472,
         418, 366, 304, 266, 227, 192, 166, 137, 113, 93.7, 77.9, 63.9, 53.1, 43.5, 35.4, 29.3, 23.8, 18.3, 14.7,
         12.0, 9.89, 8.83, 7.88, 6.55, 5.37, 4.56, 4.07, 3.27, 2.68, 2.23, 1.81, 1.51, 1.25, 1.05],
    ),
    5000: (
        [2.03e23, 2.18e23, 2.35e23, 2.52e23, 2.71e23, 2.92e23, 3.13e23, 3.37e23, 3.62e23, 3.89e23, 4.18e23, 4.50e23,
         4.83e23, 5.19e23, 5.58e23, 6.00e23, 6.45e23, 6.93e23, 7.45e23, 8.01e23, 8.60e23, 9.25e23, 9.94e23, 1.07e24,
         1.15e24, 1.23e24, 1.33e24, 1.42e24, 1.52e24, 1.63e24, 1.71e24, 1.78e24, 1.90e24, 2.05e24, 2.13e24, 2.29e24,
         2.42e24, 2.57e24, 2.66e24, 2.78e24, 2.85e24, 3.04e24, 3.27e24, 3.45e24, 3.71e24, 3.75e24, 3.84e24, 3.99e24,
         4.03e24, 4.11e24, 4.41e24, 4.75e24, 5.10e24, 5.48e24, 5.89e24, 6.33e24, 6.81e24, 6.85e24],
        [3620, 3270, 2920, 2630, 2330, 2110, 1880, 1690, 1520, 1370, 1240, 1110, 987, 907, 798, 723, 645, 580, 514,
         449, 401, 350, 302, 266, 236, 202, 170, 140, 121, 99.9, 81.3, 67.6, 55.4, 45.8, 38.1, 31.0, 25.4, 20.2, 16.5,
         13.6, 11.3, 9.34, 8.70, 7.19, 6.19, 5.00, 3.69, 2.96, 2.46, 1.99, 1.80, 1.64, 1.49, 1.36, 1.23, 1.12, 1.04,
         1.04],
    ),
    10000: (
        [2.00e23, 2.15e23, 2.31e23, 2.48e23, 2.66e23, 2.86e23, 3.08e23, 3.31e23, 3.56e23, 3.82e23, 4.11e23, 4.41e23,
         4.75e23, 5.10e23, 5.48e23, 5.89e23, 6.33e23, 6.81e23, 7.32e23, 7.86e23, 8.45e23, 9.08e23, 9.76e23, 1.05e24,
         1.13e24, 1.21e24, 1.30e24, 1.40e24, 1.51e24, 1.59e24, 1.70e24, 1.82e24, 1.95e24, 2.09e24, 2.25e24, 2.42e24,
         2.54e24, 2.71e24, 2.81e24, 2.93e24, 3.15e24, 3.39e24, 3.62e24, 3.89e24, 4.06e24, 4.26e24, 4.58e24, 4.92e24,
         5.19e24, 5.35e24, 5.61e24, 6.04e24, 6.49e24, 6.97e24, 7.49e24, 8.05e24, 8.66e24, 9.25e24],
        [3420, 3160, 2860, 2550, 2280, 2040, 1840, 1670, 1490, 1350, 1220, 1100, 994, 888, 804, 718, 645, 584, 514,
         462, 413, 358, 308, 271, 244, 209, 181, 152, 133, 110, 91.1, 76.3, 62.5, 55.0, 46.1, 38.6, 30.8, 25.4, 20.8,
         17.3, 15.0, 13.5, 11.1, 9.21, 7.66, 6.32, 5.49, 4.93, 3.96, 3.25, 2.70, 2.31, 1.98, 1.73, 1.51, 1.32, 1.15,
         1.04],
    ),
}
# fmt: on

# %%
# Results
# -------

m0 = body_masses()[::-1] * MSUN_G
fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex=True, sharey=True, constrained_layout=True)
for ax, t in zip(axes.flat, SNAPSHOTS, strict=True):
    k = int(np.argmin(np.abs(t_out - t)))
    m, n, sub = cumulative(k)
    if t == 0:
        ax.step(m0, np.arange(1, NBODY + 1), where="post", color="#d62728", lw=1.5, label="the 4000 bodies")
    else:
        ax.plot(*SYMBA_FIG12[t], "-", color="#d62728", lw=1.5, label="SyMBA, 4000 bodies (LDT12 Fig. 12)")
    ax.step(m, n, where="post", color="k", lw=1.5, label="Swiftest-LIPAD")
    ax.plot(m[sub], n[sub], "o", color="k", ms=4, label="sub-embryos")
    ax.axvline(MTR * MSUN_G, color="#17becf", lw=1.5, label="tracer mass (promotion)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e23, 3e25)
    ax.set_ylim(1, 5000)
    ax.set_title(f"t = {t:,.0f} yr")
    ax.grid(alpha=0.25)
for ax in axes[1]:
    ax.set_xlabel("Mass (g)")
for ax in axes[:, 0]:
    ax.set_ylabel("N(>m)")
axes[0, 1].legend(loc="lower left")

for t in SNAPSHOTS:
    k = int(np.argmin(np.abs(t_out - t)))
    m, n, sub = cumulative(k)
    print(f"t = {t:6.0f} yr  bodies {n[-1]:7.1f}  sub-embryos {sub.sum():3d}  largest {m[0]:.2e} g")

# %%
# The distributions of the two codes agree while the bodies are tracers, which the statistical routines alone evolve.
# Once bodies reach the tracer mass and become sub-embryos, they can grow only by whole tracers, so they pile up at one
# and two tracer masses, as the paper finds; the largest bodies and the overall growth rate still match the direct
# integration.
#
# References:
#
# - Kokubo, E., Ida, S., 2000. Formation of protoplanets from planetesimals in the solar nebula. Icarus 143, 15-27.
# - Levison, H. F., Duncan, M. J., Thommes, E., 2012. A Lagrangian integrator for planetary accretion and dynamics
#   (LIPAD). AJ 144, 119.

plt.show()
