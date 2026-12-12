r"""
Radial Drift and Settling in a Gas Disk
=======================================

Solids in a gas disk feel a headwind: pressure support makes the gas orbit slightly slower than Keplerian, at
:math:`v_g = (1 - \eta) v_K`, and drag carries the solids inward. How fast depends on the Stokes number
:math:`\mathrm{St} = \Omega t_s`, the stopping time :math:`t_s` in units of the orbital time. For a single particle
in steady state (Weidenschilling 1977; Nakagawa, Sekiya & Hayashi 1986),

.. math::

   v_r = -\frac{2 \, \mathrm{St}}{1 + \mathrm{St}^2} \, \eta v_K ,

so the drift peaks at :math:`\eta v_K` for :math:`\mathrm{St} = 1`, which is metre-sized bodies at 1 AU. Dust
(:math:`\mathrm{St} \ll 1`) is carried with the gas and drifts slowly, and planetesimals
(:math:`\mathrm{St} \gg 1`) barely feel the gas.

This example places tracers from 10 microns to 10 km on circular orbits at 1 AU in a minimum-mass (Hayashi) nebula and
measures how fast each drifts. The ``lipad`` integrator handles this span of stopping times, from far below the time
step to thousands of orbits, by moving each tracer in one of three ways: with drag in the statistical step, with its
drift cut into substeps shorter than its stopping time, or at its terminal velocity. The theory curve uses the same drag
law as the integrator (LIPAD's, from Levison et al. 2012, Section 2.4.1). The stopping time of bodies larger than the
mean free path of the gas depends on their speed through the gas, so the curve solves for :math:`t_s` and the
steady-state speed together.

A second run starts grains of four sizes 0.5 scale heights above the midplane and follows their fall: small grains
drift down at their terminal velocity, and larger ones overshoot and oscillate about the midplane. The reference is an accurate
direct integration of gravity plus the same drag force.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import swiftest

# %%
# The Gas Disk and the Drag Law
# -----------------------------
# Units are AU, solar masses and years. The nebula is Hayashi's: midplane density
# :math:`\rho_g = 1.4 \times 10^{-9} \, \mathrm{g\,cm^{-3}} \, (r / 1 \, \mathrm{AU})^{-2.75}`, Gaussian in height with
# scale height :math:`z_s = 0.047 \, \mathrm{AU} \, (r / 1 \, \mathrm{AU})^{1.25}`, which are the integrator's defaults
# apart from the density. The planetesimals have a density of 3 g/cm^3.

GCC = 1e3 * swiftest.constants.AU2M**3 / swiftest.constants.MSun  # 1 g/cm^3 in solar masses per AU^3
RHO_G0 = 1.4e-9 * GCC
RHO_P = 3.0 * GCC
ALPHA, ZS0, FLARE, GAMMA = 2.75, 0.047, 1.25, 1.4
MFP_RHO = 8.85e-15 / (4 * np.pi**2)  # mean free path times gas density (molecular hydrogen), in Msun / AU^2
GM_SUN = 4 * np.pi**2


def gas_state(r, z=0.0):
    """Gas density, sound speed, and the fraction eta by which the gas orbits slower than Keplerian, at (r, z)."""
    zs = ZS0 * r**FLARE
    rho = RHO_G0 * r**-ALPHA * np.exp(-((z / zs) ** 2))
    cs = np.sqrt(0.5 * GAMMA * GM_SUN / r) * zs / r
    eta = 0.25 * (ALPHA - 2 * FLARE + 3) * (zs / r) ** 2
    return rho, cs, eta


def drag_coefficient(mach, knudsen):
    """Drag coefficient of a sphere: free-molecular (Epstein), Stokes, intermediate and quadratic regimes."""
    re = 3 * np.sqrt(0.5 * np.pi * GAMMA) * mach / knudsen
    free = 8 / 3 * np.sqrt(8 / (np.pi * GAMMA)) / mach
    if mach >= 1:
        fluid = 2.0
    elif re > 1e3:
        fluid = 0.44 + 1.56 * mach**2
    else:
        fluid = 2 * mach**2 + (1 - mach**2) * 24 * (1 + 0.15 * re**0.687) / re
    return min(fluid, free)


def stopping_time(s, vrel, rho, cs):
    """Stopping time of a sphere of radius s moving at vrel through gas of density rho and sound speed cs."""
    vrel = max(vrel, 1e-8 * cs)
    return 8 * RHO_P * s / (3 * drag_coefficient(vrel / cs, MFP_RHO / (rho * s)) * rho * vrel)


def steady_drift(s, r=1.0):
    """Steady-state radial speed of a body of radius s at r, with its stopping time set by its own speed through the gas."""
    rho, cs, eta = gas_state(r)
    vk = np.sqrt(GM_SUN / r)
    omega = vk / r

    # The body's speed through the gas for a Stokes number St (Nakagawa et al. 1986), and the Stokes number that speed
    # gives back: the solution is where the two agree
    def mismatch(log_st):
        st = np.exp(log_st)
        vrel = eta * vk * st * np.sqrt(4 + st**2) / (1 + st**2)
        return np.log(omega * stopping_time(s, vrel, rho, cs)) - log_st

    st = np.exp(brentq(mismatch, -40.0, 40.0))
    return -2 * st / (1 + st**2) * eta * vk, st


# %%
# Run the Drift Experiment
# ------------------------
# Each tracer is a body below ``gmtiny``, so tracers do not attract each other, and its planetesimal radius is set with
# ``radius_ps``. Collisions between the planetesimals are switched off, so that drag is the only process at work. Tracers start on circular orbits at 1 AU, spread in longitude. The run lasts two years; the first
# half year lets the largest-drift bodies settle into their steady drift before the fit.

AU_PER_YR_TO_M_PER_S = swiftest.constants.AU2M / swiftest.constants.YR2S
sizes_m = np.logspace(-5, 4, 28)
sizes = sizes_m / swiftest.constants.AU2M
ntr = sizes.size
names = [f"T{i:02d}" for i in range(ntr)]
gmtiny = GM_SUN * 1e-9

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=f"{tmpdir}/drift",
        integrator="lipad",
        tstop=2.0,
        dt=0.01,
        istep_out=5,
        dump_cadence=0,
        gmtiny=gmtiny,
        general_relativity=False,
        verbose=False,
    )
    sim.set_lipad(gas_density0=RHO_G0, density_ps=RHO_P, nstat_ratio=3, collisional_damping=False, viscous_stirring=False)
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=names,
        a=np.ones(ntr),
        e=np.zeros(ntr),
        inc=np.zeros(ntr),
        capm=np.linspace(0, 360, ntr, endpoint=False),
        mass=np.full(ntr, 1e-15),
        radius=sizes,
        radius_ps=sizes,
    )
    sim.run()
    data = sim.to_xarray("data")
    t = data.time.values
    rcyl = np.hypot(data.rh.sel(name=names, space="x"), data.rh.sel(name=names, space="y")).values
    late = t >= 0.5
    drift = np.array([np.polyfit(t[late], rcyl[i, late], 1)[0] for i in range(ntr)]) * AU_PER_YR_TO_M_PER_S

    # %%
    # Run the Settling Experiment
    # ---------------------------
    # Four grains, from 1 cm to 1 m, start at rest relative to the gas 0.5 scale heights above the midplane. The 1 cm grain
    # moves at its terminal velocity, and the others with their drift cut into substeps.
    settle_m = np.array([0.01, 0.1, 0.3, 1.0])
    settle = settle_m / swiftest.constants.AU2M
    z0 = 0.5 * ZS0
    sim2 = swiftest.Simulation(
        simdir=f"{tmpdir}/settle",
        integrator="lipad",
        tstop=3.0,
        dt=0.005,
        istep_out=4,
        dump_cadence=0,
        gmtiny=gmtiny,
        general_relativity=False,
        verbose=False,
    )
    sim2.set_lipad(gas_density0=RHO_G0, density_ps=RHO_P, nstat_ratio=3, collisional_damping=False, viscous_stirring=False)
    sim2.add_solar_system_body("Sun")
    snames = [f"S{i}" for i in range(settle.size)]
    vgas = np.sqrt(GM_SUN / np.hypot(1.0, z0)) * (1 - gas_state(1.0)[2])
    sim2.add_body(
        name=snames,
        rh=[[np.cos(p), np.sin(p), z0] for p in np.linspace(0, 2 * np.pi, settle.size, endpoint=False)],
        vh=[[-vgas * np.sin(p), vgas * np.cos(p), 0.0] for p in np.linspace(0, 2 * np.pi, settle.size, endpoint=False)],
        mass=np.full(settle.size, 1e-15),
        radius=settle,
        radius_ps=settle,
    )
    sim2.run()
    data2 = sim2.to_xarray("data")
    t2 = data2.time.values
    z_sw = data2.rh.sel(name=snames, space="z").values

# %%
# Reference Integration of the Settling Grains
# --------------------------------------------
# Gravity of the Sun plus the drag force, integrated with an implicit Runge-Kutta method (Radau) at tight tolerance.


def eom(_, y, s):
    r, v = y[:3], y[3:]
    rcyl = np.hypot(r[0], r[1])
    rho, cs, eta = gas_state(rcyl, r[2])
    vg = np.sqrt(GM_SUN / np.linalg.norm(r)) * (1 - eta) * np.array([-r[1] / rcyl, r[0] / rcyl, 0.0])
    u = v - vg
    ts = stopping_time(s, np.linalg.norm(u), rho, cs)
    return np.concatenate([v, -GM_SUN * r / np.linalg.norm(r) ** 3 - u / ts])


z_ref = []
for s, p in zip(settle, np.linspace(0, 2 * np.pi, settle.size, endpoint=False), strict=True):
    y0 = [np.cos(p), np.sin(p), z0, -vgas * np.sin(p), vgas * np.cos(p), 0.0]
    sol = solve_ivp(eom, (0, t2[-1]), y0, method="Radau", t_eval=t2, rtol=1e-10, atol=1e-13, args=(s,))
    z_ref.append(sol.y[2])

theory = np.array([steady_drift(s) for s in sizes])
v_theory, st = theory[:, 0] * AU_PER_YR_TO_M_PER_S, theory[:, 1]
err = np.abs(drift - v_theory) / np.abs(v_theory)
print(f"Peak drift speed: {-drift.min():.1f} m/s (theory {-v_theory.min():.1f} m/s, eta v_K)")
print(f"Largest relative difference from steady-state theory: {err.max():.1e}")
for s, zs, zr in zip(settle_m, z_sw, z_ref, strict=True):
    print(f"Settling, s = {s:g} m: largest |z - z_ref| = {np.abs(zs - zr).max():.1e} AU")

# %%
# Plot Drift Speed Against Size, and Height Against Time
# ------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)

ax = axes[0]
fine = np.logspace(-5, 4, 300)
ax.loglog(
    fine,
    [-steady_drift(s / swiftest.constants.AU2M)[0] * AU_PER_YR_TO_M_PER_S for s in fine],
    "k-",
    lw=1.5,
    label="Steady-state theory",
)
ax.loglog(sizes_m, -drift, "o", color="#1f77b4", ms=5, label="Swiftest lipad")
ax.set_xlabel("Planetesimal radius (m)")
ax.set_ylabel("Inward drift speed (m/s)")
ax.set_title("Radial drift at 1 AU, Hayashi nebula")
ax.legend(loc="lower center")
ax.grid(alpha=0.25, which="both")

ax = axes[1]
colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728"]
for s, zs, zr, c in zip(settle_m, z_sw, z_ref, colors, strict=True):
    ax.plot(t2, zr / ZS0, "-", color=c, lw=1.2, alpha=0.6)
    ax.plot(t2[::3], zs[::3] / ZS0, "o", color=c, ms=3, label=f"{s * 100:g} cm")
ax.set_xlabel("Time (yr)")
ax.set_ylabel(r"Height $z / z_s$")
ax.set_title("Settling: Swiftest (points) and direct integration (lines)")
ax.legend(loc="lower right", title="radius", ncols=2)
ax.grid(alpha=0.25)

plt.show()
