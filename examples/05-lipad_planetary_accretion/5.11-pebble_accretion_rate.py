r"""
Pebble Accretion onto a Single Embryo
=====================================

A body moving through a stream of pebbles captures far more of them than it hits when gas drag helps: a pebble that
passes within the settling radius :math:`\tilde R` is dragged onto the body before it can leave, where

.. math::

   \tilde R^2 \, v_{\rm rel}(\tilde R) = 4 G M t_s ,

with :math:`t_s` the pebbles' stopping time and :math:`v_{\rm rel}` their speed relative to the body (Ormel & Klahr
2010, hereafter OK10). Pebbles too loosely coupled to settle (:math:`t_s` long compared with the time
:math:`t_* = GM/v^3` they spend near the body) are not captured: OK10 cut the capture off as

.. math::

   R_C = \tilde R \exp\left[-\left(\frac{t_s}{4 t_*}\right)^{0.65}\right] ,

which makes the accretion rate rise steeply once a body is massive enough. Kretke & Levison (2014, hereafter KL14) used
this capture radius in LIPAD and tested it in their Section 4: a single embryo at 4.5 AU in a stream of pebbles drifting
in from farther out. Their Figure 3 compares the accretion rate onto the embryo with the flux of pebbles through the disk
of radius :math:`R_C` (their Eq. 3),

.. math::

   \dot M = \int_0^{2\pi} \int_0^{R_C} \rho_p(z) \, |\Theta \eta v_K + x \Omega| \, b \, db \, d\theta ,
   \qquad x = b\cos\theta, \; z = b \sin\theta ,

where the pebbles drift past at :math:`\Theta\eta v_K` (:math:`\eta` being the pressure support of the gas,
:math:`\Theta = \sqrt{4\tau^2+1}/(\tau^2+1)` for Stokes number :math:`\tau`) plus the Keplerian shear
:math:`x\Omega`. Using the same velocity in the settling radius gives their cubic (Eq. 5) for :math:`\tilde R`, and the
headwind speed :math:`\Theta\eta v_K` sets :math:`t_*`.

This example repeats that test. In SyMBA-LIPAD, as in LIPAD, an embryo captures a pebble tracer when the tracer passes
within the capture radius (with LIPAD_BONDI on), and drag acts on the pebbles inside the embryo's Hill sphere as
everywhere else.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

import swiftest

# %%
# The Disk and the Pebbles
# ------------------------
# Units are AU, solar masses and years. As in KL14 the gas has the surface density
# :math:`\Sigma = 4500 \, \mathrm{g\,cm^{-2}} \, (r / 1\,\mathrm{AU})^{-1}` and the scale height
# :math:`h = 0.035 \, \mathrm{AU} \, (r / 1 \, \mathrm{AU})^{5/4}`. LIPAD's gas is Gaussian in height,
# :math:`\rho_g \propto \exp(-z^2/z_s^2)`, and its input is the scale length :math:`z_s` (0.047 AU at 1 AU for the
# Hayashi nebula, the value Levison, Kretke & Duncan 2015 quote as their "scale height"), so :math:`h` is taken as
# :math:`z_s`; the scale height is then :math:`H = z_s/\sqrt 2`, and the midplane density
# :math:`\Sigma/(\sqrt\pi z_s) \propto r^{-9/4}`. (Reading :math:`h` as :math:`H` instead doubles the headwind
# :math:`\eta v_K`, and moves the onset of pebble accretion up by more than an order of magnitude in mass, above the
# 500 km planetesimals KL14 find growing.) The pebbles are 1.25 m across with a bulk density of 1 g/cm^3, which gives a
# Stokes number close to 1 at 4.5 AU, where the drag is in the Stokes regime (the mean free path of the gas is 12 cm
# there). They are 1% of the gas by mass, and turbulence keeps
# them in a layer whose midplane density equals that of the gas, as in KL14: a Gaussian of rms height
# :math:`h_p = 0.01 H`. The turbulent diffusion of LIPAD_TURB_ALPHA holds a layer of rms height
# :math:`h_p^2 = \alpha H^2/(6\tau)` (see the example on turbulence), which sets :math:`\alpha`.

AU = float(swiftest.constants.AU2M)  # the constants are long doubles, which np.interp refuses on x86
MSUN = float(swiftest.constants.MSun)
MEARTH = float(swiftest.constants.MEarth) / MSUN
GCC = 1e3 * AU**3 / MSUN  # 1 g/cm^3 in solar masses per AU^3
GM = 4 * np.pi**2
GAMMA = 1.4  # adiabatic index of the gas (LIPAD_GAS_GAMMA)
MFP_COEF = 8.85e-15 / (4 * np.pi**2)  # LIPAD's mean free path times gas density, in solar masses per AU^2

SIGMA0 = 4500 * 10 * AU**2 / MSUN  # 4500 g/cm^2 at 1 AU
ZS0 = 0.035
FLARE = 1.25
RHO_INDEX = 1 + FLARE
RHO0 = SIGMA0 / (np.sqrt(np.pi) * ZS0)
R0 = 4.5
S_PEB = 1.25 / AU
RHO_P = 1.0 * GCC
SOLIDS = 0.01


def gas(r):
    """Midplane density, adiabatic sound speed, pressure support and scale length of the gas, as in LIPAD."""
    zs = ZS0 * r**FLARE
    cs = np.sqrt(0.5 * GAMMA * GM / r) * zs / r
    eta = -0.5 * (zs / (np.sqrt(2) * r)) ** 2 * (2 * FLARE - 3 - RHO_INDEX)
    return RHO0 * r**-RHO_INDEX, cs, eta, zs


def stopping_time(s, r, v):
    """Stopping time of a sphere of radius s moving at speed v through the gas at r (Adachi et al. 1976, as in LIPAD)."""
    rho, cs, _, _ = gas(r)
    mach, kn = v / cs, MFP_COEF / rho / s
    cd_free = (8 / 3) * np.sqrt(8 / (np.pi * GAMMA)) / mach
    re = 3 * np.sqrt(0.5 * np.pi * GAMMA) * mach / kn
    if re > 1e3:
        cd_fluid = 0.44 + 1.56 * mach**2
    else:
        cd_fluid = 2 * mach**2 + (1 - mach**2) * 24 * (1 + 0.15 * re**0.687) / re
    return 8 * RHO_P * s / (3 * min(cd_fluid, cd_free) * rho * v)


rho_g, cs, eta, zs = gas(R0)
omega, vk = np.sqrt(GM / R0**3), np.sqrt(GM / R0)
H = zs / np.sqrt(2)
TS = stopping_time(S_PEB, R0, eta * vk)
TAU = TS * omega
HP = 0.01 * H
ALPHA = 6 * TAU * (HP / H) ** 2
print(f"At {R0} AU: eta = {eta:.2e}, Stokes number of the pebbles = {TAU:.2f}, turbulent alpha = {ALPHA:.1e}")

# %%
# Fewer, Lighter Pebbles
# ----------------------
# A body is an embryo only if it is heavier than the tracer limit GMTINY, and the tracers lighter, in LIPAD as here. At
# KL14's pebble density, tracers lighter than embryos of :math:`10^{-4}\,M_\oplus` would number in the hundreds of
# millions.
# So the pebbles here are tracers of :math:`10^{-11}\,M_\odot` each, about :math:`7 \times 10^{-4}` of KL14's density,
# with the same layer thickness, and the rates are scaled back to KL14's density at the end. At this density the embryos
# hardly grow, and the rate is measured at a fixed mass. 3000 tracers start between 4.2 and 5.6 AU, and more join at
# 5.6 AU through LIPAD_GEN_FILE at the rate that keeps the flux steady. Pebbles that drift inside 4 AU are removed.
#
# Embryos of the same mass share the orbit at 4.5 AU, 30 degrees apart, so that each meets its own pebbles: a pebble
# crosses the orbit near one of them only. Masses that differ a lot are run apart, since a heavy embryo would herd the
# light ones on its orbit into each other.

MTR = 1e-11
NTR = 3000
RIN, ROUT = 4.2, 5.6
TSTOP = 400.0
TSPIN = 40.0  # spin-up of the pebble stream and of the embryos' first meals, left out of the rates
RUNS = [np.array([1e-4, 3e-4, 1e-3]), np.array([3e-3, 1e-2, 3e-2]), np.array([0.1, 0.3]), np.array([1.0, 3.0, 10.0])]
REPLICAS = [4, 4, 4, 1]

sigma_r = SOLIDS * SIGMA0  # pebble surface density times r (Sigma ~ 1/r)
scale = NTR * MTR / (2 * np.pi * sigma_r * (ROUT - RIN))
flux = scale * 2 * np.pi * sigma_r * eta * np.sqrt(GM / ROUT)  # mass per year entering at ROUT
rng = np.random.default_rng(2014)


def pebbles(n, a):
    """Positions and velocities of n pebbles on circular orbits of radius a, at random longitudes, in the layer."""
    th = rng.uniform(0, 2 * np.pi, n)
    z = rng.normal(0.0, HP, n)
    v = np.sqrt(GM / a)
    return np.array([a * np.cos(th), a * np.sin(th), z, -v * np.sin(th), v * np.cos(th), np.zeros_like(th)]).T


def run(simdir, masses, replicas):
    """Runs one set of embryos in the pebble stream and returns its output."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=TSTOP,
        dt=0.05,
        istep_out=60,
        dump_cadence=0,
        gmtiny=GM * 1e-10,
        rmax=7.0,
        general_relativity=False,
        seed=[14, 2014],
        verbose=False,
    )
    sim.set_lipad(
        gas_density0=RHO0,
        gas_density_index=RHO_INDEX,
        gas_scale_height0=ZS0,
        gas_flare=FLARE,
        density_ps=RHO_P,
        collisional_damping=False,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        migration=False,
        bondi=True,
        turbulence=True,
        turb_alpha=ALPHA,
        radius_frag_min=1e-16,
        radius_dust=1e-17,
        rmin_disk=3.5,
        rmax_disk=7.5,
        gmembryo=GM * 1.0001e-10,
        gen_file="gen.in",
        gen_mass=MTR,
    )
    sim.add_solar_system_body("Sun")
    m = np.repeat(masses, replicas) * MEARTH
    rng.shuffle(m)
    ne = m.size
    sim.add_body(
        name=[f"E{i:02d}" for i in range(ne)],
        a=np.full(ne, R0),
        e=np.zeros(ne),
        inc=np.zeros(ne),
        capom=np.zeros(ne),
        omega=np.zeros(ne),
        capm=np.arange(ne) * 360.0 / ne,
        mass=m,
        radius=(3 * m / (4 * np.pi * RHO_P)) ** (1 / 3),
    )
    xv = np.concatenate([pebbles(1, a) for a in rng.uniform(RIN, ROUT, NTR)])
    sim.add_body(
        name=[f"P{i:05d}" for i in range(NTR)],
        rh=xv[:, :3],
        vh=xv[:, 3:],
        mass=np.full(NTR, MTR),
        radius=np.full(NTR, (3 * MTR / (4 * np.pi * RHO_P)) ** (1 / 3)),
        radius_ps=np.full(NTR, S_PEB),
    )
    # Adding bodies resets rmin to the radius of the central body, so it is set after the last one
    sim.set_parameter(rmin=4.0)
    sim.save()
    ngen = int(flux / MTR * TSTOP)
    tgen = np.sort(rng.uniform(0.0, TSTOP, ngen))
    xv = pebbles(ngen, ROUT)
    with (sim.simdir / "gen.in").open("w") as f:
        f.write("# t  radius_ps  x y z vx vy vz\n")
        for k in range(ngen):
            f.write(" ".join(repr(float(x)) for x in [tgen[k], S_PEB, *xv[k]]) + "\n")
    sim.run()
    return sim.to_xarray("data")


# %%
# Run the Embryos and Count Their Meals
# -------------------------------------
# Each capture adds one tracer's mass to an embryo. The rate of an embryo mass is the mass its embryos gain after the
# spin-up, over their number and the time. The pebble surface density and layer thickness are measured from the
# tracers between 4.4 and 4.6 AU over the same time, and the theory uses them.

mass, captured, n_embryo, theory_scale, sigp_all, hp_all = [], [], [], [], [], []
with tempfile.TemporaryDirectory() as tmpdir:
    for k, (masses, replicas) in enumerate(zip(RUNS, REPLICAS, strict=True)):
        data = run(f"{tmpdir}/set{k}", masses, replicas)
        t = data.time.values
        late = t >= TSPIN
        names = data.name.values
        peb = [n for n in names if str(n).startswith(("P", "Gen"))]
        emb = [n for n in names if str(n).startswith("E")]
        x, y, z = (data.rh.sel(name=peb, space=c).values[:, late] for c in "xyz")
        ring = (np.hypot(x, y) > 4.4) & (np.hypot(x, y) < 4.6)
        sigp_all.append(ring.sum(axis=0).mean() * MTR / (2 * np.pi * R0 * 0.2))
        hp_all.append(np.sqrt(np.nanmean(z[ring] ** 2)))
        m = data.mass.sel(name=emb).values
        m0, m1 = m[:, np.argmax(late)], m[:, -1]
        # An embryo that met another on the orbit is left out
        ok = ~np.isnan(m).any(axis=1)
        for mk in masses:
            sel = np.isclose(m[:, 0], mk * MEARTH, rtol=1e-6, atol=0.0) & ok
            mass.append(mk)
            captured.append(np.round((m1 - m0)[sel].sum() / MTR))
            n_embryo.append(sel.sum())
            theory_scale.append(k)
        print(f"Set {k}: pebble surface density {sigp_all[-1]:.2e}, layer {hp_all[-1]:.2e} AU (target {HP:.2e})")

mass, captured, n_embryo = np.array(mass), np.array(captured), np.array(n_embryo)
span = TSTOP - TSPIN


# %%
# KL14's Eq. 3
# ------------


def capture_radius(m, tau, ts):
    """KL14 Eqs. 1, 2 and 4: settling radius from R^2 (Theta eta v_K + R Omega) = 4 G M t_s, cut off by
    exp[-(t_s / 4 t_*)^0.65] with t_* = G M / (Theta eta v_K)^3.
    """
    vh = np.sqrt(4 * tau**2 + 1) / (tau**2 + 1) * eta * vk
    rt = brentq(lambda r: r**2 * (vh + r * omega) - 4 * GM * m * ts, 0.0, 1.0)
    return rt * np.exp(-((ts * vh**3 / (4 * GM * m)) ** 0.65)), vh


def mdot_kl14(m, sigp, hp):
    """KL14 Eq. 3: flux of the pebble layer through the disk of radius R_C, at least the embryo's own radius."""
    rc, vh = capture_radius(m, TAU, TS)
    rc = max(rc, (3 * m / (4 * np.pi * RHO_P)) ** (1 / 3))
    b = np.linspace(0.0, rc, 300)
    th = np.linspace(0.0, 2 * np.pi, 361)
    bb, tt = np.meshgrid(b, th, indexing="ij")
    rho = sigp / (np.sqrt(2 * np.pi) * hp) * np.exp(-((bb * np.sin(tt)) ** 2) / (2 * hp**2))
    integrand = rho * np.abs(vh + bb * np.cos(tt) * omega) * bb
    return np.trapezoid(np.trapezoid(integrand, th, axis=1), b)


# Rates scaled to KL14's pebble density, and the theory for the measured layer of each set
sig_kl14 = SOLIDS * SIGMA0 / R0
rate = np.array([c * MTR / (n * span) * sig_kl14 / sigp_all[k] for c, n, k in zip(captured, n_embryo, theory_scale, strict=True)])
err = rate / np.sqrt(np.maximum(captured, 1))
expect = np.array([mdot_kl14(m * MEARTH, sigp_all[k], hp_all[k]) for m, k in zip(mass, theory_scale, strict=True)])
for m, c, n, e in zip(mass, captured, n_embryo, expect * n_embryo * span / MTR, strict=True):
    print(f"{m:7.0e} Earth masses: {c:4.0f} pebbles captured by {n} embryos, KL14 Eq. 3 expects {e:7.1f}")
mgrid = np.logspace(-4.3, 1.3, 140)
hp_mean = np.mean(hp_all)
theory = np.array([mdot_kl14(m * MEARTH, sig_kl14, hp_mean) for m in mgrid]) / MEARTH

# %%
# Growth of Single Embryos
# ------------------------
# KL14's Figure 2 follows embryos of radius 200 to 2000 km growing in this disk with the pebble flux kept up for 2000
# years. Their growth is integrated here with the rate of Eq. 3, and with that rate scaled by the ratio of the measured
# to the expected rate, interpolated in mass. Below the lightest embryos that captured at least 5 pebbles the ratio is
# not measured, and
# near the onset the rate depends so steeply on mass that any factor there decides whether an embryo grows at all; so
# the scaled rate is Eq. 3 itself down there. Above the heaviest embryo the ratio is held at its last value. The radius
# follows from the mass at 1 g/cm^3.

ratio = np.where(captured > 0, captured / np.maximum(expect * n_embryo * span / MTR, 1e-30), np.nan)
# A ratio from fewer than 5 captures says little
good = np.isfinite(ratio) & (captured >= 5)


def growth(radius_km, corrected):
    """Mass of an embryo of the given initial radius over 2000 years, by Euler steps of the rate."""
    m = 4 / 3 * np.pi * (radius_km * 1e3 / AU) ** 3 * RHO_P
    times, masses = np.linspace(0.0, 2000.0, 2001), [m]
    for _ in times[1:]:
        f = 1.0
        if corrected and m / MEARTH >= mass[good][0]:
            f = np.interp(np.log(m / MEARTH), np.log(mass[good]), ratio[good])
        m = m + f * mdot_kl14(m, sig_kl14, hp_mean) * (times[1] - times[0])
        masses.append(m)
    return times, np.array(masses) / MEARTH


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
ax1.loglog(mgrid, theory, color="k", lw=1.5, label="KL14 Eq. 3")
few = captured < 5
ax1.errorbar(mass[~few], rate[~few] / MEARTH, yerr=err[~few] / MEARTH, fmt="o", color="C3", label="Swiftest-LIPAD")
det = few & (captured > 0)
ax1.plot(mass[det], rate[det] / MEARTH, "o", mfc="none", color="C3", label="fewer than 5 captures")
ax1.set_xlabel(r"Embryo mass ($M_\oplus$)")
ax1.set_ylabel(r"Pebble accretion rate ($M_\oplus$/yr)")
ax1.set_ylim(1e-8, 1e-1)
ax1.set_title(f"Embryos at {R0} AU, pebbles with Stokes number {TAU:.1f}")
ax1.legend(loc="lower right")

colors = plt.cm.plasma(np.linspace(0.0, 0.8, 5))
for radius_km, c in zip([200, 300, 500, 1000, 2000], colors, strict=True):
    t, m = growth(radius_km, corrected=False)
    ax2.semilogy(t, m, color=c, lw=1, ls="--")
    t, m = growth(radius_km, corrected=True)
    ax2.semilogy(t, m, color=c, lw=2, label=f"{radius_km} km")
ax2.plot([], [], color="k", lw=2, label="measured rate")
ax2.plot([], [], color="k", lw=1, ls="--", label="KL14 Eq. 3")
ax2.set_xlabel("Time (yr)")
ax2.set_ylabel(r"Embryo mass ($M_\oplus$)")
ax2.set_title("Growth implied by the rates, in KL14's disk")
ax2.legend(loc="upper left", fontsize=8)
plt.show()
