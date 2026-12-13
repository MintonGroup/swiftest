r"""
Embryos Lifted Out of the Pebble Layer
======================================

Pebbles settle into a thin layer, held up only by turbulence. An embryo whose inclination carries it above and below
that layer spends most of its orbit where there are no pebbles, and grows more slowly. Levison, Kretke & Duncan (2015,
hereafter LKD15) found this to decide how giant-planet cores form by pebble accretion: once the largest embryos stir the
smaller ones out of the layer, only the largest keep growing ("viscously stirred pebble accretion", their Fig. 2). In
their fiducial run the pebbles had a mean inclination of 0.0016 rad, and most embryos were stirred out of the layer
within 3000 years.

This example measures the effect directly. Embryos of :math:`0.1\,M_\oplus` at 5 AU, in LKD15's fiducial disk, sit on
orbits of fixed inclination in a stream of pebbles, and their accretion rates are compared with the rate of
Kretke & Levison (2014, Eq. 3; see the previous example) averaged over the embryo's vertical oscillation. An embryo at
height :math:`z_e = a i \sin\phi` moving vertically at :math:`w = v_K i \cos\phi` captures pebbles within the
radius :math:`R_C` of Ormel & Klahr (2010) for its speed :math:`\sqrt{(\Theta\eta v_K)^2 + w^2}` relative to the
pebbles, from a layer offset by :math:`z_e`:

.. math::

   \langle \dot M \rangle = \frac{1}{2\pi} \int_0^{2\pi} d\phi \int_0^{2\pi}\!\!\int_0^{R_C}
   \rho_p(z_e + b\sin\theta) \sqrt{(\Theta\eta v_K + x\Omega)^2 + w^2} \; b \, db \, d\theta .

For :math:`a i \ll R_C` the embryo never leaves the layer's capture region and accretes as on a flat orbit; for
:math:`a i \gg R_C` it crosses the layer twice per orbit, faster, and the rate falls roughly as :math:`R_C / (a i)`.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

import swiftest

# %%
# LKD15's Fiducial Disk
# ---------------------
# Units are AU, solar masses and years. The gas has :math:`\Sigma = 7200 \, \mathrm{g\,cm^{-2}} \, r_{\rm AU}^{-1}` and
# the scale length :math:`z_s = 0.047 \, \mathrm{AU} \, r_{\rm AU}^{9/7}` (LKD15's "scale height", LIPAD's Gaussian
# scale length, so that :math:`H = z_s/\sqrt2`). The pebbles have Stokes number 0.6 at 5 AU, as in LKD15's fiducial run,
# a bulk density of 1 g/cm^3, and 1% of the gas mass. The layer is set to LKD15's mean pebble inclination of
# 0.0016 rad: for a Gaussian layer of scale length :math:`h_p` the vertical amplitudes have mean
# :math:`\sqrt\pi h_p/2`, so :math:`h_p = 2 a \langle i \rangle/\sqrt\pi`. The turbulent diffusion of LIPAD_TURB_ALPHA
# holds a layer of rms height :math:`h_p/\sqrt2` with :math:`\alpha = 6\tau (h_p/z_s)^2` (see the previous example).

AU = float(swiftest.constants.AU2M)  # the constants are long doubles, which np.interp refuses on x86
MSUN = float(swiftest.constants.MSun)
MEARTH = float(swiftest.constants.MEarth) / MSUN
GCC = 1e3 * AU**3 / MSUN
GM = 4 * np.pi**2
GAMMA = 1.4
MFP_COEF = 8.85e-15 / (4 * np.pi**2)

SIGMA0 = 7200 * 10 * AU**2 / MSUN
ZS0 = 0.047
FLARE = 9 / 7
RHO_INDEX = 1 + FLARE
RHO0 = SIGMA0 / (np.sqrt(np.pi) * ZS0)
R0 = 5.0
RHO_P = 1.0 * GCC
SOLIDS = 0.01
TAU_TARGET = 0.6
INC_PEB = 0.0016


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
S_PEB = brentq(lambda s: stopping_time(s, R0, eta * vk) * omega - TAU_TARGET, 1e-3 / AU, 10 / AU)
TS = stopping_time(S_PEB, R0, eta * vk)
TAU = TS * omega
HP = 2 * R0 * INC_PEB / np.sqrt(np.pi)
ALPHA = 6 * TAU * (HP / zs) ** 2
print(f"At {R0} AU: pebbles {S_PEB * AU:.2f} m across, Stokes number {TAU:.2f}; layer {HP:.2e} AU, alpha {ALPHA:.1e}")

# %%
# Fewer, Lighter Pebbles, and Inclined Embryos
# --------------------------------------------
# As in the previous example, the pebbles are tracers of :math:`10^{-11}\,M_\odot`, a small fraction of LKD15's
# density, so that the embryos can be heavier than the tracers; rates are scaled back at the end. 3000 tracers start
# between 4.7 and 6.2 AU and more join at 6.2 AU; those that drift inside 4.5 AU are removed.
#
# Embryos sharing an orbit stir one another at their encounters, which changes the inclinations under test. So each
# inclination gets its own run, with two embryos on opposite sides of the orbit and random nodes.

MTR = 1e-11
NTR = 3000
RIN, ROUT = 4.7, 6.2
TSTOP = 400.0
TSPIN = 40.0
M_EMB = 0.1
INCS = np.array([0.0, 0.003, 0.006, 0.009, 0.012, 0.018])

sigma_r = SOLIDS * SIGMA0
scale = NTR * MTR / (2 * np.pi * sigma_r * (ROUT - RIN))
_, _, eta_out, _ = gas(ROUT)
tau_out = stopping_time(S_PEB, ROUT, eta_out * np.sqrt(GM / ROUT)) * np.sqrt(GM / ROUT**3)
flux = scale * 2 * np.pi * sigma_r * eta_out * np.sqrt(GM / ROUT) * 2 * tau_out / (1 + tau_out**2)
rng = np.random.default_rng(2015)


def pebbles(n, a):
    """Positions and velocities of n pebbles on circular orbits of radius a, at random longitudes, in the layer."""
    th = rng.uniform(0, 2 * np.pi, n)
    z = rng.normal(0.0, HP / np.sqrt(2), n)
    v = np.sqrt(GM / a)
    return np.array([a * np.cos(th), a * np.sin(th), z, -v * np.sin(th), v * np.cos(th), np.zeros_like(th)]).T


def run(simdir, inc):
    """Runs two embryos of inclination inc in the pebble stream and returns the output."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=TSTOP,
        dt=0.05,
        istep_out=60,
        dump_cadence=0,
        gmtiny=GM * 1e-10,
        rmax=8.0,
        general_relativity=False,
        seed=[15, 2015],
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
        rmin_disk=4.0,
        rmax_disk=8.5,
        gmembryo=GM * 1.0001e-10,
        gen_file="gen.in",
        gen_mass=MTR,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=["E0", "E1"],
        a=[R0, R0],
        e=[0.0, 0.0],
        inc=np.full(2, np.rad2deg(inc)),
        capom=rng.uniform(0, 360, 2),
        omega=[0.0, 0.0],
        capm=[0.0, 180.0],
        mass=np.full(2, M_EMB * MEARTH),
        radius=np.full(2, (3 * M_EMB * MEARTH / (4 * np.pi * RHO_P)) ** (1 / 3)),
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
    sim.set_parameter(rmin=4.5)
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


def inclination(data, names):
    """Inclinations (rad) of the named bodies at the output times, from their positions and velocities."""
    r = [data.rh.sel(name=names, space=c).values for c in "xyz"]
    v = [data.vh.sel(name=names, space=c).values for c in "xyz"]
    hx, hy, hz = r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0]
    return np.arccos(hz / np.sqrt(hx**2 + hy**2 + hz**2))


def mdot_inclined(i, sigp, hp, lipad=False, nphi=48):
    """KL14 Eq. 3, or with lipad LIPAD's capture radius, averaged over the vertical oscillation of an embryo of inclination i."""
    vh = np.sqrt(4 * TAU**2 + 1) / (TAU**2 + 1) * eta * vk
    gm = GM * M_EMB * MEARTH
    rhill = R0 * (M_EMB * MEARTH / 3) ** (1 / 3)
    total = 0.0
    for phi in (np.arange(nphi) + 0.5) * 2 * np.pi / nphi:
        ze, w = R0 * i * np.sin(phi), vk * i * np.cos(phi)
        v = np.hypot(vh, w)
        cutoff = np.exp(-((TS * v**3 / (4 * gm)) ** 0.65))
        if lipad:
            rc = min(np.sqrt(4 * gm * TS / v) * cutoff, rhill)
        else:
            rc = brentq(lambda r, v=v: r**2 * (v + r * omega) - 4 * gm * TS, 0.0, 1.0) * cutoff
        b = np.linspace(0.0, rc, 200)
        th = np.linspace(0.0, 2 * np.pi, 241)
        bb, tt = np.meshgrid(b, th, indexing="ij")
        rho = sigp / (np.sqrt(np.pi) * hp) * np.exp(-(((ze + bb * np.sin(tt)) / hp) ** 2))
        integrand = rho * np.hypot(vh + bb * np.cos(tt) * omega, w) * bb
        total += np.trapezoid(np.trapezoid(integrand, th, axis=1), b)
    return total / nphi


# %%
# What to Expect
# --------------
# Besides Eq. 3, the rate is integrated with the capture radius that LIPAD itself applies at an encounter: the same
# settling radius without Eq. 3's shear term, :math:`\sqrt{4 G M t_s / v} \exp[-(t_s v^3/4GM)^{0.65}]`, capped at the
# Hill radius. On a flat orbit Eq. 3's radius exceeds the Hill radius, and the cap lowers the rate; crossing the
# layer at :math:`v \approx i v_K` the shear term makes Eq. 3's radius the smaller one, so Eq. 3 falls off at lower
# inclinations.
#
# Run the Embryos and Count Their Captures
# ----------------------------------------
# For each run the pebble layer is measured from the tracers between 4.9 and 5.1 AU after the spin-up: its surface
# density, its scale length (from the rms height) and the mean inclination of the pebbles. Each embryo's captures are
# the mass it gained after the spin-up, in tracers, and the theory for it uses its mean inclination and the layer of
# its run. Rates are scaled to LKD15's pebble surface density, 1% of the gas.

sig_lkd = SOLIDS * SIGMA0 / R0
inc_mean, captured, rate, expected, expected_lipad, hp_all, ipeb_all = [], [], [], [], [], [], []
with tempfile.TemporaryDirectory() as tmpdir:
    for k, i0 in enumerate(INCS):
        data = run(f"{tmpdir}/run{k}", i0)
        t = data.time.values
        late = t >= TSPIN
        span = t[-1] - t[np.argmax(late)]
        names = data.name.values
        peb = [n for n in names if str(n).startswith(("P", "Gen"))]
        x, y, z = (data.rh.sel(name=peb, space=c).values[:, late] for c in "xyz")
        ring = (np.hypot(x, y) > 4.9) & (np.hypot(x, y) < 5.1)
        sigp = ring.sum(axis=0).mean() * MTR / (2 * np.pi * R0 * 0.2)
        hp = np.sqrt(2 * np.nanmean(z[ring] ** 2))
        ipeb = np.nanmean(inclination(data, peb)[:, late][ring])
        hp_all.append(hp)
        ipeb_all.append(ipeb)
        m = data.mass.sel(name=["E0", "E1"]).values
        ie = np.nanmean(inclination(data, ["E0", "E1"])[:, late], axis=1)
        n = np.round((m[:, -1] - m[:, np.argmax(late)]) / MTR)
        for j in range(2):
            inc_mean.append(ie[j])
            captured.append(n[j])
            rate.append(n[j] * MTR / span * sig_lkd / sigp / MEARTH)
            expected.append(mdot_inclined(ie[j], sigp, hp) * span / MTR)
            expected_lipad.append(mdot_inclined(ie[j], sigp, hp, lipad=True) * span / MTR)
        print(
            f"i = {i0:.3f} rad: {n.astype(int)} pebbles captured; Eq. 3 expects {expected[-1]:.1f}, LIPAD's capture "
            f"radius {expected_lipad[-1]:.1f}; layer {hp:.2e} AU, mean pebble inclination {ipeb:.1e} rad"
        )
inc_mean, captured, rate = np.array(inc_mean), np.array(captured), np.array(rate)
err = rate / np.sqrt(np.maximum(captured, 1))

hp = np.mean(hp_all)
igrid = np.linspace(0.0, 1.1 * INCS.max(), 60)
theory = np.array([mdot_inclined(i, sig_lkd, hp) for i in igrid]) / MEARTH
theory_lipad = np.array([mdot_inclined(i, sig_lkd, hp, lipad=True) for i in igrid]) / MEARTH
flat = rate[INCS.repeat(2) == 0].mean()

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
for ax, norm, norm_eq3, norm_lipad in [(ax1, 1.0, 1.0, 1.0), (ax2, flat, theory[0], theory_lipad[0])]:
    ax.axvspan(0, np.mean(ipeb_all), color="C0", alpha=0.15, lw=0, label="mean inclination of the pebbles")
    ax.plot(igrid, theory / norm_eq3, color="k", lw=1.5, label="KL14 Eq. 3")
    ax.plot(igrid, theory_lipad / norm_lipad, color="k", lw=1.5, ls="--", label="LIPAD (legacy) capture radius")
    ax.errorbar(inc_mean, rate / norm, yerr=err / norm, fmt="o", color="C3", label="Swiftest-LIPAD")
    ax.set_xlabel("Inclination of the embryo (rad)")
    ax.set_xlim(0, igrid[-1])
    ax.set_ylim(0, None)
ax1.set_ylabel(r"Pebble accretion rate ($M_\oplus$/yr)")
ax1.set_title(rf"Embryos of {M_EMB} $M_\oplus$ at {R0:.0f} AU, pebbles with Stokes number {TAU:.1f}")
ax1.legend(loc="upper right")
ax2.set_ylabel("Rate relative to a flat orbit")
ax2.set_title("The same, each normalized to its flat-orbit rate")
plt.show()
