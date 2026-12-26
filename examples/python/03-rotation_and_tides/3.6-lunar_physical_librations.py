r"""
The Moon's Physical Librations and Cassini State
================================================

The Moon turns once per orbit, but not uniformly. The Earth and the Sun torque its permanent figure, and the Moon's
rotation answers with small periodic wobbles about the mean, the physical librations, which lunar laser ranging (LLR)
measures to milliarcseconds. Its spin axis also does not stand straight up from its orbit: it sits in a Cassini state,
tilted by about 1.54 degrees from the ecliptic pole, on the side opposite the orbit pole, and precesses with the orbit's
18.6-year node.

This example gives the Moon everything needed to reproduce those motions:

* the gravity field measured by GRAIL, to degree 3, turned with the Moon by its ``attitude``,
* its moments of inertia from LLR,
* a figure that responds to the tides with a layered rheology tuned to LLR: the slow mantle modes of Gevorgyan,
  Matsuyama & Ragazzo (2023), which set the Moon's fluid shape, and a band of fast modes fit to the tidal Love number
  and Q that LLR measures (Williams et al. 2014; Williams & Boggs 2015), fourteen relaxation modes in all, from hours
  to tens of millions of years (``k2_elastic``, ``k2_mode``, ``relaxation_time``), each started in the steady state of
  the present motion,
* a spherical fluid core that keeps its own spin, coupled to the mantle by friction (``core_inertia``,
  ``core_friction``), with the values from LLR (Williams et al. 2014).

The Earth is the central body, and the Sun is an external perturber, so the solar terms in the librations come out of
the run too. It reproduces:

* the Cassini state, with the tilt measured by LLR,
* the free libration in longitude, with the period measured by LLR (1056.13 days, Rambaux & Williams 2011),
* the forced librations in longitude, against the theory of Eckhardt (1981),
* a core whose spin axis stays near the ecliptic pole while the mantle's precesses around it.

The run covers 60 years, which takes about a second.
"""

import tempfile

import astropy.constants as const
import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pyshtools
from astroquery.jplhorizons import Horizons
from scipy.optimize import brentq, minimize_scalar, nnls
from scipy.spatial.transform import Rotation

import swiftest

# %%
# The Moon's Figure
# -----------------
#
# The GRAIL field GRGM1200B, cut to degree 3, with the degree-1 terms set to zero so that its origin is the center of
# mass. The polar moment :math:`C` comes from the LLR values of :math:`\beta = (C - A)/B`, :math:`\gamma = (B - A)/C`
# and the mean moment :math:`I/(m R^2)` (Williams et al. 2014). ``Ip`` holds the moments of the spherical Moon on which
# the figure is built, in units of :math:`m R^2`: the figure itself, and the moments that go with it, come from the
# degree-2 terms of the field and from the tides.

M_earth, M_sun = const.M_earth.to_value(u.kg), const.M_sun.to_value(u.kg)
G = const.G.to_value(u.km**3 / (u.kg * u.day**2))

grail = pyshtools.datasets.Moon.GRGM1200B(lmax=3)
c_lm = grail.coeffs.copy()
c_lm[:, 1, :] = 0.0
R_moon = (grail.r0 * u.m).to_value(u.km)
M_moon = (grail.gm * u.m**3 / u.s**2 / const.G).to_value(u.kg)
J2, C22 = -c_lm[0, 2, 0] * np.sqrt(5), c_lm[0, 2, 2] * np.sqrt(5 / 12)
beta, gamma, I_mean = 631.0213e-6, 227.7317e-6, 0.392728
C_moon = I_mean * 3 * (1 + beta) / (3 + beta + gamma - beta * gamma)
print(f"J2 = {J2:.4e}, C22 = {C22:.4e}, C/(m R^2) = {C_moon:.5f}")

# %%
# The Layered Rheology, Tuned to LLR
# ----------------------------------
#
# A figure that responds to the tides has a Love number that depends on the period of the tide. Gevorgyan, Matsuyama
# & Ragazzo (2023) showed that the five-layer interior model of the Moon (crust, mantle, a low-viscosity zone at the
# base of the mantle, and a fluid and a solid core) responds exactly as an elastic part plus a sum of relaxation modes,
#
# .. math::
#
#    k_2(\omega) = k_E + \sum_i \frac{k_i}{1 + i \omega \tau_i},
#
# and listed the modes in their Table 2: for each, :math:`s_i = -1/\tau_i` and :math:`r_i`, with :math:`k_i = r_i
# \tau_i`. Modes 1 to 4 relax in ten seconds and have :math:`k_i < 10^{-14}`, so they are part of the elastic response.
# The amplitudes are computed from the first two columns of the table: its third column, the rounded
# :math:`\tau_i r_i`, prints 1.05 for mode 9, where :math:`r_9 / |s_9| = 1.12`.
#
# Their modes 7 to 13, which relax over 60 years to millions of years, carry almost all of the fluid response,
# :math:`k_f = k_E + \sum k_i`, and so the Moon's shape under its spin and the Earth's tide. At the periods of the
# tides, from weeks to years, the dissipation comes from the two modes of the low-viscosity zone, which relax in 12 and
# 18 days. Two Maxwell modes make a peak of dissipation: their Q is 42 at a month, against 38 from LLR, rises to 79 at
# the fortnightly tide and falls to 28 at half a year. LLR finds instead a Q that hardly depends on the period: 38 ± 4
# at a month and 41 ± 9 at a year (Williams & Boggs 2015).
#
# So the slow modes are kept, and the two fast ones are replaced by a band of modes whose lag :math:`-\mathrm{Im}\,k_2
# = k_2/Q` follows LLR's Q, a power law through 38 at a month and 41 at a year, from 10 days to 1000 days: relaxation
# times spaced evenly in log, two per decade, and amplitudes from a nonnegative least-squares fit of the lag, less that
# of the slow modes (as ``swiftest.flat_q_modes`` fits a flat Q). The elastic part then gives the monthly
# :math:`k_2 = 0.02416` of GRAIL and LLR (Williams et al. 2014).

s_i = np.array([-9.4591261374e-7, -6.3419112927e-7, -5.0230520036e-10, -1.7092727755e-12, -1.3953038400e-12,
                -1.2295875216e-13, -2.4641040361e-14, -2.4038824848e-14, -7.9022589544e-17])  # 1/s  # fmt: skip
r_i = np.array([8.1074541438e-10, 8.5289052773e-10, 2.8740137719e-14, 6.2186426095e-15, 1.5631724063e-12,
                3.4739850530e-14, 8.1522986569e-17, 2.1438046989e-17, 4.0680469600e-20])  # fmt: skip
tau_gmr = (-1 / s_i * u.s).to_value(u.day)
k_gmr = -r_i / s_i
k_E_gmr = 0.024068
month, year = 27.212, u.yr.to(u.day)  # d
k2_month = 0.02416


def lag(k, tau, period):
    """The lag -Im k2 of relaxation modes with Love numbers k and times tau, at the periods of the tide."""
    wt = (2 * np.pi / period)[:, None] * tau
    return np.sum(k * wt / (1 + wt**2), axis=1)


def q_llr(period):
    """LLR's Q: the power law through 38 at a month and 41 at a year."""
    return 38.0 * (period / month) ** (np.log(41.0 / 38.0) / np.log(year / month))


k_slow, tau_slow = k_gmr[2:], tau_gmr[2:]
band = np.geomspace(10.0, 1000.0, 300)
tau_fit = 10.0 ** np.arange(np.log10(band[0] / (2 * np.pi)) - 0.5, np.log10(band[-1] / (2 * np.pi)) + 0.5 + 1e-9, 0.5)
target = k2_month / q_llr(band) - lag(k_slow, tau_slow, band)
wt = (2 * np.pi / band)[:, None] * tau_fit
k_fit, _ = nnls(wt / (1 + wt**2) / target[:, None], np.ones(len(band)))
k_mode = np.append(k_fit[k_fit > 0], k_slow)
tau_d = np.append(tau_fit[k_fit > 0], tau_slow)
k_E = k2_month - np.sum(k_mode / (1 + (2 * np.pi / month * tau_d) ** 2))
print(f"{len(k_mode)} modes, k_E = {k_E:.5f}, k_f = {k_E + k_mode.sum():.4f}")

# %%
# The figure compares the two Love numbers with LLR: the monthly :math:`k_2` of GRAIL and LLR, and :math:`k_2/Q` at a
# month and a year (Williams & Boggs 2015).

period = np.logspace(-0.5, 9, 400)  # d


def love(ke, k, tau):
    return ke + np.sum(k / (1 + 1j * (2 * np.pi / period[:, None]) * tau), axis=1)


k2_gmr, k2 = love(k_E_gmr, k_gmr, tau_gmr), love(k_E, k_mode, tau_d)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True)
ax1.semilogx(period, k2_gmr.real, lw=1, ls="--", color="C7", label="Gevorgyan et al. (2023)")
ax1.semilogx(period, k2.real, lw=2, label="Tuned to LLR")
ax1.errorbar([month], [k2_month], yerr=[0.00022], fmt="o", ms=8, color="k", label="GRAIL and LLR, 1 month")
ax1.set_ylabel(r"Re $k_2$")
ax1.set_yscale("log")
ax1.legend()
ax2.loglog(period, -k2_gmr.imag, lw=1, ls="--", color="C7")
ax2.loglog(period, -k2.imag, lw=2)
q_obs, dq = np.array([38.0, 41.0]), np.array([4.0, 9.0])
ax2.errorbar([month, year], k2_month / q_obs, yerr=k2_month * dq / q_obs**2, fmt="o", ms=8, color="k", label="LLR")
ax2.set_ylabel(r"$k_2 / Q = -$Im $k_2$")
ax2.set_xlabel("Period of the tide (days)")
ax2.legend()
ax1.set_title("The Moon's tidal response")
fig.tight_layout()

# %%
# The Orbit and the Cassini State
# -------------------------------
#
# The states of the Moon and the Earth at J2000 come from JPL Horizons. ``host_rh`` and ``host_vh`` are the state of
# this simulation's central body, the Earth, relative to the Sun; Swiftest moves the host to the Earth-Moon
# barycenter.
#
# A short run of the orbit alone gives the mean motion :math:`n`, the regression rate :math:`g` of the node and the
# inclination :math:`i` to the ecliptic. Peale's (1969) condition for the Cassini state then gives the tilt
# :math:`\theta` of the spin axis from the ecliptic pole:
#
# .. math::
#
#    K \cos(\theta + i) \sin(\theta + i) = \sin\theta, \qquad
#    K = \frac{3 G M_\oplus \langle r^{-3} \rangle}{2 n |g|} \, \frac{J_2 + 2 C_{22}}{C}.
#
# The Moon starts with its spin axis there, spinning at the mean motion, with its long axis toward the mean direction of
# the Earth: the instantaneous direction turned about the orbit normal by the equation of center.

dt = 0.25  # d


def vectors(target, center):
    v = Horizons(id=target, location=center, epochs=2451545.0, id_type=None).vectors(refplane="ecliptic")
    au = u.au.to(u.km)  # Horizons gives AU and AU/d
    return (np.array([float(v[k][0]) for k in ("x", "y", "z")]) * au,
            np.array([float(v[k][0]) for k in ("vx", "vy", "vz")]) * au)  # fmt: skip


moon_rv = vectors("301", "500@399")
earth_rv = vectors("399", "500@10")


def lunar_system(simdir, years, att=None, rate=None):
    """The Earth, the Moon and the Sun. With att, the Moon's principal axes (columns) and its spin rate (rad/d)."""
    sim = swiftest.Simulation(simdir=simdir, integrator="whm", DU="km", TU="d", MU="kg", tstop=years * u.yr, dt=dt,
                              tstep_out=1.0, rotation=True, general_relativity=False, verbose=False)  # fmt: skip
    sim.add_body(name="Earth", mass=M_earth, radius=const.R_earth.to_value(u.km), rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    kw = {}
    if att is not None:
        q = Rotation.from_matrix(att).as_quat()
        kw = {
            "rot": np.degrees(rate) * att[:, 2],
            "attitude": [q[3], q[0], q[1], q[2]],
            "Ip": [C_moon] * 3,
            "c_lm": c_lm,
            "k2_elastic": k_E,
            "k2_mode": k_mode,
            "relaxation_time": tau_d,
            "core_inertia": 7e-4 * C_moon,
            "core_friction": 1.64e-8 * C_moon,
            "core_rot": [0.0, 0.0, np.degrees(rate)],
        }
    sim.add_body(name="Moon", mass=M_moon, radius=R_moon, rh=moon_rv[0], vh=moon_rv[1], **kw)
    child = sim.add_external_perturbers(host_rh=earth_rv[0], host_vh=earth_rv[1], step_multiplier=16, verbose=False)
    child.add_body(name="Sun", mass=M_sun, radius=const.R_sun.to_value(u.km), rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.run()
    return sim.to_xarray("data")


def orbit(data):
    """The Moon's orbit: its normal, longitude in the orbit and fits of the mean longitude, node and pericenter."""
    m = data.sel(name="Moon")
    t = data.time.values
    rh, vh = m.rh.values, m.vh.values
    h_hat = np.cross(rh, vh)
    h_hat /= np.linalg.norm(h_hat, axis=1)[:, None]
    node = np.unwrap(np.arctan2(h_hat[:, 0], -h_hat[:, 1]))
    nvec = np.column_stack([np.cos(node), np.sin(node), np.zeros_like(node)])
    arg_lat = np.arctan2(np.sum(np.cross(nvec, rh) * h_hat, axis=1), np.sum(nvec * rh, axis=1))
    lam = np.unwrap(node + arg_lat)
    varpi = np.unwrap(np.radians(m.capom.values + m.omega.values))
    return {
        "t": t,
        "rh": rh,
        "h_hat": h_hat,
        "lam": lam,
        "inc": np.degrees(np.arccos(h_hat[:, 2])).mean(),
        "lam_fit": np.polyfit(t, lam, 1),
        "node_fit": np.polyfit(t, node, 1),
        "varpi_fit": np.polyfit(t, varpi, 1),
    }


with tempfile.TemporaryDirectory() as tmpdir:
    o = orbit(lunar_system(f"{tmpdir}/orbit", 20.0))
n, g = o["lam_fit"][0], o["node_fit"][0]
r = np.linalg.norm(o["rh"], axis=1)
K = 3 * G * M_earth * np.mean(r**-3.0) / (2 * n * abs(g)) * (J2 + 2 * C22) / C_moon
i_orb = np.radians(o["inc"])
theta = brentq(lambda x: K * np.cos(x) * np.sin(x) - np.sin(x - i_orb), i_orb, i_orb + 0.1) - i_orb
print(f"node period {(2 * np.pi / abs(g) * u.day).to(u.yr):.2f}, i = {o['inc']:.4f} deg")
print(f"Peale tilt {np.degrees(theta):.4f} deg")

h0 = np.cross(*moon_rv)
h0 /= np.linalg.norm(h0)
node0 = np.arctan2(h0[0], -h0[1])
s_hat = np.array([-np.sin(theta) * np.sin(node0), np.sin(theta) * np.cos(node0), np.cos(theta)])
toward = Rotation.from_rotvec((np.polyval(o["lam_fit"], 0.0) - o["lam"][0]) * h0).apply(-moon_rv[0])
x_b = toward - (toward @ s_hat) * s_hat
x_b /= np.linalg.norm(x_b)
att = np.column_stack([x_b, np.cross(s_hat, x_b), s_hat])

# %%
# The Librations in Longitude
# ---------------------------
#
# The libration in longitude :math:`\tau` is the angle of the long axis from the mean direction of the Earth: the
# Moon's rotation angle (:math:`\phi + \psi` of its Euler angles) less its mean longitude and :math:`\pi`. It is fitted
# with a free libration of adjustable period and the forced terms, whose arguments are the Delaunay arguments: the mean
# anomalies :math:`l` of the Moon and :math:`l'` of the Sun, the argument of latitude :math:`F`, the elongation
# :math:`D` and the longitude of the node :math:`\Omega`. The terms in :math:`l - F` (the argument of perigee, with a
# period of six years) and :math:`\Omega` (18.6 years) complete only a few cycles in the run, so they are fitted to
# absorb them, not to measure them.
#
# The start leaves a free libration of several hundred arcseconds. The free libration of the real Moon is about one
# arcsecond (Rambaux & Williams 2011). The first fit measures the free libration at the start, and the second
# run starts with it taken out: the Moon is turned back by it about its spin axis and the spin rate is corrected. The
# period of the free libration is measured in the first run, where the free libration is large, and the second fit
# keeps it.

years = 60.0
args_names = ["l'", "l", "2F-2D", "2l-2D", "l-2D", "2l-2F", "l-F", "Omega", "2l'", "2l", "2D"]
arcsec = u.rad.to(u.arcsec)


def librations(data, o, P=None):
    """The libration in longitude and its fit: free period (fitted unless P is given), free and forced parts."""
    t = o["t"]
    q = data.sel(name="Moon").attitude.values
    R = Rotation.from_quat(np.column_stack([q[:, 1], q[:, 2], q[:, 3], q[:, 0]]))
    eul = R.as_euler("ZXZ")
    tau = np.unwrap(eul[:, 0] + eul[:, 2]) - np.polyval(o["lam_fit"], t) - np.pi
    tau -= 2 * np.pi * np.round(tau.mean() / (2 * np.pi))
    lam_bar = np.polyval(o["lam_fit"], t)
    l_moon = lam_bar - np.polyval(o["varpi_fit"], t)
    F = lam_bar - np.polyval(o["node_fit"], t)
    # The Sun's mean longitude and mean anomaly from the Earth-Moon barycenter's osculating orbit at J2000
    mu = G * (M_sun + M_earth + M_moon)
    rb = earth_rv[0] + M_moon / (M_earth + M_moon) * moon_rv[0]
    vb = earth_rv[1] + M_moon / (M_earth + M_moon) * moon_rv[1]
    a = 1 / (2 / np.linalg.norm(rb) - vb @ vb / mu)
    ev = np.cross(vb, np.cross(rb, vb)) / mu - rb / np.linalg.norm(rb)
    e = np.linalg.norm(ev)
    nu = np.arctan2(np.cross(ev, rb)[2] / e, ev @ rb / e)
    E = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(nu / 2))
    lp = E - e * np.sin(E) + np.sqrt(mu / a**3) * t
    D = lam_bar - (np.arctan2(ev[1], ev[0]) + np.pi + lp)
    node = lam_bar - F
    args = [lp, l_moon, 2 * F - 2 * D, 2 * l_moon - 2 * D, l_moon - 2 * D, 2 * l_moon - 2 * F, l_moon - F, node]
    args += [2 * lp, 2 * l_moon, 2 * D]
    cols = sum(([np.sin(x), np.cos(x)] for x in args), [])

    def fit(P):
        w = 2 * np.pi / P
        X = np.column_stack([np.ones_like(t), t, np.cos(w * t), np.sin(w * t)] + cols)
        c, *_ = np.linalg.lstsq(X, tau, rcond=None)
        return c, tau - X @ c

    if P is None:
        P = minimize_scalar(lambda P: np.sum(fit(P)[1] ** 2), bounds=(900, 1200), method="bounded").x
    c, res = fit(P)
    return {"t": t, "tau": tau, "P": P, "c": c, "res": res, "forced": c[4:].reshape(-1, 2), "R": R, "args": args}


with tempfile.TemporaryDirectory() as tmpdir:
    data = lunar_system(f"{tmpdir}/first", years, att, n)
    lib = librations(data, orbit(data))
    free0, w = lib["c"][2], 2 * np.pi / lib["P"]
    print(f"first run: free libration {np.hypot(*lib['c'][2:4]) * arcsec:.1f} arcsec")
    print(f"free libration period {lib['P']:.1f} d (LLR 1056.13 d)")
    att = Rotation.from_rotvec(-free0 * s_hat).as_matrix() @ att
    data = lunar_system(f"{tmpdir}/moon", years, att, n - lib["c"][3] * w)
    o = orbit(data)
    lib = librations(data, o, P=lib["P"])
    moon = data.sel(name="Moon")
    rot, core = moon.rot.values, moon.core_rot.values

print(f"second run: free libration {np.hypot(*lib['c'][2:4]) * arcsec:.2f} arcsec")
print(f"residual of the fit {lib['res'].std() * arcsec:.3f} arcsec")
eckhardt = {"l'": 90.705, "l": -16.795, "2F-2D": 1.647}
print("forced librations (arcsec):   sin       cos    Eckhardt (1981)")
for name, (s, c) in zip(args_names, lib["forced"] * arcsec, strict=True):
    print(f"  {name:6s} {s:+10.3f} {c:+9.3f}   {eckhardt.get(name, '')}")

# %%
# The figure shows the libration over the first four years, with the free libration taken out, and Eckhardt's three
# largest terms. The annual term, from the Sun's pull on the figure as the Earth-Moon pair goes round the Sun, has an
# amplitude of 90 arcseconds; the anomalistic monthly term, from the Earth's pull on the figure along the eccentric
# orbit, has 17. The terms in :math:`2l - 2F`, :math:`2l - 2D` and :math:`l - 2D`, which Eckhardt's three largest
# leave out, make up most of the difference between the curves. The bars compare the amplitudes of the fitted terms with Eckhardt's.

t, c = lib["t"], lib["c"]
w = 2 * np.pi / lib["P"]
free = c[2] * np.cos(w * t) + c[3] * np.sin(w * t)
tau_forced = (lib["tau"] - c[0] - c[1] * t - free) * arcsec
model = sum(v * np.sin(lib["args"][args_names.index(k)]) for k, v in eckhardt.items())

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 7))
t_yr = (t * u.day).to_value(u.yr)
show = t_yr < 4
ax1.plot(t_yr[show], tau_forced[show], lw=2, label="Swiftest")
ax1.plot(t_yr[show], model[show], lw=1, ls="--", color="k", label="Eckhardt (1981), three largest terms")
ax1.set_ylim(-140, 180)
ax1.legend(loc="upper right", ncol=2, fontsize="small")
ax1.set_xlabel("Years since J2000")
ax1.set_ylabel(r"$\tau$ less the free libration (arcsec)")
ax1.set_title(f"Libration in longitude; free period {lib['P']:.1f} d (LLR: 1056.13 d)")
amp = np.hypot(lib["forced"][:, 0], lib["forced"][:, 1]) * arcsec
x = np.arange(len(args_names))
ax2.bar(x - 0.2, amp, width=0.4, label="Swiftest")
ax2.bar([args_names.index(k) + 0.2 for k in eckhardt], [abs(v) for v in eckhardt.values()], width=0.4,
        label="Eckhardt (1981)")  # fmt: skip
ax2.set_xticks(x, args_names)
ax2.set_yscale("log")
ax2.set_ylabel("Amplitude (arcsec)")
ax2.set_xlabel("Argument")
ax2.legend()
fig.tight_layout()

# %%
# The Cassini State and the Core
# ------------------------------
#
# Seen from above the ecliptic, the orbit pole goes round the ecliptic pole once every 18.6 years, 5.15 degrees away,
# and the Moon's spin axis follows it on the opposite side, about 1.54 degrees away: the two poles and the ecliptic pole
# stay in one plane (Cassini's third law). The fluid core is coupled to the mantle so weakly, over about a century,
# that its spin cannot follow the mantle's precession: its axis stays close to the ecliptic pole, and the mantle turns
# about the core at an angle equal to the mantle's tilt.

zb = lib["R"].as_matrix()[:, :, 2]
core_hat = core / np.linalg.norm(core, axis=1)[:, None]
tilt = np.degrees(np.arccos(zb[:, 2]))
print(f"tilt of the spin axis from the ecliptic pole: {tilt.mean():.4f} deg (LLR 1.543 deg)")


def deg_xy(vec):
    return np.degrees(vec[:, 0]), np.degrees(vec[:, 1])


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5), gridspec_kw={"width_ratios": [1, 1.1]})
ax1.plot(*deg_xy(o["h_hat"]), lw=1, label="Orbit pole")
ax1.plot(*deg_xy(zb), lw=1, label="Spin axis of the mantle")
ax1.plot(*deg_xy(core_hat), lw=1, label="Spin axis of the core")
ax1.plot(0, 0, "k+", ms=10)
for k in np.linspace(0, (18.6 * u.yr).to_value(u.day), 4, endpoint=False).astype(int):  # daily frames
    ax1.plot([np.degrees(o["h_hat"][k, 0]), np.degrees(zb[k, 0])], [np.degrees(o["h_hat"][k, 1]), np.degrees(zb[k, 1])],
             "k:", lw=1)  # fmt: skip
ax1.set_aspect("equal")
ax1.set_xlabel("Ecliptic x (deg)")
ax1.set_ylabel("Ecliptic y (deg)")
ax1.set_title("Poles seen from the ecliptic pole (+); the core's stays near it")
ax1.legend(loc="upper right", fontsize="small")
ax2.plot(t_yr, tilt, lw=1, color="C1", label="Mantle from the ecliptic pole")
core_tilt = np.degrees(np.arccos(np.clip(core_hat[:, 2], -1, 1)))
ax2.plot(t_yr, core_tilt, lw=1, color="C2", label="Core from the ecliptic pole")
mc = np.sum(core_hat * zb, axis=1)
ax2.plot(t_yr, np.degrees(np.arccos(np.clip(mc, -1, 1))), lw=1, color="C7", label="Mantle from the core")
ax2.axhline(1.543, color="k", ls="--", lw=1, label="LLR tilt")
ax2.set_xlabel("Years since J2000")
ax2.set_ylabel("Angle (deg)")
ax2.legend(fontsize="small")
fig.tight_layout()
plt.show()
