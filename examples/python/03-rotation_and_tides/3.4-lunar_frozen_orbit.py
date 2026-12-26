r"""
A Low Lunar Orbit in Three Nested Systems
==========================================

Can a nearly circular orbit just above the Moon keep its eccentricity and argument of periapsis?
Figure 4 of Elipe & Lara (2003) [#elipe2003]_ follows a frozen orbit for one nodal period.
The authors used the zonal terms of Akim's lunar field through degree 7. Here we repeat their
three diagnostics with GRAIL gravity, a rotating, deformable Moon, and the Sun and planets.
Longitude now matters. A periodic orbit of the zonal problem need not close in this field.

We change one integrator at a time, starting at the shortest period. We measure the difference
in the orbiter's position against a refined solution and time the same 110.4 minutes in each run.

.. [#elipe2003] Elipe, A. & Lara, M. (2003). Frozen Orbits About the Moon.
   Journal of Guidance, Control, and Dynamics, 26(2), 238–243.
"""

import tempfile
from contextlib import chdir
from time import perf_counter

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pyshtools
from scipy.optimize import nnls
from scipy.spatial.transform import Rotation
from swiftest.core import driver, el2xv, xv2el

import swiftest

# %%
# The lunar field and its orientation
# ------------------------------------
#
# Use GRGM1200B from SHTOOLS through degree and order 100, including the longitude-dependent
# terms. Keep the model's GM and reference radius together. The origin is the lunar center
# of mass. The first download is cached by SHTOOLS.
#
# The default Swiftest catalogue epoch (MBCL) gives all three systems the same ecliptic
# axes and epoch without a live Horizons query. As in Example 3.1, use planetary system
# masses for unresolved satellites. Earth and the Moon are resolved separately here.

duration = 6624  # s
sample = 12  # s
grail = pyshtools.datasets.Moon.GRGM1200B(lmax=100)
clm = grail.coeffs.copy()
clm[:, 1, :] = 0.0
radius = (grail.r0 * u.m).to_value(u.km)
mu = (grail.gm * u.m**3 / u.s**2).to_value(u.km**3 / u.day**2)
planets = ["Sun", "Mercury", "Venus", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]

with tempfile.TemporaryDirectory() as tmp, swiftest.Simulation(simdir=tmp, DU="km", TU="d", MU="kg", verbose=False) as pair:
    pair.add_solar_system_body(["Earth", "Moon"], date="MBCL", include_moons=False)
    moon = pair.init_cond.sel(name="Moon").isel(time=0)
    moon_r, moon_v = moon.rh.values.copy(), moon.vh.values.copy()

# %%
# The Moon's tidal response
# --------------------------
#
# Repeat the fit in Example 3.6. Retain the seven slow mantle modes of Gevorgyan, Matsuyama
# & Ragazzo (2023) and fit the shorter relaxation times to the lunar laser ranging lag from
# 10 to 1000 days. The real part of the monthly Love number fixes the elastic term.
# Relaxation times are in days. The fluid core has its own spin.

s_i = np.array([-9.4591261374e-7, -6.3419112927e-7, -5.0230520036e-10, -1.7092727755e-12, -1.3953038400e-12,
                -1.2295875216e-13, -2.4641040361e-14, -2.4038824848e-14, -7.9022589544e-17])  # 1/s  # fmt: skip
r_i = np.array([8.1074541438e-10, 8.5289052773e-10, 2.8740137719e-14, 6.2186426095e-15, 1.5631724063e-12,
                3.4739850530e-14, 8.1522986569e-17, 2.1438046989e-17, 4.0680469600e-20])  # fmt: skip
tau_gmr = (-1 / s_i * u.s).to_value(u.day)
k_gmr = -r_i / s_i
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

# %%
# Approximate the Cassini geometry with a pole 1.54 degrees from the ecliptic pole,
# opposite the orbit pole. Point the long axis toward Earth projected into the equator.
# This short experiment omits the long free-libration adjustment of Example 3.6.
# The columns of ``axes`` define the *initial* lunar equator and prime meridian in inertial
# space. Keep this reporting frame fixed even as the Moon turns.

beta, gamma = 631.0213e-6, 227.7317e-6
C = 0.392728 * 3 * (1 + beta) / (3 + beta + gamma - beta * gamma)
h = np.cross(moon_r, moon_v)
h /= np.linalg.norm(h)
tilt = np.radians(1.54)
pole = np.r_[-np.sin(tilt) * h[:2] / np.linalg.norm(h[:2]), np.cos(tilt)]
x = -moon_r + (moon_r @ pole) * pole
x /= np.linalg.norm(x)
axes = np.column_stack([x, np.cross(pole, x), pole])
rate = 360 / 27.32166
spin = {
    "attitude": np.roll(Rotation.from_matrix(axes).as_quat(), 1),
    "rot": rate * pole,
    "Ip": [C] * 3,
    "k2_elastic": k_E,
    "k2_mode": k_mode,
    "relaxation_time": tau_d,
    "core_inertia": 7e-4 * C,
    "core_friction": 1.64e-8 * C,
    "core_rot": [0.0, 0.0, rate],
}

# %%
# From mean elements to a starting state
# ---------------------------------------
#
# Elipe & Lara give averages of 1759.2 km, 0.00055, 78.26 degrees and 270 degrees.
# Adopt the magnitude and direction of the mean eccentricity vector in the orbital plane
# as our convention for eccentricity and argument of periapsis. Start near the ascending node
# on the initial lunar prime meridian, with zero mean argument of latitude.
#
# The fitted osculating elements below are specific to this field, epoch and orientation.
# To reproduce the fit, start with the paper's values. After each 6-second all-WHM trial,
# add the target minus the trapezoidal time average to each of :math:`a, i, e\cos g, e\sin g`
# at the start. Recover :math:`e,g` with the norm and atan2, and reset :math:`M=-g`.
# The code reports the averages again on the refined trajectory.

a0, e0, i0, g0 = 1759.89436663, 0.000658389004, 78.27251496, 296.079201
r0, v0 = el2xv([mu], [a0], [e0], [i0], [0.0], [g0], [360 - g0])

# %%
# Build the hierarchy
# -------------------
#
# The order in the plots is Moon, Earth, Sun. Each child step spans a whole number of
# steps of its parent. The nominal steps are
# 12, 276 and 1656 seconds. IAS15 can subdivide these intervals adaptively. The Moon
# appears as the central body and again as the massive host in the Earth simulation.
# The two copies start with the same spin and rheology and evolve independently.
# The Earth simulation uses the degree-3 field of Example 3.6. The massless orbiter
# samples the degree-100 field. All direct tides pass inward, including the Sun's.
#
# Earth enters the outer simulation automatically as the Earth–Moon barycenter, completing
# the eight planets. Relativity is enabled on that level as in Example 3.1.


def model(root, methods, step):
    """Set up the same physical experiment for one choice of integrators and timestep."""
    inner, middle, outer = methods
    sim = swiftest.Simulation(
        simdir=root,
        DU="km",
        TU="d",
        MU="kg",
        integrator=inner,
        rotation=True,
        dt=step * u.s,
        tstop=duration * u.s,
        istep_out=sample // step,
        general_relativity=False,
        close_encounter_check=True,
        compute_conservation_values=False,
        verbose=False,
    )
    sim.add_body(name="Moon", Gmass=mu, radius=radius, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], c_lm=clm, **spin)
    sim.add_body(name="Orbiter", rh=axes @ r0[0], vh=axes @ v0[0])
    earth = sim.add_external_perturbers(
        "Earth", host_rh=moon_r, host_vh=moon_v, step_multiplier=23, simdir="earth", integrator=middle
    )
    earth.set_parameter(rotation=True, general_relativity=False, close_encounter_check=True)
    earth.modify_body(name="Moon", c_lm=clm[:, :4, :4], **spin)
    solar = earth.add_external_perturbers(planets, step_multiplier=6, simdir="solar", integrator=outer)
    solar.set_parameter(rotation=True, general_relativity=True, close_encounter_check=True)
    return sim


# %%
# Time the compiled driver, including initialization and output. Saving inputs once
# and calling the driver directly separates integration from Python setup and analysis.
# The first pass warms up the solver. Each subsequent pass replaces the previous output.
# All comparisons use the same 553 epochs, including both endpoints.

seconds = np.arange(0, duration + 1, sample)


def integrate(methods, step, repeats=3):
    """Return positions, osculating elements and median driver wall time."""
    with tempfile.TemporaryDirectory() as tmp, model(tmp, methods, step) as sim:
        sim.save()
        elapsed = []
        with chdir(tmp):
            for _ in range(repeats + 1):
                start = perf_counter()
                driver(methods[0], "param.yaml", "QUIET")
                elapsed.append(perf_counter() - start)
        sim.read_output_file(verbose=False)
        state = sim.to_xarray("data").sel(name="Orbiter").transpose("time", ...)
        np.testing.assert_allclose((state.time.values * u.day).to_value(u.s), seconds, rtol=0, atol=1e-8)
        r, v = state.rh.values @ axes, state.vh.values @ axes
        a, e, inc, _, g = xv2el(np.full(len(r), mu), r, v)[:5]
        return r, (a, e, inc, g), np.median(elapsed[1:])


cases = [
    ("whm", "whm", "whm"),
    ("ias15", "whm", "whm"),
    ("ias15", "ias15", "whm"),
    ("ias15", "ias15", "ias15"),
]
labels = [" : ".join(case).upper() for case in cases]
runs = [integrate(case, sample) for case in cases]

# %%
# The three diagnostics of Figure 4
# ----------------------------------
#
# Each line follows one complete integration. Staggered symbols identify coincident
# tracks. The dashed guides mark the published averages. The phase curve is easiest to
# read by following the path from the open circle. At very small eccentricity even a small
# change in the eccentricity vector can move the periapsis through a large angle.

minutes = (seconds * u.s).to_value(u.min)
colors = ["#174b73", "#cd5229", "#008477", "#80449b"]
markers = ["o", "s", "^", "D"]
fig = plt.figure(figsize=(11, 5.9), layout="constrained")
grid = fig.add_gridspec(2, 2, width_ratios=[1.2, 1])
sma = fig.add_subplot(grid[0, 0])
incl = fig.add_subplot(grid[1, 0], sharex=sma)
phase = fig.add_subplot(grid[:, 1])
for ax in (sma, incl, phase):
    ax.grid(alpha=0.16)
    ax.spines[["right", "top"]].set_visible(False)
for ax, value in ((sma, 1759.2), (incl, 78.26), (phase, 0.55)):
    ax.axhline(value, color="0.45", ls="--", lw=1)
phase.axvline(270, color="0.45", ls="--", lw=1)
for j, (_, elements, _) in enumerate(runs):
    a, e, inc, g = elements
    style = {
        "color": colors[j],
        "marker": markers[j],
        "markevery": (j * 11 + 5, 44),
        "ms": 4,
        "lw": 1.6 - 0.3 * j,
        "label": labels[j],
    }
    sma.plot(minutes, a, **style)
    incl.plot(minutes, inc, **style)
    phase.plot(g, e * 1000, **style)
phase.scatter(g[0], e[0] * 1000, s=76, facecolors="white", edgecolors="black", zorder=5)
phase.annotate("Start", (g[0], e[0] * 1000), xytext=(12, 8), textcoords="offset points")
sma.set(ylabel="Semimajor axis (km)", xlim=(0, minutes[-1]))
incl.set(xlabel="Time (minutes)", ylabel="Inclination (deg)")
phase.set(xlabel="Argument of periapsis (deg)", ylabel=r"Eccentricity ($\times 10^{-3}$)")
sma.tick_params(labelbottom=False)
for ax in (sma, incl):
    ax.ticklabel_format(axis="y", useOffset=False)
fig.legend(*sma.get_legend_handles_labels(), loc="outside lower center", ncols=2, frameon=False)
fig.suptitle("One low lunar orbit under GRAIL gravity", fontsize=15)
plt.show()

# %%
# Numerical agreement and cost
# -----------------------------
#
# Halve all three steps together, then halve them again with IAS15 at every level.
# The difference between these two reference solutions indicates how finely we can
# distinguish the four cases. It is a convergence check, not a bound on physical error.
# In particular, a small positional residual does not establish long-term stability.
# Use position rather than the periapsis angle as the error metric because the latter
# is poorly conditioned when the orbit is nearly circular.

half, _, _ = integrate(cases[-1], 6, repeats=1)
reference, (a, e, inc, g), _ = integrate(cases[-1], 3, repeats=1)


def average(x):
    """Trapezoidal average over equally spaced samples."""
    return np.mean((x[1:] + x[:-1]) / 2)


ecc = average(e * np.exp(1j * np.radians(g)))
print(f"Mean a = {average(a):.4f} km, mean i = {average(inc):.5f} deg")
print(f"Mean eccentricity vector: magnitude {abs(ecc):.7f}, direction {np.angle(ecc, deg=True) % 360:.3f} deg")
print(f"Minimum altitude above the {radius:g} km reference sphere: {np.min(np.linalg.norm(reference, axis=1)) - radius:.2f} km")


def distance(r):
    """Moon-relative position difference in metres at each common epoch."""
    return 1000 * np.linalg.norm(r - reference, axis=1)


errors = np.array([distance(r) for r, _, _ in runs])
rms = np.sqrt(np.mean(errors**2, axis=1))
check = np.sqrt(np.mean(distance(half) ** 2))
wall = np.array([elapsed for _, _, elapsed in runs])
print(f"Reference refinement RMS: {check:.3g} m")
print(f"{'Moon : Earth : Sun':<24} {'RMS (m)':>11} {'Peak (m)':>11} {'Median (s)':>12}")
for label, err, peak, t in zip(labels, rms, errors.max(axis=1), wall, strict=True):
    print(f"{label:<24} {err:11.3g} {peak:11.3g} {t:12.3f}")

# %%
# Compare the spread among the three IAS15 cases with the reference refinement.
# When the spread is smaller, the ranking has no significance. On this short arc
# the outer systems move through only a small part of their own orbits. Wall times
# include output and depend on the machine, thread count and filesystem.

fig, (accuracy, cost) = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True, layout="constrained")
rows = np.arange(len(cases))
accuracy.set_xscale("log")
accuracy.axvline(check, ls="--", color="0.4", lw=1.2, label="Reference refinement")
for j in rows:
    accuracy.scatter(rms[j], j, color=colors[j], marker=markers[j], s=75, zorder=3)
    cost.barh(j, wall[j], color=colors[j], height=0.52)
    cost.text(wall[j] + 0.02 * wall.max(), j, f"{wall[j]:.3f}", va="center")
accuracy.set_yticks(rows, labels)
accuracy.set_ylim(len(cases) - 0.5, -0.5)
accuracy.set_xlim(min(check, rms.min()) / 5, max(check, rms.max()) * 5)
accuracy.set(title="Position agreement", xlabel="RMS difference from refined IAS15 (m)")
accuracy.legend(loc="upper center", frameon=False, fontsize=9)
cost.set(title="Driver time", xlabel="Median of three runs (s)", xlim=(0, 1.28 * wall.max()))
for ax in (accuracy, cost):
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    ax.spines[["right", "top"]].set_visible(False)
plt.show()
