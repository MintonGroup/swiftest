r"""
A Polar Orbiter over the Lunar South Pole
=========================================

Where does a low lunar orbiter make its closest approaches over six months?
Bosanac & Miceli (2026) [#bm2026]_ followed more than a million trial trajectories,
then grouped them by the shapes traced by their successive perilunes. Here we revisit
one member of global cluster 488, the highlighted orbit of their Figure 12c,f.
The test is whether its perilunes remain concentrated around the south pole for
180 days. A long lifetime by itself does not establish a frozen orbit.

.. [#bm2026] Bosanac, N. & Miceli, G. E. (2026). `Numerical exploration of low lunar,
   long-lifetime orbits <https://doi.org/10.1007/s10569-026-10334-x>`_.
   Celestial Mechanics and Dynamical Astronomy 138, 61.
   `Open PDF <https://pmc-oa-opendata.s3.amazonaws.com/PMC13635055.1/PMC13635055.1.pdf>`_ and
   `Online Resource 1 <https://pmc-oa-opendata.s3.amazonaws.com/PMC13635055.1/10569_2026_10334_MOESM2_ESM.txt>`_.
"""

import tempfile

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pyshtools
from astropy.time import Time
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq
from scipy.spatial.transform import Slerp
from swiftest.core import el2xv, xv2el

import swiftest

# %%
# Start at the published perilune
# -------------------------------
#
# Online Resource 1, line 212, gives the elements in lunar principal axes at
# 2025 January 1, 00:00 UTC (Table 1). At perilune the mean anomaly is zero.
# The original degree and order 100 truncation of GRGM900C supplies both GM
# and the 1738 km reference radius. The initial altitude is 50.48 km.

a0, e0, i0, node0, omega0 = 1863.0, 0.04, 90.0, 0.0, 270.0
grail = pyshtools.datasets.Moon.GRGM900C(lmax=100)
clm = grail.coeffs.copy()
clm[:, 1, :] = 0.0
radius = (grail.r0 * u.m).to_value(u.km)
mu = (grail.gm * u.m**3 / u.s**2).to_value(u.km**3 / u.day**2)
r0, v0 = el2xv([mu], [a0], [e0], [i0], [node0], [omega0], [0.0])

# %%
# Read the Moon and planets from DE421
# ------------------------------------
#
# The paper takes the lunar orientation and the Earth and Sun trajectories
# from DE421 throughout. Here DE421 supplies only the initial states. The
# three simulations then advance their own bodies, including the lunar spin.
#
# JPL Horizons serves only its current ephemeris, so read DE421 from SPICE
# kernels instead. Swiftest fetches these from NAIF's generic kernels on
# first use and caches them: the planetary ephemeris, the DE421 lunar
# orientation, and the frame kernel that names its principal axes MOON_PA.
# That frame gives the Moon's attitude and its instantaneous spin, librations
# included. The epoch is 2025 January 1, 00:00 UTC.

epoch = Time("2025-01-01", scale="utc")
de421 = {
    "source": "spice",
    "kernels": ["de421.bsp", "moon_pa_de421_1900-2050.bpc", "moon_080317.tf"],
    "body_frame": {"Moon": "MOON_PA"},
}


# %%
# Let the lunar figure respond
# ----------------------------
#
# Use the 14 relaxation modes fitted in Example 3.6, with the same mantle
# moments and fluid-core coupling. Both representations of the Moon start
# with the DE421 orientation and spin, and the fluid core with the same
# rate about the polar axis. The central Moon carries the full
# degree-100 field and the massive Moon in the Earth system carries degrees
# 2 and 3. Each evolves independently under the tides it experiences.

beta, gamma = 631.0213e-6, 227.7317e-6
C = 0.392728 * 3 * (1 + beta) / (3 + beta + gamma - beta * gamma)
figure = {
    "Ip": [C] * 3,
    "k2_elastic": 0.022749186427697562,
    "k2_mode": [
        0.000779178868508947,
        0.000466337114347744,
        0.00046221003485414,
        0.000449632272467927,
        0.000431081549542277,
        0.000418198753829639,
        0.000522489972664745,
        5.72164845165889e-05,
        0.00363818034115761,
        1.12030968559507,
        0.282532555997273,
        0.00330842307689364,
        0.000891809276225232,
        0.000514795450702726,
    ],
    "relaxation_time": [
        0.50329212104487,
        1.59154943091895,
        5.0329212104487,
        15.9154943091895,
        50.329212104487,
        159.154943091895,
        503.29212104487,
        23041.9156834908,
        6771344.0709827,
        8295020.58424355,
        94129729.4479153,
        469707200.041466,
        481474204.635965,
        146465385921.447,
    ],
    "core_inertia": 7e-4 * C,
    "core_friction": 1.64e-8 * C,
}

# %%
# Integrate the three levels
# --------------------------
#
# Use WHM at all levels for this long run (see Example 3.4 for the integrator
# comparison). The steps are 20 seconds, 20 minutes and 4 hours. Every level
# takes its states from DE421 and its physical properties from the Swiftest
# catalogue, and the central Moon takes the GRAIL field. Swiftest inserts the
# Moon and Earth hosts, correctly offset to their system barycenters. The
# seven other planets contribute direct tides alongside the Earth and Sun.


def propagate(folder, step=20):
    """Record the orbiter state and the Moon's attitude every two minutes."""
    with swiftest.Simulation(
        simdir=folder,
        integrator="whm",
        DU="km",
        TU="d",
        MU="kg",
        rotation=True,
        general_relativity=False,
        close_encounter_check=True,
        compute_conservation_values=False,
        ephemeris_date=epoch,
        dt=step * u.s,
        tstop=180.0,
        istep_out=120 // step,
        verbose=False,
    ) as lunar:
        lunar.add_solar_system_body("Moon", include_moons=False, **de421)
        moon = lunar.init_cond.isel(time=0).sel(name="Moon")
        core_rot = [0.0, 0.0, np.linalg.norm(moon.rot.values)]
        lunar.modify_body(name="Moon", Gmass=mu, radius=radius, c_lm=clm, core_rot=core_rot, **figure)
        # The published elements are in the lunar principal axes
        axes = moon.attitude.swiftest.rotation()
        lunar.add_body(name="Orbiter", rh=axes.apply(r0[0]), vh=axes.apply(v0[0]))
        earth = lunar.add_external_perturbers("Earth", step_multiplier=60, simdir="earth", integrator="whm", **de421)
        earth.set_parameter(rotation=True, general_relativity=False, close_encounter_check=True)
        earth.modify_body(name="Moon", radius=radius, c_lm=clm[:, :4, :4], core_rot=core_rot, **figure)
        planets = ["Mercury", "Venus", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]
        solar = earth.add_external_perturbers(
            ["Sun", *planets], step_multiplier=12, simdir="solar", integrator="whm", **de421
        )
        solar.set_parameter(rotation=True, general_relativity=True, close_encounter_check=True)
        lunar.run()
        data = lunar.to_xarray("data")
        orbiter = data.sel(name="Orbiter").transpose("time", ...)
        return (
            data.time.values.copy(),
            orbiter.rh.values.copy(),
            orbiter.vh.values.copy(),
            data.attitude.sel(name="Moon").transpose("time", ...).values.copy(),
        )


with tempfile.TemporaryDirectory() as tmp:
    time, r, v, attitude = propagate(tmp)


# %%
# Locate each perilune
# --------------------
#
# A minimum in Moon-centered distance occurs when the radial velocity changes
# from negative to positive. The paper located events inside the integrator.
# Here we bracket them with the two-minute output, then solve for the zero
# of the interpolated position dotted with velocity. Include the prescribed
# initial perilune just once.


def perilunes(t, positions, velocities, quaternions):
    """Return event times, altitude, eccentricity components and suborbiter directions."""
    rv = np.sum(positions * velocities, axis=1)
    brackets = np.flatnonzero((rv[:-1] < 0) & (rv[1:] >= 0))
    state = make_interp_spline(t, np.column_stack((positions, velocities)), k=7)

    def crossing(epoch):
        y = state(epoch)
        return y[:3] @ y[3:]

    events = np.array([0.0] + [brentq(crossing, t[j], t[j + 1]) for j in brackets if j > 0])
    # Use the instantaneous lunar principal axes for both diagnostics. The
    # velocity in the osculating elements is inertial, resolved in these axes.
    rotations = swiftest.rotation_from_attitude(quaternions)
    to_body = Slerp(t, rotations)(events).inv()
    y = state(events)
    pos, vel = to_body.apply(y[:, :3]), to_body.apply(y[:, 3:])
    distance = np.linalg.norm(pos, axis=1)
    _, e, _, _, omega = xv2el(np.full(len(events), mu), pos, vel)[:5]
    p = e * np.cos(np.radians(omega))
    q = e * np.sin(np.radians(omega))
    return events, distance - radius, p, q, pos / distance[:, None]


events, altitude, p, q, direction = perilunes(time, r, v, attitude)
# The osculating perilune argument is ill-conditioned for this polar orbit, so allow for roundoff in p and q
np.testing.assert_allclose([time[-1], altitude[0], p[0], q[0]], [180, 50.48, 0, -0.04], atol=1e-7, rtol=0)
latitude = np.degrees(np.arcsin(np.clip(direction[:, 2], -1, 1)))
print(f"{len(events)} perilunes including insertion over {time[-1]:.0f} days")
print(f"Perilune altitude: {altitude.min():.2f} to {altitude.max():.2f} km above the reference sphere")
print(f"Greatest angular distance from the south pole: {90 + latitude.max():.2f} degrees")
print(f"Perilune q: {q.min():.5f} to {q.max():.5f}")


# %%
# Compare with Figure 12c and 12f
# -------------------------------
#
# The left panel follows the eccentricity vector in the orbital plane.
# On the right, stereographic radius is proportional to the tangent of
# half the angular distance from the south pole. Zoom in on the pole to
# resolve the track. Both panels show only the published orbit starting
# at eccentricity 0.04. The authors also plot a second member of the family.
#
# The fine lines join consecutive perilunes. As in Section 4.2.2 of the
# paper, select the nearest actual event at half-day intervals. The bottom
# panel shows how the altitude at closest approach varies along the track.

targets = np.arange(0, events[-1], 0.5)
after = np.searchsorted(events, targets).clip(1, len(events) - 1)
indices = np.where(targets - events[after - 1] < events[after] - targets, after - 1, after)

fig = plt.figure(figsize=(10.4, 8), layout="constrained")
grid = fig.add_gridspec(2, 2, height_ratios=[2.2, 1])
phase = fig.add_subplot(grid[0, 0])
pole = fig.add_subplot(grid[0, 1], projection="polar")
height = fig.add_subplot(grid[1, :])
longitude = np.arctan2(direction[:, 1], direction[:, 0])
rho = np.tan(np.radians(90 + latitude) / 2)
for ax, x, y in ((phase, 1000 * p, 1000 * q), (pole, longitude, rho), (height, events, altitude)):
    ax.plot(x, y, lw=0.8, color="#526780", alpha=0.6)
    dots = ax.scatter(
        x[indices], y[indices], c=events[indices], s=11, cmap="viridis", vmin=0, vmax=180, edgecolors="none", zorder=3
    )
    ax.scatter(x[0], y[0], s=56, facecolor="white", edgecolor="#142a43", lw=1.6, zorder=4, clip_on=False)
    ax.grid(color="#c8d2dc", alpha=0.65, lw=0.7)
phase.set(xlabel=r"$10^3 e\cos\omega$", ylabel=r"$10^3 e\sin\omega$")
phase.set_title("Eccentricity at perilune", pad=16)
phase.annotate("Start", (0, -40), xytext=(14, 6), textcoords="offset points")
phase.margins(x=0.10, y=0.08)
pole.set_title("Perilunes over the south pole", pad=16)
pole.set_theta_zero_location("N")
pole.set_theta_direction(-1)
pole.set_thetagrids(np.arange(0, 360, 45), ["0°", "45°E", "90°E", "135°E", "180°", "135°W", "90°W", "45°W"])
pole.set_rlim(0, np.tan(np.radians(7) / 2))
pole.set_rgrids(np.tan(np.radians([2, 4, 6]) / 2), labels=["88°S", "86°S", "84°S"], angle=115)
pole.tick_params(labelsize=9)
height.set(xlim=(0, 180), xticks=np.arange(0, 181, 30), xlabel="Days since 1 January 2025", ylabel="Perilune altitude (km)")
for ax in (height, phase):
    ax.spines[["top", "right"]].set_visible(False)
bar = fig.colorbar(dots, ax=[phase, pole], shrink=0.86, pad=0.04, ticks=np.arange(0, 181, 30))
bar.set_label("Elapsed days")
fig.suptitle("180 days in a polar lunar orbit", fontsize=16)
plt.show()

# %%
# The eccentricity vector stays on the negative-q side, keeping perilune
# in the southern hemisphere. The altitude oscillates over successive lunar
# rotations. Compare the shape and extent of the tracks with Figure 12
# rather than expecting pointwise agreement. Swiftest advances the planets
# and the responding Moon, while the published calculation used prescribed
# ephemerides and lunar orientation with point-mass Earth and Sun perturbations.
