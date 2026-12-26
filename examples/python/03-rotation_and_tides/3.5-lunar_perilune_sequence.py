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
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation, Slerp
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
# Orient the Moon at the epoch
# ----------------------------
#
# The paper takes the lunar orientation and the Earth and Sun trajectories
# from DE421 throughout. Here DE421 supplies only the initial states. The
# three simulations then advance their own bodies, including the lunar spin.
#
# The columns of the matrix are the principal axes in ECLIPJ2000. From the
# SPICE kernels moon_080317.tf and moon_pa_de421_1900-2050.bpc, take the
# rotation R and its derivative from sxform("MOON_PA_DE421", "ECLIPJ2000", et)
# at et = 788961669.1838934 TDB seconds past J2000. The angular velocity
# comes from the skew matrix dR/dt times R transpose, converted to degrees/day.
# Rotate both inertial vectors into ecliptic axes without adding a frame velocity.

axes = np.array(
    [
        [-0.473517394081664, -0.880783676490047, -0.00118014015509845],
        [0.880438383613875, -0.473368468791925, 0.0273960838985252],
        [-0.0246886646357515, 0.0119334815650796, 0.999623960225164],
    ]
)
spin = np.array([-0.007247983765952193, 0.35703227423908956, 13.17182908712966])

# %%
# Geometric SPICE states at the same epoch, in km and km/s from de421.bsp
# (spkez with aberration correction NONE). The Moon is relative to Earth.
# Earth is relative to the Sun, as are planetary barycenters 1, 2 and 4 to 8.
# Storing these vectors here keeps the example independent of a SPICE install.

# fmt: off
states = {
    "Moon": [152116.875597601, -348772.773021786, -30661.4404852602, 0.932547350539611, 0.446665332505304, 0.0383515895199613],
    "Earth": [-26732723.1748628, 144658184.638052, -7643.65067047217, -29.7891842164625, -5.52988419665689, 9.24321672529686e-06],
    "Mercury": [-57939103.4166889, -24196559.1673406, 3336890.83456776, 8.70172394297677, -42.8413275857764, -4.29920060663926],
    "Venus": [67828588.4390984, 84107838.8424708, -2758658.13718904, -27.3683748802035, 21.8331676119178, 1.87902793782492],
    "Mars": [-78044616.886248, 228171445.213505, 6695370.96522567, -22.0099424570804, -5.78120576416475, 0.418625193436142],
    "Jupiter": [157979475.969666, 743718913.412908, -6623948.30240787, -12.9442901339834, 3.33225949566784, 0.275764005450799],
    "Saturn": [1415355862.92242, -263981879.150328, -51742453.8477063, 1.22779208230635, 9.48106498758913, -0.213933674594568],
    "Uranus": [1661078464.35078, 2407701206.36177, -12596541.7146963, -5.66832157989223, 3.5555850915519, 0.0866549940072822],
    "Neptune": [4469974780.99891, -94873742.0845913, -101052880.066343, 0.0679874011628091, 5.47261242479766, -0.114216811750802],
}
# fmt: on


def state(name):
    """Return the initial position and velocity in km and km/day (the table gives km and km/s)."""
    rv = np.array(states[name])
    return rv[:3], (rv[3:] * u.km / u.s).to_value(u.km / u.day)


# %%
# Let the lunar figure respond
# ----------------------------
#
# Use the 14 relaxation modes fitted in Example 3.6, with the same mantle
# moments and fluid-core coupling. Both representations of the Moon start
# with the same orientation and spin. The central Moon carries the full
# degree-100 field and the massive Moon in the Earth system carries degrees
# 2 and 3. Each evolves independently under the tides it experiences.

beta, gamma = 631.0213e-6, 227.7317e-6
C = 0.392728 * 3 * (1 + beta) / (3 + beta + gamma - beta * gamma)
figure = {
    "attitude": np.roll(Rotation.from_matrix(axes).as_quat(), 1),
    "rot": spin,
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
    "core_rot": [0.0, 0.0, np.linalg.norm(spin)],
}

# %%
# Integrate the three levels
# --------------------------
#
# Use WHM at all levels for this long run (see Example 3.4 for the integrator
# comparison). The steps are 20 seconds, 20 minutes and 4 hours. The two
# outer levels use the Swiftest catalogue for physical properties only.
# Replace the catalogue state vectors with the DE421 vectors above. Swiftest
# inserts the Moon and Earth hosts, correctly offset to their system barycenters.
# The seven other planets contribute direct tides alongside the Earth and Sun.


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
        dt=step * u.s,
        tstop=180.0,
        istep_out=120 // step,
        verbose=False,
    ) as lunar:
        lunar.add_body(name="Moon", Gmass=mu, radius=radius, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], c_lm=clm, **figure)
        lunar.add_body(name="Orbiter", rh=axes @ r0[0], vh=axes @ v0[0])
        r, v = state("Moon")
        earth = lunar.add_external_perturbers("Earth", host_rh=r, host_vh=v, step_multiplier=60, simdir="earth", integrator="whm")
        earth.set_parameter(rotation=True, general_relativity=False, close_encounter_check=True)
        earth.modify_body(name="Moon", c_lm=clm[:, :4, :4], **figure)
        planets = [name for name in states if name not in ("Earth", "Moon")]
        r, v = state("Earth")
        solar = earth.add_external_perturbers(
            ["Sun", *planets], host_rh=r, host_vh=v, step_multiplier=12, simdir="solar", integrator="whm"
        )
        solar.set_parameter(rotation=True, general_relativity=True, close_encounter_check=True)
        for name in planets:
            r, v = state(name)
            solar.modify_body(name=name, rh=r, vh=v)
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
    rotations = Rotation.from_quat(np.roll(quaternions, -1, axis=1))
    to_body = Slerp(t, rotations)(events).inv()
    y = state(events)
    pos, vel = to_body.apply(y[:, :3]), to_body.apply(y[:, 3:])
    distance = np.linalg.norm(pos, axis=1)
    _, e, _, _, omega = xv2el(np.full(len(events), mu), pos, vel)[:5]
    p = e * np.cos(np.radians(omega))
    q = e * np.sin(np.radians(omega))
    return events, distance - radius, p, q, pos / distance[:, None]


events, altitude, p, q, direction = perilunes(time, r, v, attitude)
np.testing.assert_allclose([time[-1], altitude[0], p[0], q[0]], [180, 50.48, 0, -0.04], atol=1e-9, rtol=0)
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
