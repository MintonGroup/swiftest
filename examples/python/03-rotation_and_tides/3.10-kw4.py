r"""
Which fruit is Squannit?
========================



.. rubric:: By David Minton

The Near-Earth Object named Moshup and its companion moon Squannit are a fascinating pair
of asteroids that quite literally reshaped our understanding of what asteroids looked like.
When they were first described, these asteroids were known as (66391) 1999 KW4 Alpha and
Beta, and even today, many small body scientists are as likely to know the name "KW4" as
"Moshup" and "Squannit," which were the names bestowed upon them in 2019 [#mpc_database]_.

Moshup and Squannit are relatively small, about 1.5 km and 500 m in diameter, respectively.
They also orbit the Sun on a highly elliptical orbit that takes them from just a bit past
the Earth's orbit at aphelion (1.08 AU) to well inside the orbit of Mercury at perihelion
(0.2 AU).  In May of 2001, this pair of small asteroids made a very close approach to
Earth, coming to within only 0.032 AU away, which is only about 12 times farther away than
the Moon.

During this closest approach in 2001, the late Dr. Steve Ostro and colleagues were able to
observe them using the Goldstone and Arecibo observatories [#ostro_radar_2006]_. These
radar observations were used to produce a shape model of these two objects, which revealed
that the primary had a distinct ridge running along its equator, making it look a bit like
a spinning toy top or a walnut. Since then, we've discovered that many small asteroids have
a similar shape, including Ryugu, Bennu, and Didymos, three asteroids that have been
visited by spacecraft.

.. figure:: /_static/moshup_640x360.gif
   :alt: Animation of Squannit in orbit about the larger, spinning Moshup
   :align: center

   Squannit in orbit about Moshup, drawn from their radar shape models
   [#ostro_radar_2006]_.  After an animation by Dr. Steve Ostro and colleagues.

In contrast to the walnut shape of Moshup, Squannit is much more ellipsoidal.
Interestingly, the asteroid (65803) Didymos, which is roughly half the size of
Moshup, also has an equatorial ridge and also has a moon, called Dimorphos, that is quite
ellipsoidal in shape. Or at least it *was* quite ellipsoidal until NASA's DART spacecraft
impacted it in 2022 to form an enormous crater.

.. figure:: /_static/didymos-and-dimorphos-with-crater.jpeg
   :alt: Asteroids Didymos and Dimorphos imaged by the Hera spacecraft. ESA.
   :align: center

   Asteroids Didymos and Dimorphos imaged by the Hera spacecraft. ESA.


The small sizes of Moshup and Squannit, along with their orbits that dip so close to both
the Sun and the Earth, make them an ideal natural laboratory to study a phenomenon known
as the Binary Yarkovsky-O’Keefe-Radzievskii-Paddack effect (BYORP). To understand BYORP,
one must first understand YORP. The YORP effect arises due to the momentum carried by
photons being emitted by a warm body with an irregular shape [#rubincam_yorp_2000]_. The
irregular shape causes the momentum transfer to be asymmetric, leading to a torque that
slowly spins up or spins down the asteroid. If the asteroid has a satellite that is
tidally locked, the satellite acts like one big enormous lump on its side [#cuk_byorp_2005]_.
If the satellite itself has its own irregular shape, the spin up or spin down of the
satellite is transferred into a growing or shrinking of its orbit around the primary.


McMahon and Scheeres (2010) [#mcmahon_kw4_2010]_ used the shape model of Moshup and Squannit
from Ostro et al. (2006) [#ostro_radar_2006]_ to predict how much Squannit's orbit
should be changing due to the BYORP effect. Using an analytical model, they predicted an
average orbital expansion rate of about 7 cm per year for the system, given what was
known about the system at the time.  Later, Scheirich et al. (2021)
[#scheirich_satellite_2021]_ timed the mutual events of the pair from 2000 to 2019 and
found that the semimajor axis of Squannit only grows by **1.2 ± 0.3 cm per year**,
which is about 6 times slower than was predicted by McMahon and Scheeres.

In this example, we will use Swiftest to investigate the Moshup and Squannit system.
We will use Swiftest's nested n-body architecture to model the Moshup system orbit over
two years near the end of the period covered by the observational study of Scheirich et al. The
nested n-body allows us to model the perturbations on the system by the Sun and eight
planets. We will also use the mesh body functionality in Swiftest to model the
gravitational, rotational, and thermal effects arising from Moshup and Squannit's
irregular shapes. Swiftest also tracks eclipses, self-shadowing, and thermal radiation that
scatters off of the irregular surfaces onto other surfaces, including between Moshup and
Squannit.  We will also explore alternative shapes for Squannit, other than the one derived from radar
observations, which resembles a lumpy potato, in order to unlock the mystery of why
Squannit's orbit is moving so slowly.
"""

import hashlib
import io
import os
import tempfile
from pathlib import Path
from zipfile import ZipFile

import matplotlib.pyplot as plt
import numpy as np
import requests
from astropy.time import Time
from matplotlib.collections import PolyCollection
from scipy.constants import G, Julian_year, astronomical_unit, c, day, hour
from scipy.spatial.transform import Rotation

import swiftest
from swiftest.shape import ShapeModel, load_shape

# %%
# The pair of Scheirich et al.
# ----------------------------
#
# These are the values of their Table 4: the mean separation and period of the
# mutual orbit, the ecliptic longitude and latitude of its pole, the longitude
# of Squannit at an epoch, and the spin period of Moshup. The albedo follows from
# their :math:`p_V` and :math:`G`. They give both bodies the density of Moshup.

A, PERIOD = 2548.0, 17.45763 * hour
POLE = np.radians([329.6, -62.3])
L0, EPOCH, DRIFT = 40.0, 2455305.0, -0.65
SPIN = 360 / (2.7645 * hour)
DENSITY = 1970.0
ALBEDO = 0.162 * (0.290 + 0.684 * 0.24)
N = 2 * np.pi / PERIOD

# %%
# Download the radar shapes of Ostro et al. (2006) [#ostro_radar_2006]_
# from NASA PDS [#lawrence_radar_2020]_. The depths of the mutual events need a Squannit that is 30% larger
# than its radar shape, so scale it as Scheirich et al. do. Turn both bodies to
# their principal axes.

URL = "https://sbnarchive.psi.edu/pds4/non_mission/gbo.ast.jpl.radar.shape_models_V1_0.zip"
SHA = "d8cbc8d847c7568d7ddf06b92b4ae5ab2775bcb3dd0e1116050a2d75a468112e"
response = requests.get(URL, timeout=60)
response.raise_for_status()
raw = response.content
if hashlib.sha256(raw).hexdigest() != SHA:
    raise ValueError("Unexpected PDS bundle")


def principal(mesh):
    """Center a mesh and turn its principal axes to x, y and z, by the smallest angle."""
    mesh = mesh.centered()
    _, axes = mesh.principal_axes()
    axes = axes * np.sign(np.diag(axes))
    axes[:, 1] = np.cross(axes[:, 2], axes[:, 0])
    return mesh.rotated(axes.T)


radar = {}
with tempfile.TemporaryDirectory() as tmp, ZipFile(io.BytesIO(raw)) as bundle:
    for body in ["primary", "secondary"]:
        name = f"a66391_1999kw4_{body}.obj"
        path = Path(tmp) / name
        path.write_bytes(bundle.read(next(p for p in bundle.namelist() if p.endswith("/" + name))))
        radar[body] = principal(load_shape(path, unit="km", repair=False).to("m"))

moshup = radar["primary"]
squannit = radar["secondary"].scaled(1.3)
MASS = DENSITY * squannit.volume
print(f"Diameters of equal volume: {2 * moshup.radius:.0f} m and {2 * squannit.radius:.0f} m")

# %%
# The simulations
# ---------------
#
# Follow the pair for two years from 25 May 2017, just over four of its orbits about the
# Sun. An outer simulation holds the Sun and the eight planets, from JPL Horizons.
# Put Squannit where the solution of Scheirich et al. has it on that date, with
# its long axis toward Moshup.
#
# Moshup is oblate, so the period does not follow from the mass and distance
# alone. ``circular_orbit`` finds the total mass and the speed that give the
# period and mean separation of Table 4 to an isolated pair on a circular orbit.
#
# The meshes of both bodies catch and emit the sunlight. For its gravity we give Moshup
# only its overall ellipsoidal figure, of degree two. With the gravity of its whole
# polyhedron the orbit and the spin of Moshup trade a little angular momentum. In our tests this
# changed the baseline below by -0.2 to -1.1 cm per year over two years, depending on where
# Squannit starts. Squannit has the gravity of its polyhedron. The thermal inertia of
# 150 in SI units is the mean that Rozitis et al. (2018)
# [#rozitis_thermal_2018]_
# found for seven binary near-Earth asteroids. The emissivity of 0.9 is assumed.

START, DAYS = 2457898.5, 752.0
STEPS, SAMPLES = 64, 4
PLANETS = ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]

longitude, latitude = POLE
pole = np.array([np.cos(latitude) * np.cos(longitude), np.cos(latitude) * np.sin(longitude), np.sin(latitude)])
node = np.cross([0, 0, 1], pole)
node /= np.linalg.norm(node)
# From axes along the ascending node and the pole of the mutual orbit to the ecliptic
frame = Rotation.from_matrix(np.column_stack([node, np.cross(pole, node), pole]))
since = START - EPOCH
place = Rotation.from_euler("z", L0 + 360 * since * day / PERIOD + DRIFT * (since / 365.25) ** 2, degrees=True)


def integrate(shape, total, speed, *, sunlight=False, tides=False, sun=True, days=DAYS):
    response = {"rheology": "rubble_pile"} if tides else {}
    if sunlight:
        response |= {"gamma": 150.0, "albedo": ALBEDO, "emissivity": 0.9}
    tstop = days * day
    with tempfile.TemporaryDirectory() as root:
        sim = swiftest.Simulation(
            simdir=root,
            integrator="whm",
            DU="m",
            MU="kg",
            TU="s",
            general_relativity=True,
            rotation=True,
            shape_gravity_inner=10.0,
            shape_gravity_outer=11.0,
            mesh_radiation=sunlight,
            mesh_mutual_heating=sunlight,
            dt=tstop / round(tstop / PERIOD * STEPS),
            tstop=tstop,
            istep_out=STEPS // SAMPLES,
            verbose=False,
        )
        sim.add_body(
            name="Moshup",
            mass=total - MASS,
            shape=moshup,
            shape_lmax=2,
            rh=np.zeros(3),
            vh=np.zeros(3),
            rot=SPIN * pole,
            attitude=np.roll(frame.as_quat(), 1),
            **response,
        )
        facing = frame * place * Rotation.from_euler("z", 180, degrees=True)
        sim.add_body(
            name="Squannit",
            mass=MASS,
            shape=shape,
            shape_lmax=12,
            shape_gravity=True,
            rh=(frame * place).apply([A, 0, 0]),
            vh=(frame * place).apply([0, speed, 0]),
            rot=np.degrees(N) * pole,
            attitude=np.roll(facing.as_quat(), 1),
            **response,
        )
        if sun:
            outer = sim.add_external_perturbers(
                PLANETS,
                host_name="1999 KW4",
                date=Time(START, format="jd", scale="tdb"),
                step_multiplier=STEPS // SAMPLES,
                verbose=False,
            )
        sim.run()
        data = sim.to_xarray("data")
        moon = data.sel(name="Squannit")
        run = {"t": moon.time.values, "x": moon.rh.values, "v": moon.vh.values, "spin": data.sel(name="Moshup").rot.values}
        if sun:
            orbit = outer.to_xarray("data").sel(name="1999 KW4")
            run["sun"] = -np.column_stack([np.interp(run["t"], orbit.time, orbit.rh[:, k]) for k in range(3)])
        return {key: np.array(value) for key, value in run.items()}


def turning(x):
    """Angle that Squannit has turned about Moshup since the start."""
    turn = np.arctan2(np.linalg.norm(np.cross(x[:-1], x[1:]), axis=1), (x[:-1] * x[1:]).sum(axis=1))
    return np.concatenate([[0], np.cumsum(turn)])


def circular_orbit(shape):
    """Total mass and speed for the period and mean separation of Table 4, by Newton's method."""

    def miss(guess):
        run = integrate(shape, *guess, sun=False, days=20)
        whole = run["t"] <= 27 * PERIOD
        rate = np.polyfit(run["t"], turning(run["x"]), 1)[0]
        return np.array([N / rate - 1, np.linalg.norm(run["x"][whole], axis=1).mean() / A - 1])

    guess = np.array([N**2 * A**3 / G, N * A])
    for _ in range(6):
        error = miss(guess)
        if abs(error).max() < 1e-6:
            return guess
        steps = guess * [1e-3, 1e-4]
        slope = np.column_stack([(miss(guess + step) - error) / step.sum() for step in np.diag(steps)])
        guess = guess - np.linalg.solve(slope, error)
    raise RuntimeError("No circular orbit")


# %%
# Measure the drift of the mean anomaly
# -------------------------------------
#
# Scheirich et al. fit the times of the mutual events with
#
# .. math:: M(t) = M(t_0) + n (t - t_0) + \Delta M_d (t - t_0)^2,
#    \qquad \Delta M_d = \dot n / 2.
#
# We know the exact positions at every output, so fit the same equation to the
# angle that Squannit has turned instead. Over two years three small effects of
# gravity would hide a slow drift. We know their form exactly, so fit their sizes too:
#
# - the Sun's tide, which goes as the inverse cube of its distance :math:`R`,
# - the part of it that depends on the height of the Sun above the orbit, and
# - the tilt of the orbit from Moshup's equator, which the Sun keeps changing.
#
# Each changes the mean motion, so its integral over time enters the angle. Average
# over each orbit first. Then :math:`\dot a = -4 a \, \Delta M_d / 3 n`.


def unit(vectors):
    return vectors / np.linalg.norm(vectors, axis=1)[:, None]


def anomaly(run):
    """Years from the middle of the run, turned angle less n t in degrees, and the terms of its fit."""
    years = run["t"] / Julian_year
    up, sunward = unit(np.cross(run["x"], run["v"])), unit(run["sun"])
    tide = (0.642 * astronomical_unit / np.linalg.norm(run["sun"], axis=1)) ** 3
    height = (sunward * up).sum(axis=1)
    tilt = np.linalg.norm(np.cross(up, unit(run["spin"])), axis=1)

    def smooth(values):
        weights = np.convolve(np.ones(SAMPLES) / SAMPLES, [0.5, 0.5])
        return np.convolve(values, weights, "valid")

    def integral(rate):
        return np.concatenate([[0], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(years))])

    when = smooth(years - years[-1] / 2)
    terms = [np.ones_like(when), when, when**2] + [smooth(integral(q)) for q in (tide, tide * height**2, tilt**2)]
    return when, smooth(np.degrees(turning(run["x"]) - N * run["t"])), np.column_stack(terms)


def growth(drift):
    """Growth of the semimajor axis in cm/yr for a drift of the mean anomaly in deg/yr²."""
    return -4 / 3 * 100 * A * drift / np.degrees(N * Julian_year)


def mean_anomaly_drift(run):
    """The drift in deg/yr², and the turned angle without the other fitted terms."""
    when, angle, terms = anomaly(run)
    size = np.linalg.norm(terms, axis=0)
    fit = np.linalg.lstsq(terms / size, angle, rcond=None)[0] / size
    return fit[2], when, angle - np.delete(terms, 2, axis=1) @ np.delete(fit, 2)


# %%
# Set ``SWIFTEST_KW4_RUNS`` to a directory to keep the runs there and use them
# again. The runs with sunlight take some minutes each, and need about 12 GB
# of temporary disk space for the temperatures under all the facets.

shapes = {"radar": squannit}


def simulate(name, sunlight, tides):
    cache = os.getenv("SWIFTEST_KW4_RUNS")
    path = Path(cache or ".") / f"{name.replace(' ', '')}{'_light' * sunlight}{'_tides' * tides}.npz"
    if cache and path.exists():
        with np.load(path) as run:
            return dict(run)
    run = integrate(shapes[name], *circular_orbit(shapes[name]), sunlight=sunlight, tides=tides)
    if cache:
        np.savez(path, **run)
    return run


# %%
# The baseline: gravity alone
# ---------------------------
#
# Without sunlight or tides nothing should change the orbit for good. This run
# tests the setup and the measurement together. Then turn on the other
# effects, one at a time and all together.

labels = {
    (False, False): "Gravity alone",
    (False, True): "Tides",
    (True, False): "Sunlight",
    (True, True): "Sunlight and tides",
}
print("Radar shape          deg/yr²   cm/yr")
runs, measured = {}, {}
for (sunlight, tides), label in labels.items():
    runs[label] = simulate("radar", sunlight, tides)
    measured[label] = mean_anomaly_drift(runs[label])
    print(f"{label:<20} {measured[label][0]:+7.3f} {growth(measured[label][0]):+7.2f}")

# %%
# Gravity alone gives no drift, so any drift in the other runs is from tides or sunlight.
# The tides of two rubble piles alone would widen the orbit at about the observed rate.
# Sunlight on the radar shape adds 8 cm per year, close to the 8.5 cm per year that
# Scheirich et al. calculate for it, and the sum is far too fast.
#
# See how the orbit grows with time. A wider orbit turns more slowly, so the change of
# the semimajor axis follows from how far Squannit falls behind the run with gravity alone:
# :math:`\Delta a = -2 a \, \Delta n / 3 n`. Compare it with the mean rate of 7 cm per year of
# McMahon and Scheeres (2010) [#mcmahon_kw4_2010]_, spread over time as the sunlight that reaches the pair.


def widening(run):
    """Years since the start, and the change of the semimajor axis in cm, averaged over a week or so."""
    window = np.ones(7 * SAMPLES) / (7 * SAMPLES)
    behind = np.gradient(turning(run["x"]) - turning(runs["Gravity alone"]["x"]), run["t"])
    years, rate = (np.convolve(np.convolve(q, window, "valid"), window, "valid") for q in (run["t"] / Julian_year, behind))
    return years, -2 / 3 * 100 * A * rate / N


start = runs["Gravity alone"]
years, distance = start["t"] / Julian_year, np.linalg.norm(start["sun"], axis=1) / astronomical_unit
flux = 0.6423**2 * np.sqrt(1 - 0.6885**2) / distance**2  # over its mean along the orbit about the Sun
exposure = np.concatenate([[0], np.cumsum((flux[1:] + flux[:-1]) / 2 * np.diff(years))])
perihelia = years[1:-1][(distance[1:-1] < distance[:-2]) & (distance[1:-1] < distance[2:])]

fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
for key, label, color in [
    ("Sunlight and tides", "Full sunlight and tides", "#086978"),
    ("Sunlight", "Sunlight alone", "#d1702a"),
    ("Tides", "Tides alone", "#7a4a9e"),
]:
    ax.plot(*widening(runs[key]), color=color, lw=2, label=label)
ax.plot(years, 7 * exposure, "--", color="0.35", label="McMahon & Scheeres (2010), sunlight alone")
ax.fill_between(years, 0.9 * years, 1.5 * years, color="0.75", label="Observed, Scheirich et al. (2021)")
for passage in perihelia:
    ax.axvline(passage, color="0.75", ls=":", zorder=0)
ax.set(xlabel="Years since 25 May 2017", ylabel="Change of the semimajor axis (cm)", xlim=(0, years[-1]))
ax.legend(frameon=False, loc="upper left")
plt.show()

# %%
# The dotted lines mark perihelia. Sunlight widens the orbit in steps there, while
# the tides work at a steady rate. Even with all of this physics, the orbit grows about
# eight times too fast. That leaves the shape of Squannit itself.

# %%
# Three kinds of fruit
# --------------------
#
# A symmetric body feels no net push along its orbit, so the drift comes from
# the lumps of Squannit. Compare its radar shape with ellipsoids of the same volume
# and ratios of moments:
#
# - a **watermelon** is smooth,
# - a **durian** has many small bumps. Each vertex moves at random by up to 5%
#   of the shortest semiaxis, close to the case :math:`i = 4`, :math:`h = 0.1` of
#   Ćuk et al. (2024) [#cuk_byorp_2024]_, and
# - a **kiwano**, or horned melon, has 40 large horns in random places. Each is
#   20% of the shortest semiaxis high.

semiaxes, _ = squannit.ellipsoid()


def fruit(kind, seed=0):
    mesh = ShapeModel.from_ellipsoid(*semiaxes, subdivisions=4, unit="m")
    points, short = mesh.vertices, semiaxes[2]
    up = points / np.linalg.norm(points, axis=1)[:, None]
    if kind == "durian":
        random = np.random.default_rng([2024, seed])
        points = points + 0.05 * short * random.uniform(-1, 1, (len(points), 1)) * up
    elif kind == "kiwano":
        random = np.random.default_rng([2025, seed])
        width, horns = 0.15 * short, []
        while len(horns) < 40:
            # Spread the horns evenly over the area, and keep them apart.
            ray = random.normal(size=3)
            ray /= np.linalg.norm(ray)
            even = random.random() < np.linalg.norm(ray / semiaxes) * short
            if even and all(np.linalg.norm(ray * semiaxes - h) > 3 * width for h in horns):
                horns.append(ray * semiaxes)
        distance = np.linalg.norm(points[:, None] - np.array(horns), axis=2)
        points = points + 0.2 * short * np.exp(-0.5 * (distance / width) ** 2).sum(axis=1)[:, None] * up
    mesh = ShapeModel(points, mesh.faces, unit="m")
    if kind != "watermelon":
        mesh = principal(mesh)
    return mesh.scaled((squannit.volume / mesh.volume) ** (1 / 3))


shapes["watermelon"] = fruit("watermelon")
shapes |= {f"{kind} {k + 1}": fruit(kind, k) for kind in ("durian", "kiwano") for k in range(3)}


def draw(ax, mesh, view, sunlight=(-0.55, 0.55, 0.65)):
    """Shade the facets that face the viewer, the far ones first."""
    corners = view.apply(mesh.vertices)[mesh.faces]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    near = np.flatnonzero(normals[:, 2] > 0)
    near = near[np.argsort(corners[near, :, 2].mean(axis=1))]
    shade = np.maximum(0, normals[near] @ np.array(sunlight) / np.linalg.norm(sunlight))
    colors = plt.cm.bone(0.12 + 0.83 * shade)
    ax.add_collection(PolyCollection(corners[near, :, :2], facecolors=colors, edgecolors=colors, linewidths=0.2))
    ax.set(aspect="equal")
    ax.axis("off")


view = Rotation.from_euler("zx", [-35, -62], degrees=True)
fig, axes = plt.subplots(1, 4, figsize=(12, 3.4), layout="constrained")
titles = {"radar": "Radar shape × 1.3", "watermelon": "Watermelon", "durian 1": "Durian", "kiwano 1": "Kiwano"}
for ax, (name, title) in zip(axes, titles.items(), strict=True):
    draw(ax, shapes[name], view)
    ax.set(xlim=(-430, 430), ylim=(-400, 400), title=title)
axes[0].plot([-400, -200], [-370, -370], color="k", lw=2)
axes[0].text(-300, -350, "200 m", ha="center")
plt.show()

# %%
# Now give every kind of fruit the same sunlight and tides.

print("All physics          deg/yr²   cm/yr")
for name in list(shapes)[1:]:
    measured[name] = mean_anomaly_drift(simulate(name, True, True))
    print(f"{name:<20} {measured[name][0]:+7.3f} {growth(measured[name][0]):+7.2f}")
print(f"{'observed':<20} {DRIFT:+7.3f} {growth(DRIFT):+7.2f}")

# %%
# Plot the drift of the mean anomaly, as in Figure 6 of Scheirich et al., with the steady
# motion and the three effects of gravity taken away. Downward curves are growing orbits.
# They bend at each perihelion, where the sunlight is strongest.

curves = [
    ("Gravity alone", "Radar shape, gravity alone", "0.35", "-"),
    ("Sunlight and tides", "Radar shape", "#b3421b", "-"),
    ("watermelon", "Watermelon", "#3f7f3a", "-"),
    ("durian 1", "Durians", "#a88a12", "-"),
    ("kiwano 1", "Kiwanos", "#d9721e", "--"),
]
fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
span = np.linspace(-1.03, 1.03, 100)
ax.fill_between(span, -0.81 * span**2, -0.49 * span**2, color="0.8", label="Observed, Scheirich et al. (2021)")
for key, label, color, style in curves:
    for name in [key] if key[-1] != "1" else [f"{key[:-1]}{k}" for k in (1, 2, 3)]:
        _, when, drift = measured[name]
        ax.plot(when, drift, style, color=color, lw=2, label=label if name == key else None)
ax.set(xlabel="Years from the middle of the run", ylabel="Drift of the mean anomaly (deg)", xlim=(-1.03, 1.03))
ax.legend(frameon=False)
plt.show()

# %%
# A field of fruit
# ----------------
#
# Bumps are random, so a few fruit say little about their kind. Estimate the
# drift of many without a simulation: average the push of the sunlight along the orbit
# over a turn of Squannit, with the Sun in the plane of the orbit. The facets shade and
# heat one another, and emit at once what they absorb. The leading side is -y, as +x
# points toward Moshup.

angle = 2 * np.pi * np.arange(128) / 128
sunward = np.column_stack([np.cos(angle), np.sin(angle), 0 * angle])
pressure = 3.828e26 / (4 * np.pi * c * (0.6423 * astronomical_unit) ** 2 * np.sqrt(1 - 0.6885**2))


def push(shape):
    """Growth of the orbit from sunlight in cm/yr, with Lambertian emission."""
    recoil, _ = shape.radiation_recoil(sunward, self_interaction="heating", rays=64)
    force = -2 / 3 * recoil[:, 1].mean() * shape.radius**2 * pressure
    return 100 * Julian_year * 2 * force / (N * MASS)


tide = growth(measured["Tides"][0])
field = {kind: np.array([push(fruit(kind, seed)) for seed in range(500)]) for kind in ("durian", "kiwano")}
print(f"Radar shape, sunlight alone: {push(squannit):+.1f} cm/yr")
for kind, sunlight in field.items():
    typical, inside = np.sqrt(np.mean(sunlight**2)), np.mean(abs(sunlight + tide - 1.2) < 0.3)
    print(f"500 {kind}s: sunlight {typical:.1f} cm/yr RMS, {100 * inside:.0f}% within the observed range with tides")

fig, axes = plt.subplots(2, 1, figsize=(9, 5.5), layout="constrained", sharex=True)
for ax, (kind, sunlight), color in zip(axes, field.items(), ["#a88a12", "#d9721e"], strict=True):
    ax.axvspan(0.9, 1.5, color="0.8", label="Observed")
    ax.hist(sunlight + tide, bins=np.arange(-14, 16, 0.5), color=color, alpha=0.75, label=f"500 {kind}s, estimated")
    ax.plot([growth(measured[f"{kind} {k}"][0]) for k in (1, 2, 3)], [5] * 3, "^", ms=9, color="k", mec="w", label="Simulated")
    ax.axvline(growth(measured["watermelon"][0]), color="#3f7f3a", lw=2, label="Watermelon")
    ax.axvline(growth(measured["Sunlight and tides"][0]), color="#b3421b", lw=2, label="Radar shape")
    ax.set(ylabel=f"{kind.capitalize()}s per bin")
axes[0].legend(frameon=False, loc="upper left")
axes[1].set_xlabel("Growth of the semimajor axis from sunlight and tides (cm/yr)")
plt.show()

# %%
# The watermelon feels only the tides, and drifts at the observed rate. The small bumps
# of a durian push it either way by about 1 cm per year, so about one in five still
# falls within the observed range. The horns of a kiwano push four times as hard, and few
# of them do. With these tides the observed drift favors a Squannit that is
# smoother, or at least more even, than its radar shape. The tides themselves are uncertain, however:
# other tides would favor other fruit.
#
# References
# ----------
# .. [#mpc_database] Minor Planet Center, (66391) Moshup. `MPC Database <https://www.minorplanetcenter.net/db_search/show_object?object_id=66391>`_
# .. [#ostro_radar_2006] Ostro, Steven.J., Margot, J.-L., Benner, L.A.M., Giorgini, J.D., Scheeres, D.J., Fahnestock, E.G., Broschart, S.B., Bellerose, J., Nolan, M.C., Magri, C., Pravec, P., Scheirich, P., Rose, R., Jurgens, R.F., De Jong, E.M., Suzuki, S., 2006. Radar Imaging of Binary Near-Earth Asteroid (66391) 1999 KW4. Science 314, 1276–1280. `doi:10.1126/science.1133622 <https://doi.org/10.1126/science.1133622>`_
# .. [#rubincam_yorp_2000] Rubincam, D.P., 2000. Radiative Spin-up and Spin-down of Small Asteroids. Icarus 148, 2–11. `doi:10.1006/icar.2000.6485 <https://doi.org/10.1006/icar.2000.6485>`_
# .. [#cuk_byorp_2005] Ćuk, M., Burns, J.A., 2005. Effects of thermal radiation on the dynamics of binary NEAs. Icarus 176, 418–431. `doi:10.1016/j.icarus.2005.02.001 <https://doi.org/10.1016/j.icarus.2005.02.001>`_
# .. [#mcmahon_kw4_2010] McMahon, J., Scheeres, D., 2010. Detailed prediction for the BYORP effect on binary near-Earth Asteroid (66391) 1999 KW4 and implications for the binary population. Icarus 209, 494–509. `doi:10.1016/j.icarus.2010.05.016 <https://doi.org/10.1016/j.icarus.2010.05.016>`_
# .. [#scheirich_satellite_2021] Scheirich, P., Pravec, P., Kušnirák, P., Hornoch, K., McMahon, J., Scheeres, D.J., Čapek, D., Pray, D.P., Kučáková, H., Galád, A., Vraštil, J., Krugly, Y.N., Moskovitz, N., Avner, L.D., Skiff, B., McMillan, R.S., Larsen, J.A., Brucker, M.J., Tubbiolo, A.F., Cooney, W.R., Gross, J., Terrell, D., Burkhonov, O., Ergashev, K.E., Ehgamberdiev, Sh.A., Fatka, P., Durkee, R., Schunova, E.L., Inasaridze, R.Y., Ayvazian, V.R., Kapanadze, G., Gaftonyuk, N.M., Sanchez, J.A., Reddy, V., McGraw, L., Kelley, M.S., Molotov, I.E., 2021. A satellite orbit drift in binary near-Earth asteroids (66391) 1999 KW4 and (88710) 2001 SL9 — Indication of the BYORP effect. Icarus 360, 114321. `doi:10.1016/j.icarus.2021.114321 <https://doi.org/10.1016/j.icarus.2021.114321>`_
# .. [#lawrence_radar_2020] Lawrence, K., Benner, L., 2020. Radar shape models of asteroids compiled by Lawrence Bundle V1.0. NASA Planetary Data System. `doi:10.26033/xtkf-wz81 <https://doi.org/10.26033/xtkf-wz81>`_
# .. [#rozitis_thermal_2018] Rozitis, B., Brown, E.C., Green, S.F., Lowry, S.C., Fitzsimmons, A., Rozek, A., Snodgrass, C., Weissman, P., Zegmott, T., 2018. Thermal inertia of binary near-Earth asteroids. Didymos Observer Workshop, Prague. `Abstract <https://www.asu.cas.cz/~didymos/contents/abstracts/pdf/abstracts_0014.pdf>`_
# .. [#cuk_byorp_2024] Ćuk, M., Agrusa, H., Cueva, R.H., Ferrari, F., Hirabayashi, M., Jacobson, S.A., McMahon, J., Michel, P., Sánchez, P., Scheeres, D.J., Schwartz, S., Walsh, K.J., Zhang, Y., 2024. BYORP and Dissipation in Binary Asteroids: Lessons from DART. The Planetary Science Journal 5, 166. `doi:10.3847/PSJ/ad5d5e <https://doi.org/10.3847/PSJ/ad5d5e>`_
