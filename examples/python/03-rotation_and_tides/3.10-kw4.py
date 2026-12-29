r"""
Which fruit is Squannit?
========================

The orbit of Squannit about Moshup, (66391) 1999 KW4, is slowly growing.
`Scheirich et al. (2021) <https://doi.org/10.1016/j.icarus.2021.114321>`_
timed the mutual events of the pair from 2000 to 2019 and found that its mean
anomaly drifts by :math:`\Delta M_d = -0.65 \pm 0.16` degrees per year
squared, or a semimajor axis that grows by **1.2 ± 0.3 cm per year**. Sunlight
on the radar shape of Squannit should push it out much faster. They calculate
8.5 cm per year, and suggest that the shape may not be good enough for this.

Here we measure the same :math:`\Delta M_d` in simulations with all the physics
that Swiftest has for such a pair: the Sun and eight planets, general
relativity, free rotation, tides in two rubble piles, and photon forces
and torques on the triangles of both meshes, with shadows, eclipses, thermal
inertia and the light that the surfaces send to each other. We then
replace Squannit with three kinds of fruit.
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
# Download the `radar shapes of Ostro et al. <https://doi.org/10.26033/xtkf-wz81>`_
# from NASA PDS. The depths of the mutual events need a Squannit that is 30% larger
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
#   `Ćuk et al. (2024) <https://arxiv.org/abs/2406.20064>`_, and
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


shapes = {"radar": squannit, "watermelon": fruit("watermelon")}
shapes |= {f"{kind} {k + 1}": fruit(kind, k) for kind in ("durian", "kiwano") for k in range(3)}


def draw(ax, mesh, view, light=(-0.55, 0.55, 0.65)):
    """Shade the facets that face the viewer, the far ones first."""
    corners = view.apply(mesh.vertices)[mesh.faces]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    near = np.flatnonzero(normals[:, 2] > 0)
    near = near[np.argsort(corners[near, :, 2].mean(axis=1))]
    shade = np.maximum(0, normals[near] @ np.array(light) / np.linalg.norm(light))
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
# The meshes of both bodies catch and emit the light. For its gravity we give Moshup
# only its overall ellipsoidal figure, of degree two. With the gravity of its whole
# polyhedron the orbit and the spin of Moshup trade a little angular momentum. In our tests this
# changed the baseline below by -0.2 to -1.1 cm per year over two years, depending on where
# Squannit starts. Squannit has the gravity of its polyhedron. The thermal inertia of
# 150 in SI units is the mean that `Rozitis et al.
# <https://www.asu.cas.cz/~didymos/contents/abstracts/pdf/abstracts_0014.pdf>`_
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


def integrate(shape, total, speed, *, light=False, tides=False, sun=True, days=DAYS):
    response = {"rheology": "rubble_pile"} if tides else {}
    if light:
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
            mesh_radiation=light,
            mesh_mutual_heating=light,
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
# again. The runs with light take some minutes each, and need about 12 GB
# of temporary disk space for the temperatures under all the facets.


def simulate(name, light, tides):
    cache = os.getenv("SWIFTEST_KW4_RUNS")
    path = Path(cache or ".") / f"{name.replace(' ', '')}{'_light' * light}{'_tides' * tides}.npz"
    if cache and path.exists():
        with np.load(path) as run:
            return dict(run)
    run = integrate(shapes[name], *circular_orbit(shapes[name]), light=light, tides=tides)
    if cache:
        np.savez(path, **run)
    return run


# %%
# The baseline: gravity alone
# ---------------------------
#
# Without light or tides nothing should change the orbit for good. This run
# tests the setup and the measurement together. Then turn on the other
# effects, one at a time and all together.

labels = {
    (False, False): "Gravity alone",
    (False, True): "Tides",
    (True, False): "Sunlight",
    (True, True): "Sunlight and tides",
}
print("Radar shape          deg/yr²   cm/yr")
measured = {}
for (light, tides), label in labels.items():
    measured[label] = mean_anomaly_drift(simulate("radar", light, tides))
    print(f"{label:<20} {measured[label][0]:+7.3f} {growth(measured[label][0]):+7.2f}")

# %%
# Gravity alone gives no drift, so any drift in the other runs is from tides or light.
# The tides of two rubble piles alone would widen the orbit at about the observed rate.
# Sunlight on the radar shape adds 8 cm per year, close to the 8.5 cm per year that
# Scheirich et al. calculate for it, and the sum is far too fast.
#
# Now give every kind of fruit the same light and tides.

print("All physics          deg/yr²   cm/yr")
for name in list(shapes)[1:]:
    measured[name] = mean_anomaly_drift(simulate(name, True, True))
    print(f"{name:<20} {measured[name][0]:+7.3f} {growth(measured[name][0]):+7.2f}")
print(f"{'observed':<20} {DRIFT:+7.3f} {growth(DRIFT):+7.2f}")

# %%
# Plot the drift of the mean anomaly, as in Figure 6 of the paper, with the steady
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
# drift of many without a simulation: average the push of the light along the orbit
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
for kind, light in field.items():
    typical, inside = np.sqrt(np.mean(light**2)), np.mean(abs(light + tide - 1.2) < 0.3)
    print(f"500 {kind}s: sunlight {typical:.1f} cm/yr RMS, {100 * inside:.0f}% within the observed range with tides")

fig, axes = plt.subplots(2, 1, figsize=(9, 5.5), layout="constrained", sharex=True)
for ax, (kind, light), color in zip(axes, field.items(), ["#a88a12", "#d9721e"], strict=True):
    ax.axvspan(0.9, 1.5, color="0.8", label="Observed")
    ax.hist(light + tide, bins=np.arange(-14, 16, 0.5), color=color, alpha=0.75, label=f"500 {kind}s, estimated")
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
