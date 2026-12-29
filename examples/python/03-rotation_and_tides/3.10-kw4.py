r"""
Sunlight and rubble-pile tides on Moshup and Squannit
=====================================================

How much does the mutual orbit of (66391) 1999 KW4 expand as the binary
passes perihelion? In example 3.9 we saw why the leading hemisphere
matters. Here we turn on all the physics that Swiftest has for such a pair:

- the exact gravity of both radar shapes,
- free rotation of both bodies, with no synchronization imposed,
- general relativity,
- tides in two rubble piles, and
- photon forces and torques summed over the triangles of both meshes, with
  eclipses, shadows, thermal inertia, the light that facets exchange and the
  light that each body sends to the other. No BYORP rate is prescribed.

We compare with the roughly **7 cm per year** expansion predicted by
`McMahon & Scheeres (2010) <https://doi.org/10.1016/j.icarus.2010.05.016>`_
for radiation alone, and with the **1.2 ± 0.3 cm per year** that
`Scheirich et al. (2021) <https://arxiv.org/abs/1912.06456>`_ measured
from two decades of mutual events. At the end we replace Squannit with bumpy
ellipsoids, to see how much of the difference its shape can explain.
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
from matplotlib.collections import PolyCollection
from scipy.constants import Julian_year, astronomical_unit, c
from scipy.spatial.transform import Rotation

import swiftest
from swiftest.shape import ShapeModel, load_shape

# %%
# The radar shapes
# ----------------
#
# Download the `Ostro et al. radar models <https://doi.org/10.26033/xtkf-wz81>`_
# from NASA PDS. Work in meters, kilograms and seconds. Center both meshes
# assuming uniform density and retain the archived axes.

URL = "https://sbnarchive.psi.edu/pds4/non_mission/gbo.ast.jpl.radar.shape_models_V1_0.zip"
SHA = "d8cbc8d847c7568d7ddf06b92b4ae5ab2775bcb3dd0e1116050a2d75a468112e"
response = requests.get(URL, timeout=60)
response.raise_for_status()
raw = response.content
if hashlib.sha256(raw).hexdigest() != SHA:
    raise ValueError("Unexpected PDS bundle")
models = []
with tempfile.TemporaryDirectory() as tmp, ZipFile(io.BytesIO(raw)) as bundle:
    for body in ["primary", "secondary"]:
        name = f"a66391_1999kw4_{body}.obj"
        path = Path(tmp) / name
        path.write_bytes(bundle.read(next(p for p in bundle.namelist() if p.endswith("/" + name))))
        m = load_shape(path, unit="km", repair=False).to("m").centered()
        m.check()
        if m.nface != (9168 if body == "primary" else 2292):
            raise ValueError(f"Unexpected face count for {body}")
        models.append(m)

alpha, beta = models

# %%
# Show both meshes to scale. Squannit's archived +x points toward Moshup.
# This orientation matches the signs of the in-plane coefficients in
# Figure 10 of the paper. A half-turn swaps the leading and trailing sides.

A, E = 2548.0, 0.0004
alpha_rot = Rotation.from_euler("x", 3, degrees=True)
view = Rotation.from_euler("x", -65, degrees=True)
fig, ax = plt.subplots(figsize=(10, 4), layout="constrained")
for shape, spin, offset, name in [
    (alpha, alpha_rot, 0, "Moshup"),
    (beta, Rotation.from_quat([0, 0, 1, 0]), A * (1 - E), "Squannit"),
]:
    triangles = view.apply(spin.apply(shape.vertices) + [offset, 0, 0])[shape.faces]
    triangles = triangles[np.argsort(triangles[:, :, 2].mean(axis=1))]
    normals = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    shade = normals @ [-0.5, 0.6, 0.6] / np.linalg.norm(normals, axis=1)
    colors = plt.cm.bone(0.23 + 0.75 * np.maximum(0, shade))
    ax.add_collection(PolyCollection(triangles[:, :, :2], facecolors=colors, edgecolors=colors, linewidths=0.3))
    ax.text(offset, -740, f"{name}   ·   {shape.nface:,} facets", ha="center")
ax.plot([1000, 1500], [0, 0], lw=2, color="#126877")
ax.text(1250, 80, "500 m", ha="center")
ax.set(xlim=(-850, 3160), ylim=(-830, 730), aspect="equal")
ax.axis("off")
plt.show()

# %%
# A nested solar orbit
# --------------------
#
# Use the masses, elements and radiation scale of Tables 1–3. Start at
# mutual periapse and heliocentric aphelion. These phases are choices for
# the experiment. We take one outer step per mutual period to resolve
# perihelion on this eccentric orbit. The Sun exerts differential gravity
# even in the dark runs. YEAR denotes the binary's heliocentric period.

MA, MB = 2.353e12, 1.35e11
AS, ES = 0.642 * astronomical_unit, 0.6884
GM = 1.3271244e20
G1 = 1e17
INC, NODE = 168.07, -28.1487
YEAR = 2 * np.pi * np.sqrt(AS**3 / GM)
MU = 6.67430e-11 * (MA + MB)
N = np.sqrt(MU / A**3)
P = 2 * np.pi / N
Z = np.array([0.0, 0.0, 1.0])


orbits, steps, samples = 4, 128, 4
duration = orbits * YEAR

# %%
# Every effect at once
# --------------------
#
# With ``shape_gravity`` a body near the other feels the gravity of its uniform
# polyhedron. The two settings ``shape_gravity_inner`` and ``shape_gravity_outer``
# move the change to spherical harmonics outside the orbit. The rubble-pile
# preset from example 3.8 supplies the response of both bodies to tides.
#
# The heat that a surface stores delays its emission. Moshup's thermal inertia
# is not well known. We take 150 in SI units, the mean that `Rozitis et al.
# <https://www.asu.cas.cz/~didymos/contents/abstracts/pdf/abstracts_0014.pdf>`_
# found for seven binary near-Earth asteroids, with an assumed Bond albedo
# of 0.1 and emissivity of 0.9.
#
# ``light`` picks one of three models. *Dark* has no sunlight, *simple* has
# shadows on surfaces that give off at once all that they absorb, and *full*
# adds the rest. General relativity and the Sun's gravity act in all of them.


def integrate(light, tides, secondary=beta, circular=False):
    # The circular solar orbit has the same mean sunlight and lasts one revolution.
    eccentricity, tstop = (0.0, YEAR) if circular else (ES, duration)
    force = G1 / np.sqrt(1 - ES**2) if circular else G1
    response = {"rheology": "rubble_pile"} if tides else {}
    settings = {}
    if light == "full":
        response.update(gamma=150.0, albedo=0.1, emissivity=0.9)
        settings = {"mesh_mutual_heating": True}
    elif light == "simple":
        settings = {"mesh_self_interaction": "SHADOW"}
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
            mesh_radiation=light != "dark",
            dt=tstop / round(tstop / P * steps),
            tstop=tstop,
            istep_out=steps // samples,
            verbose=False,
            **settings,
        )
        sim.add_body(
            name="Moshup",
            mass=MA,
            shape=alpha,
            shape_lmax=16,
            shape_gravity=True,
            rh=Z * 0,
            vh=Z * 0,
            rot=alpha_rot.apply(Z) * 360 / (2.7645 * 3600),
            attitude=np.roll(alpha_rot.as_quat(), 1),
            **response,
        )
        sim.add_body(
            name="Squannit",
            mass=MB,
            shape=secondary,
            shape_lmax=12,
            shape_gravity=True,
            rh=[A * (1 - E), 0, 0],
            vh=[0, N * A * np.sqrt((1 + E) / (1 - E)), 0],
            rot=Z * np.degrees(N),
            attitude=[0, 0, 0, 1],
            **response,
        )
        # Start at heliocentric aphelion, with the Sun on the solar ascending node.
        frame = Rotation.from_euler("ZX", [NODE, INC], degrees=True)
        outer = sim.add_external_perturbers(
            host_rh=frame.apply([-AS * (1 + eccentricity), 0.0, 0.0]),
            host_vh=frame.apply([0.0, -np.sqrt(GM / AS * (1 - eccentricity) / (1 + eccentricity)), 0.0]),
            step_multiplier=steps,
            verbose=False,
        )
        outer.add_body(name="Sun", Gmass=GM, radius=6.957e8, luminosity=4 * np.pi * c * force, rh=Z * 0, vh=Z * 0)
        sim.run()

        moon = sim.to_xarray("data").sel(name="Squannit")
        return moon.time.values.copy(), moon.a.values.copy(), moon.rh.values.copy()


# %%
# Matched experiments
# -------------------
#
# The integrations take tens of minutes in all, and each one with the full
# light model needs 12 GB of temporary disk space for the temperatures under
# all the facets. Set ``SWIFTEST_KW4_RUNS`` to a directory to keep the
# trajectories there and use them again. The last section adds ten shorter runs.


def trajectory(light, tides, name="", **kwargs):
    cache = os.getenv("SWIFTEST_KW4_RUNS")
    if not cache:
        return integrate(light, tides, **kwargs)
    path = Path(cache) / f"{light}_{'tide' if tides else 'rigid'}{name}.npz"
    if not path.exists():
        time, values, position = integrate(light, tides, **kwargs)
        np.savez(path, t=time, a=values, r=position)
    with np.load(path) as run:
        return run["t"], run["a"], run["r"]


axis = {}
for case in [("dark", False), ("dark", True), ("simple", True), ("full", False), ("full", True)]:
    time, values, _ = trajectory(*case)
    if not axis:
        t = time
    if not np.array_equal(time, t) or not np.isclose(time[-1], duration) or not np.isfinite(values).all():
        raise ValueError("Expected complete trajectories on the same grid")
    axis[case] = values

# %%
# Separate the two contributions
# ------------------------------
#
# Subtract the matching dark orbit before averaging. The osculating
# semimajor axis oscillates by meters while the drift is only centimeters.
# The time integral of inverse-square flux is proportional to unwrapped
# heliocentric true anomaly. Fit radiation against this measure of exposure
# and tides against elapsed time. Each fit includes an intercept.

mean = 2 * np.pi * t / YEAR - np.pi
ecc = mean.copy()
for _ in range(10):
    ecc -= (ecc - ES * np.sin(ecc) - mean) / (1 - ES * np.cos(ecc))
true = np.unwrap(np.arctan2(np.sqrt(1 - ES**2) * np.sin(ecc), np.cos(ecc) - ES))
exposure = (true - true[0]) / (2 * np.pi) * YEAR / Julian_year
years = t / Julian_year
groups = np.array_split(np.arange(len(t)), min(len(t), 24 * orbits))


def average(values):
    return [values[group].mean() for group in groups]


def rate(x, y):
    return np.polyfit(x, y, 1)[0]


tidal = 100 * (axis["dark", True] - axis["dark", False])
print(f"Tides alone                 {rate(years, tidal):+.2f} cm/yr")
recoil = {}
for light, tides, label in [
    ("simple", True, "Simple light, with tides"),
    ("full", False, "Full light, rigid bodies"),
    ("full", True, "Full light, with tides"),
]:
    recoil[light, tides] = 100 * (axis[light, tides] - axis["dark", tides])
    print(f"{label:<27} {rate(exposure, recoil[light, tides]):+.2f} cm/yr")
total = rate(years, tidal) + rate(exposure, recoil["full", True])
print(f"Full light and tides        {total:+.2f} cm/yr")

fig, ax = plt.subplots(figsize=(9, 5.5), layout="constrained")
ax.plot(average(years), average(tidal + recoil["full", True]), lw=2, color="#086978", label="All physics")
ax.plot(average(years), average(recoil["full", True]), color="#d1702a", label="Full light alone")
ax.plot(average(years), average(recoil["simple", True]), ":", lw=2.5, color="#5b2a0c", label="Simple light alone")
ax.plot(average(years), average(tidal), color="#7a4a9e", label="Tides alone")
ax.plot(years, 7 * exposure, "--", color="0.35", label="McMahon & Scheeres (2010), light alone, at matched exposure")
ax.fill_between(years, 0.9 * years, 1.5 * years, color="0.75", label="Observed, Scheirich et al. (2021)")
for passage in range(orbits):
    ax.axvline((passage + 0.5) * YEAR / Julian_year, color="0.75", ls=":", zorder=0)
ax.set(xlabel="Julian years from aphelion", ylabel="Change of the semimajor axis (cm)", xlim=(0, years[-1]))
ax.legend(frameon=False, loc="upper left")
plt.show()

# %%
# The dotted lines mark perihelia. The dashed curve distributes
# the paper's mean rate according to solar exposure.
#
# Sunlight alone expands the orbit by 6.9 cm/yr, close to the secular
# estimate. Thermal inertia and the exchange of light change that by about
# 0.1 cm/yr here, probably because these shapes have few deep hollows. Tides
# add 0.85 cm/yr, for a sum of +7.7 cm/yr.
#
# That is about six times the observed expansion, so the physics that the
# secular theory leaves out does not explain why the real binary drifts so
# slowly.

# %%
# How well is the rate measured?
# ------------------------------
#
# We look for a drift of centimeters in an axis that the Sun's gravity makes
# swing by meters. Subtracting the dark run removes these swings only while
# both runs keep the same mutual phase. Sunlight changes the period, so the
# lit Squannit gets slightly ahead or behind. The Sun's pull, strongest at
# perihelion, then probably acts a little differently on the two orbits. What
# is left looks like a drift.
#
# A test shows how much. Sunlight should hardly move the orbit of a smooth
# ellipsoid, yet with one in place of Squannit the same fit gives -2.2 cm/yr.
# **Take the rates of sunlight above as uncertain by about 2 cm/yr.** The four
# revolutions taken one at a time scatter more, with +12.4, +4.4, +4.4 and
# +10.9 cm/yr for the full light model with tides.
#
# Over the first revolution halving the time step changes the rate by less
# than 1%, and thermal inertias from 0 to 480 give +12.1 to +12.6 cm/yr. The
# starting phases are choices for the experiment. A prediction for the
# observed binary would require fitting the initial state and attitude.

# %%
# A more ellipsoidal Squannit
# ---------------------------
#
# A symmetric body feels no BYORP, so the drift comes from the lumps of the
# shape. Scheirich et al. suggest that the radar shape may not be good enough
# to predict it. `Ćuk et al. (2024) <https://arxiv.org/abs/2406.20064>`_ study
# ellipsoids with random bumps. Give the ellipsoid of the same volume and
# ratios of moments as the radar shape 5,120 facets, and move each vertex at
# random by up to 5% of the shortest semiaxis. This is their :math:`i = 4`,
# :math:`h = 0.1`, with offsets within :math:`\pm h/2`, which fits their figures.

semiaxes, _ = beta.ellipsoid()


def football(seed=None):
    m = ShapeModel.from_ellipsoid(*semiaxes, subdivisions=4, unit="m")
    m = m.scaled((beta.volume / m.volume) ** (1 / 3))
    if seed is None:
        return m
    ray = m.vertices / np.linalg.norm(m.vertices, axis=1)[:, None]
    bumps = 0.05 * semiaxes[2] * np.random.default_rng([2024, seed]).uniform(-1, 1, (m.nvert, 1))
    m = ShapeModel(m.vertices + ray * bumps, m.faces, unit="m").centered()
    # Turn the principal axes to x, y and z, by the smallest angle.
    _, axes = m.principal_axes()
    axes = axes * np.sign(np.diag(axes))
    axes[:, 1] = np.cross(axes[:, 2], axes[:, 0])
    m = m.rotated(axes.T)
    return m.scaled((beta.volume / m.volume) ** (1 / 3))


# %%
# First estimate the drift without an integration. Average the recoil along the
# orbit over a turn of a synchronous Squannit, with the Sun in the plane of the
# orbit. The leading side is -y, as +x points toward Moshup. The facets shade
# and heat one another, and emit at once what they absorb.

angle = 2 * np.pi * np.arange(128) / 128
sunward = np.column_stack([np.cos(angle), np.sin(angle), 0 * angle])
pressure = G1 / (AS**2 * np.sqrt(1 - ES**2))


def secular(shape):
    """Drift from sunlight in cm/yr, with Lambertian emission."""
    push, _ = shape.radiation_recoil(sunward, self_interaction="heating", rays=64)
    along = -2 / 3 * push[:, 1].mean() * shape.radius**2 * pressure
    return 100 * Julian_year * 2 * along / (N * MB)


estimate = np.array([secular(football(seed)) for seed in range(1000)])
print(f"Radar shape       {secular(beta):+.2f} cm/yr")
print(f"Smooth ellipsoid  {abs(secular(football())):.2f} cm/yr")
print(f"1000 footballs    {np.sqrt(np.mean(estimate**2)):.2f} cm/yr RMS, largest {abs(estimate).max():.2f}")

# %%
# Then integrate the radar shape, the smooth ellipsoid and the first three
# footballs with all the physics. A circular solar orbit with the same mean
# sunlight avoids the kicks at perihelion. Measure the drift from the timing of
# the mutual orbit, as observers do. A steady drift makes the longitude of the
# lit run fall behind that of the dark run with the square of time.


def timing(shape, name):
    """Drift from sunlight in cm/yr, from the longitudes of a lit and a dark run."""
    (time, _, lit), (_, _, dark) = [trajectory(k, True, f"_{name}", secondary=shape, circular=True) for k in ("full", "dark")]
    longitude = [np.arctan2(position[:, 1], position[:, 0]) for position in (lit, dark)]
    lag = np.unwrap(np.angle(np.exp(1j * (longitude[0] - longitude[1]))))
    curvature = np.polyfit(time, lag, 2)[0]
    return 100 * Julian_year * curvature * -4 * A / (3 * N)


simulated = {"Radar shape": timing(beta, "radar"), "Smooth ellipsoid": timing(football(), "smooth")}
for seed in range(3):
    simulated[f"Football {seed + 1}"] = timing(football(seed), f"football{seed}")
for name, value in simulated.items():
    print(f"{name:<17} {value:+.2f} cm/yr")

# %%
# Add the drift from tides to both.

tide = rate(years, tidal)
fig, ax = plt.subplots(figsize=(9, 4.8), layout="constrained")
ax.hist(estimate + tide, bins=40, color="#8fb8bf", label="1000 footballs, orbit-averaged estimate")
ax.axvspan(0.9, 1.5, color="0.75", zorder=0, label="Observed, Scheirich et al. (2021)")
for (name, value), marker in zip(simulated.items(), "sD^^^", strict=True):
    color = {"s": "#b3421b", "D": "#7a4a9e", "^": "#086978"}[marker]
    label = None if name in ("Football 2", "Football 3") else name.replace(" 1", "s 1 to 3") + ", integrated"
    ax.plot(value + tide, 4, marker, ms=9, color=color, mec="white", label=label)
ax.set(xlabel="Drift of the semimajor axis from sunlight and tides (cm/yr)", ylabel="Footballs per bin")
ax.legend(frameon=False)
plt.show()

inside = np.mean(abs(estimate + tide - 1.2) < 0.3)
print(f"{100 * inside:.0f}% of the footballs fall within the observed range")

# %%
# On the circular orbit the smooth ellipsoid drifts by only 0.1 cm/yr, and the
# integrations agree with the estimate to about 0.3 cm/yr.
#
# Footballs of Squannit's size typically feel 0.9 cm/yr of drift from sunlight,
# outward or inward at random, and none of the thousand reaches half of the
# 7 cm/yr of the radar shape. The lumps of the radar shape are broad, so their
# pushes probably add up where those of small random bumps cancel. With tides
# a quarter of the footballs fall within the observed range.
#
# A more ellipsoidal Squannit can therefore explain the slow drift, but this
# does not show that the radar shape is wrong. The bumps are random, so they
# cannot predict the drift of the real body, and the rate of the tides rests
# on a poorly known rheology.
