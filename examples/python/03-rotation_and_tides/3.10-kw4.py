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
from two decades of mutual events.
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
from swiftest.shape import load_shape

# %%
# The radar shapes
# ----------------
#
# Download the `Ostro et al. radar models <https://doi.org/10.26033/xtkf-wz81>`_
# from NASA PDS. Work in metres, kilograms and seconds. Centre both meshes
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
dt = duration / round(duration / P * steps)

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


def integrate(light, tides):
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
            dt=dt,
            tstop=duration,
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
            shape=beta,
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
            host_rh=frame.apply([-AS * (1 + ES), 0.0, 0.0]),
            host_vh=frame.apply([0.0, -np.sqrt(GM / AS * (1 - ES) / (1 + ES)), 0.0]),
            step_multiplier=steps,
            verbose=False,
        )
        outer.add_body(name="Sun", Gmass=GM, radius=6.957e8, luminosity=4 * np.pi * c * G1, rh=Z * 0, vh=Z * 0)
        sim.run()

        moon = sim.to_xarray("data").sel(name="Squannit")
        return moon.time.values.copy(), moon.a.values.copy()


# %%
# Matched experiments
# -------------------
#
# The integrations take tens of minutes in all, and each one with the full
# light model needs 12 GB of temporary disk space for the temperatures under
# all the facets. Set ``SWIFTEST_KW4_RUNS`` to a directory to keep the
# trajectories there and use them again.


def trajectory(light, tides):
    cache = os.getenv("SWIFTEST_KW4_RUNS")
    if not cache:
        return integrate(light, tides)
    path = Path(cache) / f"{light}_{'tide' if tides else 'rigid'}.npz"
    if not path.exists():
        time, values = integrate(light, tides)
        np.savez(path, t=time, a=values)
    with np.load(path) as run:
        return run["t"], run["a"]


axis = {}
for case in [("dark", False), ("dark", True), ("simple", True), ("full", False), ("full", True)]:
    time, values = trajectory(*case)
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
# semimajor axis oscillates by metres while the drift is only centimetres.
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
# slowly. What remains uncertain is mostly the input. The BYORP effect
# depends on details of the shape finer than the radar models resolve, and
# tides depend on the poorly known rheology.
#
# These are fits to a short arc. The four revolutions taken one at a time
# give +12.4, +4.4, +4.4 and +10.9 cm/yr for the full light model with
# tides, because the mutual phase and libration of the lit and dark runs
# drift apart. Over the first revolution halving the time step changes the
# rate by less than 1%, and thermal inertias from 0 to 480 give rates from
# +12.1 to +12.6 cm/yr. The starting phases are choices for the
# experiment. A prediction for the observed binary would require fitting
# the initial state and attitude.
