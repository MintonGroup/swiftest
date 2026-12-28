r"""
Sunlight and rubble-pile tides on Moshup and Squannit
=====================================================

How much does the mutual orbit of (66391) 1999 KW4 expand as the binary
passes perihelion? In example 3.9 we saw why the leading hemisphere
matters. Here both radar shapes rotate freely. Swiftest sums photon
forces and torques on their illuminated triangles without imposing
synchronization or a BYORP rate.

We compare with the roughly **7 cm per year** expansion predicted by
`McMahon & Scheeres (2010) <https://doi.org/10.1016/j.icarus.2010.05.016>`_.
That secular estimate concerns radiation alone. We will also let both bodies
dissipate tidal energy and change the degree of the gravity expansion.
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


orbits, steps = 4, 128
duration = orbits * YEAR
dt = duration / round(duration / P * steps)

# %%
# At this separation, mesh harmonics to degrees 16 and 12 closely
# reproduce the polyhedral fields. Each acts at the companion's centre
# of mass. In the degree-two comparison Squannit's principal moments
# supply its quadrupole. The radiation meshes stay the same.


def integrate(high, tides, lit):
    response = {"rheology": "rubble_pile"} if tides else {}
    with tempfile.TemporaryDirectory() as root:
        sim = swiftest.Simulation(
            simdir=root,
            integrator="whm",
            DU="m",
            MU="kg",
            TU="s",
            general_relativity=False,
            rotation=True,
            facet_radiation=lit,
            dt=dt,
            tstop=duration,
            istep_out=steps // 16,
            verbose=False,
        )
        sim.add_body(
            name="Moshup",
            mass=MA,
            shape=alpha,
            shape_lmax=16 if high else 2,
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
            shape_lmax=12 if high else 0,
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
# For each field run four combinations of sunlight and tidal response.
# The illuminated cases include incident momentum, instantaneous Lambertian
# emission, self-shadowing and eclipses. The rubble-pile preset from
# example 3.8 supplies estimated material properties for both bodies.
#
# The eight integrations can take tens of minutes. To reuse benchmark
# trajectories set ``SWIFTEST_KW4_RUNS`` to the directory produced by
# ``benchmarks/byorp/kw4/compare.py long``. Otherwise run from scratch.


def trajectory(high, tides, lit):
    cache = os.getenv("SWIFTEST_KW4_RUNS")
    if not cache:
        return integrate(high, tides, lit)
    model = ("harm" if high else "quad") + ("tide" if tides else "")
    state = "in" if lit else "dark_in"
    path = Path(cache) / f"{model}_{state}_{steps}_{duration / 86400:g}d_k{steps}.npz"
    with np.load(path) as run:
        if int(run["multiplier"]) != steps:
            raise ValueError("Unexpected outer step")
        return run["t"], run["a"]


axis = {}
for high in (False, True):
    for tides in (False, True):
        for lit in (False, True):
            time, values = trajectory(high, tides, lit)
            if not axis:
                t = time
            if not np.array_equal(time, t) or not np.isclose(time[-1], duration) or not np.isfinite(values).all():
                raise ValueError("Expected complete trajectories on the same grid")
            axis[high, tides, lit] = values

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


fig, panels = plt.subplots(2, 1, figsize=(9, 6), layout="constrained", sharex=True)
for high, label, color in [(False, "Degree two", "#ae4b17"), (True, "Degrees 16 and 12", "#086978")]:
    rigid = 100 * (axis[high, False, True] - axis[high, False, False])
    tidal = 100 * (axis[high, True, False] - axis[high, False, False])
    recoil = 100 * (axis[high, True, True] - axis[high, True, False])
    rates = [np.polyfit(x, y, 1)[0] for x, y in [(exposure, rigid), (years, tidal), (exposure, recoil)]]
    print(
        f"{label} (cm/yr)   radiation alone {rates[0]:+.2f}   tides alone {rates[1]:+.2f}   "
        f"radiation with tides {rates[2]:+.2f}   sum {rates[1] + rates[2]:+.2f}"
    )
    panels[0].plot(average(years), average(rigid), color=color, label=label)
    panels[1].plot(average(years), average(tidal + recoil), color=color, label=label)
panels[0].plot(years, 7 * exposure, "--", color="0.35", label="Secular estimate at matched exposure")
panels[1].plot(average(years), average(tidal), "--", color="0.35", label="Tides alone, degrees 16 and 12")
for panel, title in zip(panels, ["Radiation alone", "Radiation and rubble-pile tides"], strict=True):
    for passage in range(orbits):
        panel.axvline((passage + 0.5) * YEAR / Julian_year, color="0.75", ls=":", zorder=0)
    panel.set(title=title, ylabel="Change relative to control (cm)", xlim=(0, years[-1]))
    panel.legend(frameon=False, loc="upper left")
panels[1].set_xlabel("Julian years from aphelion")
plt.show()

# %%
# The dotted lines mark perihelia. The dashed curve in the first panel
# distributes the paper's mean rate according to solar exposure. The
# second panel compares each illuminated, deformable system with its own
# rigid dark control. Changing the field at fixed initial position and
# velocity changes the mutual phase and libration. These slopes describe
# this initial state over four solar revolutions. A prediction for the
# observed binary would require fitting the initial state and attitude.
#
# In the higher-degree rigid run, fitting each revolution separately
# gives +12.35, +4.27, +5.12 and +11.20 cm/yr. The full fit gives
# +6.97 cm/yr, close to the secular estimate. The first passage alone
# would have suggested much faster expansion. With tides the combined
# fit is +7.83 cm/yr. Comparing averages over the first and last 16
# mutual periods gives +8.50 cm/yr, an indication of the sensitivity
# to short-period structure even over this longer arc.
