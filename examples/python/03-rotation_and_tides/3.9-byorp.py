r"""
Binary YORP and the Leading Hemisphere
======================================

A synchronous moon keeps the same hemisphere facing forward. If that side and the trailing side reradiate
sunlight differently, the recoil can expand or contract the binary. Turn the moon through half a rotation
and the transverse recoil reverses. The instantaneous orbit can also exchange momentum with the spin.

We follow Figs. 3 and 4 of Ćuk & Burns (2005, Icarus 176, 418) with a new sample of 100 random Gaussian
spheroids. Then we illuminate one rotating mesh directly and let the mutual orbit evolve. No coefficient
enters the integration. Reversing the moon changes which end of the long axis faces the primary.
"""

import math
import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import c
from scipy.spatial import ConvexHull
from scipy.special import lpmv, spherical_in

import swiftest
from swiftest.shape import ShapeModel

# %%
# A sample of secondaries
# -----------------------
#
# Sample the log radius on a Fibonacci sphere with the paper's 1162 vertices. Triangulate the unit sphere
# before varying the radii so that the surface retains concavities. Equations 1–5 set the harmonic amplitudes.

rng = np.random.default_rng(289)
j = np.arange(1162)
z = 1 - (2 * j + 1) / len(j)
phi = j * np.pi * (3 - np.sqrt(5))
xy = np.sqrt(1 - z**2)
directions = np.column_stack((xy * np.cos(phi), xy * np.sin(phi), z))
faces = ConvexHull(directions).simplices.copy()
inward = np.linalg.det(directions[faces]) < 0
faces[inward] = faces[inward, ::-1]
beta2 = np.log1p(0.274**2)
kappa = 1 / (4 * np.sin(np.radians(30.9) / 2) ** 2)
basis = []
for degree in range(1, 11):
    cl = (2 * degree + 1) * np.exp(-kappa) * spherical_in(degree, kappa)
    for m in range(1, degree + 1):
        ratio = math.factorial(degree - m) / math.factorial(degree + m)
        amplitude = np.sqrt(2 * ratio * cl * beta2) * lpmv(m, degree, z)
        basis.extend([amplitude * np.cos(m * phi), amplitude * np.sin(m * phi)])

radii = np.exp(rng.normal(size=(100, len(basis))) @ np.asarray(basis) - beta2 / 2)
moons = []
for r in radii:
    mesh = ShapeModel(directions * r[:, None], faces).centered()
    _, axes = mesh.principal_axes()
    moons.append(mesh.rotated(axes.T))

# %%
# Secular rates
# -------------
#
# The diameter of the primary is 1 km. The solar flux, secondary density, equivalent radius, orbital
# separation and period follow the paper. Each coefficient multiplies the same acceleration scale.
# Dividing by the orbital speed gives the fractional angular momentum rate and the inclination rate.

radius, separation, period = 150.0, 2000.0, 20 * 3600.0
mass = 4 * np.pi / 3 * radius**3 * 1750
speed = 2 * np.pi * separation / period
scale = (1368 / c) * radius**2 / mass
inclinations = np.arange(0, 181, 5)
tables = [moon.recoil_tables(inclinations, nphase=36) for moon in moons]
coeff = np.array([orbit_table[:, 1:] for _, orbit_table in tables])
rates = coeff * scale / speed
fig, panels = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
for ax, curves, label in zip(
    panels, rates.transpose(2, 1, 0), [r"$\dot L/L$ ($10^{-12}$ s$^{-1}$)", r"$di/dt$ ($10^{-12}$ rad s$^{-1}$)"], strict=True
):
    ax.plot(inclinations, curves * 1e12, color="steelblue", alpha=0.23, lw=0.9)
    ax.axhline(0, color="0.35", lw=0.7)
    ax.set(xlabel="Inclination (deg)", ylabel=label, xticks=[0, 45, 90, 135, 180], xlim=(0, 180))
plt.show()

# %%
# The transverse curves are symmetric about 90 degrees and the inclination curves are antisymmetric.
# Count the sign changes over the prograde half. Ćuk & Burns found one crossing in 92 of 100 cases.
# The shapes here are independent realizations and the 5-degree grid can miss closely spaced crossings.

prograde = rates[:, inclinations <= 90, 0]
crossings = np.count_nonzero(np.diff(np.sign(prograde), axis=1), axis=1)
print(f"{np.count_nonzero(crossings == 1)} of {len(moons)} moons have a single prograde zero crossing.")

# %%
# Reversing the leading hemisphere
# --------------------------------
#
# Choose the largest positive coplanar coefficient. Use its measured moments in both integrations.
# Work in metres and seconds. To isolate the small drift from the figure's short-period perturbations,
# subtract a control orbit integrated with the same triaxial figure and zero recoil.

index = np.argmax(coeff[:, 0, 0])
# At zero inclination we can also sum the actual facet forces for a full circle of solar
# directions. Torque about the moon's center changes its spin. The transverse force changes
# the mutual orbit. After a half-turn the spin torque is unchanged and the transverse force reverses.
longitude = np.linspace(0, 2 * np.pi, 8192, endpoint=False)
sun = np.column_stack((np.cos(longitude), np.sin(longitude), np.zeros_like(longitude)))
force, torque = moons[index].radiation_recoil(sun)
spin_table, orbit_table = tables[index]
print(f"Spin coefficient from facet torques {torque[:, 2].mean():.6f}, table {spin_table[0, 1]:.6f}")
print(f"Orbital coefficient from facet forces {force[:, 1].mean():.6f}, table {orbit_table[0, 1]:.6f}")
# %%
# Direct illumination
# -------------------
#
# Scale the vertices to metres and import the mesh with the same shape argument used for Ida in example 2.5.
# The Sun follows the outer orbit. This calculation includes eclipses, self-shadowing and incoming photon
# momentum. Leave thermal inertia at zero here to isolate the geometric effect. Give the secondary a positive
# gamma, emissivity and albedo to follow subsurface heating and cooling as well.
model = moons[index]
secondary = ShapeModel(model.vertices * (radius / model.radius), model.faces, unit="m")
distance = 1.496e11
solar_gm = 1.3271244e20
n = 2 * np.pi / period


def orbit(angle, illuminated):
    with tempfile.TemporaryDirectory() as path:
        sim = swiftest.Simulation(
            simdir=path,
            integrator="whm",
            DU="m",
            TU="s",
            MU="kg",
            rotation=True,
            general_relativity=False,
            dt=period / 256,
            tstop=8 * period,
            facet_radiation=illuminated,
            tstep_out=period,
            verbose=False,
        )
        sim.add_body(
            name="Primary", Gmass=n**2 * separation**3 - sim.GU * mass, radius=500.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0]
        )
        sim.add_body(
            name="Secondary",
            mass=mass,
            shape=secondary,
            rh=[separation, 0.0, 0.0],
            vh=[0.0, speed, 0.0],
            rot=[0.0, 0.0, np.degrees(n)],
            attitude=[np.cos(angle / 2), 0.0, 0.0, np.sin(angle / 2)],
        )
        outer = sim.add_external_perturbers(
            host_rh=[distance, 0.0, 0.0], host_vh=[0.0, np.sqrt(solar_gm / distance), 0.0], step_multiplier=1, verbose=False
        )
        outer.add_body(
            name="Sun",
            Gmass=solar_gm,
            radius=6.957e8,
            luminosity=1368 * 4 * np.pi * distance**2,
            rh=[0.0, 0.0, 0.0],
            vh=[0.0, 0.0, 0.0],
        )
        sim.run()
        body = sim.to_xarray("data").sel(name="Secondary")
        work = sim.ledger[sim.ledger.name == "facet_radiation"].E
        return body.time.values.copy() / period, body.a.values.copy(), np.asarray(work)


# %%
# The ledger measures the work done by the photons on the spin and the orbit together.
# In these eight periods the two orientations gain and lose energy respectively.
# Their osculating semimajor axes can both fall below the control as the triaxial moon
# exchanges angular momentum with the orbit. A short arc alone can misidentify the secular drift.

time, control, _ = orbit(0, False)
fig, (energy, orbit_axis) = plt.subplots(2, 1, figsize=(7, 6), sharex=True, layout="constrained")
for angle, label in [(0, "Original orientation"), (np.pi, "Rotated by 180°")]:
    _, a, work = orbit(angle, True)
    energy.plot(time, work, label=label)
    orbit_axis.plot(time, (a - control) * 1000)
energy.set(ylabel="Work done by sunlight (J)")
energy.legend()
orbit_axis.set(xlabel="Binary orbits", ylabel="Semimajor axis relative to control (mm)")
plt.show()
