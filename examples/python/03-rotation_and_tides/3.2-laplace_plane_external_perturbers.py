r"""
External Perturbers: Satellites on Mars's Laplace Plane
=======================================================

A satellite feels two torques: the planet's oblateness pulls its orbit toward the equator, and the Sun's tide pulls it
toward the planet's orbital plane. Each circular orbit precesses about the plane in between, the local *Laplace plane*,
which tilts from the equator close in to the orbital plane far out (Tremaine, Touma & Namouni, 2009
[#tremaine_satellite_2009]_). The transition happens around the Laplace radius (their Eq. 24),

.. math::

    r_L^5 = J_2 R^2 a_p^3 (1 - e_p^2)^{3/2} \frac{M_p}{M_\odot},

and the Laplace plane's normal lies between the spin axis and the orbit normal, at an angle :math:`\phi` from the spin
axis given by their Eq. 23,

.. math::

    \tan 2\phi = \frac{\sin 2\varepsilon}{\cos 2\varepsilon + 2 (r_L / r)^5},

where :math:`\varepsilon` is the planet's obliquity.

Here Mars, from the catalogue, and a set of test particles make up the main simulation, with a step set by the particles' orbits, while
the Sun is an *external perturber* in a simulation of its own with a step set by Mars's orbit
(:meth:`~swiftest.Simulation.add_external_perturbers`). Particles started on their local Laplace plane should stay on
it, and a particle started a few degrees off it should precess around it at a constant tilt. The Sun also torques
Mars's equatorial bulge, so Mars's spin axis slowly precesses, and the Laplace planes, and the particles on them, move
with it.

References
----------
.. [#tremaine_satellite_2009] Tremaine, S., Touma, J., Namouni, F., 2009. Satellite dynamics on the Laplace surface. The Astronomical Journal 137, 3706-3717. `doi:10.1088/0004-6256/137/3/3706 <https://doi.org/10.1088/0004-6256/137/3/3706>`_
"""

import tempfile
from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Mars and the Laplace radius
# ---------------------------
# Units are AU, days, and solar masses. Mars comes from the catalogue with its mass, radius, oblateness and spin axis.
# Its heliocentric orbit, from the catalogue too, gives the orbit normal and the elements in the Laplace radius.

units = {"MU": "Msun", "DU": "AU", "TU": "d", "verbose": False}
workdir = tempfile.TemporaryDirectory()
heliocentric = swiftest.Simulation(simdir=Path(workdir.name) / "heliocentric", **units)
heliocentric.add_solar_system_body(["Sun", "Mars"])
orbit = heliocentric.init_cond.sel(name="Mars").isel(time=0)
orbit_normal = np.cross(orbit.rh.values, orbit.vh.values)
orbit_normal /= np.linalg.norm(orbit_normal)

sim = swiftest.Simulation(simdir=Path(workdir.name) / "mars", integrator="whm", rotation=True, **units)
sim.add_solar_system_body("Mars")
mars = sim.init_cond.sel(name="Mars").isel(time=0)
spin_hat = mars.rot.values / np.linalg.norm(mars.rot.values)
OBLIQUITY = np.arccos(spin_hat @ orbit_normal)
R_MARS = float(mars.radius)
J2 = float(mars.j2rp2) / R_MARS**2
MASS_RATIO = float(mars.Gmass) / float(heliocentric.init_cond.Gmass.sel(name="Sun").isel(time=0))

r_laplace = (J2 * R_MARS**2 * float(orbit.a) ** 3 * (1 - float(orbit.e) ** 2) ** 1.5 * MASS_RATIO) ** 0.2
print(f"Obliquity: {np.rad2deg(OBLIQUITY):.2f} deg; Laplace radius: {r_laplace / R_MARS:.2f} Mars radii")


def laplace_tilt(r, obliquity=OBLIQUITY):
    """Angle between the spin axis and the Laplace plane's normal at radius r (radians)."""
    return 0.5 * np.arctan2(np.sin(2 * obliquity), np.cos(2 * obliquity) + 2 * (r_laplace / r) ** 5)


def laplace_normal(r, spin, normal, obliquity=OBLIQUITY):
    """Normal of the local Laplace plane at radius r, between the spin axis and the orbit normal."""
    phi = laplace_tilt(r, obliquity)
    return (np.sin(obliquity - phi) * spin + np.sin(phi) * normal) / np.sin(obliquity)


# %%
# Satellites on their local Laplace planes
# ----------------------------------------
# Three test particles on circular orbits at 0.5, 1, and 2 Laplace radii start on their local Laplace planes. A fourth,
# at the Laplace radius, starts 5 degrees off it, its orbit tilted about the line where the Laplace plane meets the
# equator. A plane's normal gives its inclination and node.

radii = np.array([0.5, 1.0, 2.0, 1.0]) * r_laplace
offsets = np.deg2rad([0.0, 0.0, 0.0, 5.0])
names = ["0.5 r_L", "1 r_L", "2 r_L", "1 r_L, tilted 5 deg"]
normals = []
for r, offset in zip(radii, offsets, strict=True):
    n = laplace_normal(r, spin_hat, orbit_normal)
    axis = np.cross(spin_hat, n) / np.linalg.norm(np.cross(spin_hat, n))
    normals.append(n * np.cos(offset) + np.cross(axis, n) * np.sin(offset))
normals = np.array(normals)
inc = np.rad2deg(np.arccos(normals[:, 2]))
capom = np.rad2deg(np.arctan2(normals[:, 0], -normals[:, 1]))
period_laplace = 2 * np.pi * np.sqrt(r_laplace**3 / sim.init_cond.Gmass.sel(name="Mars").item())
norbits = 1e5
tstop = norbits * period_laplace
print(f"Orbital period at the Laplace radius: {period_laplace:.2f} d; run length: {(tstop * u.day).to(u.yr):.0f}")

sim.add_body(name=names, a=radii, e=np.zeros(4), inc=inc, capom=capom, omega=np.zeros(4), capm=np.linspace(0.0, 270.0, 4))
dt = sim.suggest_dt()  # set by the innermost orbit
sim.set_parameter(tstop=tstop, dt=dt, istep_out=round(tstop / 2000 / dt), verbose=False)

# %%
# The Sun as an external perturber
# --------------------------------
# The Sun moves about Mars in a simulation of its own, with a step of 1/20 of Mars's orbital period, which runs one step
# ahead of the main simulation; the main simulation's steps interpolate the Sun's position across it.
child = sim.add_external_perturbers(name="Sun", verbose=False)
sim.run()

print(f"Main step: {sim.param['DT']:.4f} d; perturber step: {child.param['DT']:.2f} d "
      f"({sim.param['EXT_PERT_NSUB']} main steps)")  # fmt: skip

ds = sim.to_xarray("data")
t = (ds.time.values * u.day).to_value(u.yr)
# Mars's spin axis precesses under the Sun's torque, so the Laplace plane is rebuilt from the current axis
s_hat = ds.rot.sel(name="Mars").values
s_hat /= np.linalg.norm(s_hat, axis=1)[:, None]
eps = np.arccos(np.clip(s_hat @ orbit_normal, -1.0, 1.0))
print(f"Mars's spin axis moved {np.rad2deg(np.arccos(np.clip(s_hat[0] @ s_hat[-1], -1.0, 1.0))):.3f} deg")
tilt = {}
for name, r in zip(names, radii, strict=True):
    h = np.cross(ds.rh.sel(name=name).values, ds.vh.sel(name=name).values)
    h /= np.linalg.norm(h, axis=1)[:, None]
    n_laplace = laplace_normal(r, s_hat, orbit_normal, eps[:, None])
    tilt[name] = np.rad2deg(np.arccos(np.clip(np.sum(h * n_laplace, axis=1), -1.0, 1.0)))
    print(f"{name:>20}: tilt from the local Laplace plane {tilt[name].min():.3f} to {tilt[name].max():.3f} deg")
workdir.cleanup()

# %%
# Tilt from the local Laplace plane
# ---------------------------------
# Over :math:`10^5` orbits at the Laplace radius, Mars's spin axis moves by about 0.65 degrees, and the particles
# started on their Laplace planes stay within about a tenth of a degree of them as they move: the Sun's motion around
# Mars makes them wobble, but nothing drifts. The tilted particle keeps its 5 degree tilt as it precesses about the
# plane.

fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True, constrained_layout=True)
for name in names[:3]:
    axes[0].plot(t, tilt[name], lw=0.6, label=name)
axes[1].plot(t, tilt[names[3]], lw=0.6, color="C3", label=names[3])
axes[0].set_ylabel("Tilt (deg)")
axes[1].set_ylabel("Tilt (deg)")
axes[1].set_xlabel("Time (y)")
axes[0].set_title("Tilt of each orbit from its local Laplace plane")
for ax in axes:
    ax.legend(loc="upper right", ncols=3)
axes[0].set_ylim(0, 0.12)
axes[1].set_ylim(4.5, 5.5)
plt.show()
