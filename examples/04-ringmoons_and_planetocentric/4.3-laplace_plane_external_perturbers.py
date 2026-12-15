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

Here Mars and a set of test particles make up the main simulation, with a step set by the particles' orbits, while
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

import matplotlib.pyplot as plt
import numpy as np
from swiftest.core import el2xv

import swiftest

# %%
# Mars and the Laplace radius
# ---------------------------
# Units are AU, days, and solar masses for both simulations. Mars's orbit lies in the reference plane, and its spin
# axis is tilted by its obliquity toward the :math:`y` axis.

AU = swiftest.constants.AU2M
GMSUN = swiftest.constants.GMSun * 86400**2 / AU**3
MARS_M = 6.4171e23 / swiftest.constants.MSun
R_MARS = 3389.5e3 / AU
J2 = 1.9555e-3
A_MARS, E_MARS = 1.5237, 0.0934
OBLIQUITY = np.deg2rad(25.19)
spin_hat = np.array([0.0, np.sin(OBLIQUITY), np.cos(OBLIQUITY)])

r_laplace = (J2 * R_MARS**2 * A_MARS**3 * (1 - E_MARS**2) ** 1.5 * MARS_M) ** 0.2
print(f"Laplace radius: {r_laplace / R_MARS:.2f} Mars radii")


def laplace_tilt(r, obliquity=OBLIQUITY):
    """Angle between the spin axis and the Laplace plane's normal at radius r (radians)."""
    return 0.5 * np.arctan2(np.sin(2 * obliquity), np.cos(2 * obliquity) + 2 * (r_laplace / r) ** 5)


# %%
# Satellites on their local Laplace planes
# ----------------------------------------
# Three test particles on circular orbits at 0.5, 1, and 2 Laplace radii start on their local Laplace planes. A fourth,
# at the Laplace radius, starts 5 degrees off it. A plane whose normal is tilted by :math:`\theta` from the reference
# pole toward :math:`+y` has an inclination of :math:`\theta` and a node at 180 degrees.

radii = np.array([0.5, 1.0, 2.0, 1.0]) * r_laplace
offsets = np.array([0.0, 0.0, 0.0, 5.0])
names = ["0.5 r_L", "1 r_L", "2 r_L", "1 r_L, tilted 5 deg"]
inc = np.rad2deg(OBLIQUITY - laplace_tilt(radii)) + offsets
period_laplace = 2 * np.pi * np.sqrt(r_laplace**3 / (GMSUN * MARS_M))
norbits = 1e5
tstop = norbits * period_laplace
print(f"Orbital period at the Laplace radius: {period_laplace:.2f} d; run length: {tstop / 365.25:.0f} y")

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="whm",
        MU="Msun",
        DU="AU",
        TU="d",
        tstop=tstop,
        tstep_out=tstop / 2000,
        rotation=True,
        verbose=False,
    )
    sim.add_body(
        name="Mars",
        mass=MARS_M,
        radius=R_MARS,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        j2rp2=J2 * R_MARS**2,
        rot=spin_hat * 360.0 / 1.025957,
        Ip=[0.366, 0.366, 0.366],
    )
    sim.add_body(name=names, a=radii, e=np.zeros(4), inc=inc, capom=np.full(4, 180.0), omega=np.zeros(4),
                 capm=np.linspace(0.0, 270.0, 4))  # fmt: skip

    # %%
    # The Sun as an external perturber
    # --------------------------------
    # The perturber simulation holds the Sun and a single body standing for the Mars system, placed on Mars's orbit.
    # Its step is 1/20 of Mars's orbital period, and it runs one step ahead of the main simulation, whose steps
    # interpolate the Sun's position across it.
    mu = np.array([GMSUN * (1.0 + MARS_M)])
    mars_rh, mars_vh = el2xv(mu, np.array([A_MARS]), np.array([E_MARS]), np.zeros(1), np.zeros(1), np.zeros(1),
                             np.zeros(1))  # fmt: skip
    child = sim.add_external_perturbers(host_rh=np.ravel(mars_rh)[:3], host_vh=np.ravel(mars_vh)[:3], verbose=False)
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.run()

    print(f"Main step: {sim.param['DT']:.4f} d; perturber step: {child.param['DT']:.2f} d "
          f"({sim.param['EXT_PERT_NSUB']} main steps)")  # fmt: skip

    ds = sim.to_xarray("data")
    t = ds.time.values / 365.25
    # Mars's spin axis precesses under the Sun's torque, so the Laplace plane is rebuilt from the current axis
    s_hat = ds.rot.sel(name="Mars").values
    s_hat /= np.linalg.norm(s_hat, axis=1)[:, None]
    pole = np.array([0.0, 0.0, 1.0])
    eps = np.arccos(np.clip(s_hat @ pole, -1.0, 1.0))
    print(f"Mars's spin axis moved {np.rad2deg(np.arccos(np.clip(s_hat[0] @ s_hat[-1], -1.0, 1.0))):.3f} deg")
    tilt = {}
    for name, r in zip(names, radii, strict=True):
        rh = ds.rh.sel(name=name).values
        vh = ds.vh.sel(name=name).values
        h = np.cross(rh, vh)
        h /= np.linalg.norm(h, axis=1)[:, None]
        phi = laplace_tilt(r, eps)[:, None]
        n_laplace = (np.sin(eps[:, None] - phi) * s_hat + np.sin(phi) * pole) / np.sin(eps)[:, None]
        tilt[name] = np.rad2deg(np.arccos(np.clip(np.sum(h * n_laplace, axis=1), -1.0, 1.0)))
        print(f"{name:>20}: tilt from the local Laplace plane {tilt[name].min():.3f} to {tilt[name].max():.3f} deg")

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
