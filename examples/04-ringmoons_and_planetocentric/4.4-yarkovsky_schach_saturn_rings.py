r"""
Thermal Forces on Saturn's Ring Particles
=========================================

A centimetre-sized ring particle heats up on its day side and cools down in Saturn's shadow, and the lag of its
temperature behind the heating makes its thermal emission push it along its orbit. Vokrouhlický et al. (2007)
[#vokrouhlicky_ring_2007]_ worked out two seasonal parts of this push, averaged over Saturn's year and over randomly
oriented spin axes:

* the *planetary Yarkovsky effect*: Saturn's infrared light heats the particle from a direction that turns once per
  orbit, and the lagging response drains the orbit (their Eq. 42);
* the *Yarkovsky-Schach effect*: sunlight switches off in Saturn's shadow once per orbit, and the lagging response
  feeds the orbit (their Eq. 54).

Close to Saturn the first wins and the particles drift inward; farther out the second wins and they drift outward, as
in their Fig. 2.

Swiftest computes neither formula. Each particle carries a profile of its temperature along its spin axis, which the
solver advances with the heating of the moment: Saturn's infrared light, and the Sun's light dimmed by Saturn's shadow.
Here Saturn and the Sun come from the catalogue, the Sun as an external perturber, and the run lasts one Saturn year.

References
----------
.. [#vokrouhlicky_ring_2007] Vokrouhlický, D., Nesvorný, D., Dones, L., Bottke, W.F., 2007. Thermal forces on planetary ring particles: application to the main system of Saturn. Astronomy & Astrophysics 471, 717-730. `doi:10.1051/0004-6361:20067029 <https://doi.org/10.1051/0004-6361:20067029>`_
"""

import tempfile

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Saturn and the Sun
# ------------------
# Saturn shines in the infrared with the flux of Vokrouhlický et al., 4.41 W/m² at its surface. The particles of their
# Fig. 2 absorb 0.5 of sunlight and 0.665 of Saturn's infrared light; a Swiftest body has one albedo, so the particles
# get albedo 0.5 and Saturn shines 0.665/0.5 times brighter instead.

workdir = tempfile.TemporaryDirectory()
sim = swiftest.Simulation(
    simdir=workdir.name,
    DU="km",
    TU="d",
    MU="kg",
    tstop=29.46 * 365.25,  # one Saturn year
    dt=0.01,
    tstep_out=100.0,
    yarkovsky=True,
    verbose=False,
)
sim.add_solar_system_body("Saturn", verbose=False)
saturn = sim.init_cond.sel(name="Saturn").squeeze()
r_saturn = float(saturn.radius) * u.km
# Saturn's oblateness would make the osculating semimajor axes, from which the drift is measured, swing by far more
# than the drift itself, so it is switched off
sim.modify_body(name="Saturn", surface_flux=4.41 * u.W / u.m**2 * 0.665 / 0.5, j2rp2=0.0, j4rp4=0.0)
sim.add_external_perturbers(name="Sun")

# %%
# Ring particles
# --------------
# The particles orbit in Saturn's equator, whose orientation follows from Saturn's spin axis. Their spin axes point
# along :math:`\pm x, \pm y, \pm z`, which averages over random orientations as the paper does, and they turn once an
# hour, so the parts of the force that follow the spin cancel between opposite spins. At each distance a particle
# that does not spin feels no thermal force; the drift of the others is measured against it.

pole = saturn.rot.values / np.linalg.norm(saturn.rot.values)
ring_plane = {"e": 0.0, "inc": np.degrees(np.arccos(pole[2])), "capom": np.degrees(np.arctan2(pole[0], -pole[1]))}
particle = {
    "radius": 0.5 * u.cm,
    "density": 500 * u.kg / u.m**3,
    "albedo": 0.5,
    "emissivity": 1.0,
    "heat_capacity": 820 * u.J / u.kg / u.K,
    "gamma": np.sqrt(1e-4 * 500 * 820) * u.J / u.m**2 / u.K / u.s**0.5,  # sqrt(K rho C), conductivity 1e-4 W/m/K
}
rhos = np.round(np.arange(1.4, 2.51, 0.1), 2)
spins = np.vstack([np.eye(3), -np.eye(3)]) * 360 * 24  # deg/day
for rho in rhos:
    a = rho * float(saturn.radius)
    for k, spin in enumerate(spins):
        sim.add_body(name=f"{rho}_{k}", a=a, rot=spin, **ring_plane, **particle)
    sim.add_body(name=f"{rho}_still", a=a, rot=[0.0, 0.0, 0.0], **ring_plane, **particle)

sim.run()

# %%
# The thermal push across the rings
# ---------------------------------
# Over the year the semimajor axis of a spinning particle drifts away from that of the particle that does not, at the
# rate :math:`\dot a = 2 f_\tau / n` of a transverse acceleration :math:`f_\tau`.

data = sim.to_xarray("data")
seconds = float(data.time[-1] - data.time[0]) * 86400.0
gm_saturn = float(saturn.Gmass) * 1e9 / 86400**2  # m^3/s^2
f_tau = []
for rho in rhos:
    still = data.a.sel(name=f"{rho}_still")
    drift = np.mean([float((data.a.sel(name=f"{rho}_{k}") - still)[-1]) for k in range(len(spins))]) * 1e3 / seconds
    n = np.sqrt(gm_saturn / (rho * r_saturn.to_value(u.m)) ** 3)
    f_tau.append(drift * n / 2 * 1e12)  # pm/s^2

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.axhline(0.0, color="#666666", lw=0.8)
ax.plot(rhos, f_tau, "o-", color="#257de0", lw=2, ms=7, mec="white", mew=1.5)
ax.set_xlabel(r"$\rho$ (Saturn radii)")
ax.set_ylabel(r"$f_\tau$ (pm/s$^2$)")
ax.set_title("Year-averaged thermal push on 1 cm ring particles")
ax.text(0.02, 0.95, "orbit expands", transform=ax.transAxes, va="top", color="#666666")
ax.text(0.02, 0.05, "orbit shrinks", transform=ax.transAxes, va="bottom", color="#666666")
ax.set_ylim(bottom=-1.5)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()
