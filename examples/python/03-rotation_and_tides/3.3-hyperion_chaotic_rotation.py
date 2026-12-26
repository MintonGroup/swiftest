r"""
Chaotic Rotation of Hyperion
============================

Saturn's moon Hyperion is elongated (about 190 x 145 x 114 km) and moves on an eccentric orbit, so the torque Saturn
exerts on it changes strongly around each orbit. Wisdom, Peale & Mignard (1984) showed that its rotation is chaotic:
in a large zone of spin rates, the spin never settles into a regular pattern, and in that zone the spin axis does not
stay perpendicular to the orbit either, so the moon tumbles.

This example gives Hyperion an orientation (``attitude``) and its full moment-of-inertia tensor, so that Swiftest
follows its rigid-body rotation under Saturn's torque. It reproduces three results of Wisdom, Peale & Mignard:

* the surface of section of the rotation in the orbit plane, with the islands of regular rotation in the chaotic sea,
* the attitude instability: a small tilt of the spin axis grows in the chaotic zone, but not for a fast spinner,
* the exponential divergence of nearby chaotic rotations.

As in that paper, the orbit is a fixed Keplerian ellipse with :math:`e = 0.1`, and only the ratios of the moments of
inertia matter. Each body below has a very small mass, so the bodies do not perturb each other.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Hyperion's Figure and Orbit
# ---------------------------
#
# For a uniform ellipsoid with semi-axes :math:`a > b > c`, the principal moments are
# :math:`A \propto b^2 + c^2`, :math:`B \propto a^2 + c^2` and :math:`C \propto a^2 + b^2`. Hyperion's axes give
# :math:`(B - A)/C = 0.26`, and the strength of the torque, :math:`\omega_0 = \sqrt{3 (B - A) / C} = 0.89`. ``Ip``
# holds the moments divided by :math:`m R^2`. ``attitude`` is a unit quaternion that turns the body's principal axes
# into the simulation frame; the angle :math:`\theta` of the long axis in the orbit plane is a turn about the orbit
# normal.

axes = np.array([190.0, 145.0, 114.0])  # km
radius = 135.0  # km
Ip = np.array([axes[1] ** 2 + axes[2] ** 2, axes[0] ** 2 + axes[2] ** 2, axes[0] ** 2 + axes[1] ** 2]) / (5 * radius**2)
omega0 = np.sqrt(3 * (Ip[1] - Ip[0]) / Ip[2])
print(f"Ip = {np.round(Ip, 4)},  omega_0 = {omega0:.3f}")

a_orbit = 1.48e6  # km
e_orbit = 0.1
m_saturn = 5.683e26  # kg


def quat_z(angle):
    """A turn by angle about the orbit normal."""
    return np.array([np.cos(angle / 2), 0.0, 0.0, np.sin(angle / 2)])


def quat_x(angle):
    """A turn by angle about the body's long axis, which tilts its spin axis away from the orbit normal."""
    return np.array([np.cos(angle / 2), np.sin(angle / 2), 0.0, 0.0])


def quat_mul(p, q):
    return np.array([p[0] * q[0] - p[1:] @ q[1:], *(p[0] * q[1:] + q[0] * p[1:] + np.cross(p[1:], q[1:]))])


def quat_matrix(q):
    q0, q1, q2, q3 = q
    return np.array(
        [
            [1 - 2 * (q2**2 + q3**2), 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
            [2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1**2 + q3**2), 2 * (q2 * q3 - q0 * q1)],
            [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), 1 - 2 * (q1**2 + q2**2)],
        ]
    )


def hyperion_system(simdir, starts):
    """
    A Saturn and one Hyperion for each start (theta, dtheta/dt in units of the mean motion, tilt). Every Hyperion has
    its own copy of the orbit, turned about the orbit normal by its longitude of pericenter, and all of them are at
    pericenter at t = 0. Its angle theta is measured from its own pericenter.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator="whm", DU="km", TU="d", MU="kg", rotation=True,
                              general_relativity=False, verbose=False)  # fmt: skip
    sim.add_body(name="Saturn", mass=m_saturn, radius=60268.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    gm = float(sim.init_cond.Gmass.sel(name="Saturn").values.squeeze())
    n = np.sqrt(gm / a_orbit**3)
    varpi = np.linspace(0.0, 360.0, len(starts), endpoint=False)
    for k, (theta, rate, tilt) in enumerate(starts):
        q = quat_mul(quat_z(theta + np.radians(varpi[k])), quat_x(tilt))
        rot = np.degrees(quat_matrix(q) @ [0.0, 0.0, rate * n])
        sim.add_body(name=f"Hyperion{k:02d}", mass=1e6, radius=radius, a=a_orbit, e=e_orbit, inc=0.0, capom=0.0,
                     omega=varpi[k], capm=0.0, Ip=Ip, rot=rot, attitude=q)  # fmt: skip
    return sim, n, np.radians(varpi)


# %%
# The Surface of Section
# ----------------------
#
# The rotation in the orbit plane, sampled once an orbit at pericenter: the angle of the long axis from the direction
# of Saturn, :math:`\theta` modulo :math:`\pi`, and the spin rate in units of the mean motion. Each start fills a curve
# (regular rotation) or a scattered region (chaotic rotation). A large chaotic sea surrounds the islands of regular
# rotation. The largest, at :math:`\theta = 0`, is the synchronous state: Hyperion turns once per orbit, and its long
# axis points at Saturn at every pericenter. There Saturn's torque is so strong that the spin at pericenter is only
# about half the mean motion, although it averages one turn per orbit. The small island at :math:`\theta = \pi/2`,
# near 0.86, is the 1:2 state, which turns once every two orbits. Above a spin rate of about 2.3 the rotation is
# regular again.

rates = np.linspace(0.3, 2.8, 26)
starts = [(0.0, r, 0.0) for r in rates] + [(0.5 * np.pi, r, 0.0) for r in rates]
norbits = 400

with tempfile.TemporaryDirectory() as tmpdir:
    sim, n, varpi = hyperion_system(f"{tmpdir}/section", starts)
    period = 2 * np.pi / n
    sim.run(tstop=norbits * period, dt=period / 100, tstep_out=period)
    data = sim.to_xarray("data")

fig, ax = plt.subplots(figsize=(7, 5))
for k in range(len(starts)):
    h = data.sel(name=f"Hyperion{k:02d}")
    q = h.attitude.values
    theta = np.mod(2 * np.arctan2(q[:, 3], q[:, 0]) - varpi[k], np.pi)
    rate = np.radians(h.rot.values[:, 2]) / n
    ax.plot(theta, rate, ",", color=plt.cm.viridis(k / len(starts)))
ax.set_xlim(0, np.pi)
ax.set_ylim(0, 3)
ax.set_xlabel(r"$\theta$ at pericenter (rad, modulo $\pi$)")
ax.set_ylabel(r"$\dot\theta / n$")
ax.set_title("Planar rotation of Hyperion (compare Wisdom, Peale & Mignard 1984, Fig. 2)")
fig.tight_layout()

# %%
# Attitude Instability and Divergence
# -----------------------------------
#
# Two Hyperions start with their spin axes tilted by 0.1 degree from the orbit normal: one in the chaotic zone, one
# spinning fast, at four times the mean motion. The tilt of the chaotic one grows to tens of degrees within a few tens
# of orbits, and the moon tumbles. The fast spinner is held upright by its spin, as a top is.
#
# Two more start in the plane, in the chaotic zone, with spin rates that differ by one part in :math:`10^{10}`. The
# angle between their long axes grows exponentially, on a time scale of a few orbits, until it is as large as it can be.

starts = [(0.0, 1.6, np.radians(0.1)), (0.0, 4.0, np.radians(0.1)), (0.0, 1.6, 0.0), (0.0, 1.6 + 1.6e-10, 0.0)]
norbits = 100

with tempfile.TemporaryDirectory() as tmpdir:
    sim, n, varpi = hyperion_system(f"{tmpdir}/attitude", starts)
    period = 2 * np.pi / n
    sim.run(tstop=norbits * period, dt=period / 100, tstep_out=period / 10)
    data = sim.to_xarray("data")

orbits = data.time.values / period
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 7), sharex=True)
for k, label in [(0, r"chaotic zone, $\dot\theta = 1.6\,n$"), (1, r"fast spin, $\dot\theta = 4\,n$")]:
    q = data.sel(name=f"Hyperion{k:02d}").attitude.values
    tilt = np.degrees(np.arccos(np.clip([quat_matrix(qq)[2, 2] for qq in q], -1, 1)))
    ax1.semilogy(orbits, tilt, label=label)
ax1.set_ylabel("Tilt of the largest-moment axis (deg)")
ax1.legend()

qa = data.sel(name="Hyperion02").attitude.values
qb = data.sel(name="Hyperion03").attitude.values
theta_a = np.unwrap(2 * np.arctan2(qa[:, 3], qa[:, 0]) - varpi[2])
theta_b = np.unwrap(2 * np.arctan2(qb[:, 3], qb[:, 0]) - varpi[3])
separation = np.abs(np.angle(np.exp(1j * (theta_a - theta_b))))
ax2.semilogy(orbits, separation)
growing = (separation > 1e-8) & (separation < 1e-2)
slope = np.polyfit(orbits[growing], np.log(separation[growing]), 1)[0]
ax2.set_title(f"Nearby chaotic rotations: e-folding time {1 / slope:.1f} orbits")
ax2.set_xlabel("Orbits")
ax2.set_ylabel(r"$|\Delta\theta|$ (rad)")
fig.tight_layout()
plt.show()
