r"""
Collisional Damping of a Planetesimal Disk
==========================================

This example repeats the collisional damping test of Levison, Duncan & Thommes (2012, Section 3.1). A ring of
planetesimals between 4 and 6 AU starts with rms eccentricity 0.005 and rms inclination 0.0025, and the only process at
work is collisions between them. The collisions are perfectly inelastic: the coefficient of restitution is zero, so a
planetesimal that is hit takes on the mass-weighted mean velocity of the pair. That damps the random velocities, and
the question the test answers is how the ratio :math:`e_{rms} / i_{rms}` evolves. Statistical (Eulerian) codes assume
that it stays at 2, but with a zero coefficient of restitution there is nothing to couple :math:`e` and :math:`i`, and
Levison et al. found that it falls.

The LIPAD integrator handles collisions statistically. Each tracer stands for many planetesimals; at every
statistical step it collides with probability :math:`p = n \sigma w \, \delta t` with the planetesimals around it,
from the local number density :math:`n`, the cross-section :math:`\sigma` and the encounter speed :math:`w`
(the particle-in-a-box approximation), and an impactor is drawn from a tracer passing through the same part of the disk.

To check this against real collisions, both runs here use the same 1660 bodies, each with a radius of 0.0015 AU
(inflated, so that collisions happen within a few thousand years) and a negligible mass, so that gravitational stirring
plays no part:

- **Swiftest LIPAD**: each body is a tracer that stands for exactly one planetesimal, so the statistical collision rate
  should be the real one.
- **Direct simulation**: the bodies move on Keplerian orbits, and whenever two approach within two radii they collide,
  both taking the mean velocity of the pair. This is done in Python, with Swiftest's Kepler solver.

The radius is kept small enough that the Keplerian shear across a colliding pair, :math:`\tfrac{3}{2} \Omega \, 2R`,
stays below the random velocities. Levison et al. used SyMBA with perfect mergers and radii of 0.01 AU, which keeps the
merged body near circular velocity but removes a body at each collision.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

import swiftest
from swiftest import core

# %%
# Initial Conditions
# ------------------
# Semimajor axes are uniform between 4 and 6 AU, and eccentricities and inclinations follow Rayleigh distributions with
# rms values 0.005 and 0.0025 radians. Units are AU, solar masses and years.

NBODY = 1660
RADIUS = 0.0015
MASS = 1e-13
TSTOP = 10000.0
GM_SUN = 4 * np.pi**2

rng = np.random.default_rng(31)
a = rng.uniform(4.0, 6.0, NBODY)
e = rng.rayleigh(0.005 / np.sqrt(2), NBODY)
inc = np.rad2deg(rng.rayleigh(0.0025 / np.sqrt(2), NBODY))
capom, omega, capm = (rng.uniform(0, 360, NBODY) for _ in range(3))


def rms_e_and_sini(e, inc_deg):
    return np.sqrt(np.mean(e**2)), np.sqrt(np.mean(np.sin(np.deg2rad(inc_deg)) ** 2))


# %%
# The LIPAD Run
# -------------
# Each tracer's planetesimal mass equals its own mass (``mass_ps``), and the planetesimal density is chosen so that the
# planetesimal radius is ``RADIUS``. Stirring, dynamical friction and fragmentation are switched off, so collisional
# damping is the only statistical process.

with tempfile.TemporaryDirectory() as tmpdir:
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=TSTOP,
        dt=0.2,
        tstep_out=TSTOP / 40,
        dump_cadence=0,
        gmtiny=GM_SUN * 1e-6,
        general_relativity=False,
        seed=[2012, 3],  # LIPAD's collisions are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_lipad(
        nstat_ratio=1,
        density_ps=MASS / (4 / 3 * np.pi * RADIUS**3),
        radius_frag_min=RADIUS / 10,
        viscous_stirring=False,
        dynamical_friction=False,
        fragmentation=False,
        rmin_disk=3.0,
        rmax_disk=8.0,
        nbin_r=40,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    names = [f"P{i:04d}" for i in range(NBODY)]
    sim.add_body(
        name=names,
        a=a,
        e=e,
        inc=inc,
        capom=capom,
        omega=omega,
        capm=capm,
        mass=np.full(NBODY, MASS),
        radius=np.full(NBODY, RADIUS),
        mass_ps=np.full(NBODY, MASS),
    )
    sim.run()
    data = sim.to_xarray("data").sel(name=names)
    t_lipad = data.time.values
    e_lipad, i_lipad = np.array(
        [rms_e_and_sini(data.e.isel(time=k).values, data.inc.isel(time=k).values) for k in range(t_lipad.size)]
    ).T

# %%
# The Direct Simulation
# ---------------------
# The same bodies, moved along their Keplerian orbits in steps of 0.05 years. After each step, pairs closer than two
# radii that are approaching each other collide.

DT_REF = 0.05
rh, vh = (np.array(x) for x in core.el2xv(np.full(NBODY, GM_SUN), a, e, inc, capom, omega, capm))
nstep = int(round(TSTOP / DT_REF))
every = nstep // 40
t_ref, e_ref, i_ref = [0.0], *([v] for v in rms_e_and_sini(e, inc))
for k in range(1, nstep + 1):
    rh, vh, _ = core.drift_kepler(GM_SUN, rh, vh, DT_REF)
    for i, j in cKDTree(rh).query_pairs(2 * RADIUS, output_type="ndarray"):
        if np.dot(rh[j] - rh[i], vh[j] - vh[i]) < 0:
            vh[i] = vh[j] = 0.5 * (vh[i] + vh[j])
    if k % every == 0:
        el = core.xv2el(np.full(NBODY, GM_SUN), rh, vh)
        er, ir = rms_e_and_sini(el[1], el[2])
        t_ref.append(k * DT_REF)
        e_ref.append(er)
        i_ref.append(ir)
t_ref, e_ref, i_ref = (np.array(x) for x in (t_ref, e_ref, i_ref))

print(f"After {TSTOP:.0f} years:")
print(f"  e_rms        LIPAD {e_lipad[-1]:.5f}   direct {e_ref[-1]:.5f}")
print(f"  sin(i)_rms   LIPAD {i_lipad[-1]:.5f}   direct {i_ref[-1]:.5f}")
print(f"  e_rms/i_rms  LIPAD {e_lipad[-1] / i_lipad[-1]:.3f}     direct {e_ref[-1] / i_ref[-1]:.3f}")

# %%
# Compare with Levison et al. (2012)
# ----------------------------------
# Levison et al. plotted :math:`e_{rms}/i_{rms}` against :math:`e_{rms}` (their Figure 3), which removes differences
# in the collision timescale; time runs from right to left. The points below were read by eye from that figure, for
# their LIPAD run and their SyMBA run with merging, which ended at :math:`e_{rms} \approx 0.0034`.

ldt12_lipad = np.array(
    [
        [0.0050, 2.07],
        [0.0045, 1.90],
        [0.0040, 1.73],
        [0.0035, 1.55],
        [0.0030, 1.43],
        [0.0025, 1.27],
        [0.0020, 1.13],
        [0.0015, 0.98],
        [0.0010, 0.88],
    ]
)
ldt12_symba = np.array([[0.0050, 2.07], [0.0045, 1.88], [0.0040, 1.78], [0.0037, 1.72], [0.0034, 1.65]])

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)

ax = axes[0]
ax.plot(t_lipad, e_lipad, "-", color="#1f77b4", lw=2, label=r"$e_{rms}$, Swiftest-LIPAD")
ax.plot(t_ref, e_ref, "--", color="#1f77b4", lw=1.5, label=r"$e_{rms}$, direct")
ax.plot(t_lipad, i_lipad, "-", color="#d62728", lw=2, label=r"$\sin(i)_{rms}$, Swiftest-LIPAD")
ax.plot(t_ref, i_ref, "--", color="#d62728", lw=1.5, label=r"$\sin(i)_{rms}$, direct")
ax.set_xlabel("Time (yr)")
ax.set_ylabel("rms value")
ax.set_ylim(0, None)
ax.set_title("Damping by inelastic collisions")
ax.legend()
ax.grid(alpha=0.25)

ax = axes[1]
ax.plot(e_lipad, e_lipad / i_lipad, "o-", color="#1f77b4", ms=3, label="Swiftest-LIPAD")
ax.plot(e_ref, e_ref / i_ref, "s--", color="#ff7f0e", ms=3, label="Direct simulation")
ax.plot(*ldt12_lipad.T, "k:", lw=1.5, label="LIPAD (legacy), LDT12 Fig. 3 (approx.)")
ax.plot(*ldt12_symba.T, "+", color="gray", ms=8, label="LDT12 Fig. 3, SyMBA (approx.)")
ax.set_xlim(0.0055, 0.0008)
ax.set_ylim(0.0, 2.5)
ax.set_xlabel(r"$e_{rms}$")
ax.set_ylabel(r"$e_{rms} / i_{rms}$")
ax.set_title(r"$e_{rms}/i_{rms}$ falls from 2 as the disk damps")
ax.legend(loc="lower left")
ax.grid(alpha=0.25)

plt.show()
