r"""
Dynamical Friction on Heavy Bodies in a Planetesimal Swarm
==========================================================

Bodies much heavier than the planetesimals around them share their random velocity with the swarm: encounters
transfer energy from the heavy, fast-moving bodies to the light, slow ones, until the two are near equipartition. This
dynamical friction is what keeps growing embryos on nearly circular, coplanar orbits.

Levison, Duncan & Thommes (2012) have no test of dynamical friction alone, so this example makes one in the same style
as their Section 3. Twenty bodies of :math:`10^{-8}` solar masses with rms eccentricity and inclination
:math:`5 \times 10^{-3}` orbit among 2000 planetesimals of :math:`10^{-9}` solar masses with rms values of
:math:`10^{-3}`, all between 0.95 and 1.05 AU. The planetesimals stir each other and the heavy bodies stir them, while
the heavy bodies are slowed down by the swarm.

The LIPAD integrator applies dynamical friction as Chandrasekhar's deceleration of a body moving through a swarm
with a Maxwellian velocity distribution about the local circular velocity, for each size bin of the disk. The heavy
bodies are run in the two ways LIPAD can hold them:

- **as tracers**, binned with the planetesimals. They feel friction from all smaller bins, and their own encounters with
  the planetesimals are part of viscous stirring, so they heat the swarm as well.
- **as sub-embryos**, N-body bodies between ``gmtiny`` and ``gmembryo``. They feel friction from every bin of the disk
  but, as in the original LIPAD, are not part of the disk the tracers are stirred by.

These are compared with a direct N-body simulation with Swiftest's ``symba`` integrator, and with a tracer run without
friction. The four runs take about three minutes in all, most of it the direct run.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# The Swarm
# ---------
# Units are AU, solar masses and years. Every body has a density of 3 g/cm³.

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO = 3.0
GM_SUN = 4 * np.pi**2
TSTOP = 300.0
NB, MB = 20, 1e-8  # heavy bodies
NS, MS = 2000, 1e-9  # planetesimals
NPS = 4  # planetesimals per tracer


def radius(m):
    return (m * MSUN_G / (4 / 3 * np.pi * RHO)) ** (1 / 3) / AU_CM


def orbits(n, rms, rng):
    """Semimajor axes uniform across the ring, and Rayleigh-distributed eccentricities and inclinations."""
    sigma = rms / np.sqrt(2)
    return {
        "a": rng.uniform(0.95, 1.05, n),
        "e": rng.rayleigh(sigma, n),
        "inc": np.rad2deg(rng.rayleigh(sigma, n)),
        "capom": rng.uniform(0, 360, n),
        "omega": rng.uniform(0, 360, n),
        "capm": rng.uniform(0, 360, n),
    }


HEAVY = orbits(NB, 5e-3, np.random.default_rng(1))
HEAVY_NAMES = [f"B{i:02d}" for i in range(NB)]


def rms_history(sim, prefix):
    """Rms eccentricity and inclination (radians) of the bodies whose names start with prefix, in each output frame."""
    data = sim.to_xarray("data")
    data = data.sel(name=[n for n in data.name.values if str(n).startswith(prefix)])
    e_rms = np.sqrt((data.e**2).mean("name", skipna=True)).values
    i_rms = np.sqrt((np.deg2rad(data.inc) ** 2).mean("name", skipna=True)).values
    return data.time.values, e_rms, i_rms


# %%
# The LIPAD Runs
# --------------
# Each tracer stands for four planetesimals. Collisional damping and fragmentation are off, so viscous stirring and
# dynamical friction are the only statistical processes. With ``gmtiny`` above the heavy mass every body is a tracer;
# with it between the two masses the heavy bodies are sub-embryos.


def run_lipad(tmpdir, subembryo, friction=True):
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=TSTOP,
        dt=0.01,
        tstep_out=TSTOP / 30,
        dump_cadence=0,
        gmtiny=GM_SUN * (0.5 * MB if subembryo else 2 * MB),
        general_relativity=False,
        collision_model="merge",
        seed=[5, 6],  # the encounters are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_lipad(
        nstat_ratio=4,
        density_ps=RHO * AU_CM**3 / MSUN_G,
        radius_frag_min=30e5 / AU_CM,
        radius_ps_max=3000e5 / AU_CM,
        collisional_damping=False,
        viscous_stirring=True,
        dynamical_friction=friction,
        fragmentation=False,
        rmin_disk=0.9,
        rmax_disk=1.1,
        nbin_r=10,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name=HEAVY_NAMES, **HEAVY, mass=np.full(NB, MB), radius=np.full(NB, radius(MB)), mass_ps=np.full(NB, MB))
    nt = NS // NPS
    sim.add_body(
        name=[f"S{i:04d}" for i in range(nt)],
        **orbits(nt, 1e-3, np.random.default_rng(2)),
        mass=np.full(nt, NPS * MS),
        radius=np.full(nt, radius(MS)),
        mass_ps=np.full(nt, MS),
    )
    sim.run()
    return rms_history(sim, "B"), rms_history(sim, "S")


# %%
# The Direct Run
# --------------
# Every planetesimal is an N-body particle with its physical radius. The few that touch merge.


def run_direct(tmpdir):
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        tstop=TSTOP,
        dt=0.01,
        tstep_out=TSTOP / 30,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name=HEAVY_NAMES, **HEAVY, mass=np.full(NB, MB), radius=np.full(NB, radius(MB)))
    sim.add_body(
        name=[f"S{i:04d}" for i in range(NS)],
        **orbits(NS, 1e-3, np.random.default_rng(2)),
        mass=np.full(NS, MS),
        radius=np.full(NS, radius(MS)),
    )
    sim.run()
    return rms_history(sim, "B"), rms_history(sim, "S")


RUNS = {
    "symba": ("Swiftest symba", "#ff7f0e", "-", run_direct),
    "tracer": ("Swiftest-LIPAD, heavy bodies as tracers", "#1f77b4", "-", lambda d: run_lipad(d, subembryo=False)),
    "subembryo": ("Swiftest-LIPAD, heavy bodies as sub-embryos", "#2ca02c", "-", lambda d: run_lipad(d, subembryo=True)),
    "nofric": ("Swiftest-LIPAD, tracers, no friction", "#7f7f7f", "--", lambda d: run_lipad(d, False, friction=False)),
}
results = {}
for key, (_, _, _, run) in RUNS.items():
    with tempfile.TemporaryDirectory() as tmpdir:
        results[key] = run(tmpdir)

print(f"After {TSTOP:.0f} years (rms e / rms i):")
for key, (label, *_) in RUNS.items():
    (_, eb, ib), (_, es, is_) = results[key]
    print(f"  {label:36s} heavy {eb[-1]:.2e} / {ib[-1]:.2e}   swarm {es[-1]:.2e} / {is_[-1]:.2e}")

# %%
# Results
# -------
# Friction cools the heavy bodies at about the rate of the direct run whichever way they are held, while without it
# they keep their initial random velocities. The swarm is heated by its own encounters and by the heavy bodies. When
# the heavy bodies are sub-embryos they do not stir the tracers, so the swarm runs somewhat cooler than in the
# direct run.

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True, constrained_layout=True)
for col, title in enumerate(("Heavy bodies", "Planetesimal swarm")):
    for row, (ylabel, idx) in enumerate(((r"$e_{rms}$", 1), (r"$i_{rms}$", 2))):
        ax = axes[row, col]
        for key, (label, color, ls, _) in RUNS.items():
            hist = results[key][col]
            ax.plot(hist[0], hist[idx], ls, color=color, lw=2, label=label)
        ax.set_ylabel(ylabel)
        ax.set_ylim(0, None)
        ax.grid(alpha=0.25)
        if row == 0:
            ax.set_title(title)
        else:
            ax.set_xlabel("Time (yr)")
axes[0, 1].legend(loc="lower right")

plt.show()
