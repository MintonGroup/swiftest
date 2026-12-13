r"""
Viscous Stirring of a Planetesimal Disk
=======================================

This example repeats the two viscous stirring tests of Levison, Duncan & Thommes (2012, Section 3.4). A narrow ring of
equal planetesimals near 1 AU starts out dynamically cold, and the only process at work is their mutual gravitational
scattering, which pumps up their eccentricities and inclinations:

- **Dispersion-dominated**: 800 planetesimals of radius 540 km (0.26 Earth masses in all) between 0.94 and 1.06 AU,
  with initial rms eccentricity and inclination :math:`3 \times 10^{-5}` (their Figure 9). Random velocities soon exceed
  the Hill velocity.
- **Shear-dominated**: 610 planetesimals of radius 93 km (0.001 Earth masses) between 0.944 and 1.056 AU, which stay
  slower than the Keplerian shear across a Hill sphere for the whole run (their Figure 10). The text of the paper gives
  initial rms values of :math:`7 \times 10^{-5}`, but its figure starts both at about :math:`1.2 \times 10^{-5}`, which
  is used here.

The LIPAD integrator handles the scattering statistically. Each tracer stands for several planetesimals; at each
statistical step it has :math:`p = n \sigma w f_g \, \delta t` encounters with the planetesimals of each size bin, within
two Hill radii, where :math:`n` is their number density, :math:`\sigma` the part of the encounter circle the disk's
thickness allows, :math:`w` the encounter speed including the shear, and :math:`f_g` the gravitational focusing. For
each encounter an interloper and a point of closest approach are drawn; encounters slower than three Hill velocities
are integrated as a three-body problem with the Sun, and faster ones get the kick of a two-body hyperbolic encounter.

Both cases are compared with a direct N-body simulation with Swiftest's ``symba`` integrator, with every planetesimal a
fully interacting body. Since only stirring is being tested, the radii of the direct runs are reduced a hundredfold, so
that only a handful of planetesimals merge. (With their physical radii, about a sixth of the planetesimals of the
dispersion-dominated case and one in twenty of the shear-dominated case merge in 2000 years; the larger bodies this
makes stir the disk to about the values of the SyMBA curves of Levison et al., which suggests that their direct runs
included mergers.)

The four runs take a few minutes in all.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# The Two Cases
# -------------
# Units are AU, solar masses and years. Each tracer stands for about four planetesimals, as in the paper.

MEARTH = 3.0034896e-6  # solar masses
AU_KM = 1.495978707e8
GM_SUN = 4 * np.pi**2
TSTOP = 2000.0

CASES = {
    "dispersion": {
        "title": "Dispersion-dominated (LDT12 Fig. 9)",
        "mass": 0.26 * MEARTH,
        "nps": 800,
        "ntracer": 200,
        "radius_km": 540.0,
        "a": (0.94, 1.06),
        "rms0": 3e-5,
    },
    "shear": {
        "title": "Shear-dominated (LDT12 Fig. 10)",
        "mass": 0.001 * MEARTH,
        "nps": 610,
        "ntracer": 152,
        "radius_km": 93.0,
        "a": (0.944, 1.056),
        "rms0": 1.2e-5,
    },
}


def initial_orbits(case, n, rng):
    """Semimajor axes uniform across the ring, and Rayleigh-distributed eccentricities and inclinations."""
    sigma = case["rms0"] / np.sqrt(2)
    return {
        "a": rng.uniform(*case["a"], n),
        "e": rng.rayleigh(sigma, n),
        "inc": np.rad2deg(rng.rayleigh(sigma, n)),
        "capom": rng.uniform(0, 360, n),
        "omega": rng.uniform(0, 360, n),
        "capm": rng.uniform(0, 360, n),
    }


def rms_history(sim, names):
    """Rms eccentricity and inclination (radians) of the named bodies still present in each output frame."""
    data = sim.to_xarray("data").sel(name=names)
    e_rms = np.sqrt((data.e**2).mean("name", skipna=True)).values
    i_rms = np.sqrt((np.deg2rad(data.inc) ** 2).mean("name", skipna=True)).values
    return data.time.values, e_rms, i_rms, int(data.e.isel(time=-1).count())


# %%
# The LIPAD Runs
# --------------
# Each tracer carries the mass of ``nps / ntracer`` planetesimals and their individual mass (``mass_ps``). Collisional
# damping, dynamical friction and fragmentation are switched off, so viscous stirring is the only statistical process.
# ``gmtiny`` puts every tracer below the N-body threshold, so they feel each other only through the statistical model.


def run_lipad(case, tmpdir):
    s = case["radius_km"] / AU_KM
    m_ps = case["mass"] / case["nps"]
    n = case["ntracer"]
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="lipad",
        tstop=TSTOP,
        dt=0.005,
        tstep_out=TSTOP / 40,
        dump_cadence=0,
        gmtiny=GM_SUN * 1e-8,
        general_relativity=False,
        seed=[2012, 34],  # the encounters are random; a fixed seed makes the run repeatable
        verbose=False,
    )
    sim.set_lipad(
        nstat_ratio=4,
        density_ps=m_ps / (4 / 3 * np.pi * s**3),
        radius_frag_min=s / 10,
        radius_ps_max=s * 10,
        collisional_damping=False,
        viscous_stirring=True,
        dynamical_friction=False,
        fragmentation=False,
        rmin_disk=0.9,
        rmax_disk=1.1,
        nbin_r=10,
        nbin_s=4,
    )
    sim.add_solar_system_body("Sun")
    names = [f"T{i:03d}" for i in range(n)]
    sim.add_body(
        name=names,
        **initial_orbits(case, n, np.random.default_rng(34)),
        mass=np.full(n, case["mass"] / n),
        radius=np.full(n, s),
        mass_ps=np.full(n, m_ps),
    )
    sim.run()
    return rms_history(sim, names)


# %%
# The Direct Runs
# ---------------
# Every planetesimal is an N-body particle, with its radius reduced a hundredfold so that few of them touch. Those that
# do merge.


def run_direct(case, tmpdir):
    n = case["nps"]
    sim = swiftest.Simulation(
        simdir=tmpdir,
        integrator="symba",
        tstop=TSTOP,
        dt=0.01,
        tstep_out=TSTOP / 40,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    names = [f"P{i:03d}" for i in range(n)]
    sim.add_body(
        name=names,
        **initial_orbits(case, n, np.random.default_rng(340)),
        mass=np.full(n, case["mass"] / n),
        radius=np.full(n, case["radius_km"] / AU_KM / 100),
    )
    sim.run()
    return rms_history(sim, names)


results = {}
nleft = {}
for key, case in CASES.items():
    with tempfile.TemporaryDirectory() as lipad_dir, tempfile.TemporaryDirectory() as direct_dir:
        results[key] = {"lipad": run_lipad(case, lipad_dir), "direct": run_direct(case, direct_dir)}
        nleft[key] = results[key]["direct"][3]

for key, case in CASES.items():
    print(f"{case['title']}, after {TSTOP:.0f} years:")
    for run in ("lipad", "direct"):
        _, e_rms, i_rms, _ = results[key][run]
        print(f"  {run:7s} e_rms {e_rms[-1]:.2e}   i_rms {i_rms[-1]:.2e}")
    print(f"  {nleft[key]} of {case['nps']} planetesimals left unmerged in the direct run")

# %%
# Compare with Levison et al. (2012)
# ----------------------------------
# The points below were read by eye from Figures 9 and 10 of the paper, for their LIPAD runs and their SyMBA runs.

LDT12 = {
    "dispersion": {
        "t": [0, 100, 200, 400, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000],
        "e_lipad": [3e-5, 2.8e-3, 3.6e-3, 4.1e-3, 4.4e-3, 5.0e-3, 5.2e-3, 5.3e-3, 5.5e-3, 5.6e-3, 5.9e-3, 5.9e-3],
        "e_symba": [3e-5, 2.6e-3, 3.4e-3, 3.9e-3, 4.3e-3, 4.7e-3, 4.9e-3, 5.2e-3, 5.4e-3, 5.6e-3, 5.8e-3, 5.9e-3],
        "i_lipad": [3e-5, 0.9e-3, 1.6e-3, 1.9e-3, 2.2e-3, 2.5e-3, 2.7e-3, 2.8e-3, 2.9e-3, 3.0e-3, 3.0e-3, 3.1e-3],
        "i_symba": [3e-5, 0.8e-3, 1.1e-3, 1.6e-3, 1.9e-3, 2.2e-3, 2.3e-3, 2.4e-3, 2.5e-3, 2.6e-3, 2.7e-3, 2.8e-3],
    },
    "shear": {
        "t": [0, 200, 400, 600, 800, 1000, 1200, 1400, 1600, 1800, 2000],
        "e_lipad": [1.3e-5, 7.9e-5, 1.32e-4, 1.48e-4, 1.90e-4, 2.10e-4, 2.61e-4, 3.02e-4, 3.02e-4, 3.22e-4, 3.26e-4],
        "e_symba": [1.3e-5, 9.9e-5, 1.41e-4, 1.79e-4, 2.07e-4, 2.35e-4, 2.53e-4, 2.71e-4, 2.85e-4, 2.95e-4, 3.08e-4],
        "i_lipad": [1.2e-5, 1.2e-5, 1.2e-5, 1.2e-5, 3.2e-5, 3.8e-5, 4.5e-5, 4.2e-5, 5.3e-5, 6.1e-5, 6.7e-5],
        "i_symba": [1.2e-5, 1.2e-5, 1.2e-5, 1.2e-5, 2.0e-5, 2.6e-5, 2.9e-5, 3.3e-5, 3.7e-5, 4.3e-5, 5.1e-5],
    },
}

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True, constrained_layout=True)
for col, (key, case) in enumerate(CASES.items()):
    ref = LDT12[key]
    for row, (label, idx) in enumerate(((r"$e_{rms}$", 1), (r"$i_{rms}$", 2))):
        ax = axes[row, col]
        ax.plot(results[key]["lipad"][0], results[key]["lipad"][idx], "-", color="#1f77b4", lw=2, label="Swiftest-LIPAD")
        ax.plot(results[key]["direct"][0], results[key]["direct"][idx], "-", color="#ff7f0e", lw=2, label="Swiftest symba")
        name = "e" if idx == 1 else "i"
        ax.plot(ref["t"], ref[f"{name}_lipad"], "o:", color="#1f77b4", ms=4, mfc="none", label="LIPAD (legacy), LDT12 (approx.)")
        ax.plot(ref["t"], ref[f"{name}_symba"], "s:", color="#ff7f0e", ms=4, mfc="none", label="LDT12 SyMBA (approx.)")
        ax.set_ylabel(label)
        ax.set_ylim(0, None)
        ax.grid(alpha=0.25)
        if row == 0:
            ax.set_title(case["title"])
        else:
            ax.set_xlabel("Time (yr)")
axes[0, 0].legend(loc="lower right")

plt.show()
