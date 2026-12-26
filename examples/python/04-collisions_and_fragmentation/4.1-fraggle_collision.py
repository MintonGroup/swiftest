"""
Collisional Outcomes with Fraggle
=================================

Swiftest's ``fraggle`` collision model sorts each impact into a regime: a merger, a hit and run, a disruption or a
supercatastrophic disruption. It then generates fragments that conserve mass, momentum and energy. Each animation below
follows one impact, run with the ``symba`` integrator, in a frame centred on the colliding mass. Every body is drawn to
scale, and the line across it turns with its spin.

The initial conditions were found by trial and error. They place bodies of a few hundred kilometres near 1 AU on
converging orbits. The last case is a four-body supercatastrophic collision in which all four bodies meet at the same
moment.
"""

import tempfile

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# sphinx_gallery_thumbnail_number = 9

# %%
# The impacts
# -----------
# Units are the default AU, years and solar masses: masses are given as :math:`G m` in AU³/yr², spins in degrees per
# year. The bodies have the density of rock, from which Swiftest computes their radii, except in the hit-and-run cases,
# which set the radii directly. ``nfrag_reduction`` thins out the fragments that Fraggle generates, to keep the
# animations light.

pair = (np.array([1.0, -5.0e-5, 0.0]), np.array([1.0, 5.0e-5, 0.0]))
grazing = (np.array([1.0, -4.2e-5, 0.0]), np.array([1.0, 4.2e-5, 0.0]))
corners = np.array([[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]]) / np.sqrt(2.0)
no_spin = [[0.0, 0.0, 0.0]] * 2

scenarios = {
    "disruption_headon": {
        "title": "Head-on disruption",
        "Gmass": [1e-7, 1e-9],
        "rh": pair,
        "vh": [[0.0, 6.280005, 0.0], [0.0, 3.90, 0.0]],
        "rot": no_spin,
    },
    "disruption_off_axis": {
        "title": "Off-axis disruption",
        "Gmass": [1e-7, 1e-9],
        "rh": pair,
        "vh": [[0.0, 6.280005, 0.0], [0.05, 3.90, 0.0]],
        "rot": no_spin,
    },
    "supercatastrophic_headon": {
        "title": "Head-on supercatastrophic disruption",
        "Gmass": [1e-7, 1e-8],
        "rh": pair,
        "vh": [[0.0, 6.28, 0.0], [0.0, 4.28, 0.0]],
        "rot": no_spin,
    },
    "supercatastrophic_off_axis": {
        "title": "Off-axis supercatastrophic disruption",
        "Gmass": [1e-7, 1e-8],
        "rh": pair,
        "vh": [[0.0, 6.28, 0.0], [0.05, 4.28, 0.0]],
        "rot": [[0.0, 0.0, 1.0e5], [0.0, 0.0, -1.0e4]],
    },
    "hitandrun_disrupt": {
        "title": "Hit and run with a disrupted runner",
        "Gmass": [1e-7, 7e-10],
        "radius": [7e-6, 3.25e-6] * u.au,
        "rh": grazing,
        "vh": [[0.0, 6.28, 0.0], [-1.45, -6.28, 0.0]],
        "rot": [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0e5]],
        "tstop": 2.0e-4,
        "zoom": 2.0,
    },
    "hitandrun_pure": {
        "title": "Pure hit and run",
        "Gmass": [1e-7, 7e-10],
        "radius": [7e-6, 3.25e-6] * u.au,
        "rh": grazing,
        "vh": [[0.0, 6.28, 0.0], [-1.52, -6.28, 0.0]],
        "rot": [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0e5]],
        "tstop": 2.0e-4,
        "zoom": 2.0,
        "nfrag_reduction": 1.0,
    },
    "merge": {
        "title": "Merger",
        "Gmass": [1e-7, 1e-8],
        "rh": pair,
        "vh": [[0.04, 6.28, 0.0], [0.05, 6.18, 0.0]],
        "rot": no_spin,
        "tstop": 5.0e-3,
        "nfrag_reduction": 1.0,
    },
    "merge_spinner": {
        "title": "Spin barrier prevents a merger",
        "Gmass": [1e-7, 1e-8],
        "rh": pair,
        "vh": [[0.04, 6.28, 0.0], [0.05, 6.18, 0.0]],
        "rot": [[0.0, 0.0, -1.2e6], [0.0, 0.0, 0.0]],
        "tstop": 5.0e-3,
        "nfrag_reduction": 1.0,
    },
    "supercatastrophic_multi": {
        "title": "Four-body supercatastrophic disruption",
        "names": ["Body1", "Body2", "Body3", "Body4"],
        "Gmass": [2e-7] * 4,
        "rh": np.array([1.0, 0.0, 0.0]) + 1e-4 * corners,
        "vh": np.array([0.0, 6.28, 0.0]) - 2.0 * corners,
        "rot": [[0.0, 0.0, w] for w in (1e5, -2e5, 3e5, 0.0)],
        "nfrag_reduction": 5.0,
        "gmtiny": 0.10,
        "minimum_fragment_gmass": 0.05,
    },
}


def run_collision(simdir, case):
    """Run one impact with SyMBA and Fraggle, and return the simulation."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        rotation=True,
        compute_conservation_values=True,
        collision_model="fraggle",
        encounter_save="both",
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    nbody = len(case["Gmass"])
    shape = {"radius": case["radius"]} if "radius" in case else {"density": [3000.0] * nbody * u.kg / u.m**3}
    sim.add_body(
        name=case.get("names", ["Target", "Projectile"]),
        Gmass=case["Gmass"],
        rh=case["rh"],
        vh=case["vh"],
        rot=case["rot"],
        **shape,
    )
    tstop = case.get("tstop", 2.0e-3)
    projectile_gm = case["Gmass"][1]
    sim.run(
        dt=tstop / 4,
        tstop=tstop,
        istep_out=1,
        gmtiny=case.get("gmtiny", 0.50) * projectile_gm,
        minimum_fragment_gmass=case.get("minimum_fragment_gmass", 0.01) * projectile_gm,
        nfrag_reduction=case.get("nfrag_reduction", 10.0),
    )
    return sim


# %%
# The movie
# ---------
# :func:`swiftest.visualize.collision_movie` draws the bodies to scale in a frame centred on the colliding mass, with
# a line across each that turns with its spin. A fragment can be born and lost between two regular outputs, so the
# tracks come from the encounter output too, and the bodies are followed by id, since a surviving target can change its
# name. The animation is made while the run's output exists; it reads nothing afterwards.


def collision_movie(style, nframes=200):
    """Run one impact and return the animation of it."""
    case = scenarios[style]
    with tempfile.TemporaryDirectory() as tmpdir:
        sim = run_collision(tmpdir, case)
        nafter = sum(len(event.after) for event in sim.collision_tree)
        print(f"{case['title']}: {len(sim.collision_tree)} collision(s), {nafter} bodies after them")
        return swiftest.visualize.collision_movie(sim, nframes, zoom=case.get("zoom", 1.0), title=case["title"])


# %%
# Disruption
# ----------
# A small projectile strikes a target a hundred times its mass hard enough to break it apart. The largest remnant holds
# a good part of the mass; the rest leaves as fragments.
movie = collision_movie("disruption_headon")
plt.show()

# %%
# The same impact off axis: the debris carries away angular momentum and sets the remnant spinning.
movie = collision_movie("disruption_off_axis")
plt.show()

# %%
# Supercatastrophic disruption
# ----------------------------
# A projectile with a tenth of the target's mass shatters it: no remnant holds more than a tenth of the total mass.
movie = collision_movie("supercatastrophic_headon")
plt.show()

# %%
# Off axis, with both bodies spinning.
movie = collision_movie("supercatastrophic_off_axis")
plt.show()

# %%
# Hit and run
# -----------
# A grazing impact that does not stop the projectile. It passes the target and is itself disrupted by the encounter.
movie = collision_movie("hitandrun_disrupt")
plt.show()

# %%
# A slightly faster, more glancing pass leaves both bodies intact.
movie = collision_movie("hitandrun_pure")
plt.show()

# %%
# Merger
# ------
# A slow impact: the projectile cannot escape the target, and the two merge.
movie = collision_movie("merge")
plt.show()

# %%
# The same impact onto a target spinning near its breakup rate. The merged body would spin faster than it can hold
# together, so Fraggle does not merge them.
movie = collision_movie("merge_spinner")
plt.show()

# %%
# Four bodies at once
# -------------------
# Four equal bodies converge from the corners of a square and meet at the same moment, which SyMBA resolves as one
# collision with four participants.
movie = collision_movie("supercatastrophic_multi")
plt.show()
