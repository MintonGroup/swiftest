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
from matplotlib.animation import FuncAnimation
from matplotlib.collections import LineCollection
from scipy.spatial.transform import Rotation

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
# From the output to the frames of a movie
# ----------------------------------------
# A fragment can be born and lost between two regular outputs, so the tracks come from the encounter output too
# (``include_encounters=True``), and the bodies are followed by id, since a surviving target can change its name. The
# encounter output records the state just after an impact; the state just before it, from ``sim.collision_tree``, is
# added so that the interpolation does not smear an impact across the preceding step.


def movie_frames(sim, nframes):
    """Each body's position, radius and spin orientation at evenly spaced times, centred on the colliding mass."""
    frames = sim.frames
    times = np.linspace(frames.time[0], frames.time[-1], nframes)
    ids = set(frames.pl.id[0].tolist())
    impacts = {}
    for event in sim.collision_tree:
        ids.update(event.after.id.tolist())
        for body in event.before:
            impacts.setdefault(int(body.id), []).append((event.time, body))

    shape = (nframes, len(ids))
    xy, gm, radius, spin = np.zeros((*shape, 2)), np.zeros(shape), np.zeros(shape), np.zeros((*shape, 3))
    for j, body_id in enumerate(sorted(ids)):
        track = sim.trajectory(body_id, include_encounters=True)
        fields = (track.time, track.rh.x, track.rh.y, track.Gmass, track.radius, track.rot.x, track.rot.y, track.rot.z)
        samples = np.column_stack([np.asarray(field) for field in fields])
        for t, b in impacts.get(body_id, []):
            incoming = [np.nextafter(t, -np.inf), b.rh.x, b.rh.y, b.Gmass, b.radius, b.rot.x, b.rot.y, b.rot.z]
            samples = np.vstack((samples, incoming))
        ts, index = np.unique(samples[:, 0], return_index=True)  # regular frames and encounter steps can coincide
        active = (times >= ts[0]) & (times <= ts[-1])
        values = np.column_stack([np.interp(times[active], ts, col) for col in samples[index, 1:].T])
        xy[active, j] = values[:, :2]
        gm[active, j] = values[:, 2]
        radius[active, j] = values[:, 3]
        spin[active, j] = values[:, 4:]

    # Bodies that do not exist at a time have no mass, and so no weight in the centre; the Sun is not in the tracks
    center = (gm[..., None] * xy).sum(axis=1) / gm.sum(axis=1)[:, None]
    xy -= center[:, None, :]
    # The spin is in degrees per year: integrate it for the angle each body has turned through
    angles = np.zeros_like(spin)
    angles[1:] = np.cumsum(spin[:-1] * np.diff(times)[:, None, None], axis=0)
    directions = Rotation.from_rotvec(angles.reshape(-1, 3), degrees=True).apply([0.0, 1.0, 0.0])
    offsets = directions.reshape(angles.shape)[..., :2] * radius[..., None]
    return xy, radius, offsets


def collision_movie(style, nframes=200):
    """Run one impact and return the animation of it."""
    case = scenarios[style]
    with tempfile.TemporaryDirectory() as tmpdir:
        sim = run_collision(tmpdir, case)
        xy, radius, offsets = movie_frames(sim, nframes)
        nafter = sum(len(event.after) for event in sim.collision_tree)
        print(f"{case['title']}: {len(sim.collision_tree)} collision(s), {nafter} bodies after them")

    scale = np.ptp(xy[0, radius[0] > 0, 1]) * case.get("zoom", 1.0)
    fig = plt.figure(figsize=(4, 4))
    ax = fig.add_axes([0.1, 0.1, 0.8, 0.8])
    ax.set(xlim=(-scale, scale), ylim=(-scale, scale), xticks=[], yticks=[], xlabel="x", ylabel="y")
    ax.set_title(case["title"], fontsize=11)
    points_per_au = fig.get_figwidth() * 72 * ax.get_position().width / (2 * scale)
    bodies = ax.scatter([], [], color="black", linewidths=0)
    diameters = ax.add_collection(LineCollection([], colors="xkcd:beige", linewidths=1))

    def update(frame):
        active = radius[frame] > 0
        pos = xy[frame, active]
        delta = offsets[frame, active]
        bodies.set_offsets(pos)
        bodies.set_sizes((2 * radius[frame, active] * points_per_au) ** 2)
        diameters.set_segments(np.stack((pos - delta, pos + delta), axis=1))
        return bodies, diameters

    return FuncAnimation(fig, update, frames=nframes, interval=1000 / 30, blit=True)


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
