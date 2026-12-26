r"""
A Nested Simulation: Mars's Moons and the Sun
=============================================

A satellite system is costly to integrate together with the planets: the step has to resolve the shortest orbit,
Phobos's 7.7 hours, while the Sun and planets would need a step of days. A *nested* simulation splits the work. The
main simulation holds Mars, Phobos and Deimos, with a step set by Phobos. The Sun and planets move in a second
simulation, the *external perturber* simulation, with a step set by their own orbits, and Mars's whole system is a
single body in it. Each step of the main simulation feels the tide of the outer bodies, interpolated between the outer
simulation's steps (:meth:`~swiftest.Simulation.add_external_perturbers`).

This example runs the Mars system twice, alone and nested in the Solar System, and compares the orbit of Deimos.
Alone, Mars's oblateness makes the orbit precess about Mars's equator at a fixed tilt. Nested, the Sun's tide also pulls
the orbit toward Mars's orbital plane, and the tilt of Deimos's orbit from the equator changes as it precesses.
Example 3.2 follows this to the Laplace plane.
"""

import tempfile
from pathlib import Path

import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Two Mars systems
# ----------------
# Units are kilometers, days and kilograms. The bodies come from the catalogue, in ecliptic axes, as the outer simulation
# needs (it shares the axes of the main one). ``add_external_perturbers`` adds the Sun and the planets to a simulation of
# their own, with Mars's system as its host.
years = 60.0
planets = ["Sun", "Mercury", "Venus", "Earth", "Jupiter", "Saturn", "Uranus", "Neptune"]
workdir = tempfile.TemporaryDirectory()
runs = {}
for label in ("Alone", "Nested"):
    sim = swiftest.Simulation(simdir=Path(workdir.name) / label, integrator="whm", DU="km", TU="d", MU="kg", verbose=False)
    sim.add_solar_system_body(["Mars", "Phobos", "Deimos"])
    dt = sim.suggest_dt()  # set by Phobos's orbit
    sim.set_parameter(dt=dt, tstop=(years * u.yr).to_value(u.day), istep_out=round(10.0 / dt))  # a frame about every 10 days
    if label == "Nested":
        outer = sim.add_external_perturbers(planets, verbose=False)
    sim.run()
    runs[label] = sim

print(f"Main step: {(sim.param['DT'] * u.day).to(u.min):.1f}; outer step: {outer.param['DT'] * u.day:.2f}")

# %%
# Deimos's orbit pole
# -------------------
# The direction of Mars's spin axis comes from the catalogue. The orbit pole of Deimos is the direction of its specific
# angular momentum, :math:`\mathbf{r} \times \mathbf{v}`, relative to Mars.
spin = sim.init_cond.rot.sel(name="Mars").squeeze().values
spin_axis = spin / np.linalg.norm(spin)
tilt = {}
for label, run in runs.items():
    deimos = run.trajectory("Deimos")
    r = np.column_stack([ak.to_numpy(deimos.rh[c]) for c in "xyz"])
    v = np.column_stack([ak.to_numpy(deimos.vh[c]) for c in "xyz"])
    pole = np.cross(r, v)
    pole /= np.linalg.norm(pole, axis=1, keepdims=True)
    tilt[label] = np.degrees(np.arccos(pole @ spin_axis))
    time = (ak.to_numpy(deimos.time) * u.day).to_value(u.yr)
    print(f"{label:6s}: Deimos's orbit is tilted {tilt[label].min():.2f} to {tilt[label].max():.2f} deg from the equator")
workdir.cleanup()

# %%
# The Sun's tide on Deimos
# ------------------------
# Alone, the tilt holds steady apart from short-period wobbles. Nested, it swings with the 54-year precession of Deimos's
# node: the orbit precesses about its Laplace plane, which is tilted from Mars's equator toward Mars's orbit.
fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
ax.plot(time, tilt["Alone"], color="#7f7f7f", lw=1.5, label="Mars system alone")
ax.plot(time, tilt["Nested"], color="#257de0", lw=1.5, label="Nested in the Solar System")
ax.set(xlabel="Time (years)", ylabel="Tilt from Mars's equator (deg)", title="The orbit of Deimos")
ax.legend(frameon=False)
ax.spines[["top", "right"]].set_visible(False)
plt.show()
