"""
Three equal masses on a figure-eight orbit
==========================================

In the periodic solution of Chenciner & Montgomery (2000, doi:10.2307/2661357),
three bodies trace the same curve a third of a period apart. Each passes between
the other two. No pair remains the natural inner binary throughout the orbit.

Compare three fixed-step T+U compositions on this smooth, nonhierarchical
problem. Use the rounded initial conditions computed by Carles Simó
(https://people.ucsc.edu/~rmont/Nbdy/NbdyB.html) and integrate a separate
reference from those same numbers. The rounded orbit need not close exactly.
"""

from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

import swiftest

# In these units every Gm is one. The origin is the center of mass.
period = 6.32591398
names = ["A", "B", "C"]
r0 = np.array([[-0.97000436, 0.24308753, 0.0], [0.97000436, -0.24308753, 0.0], [0.0, 0.0, 0.0]])
v0 = np.array([-0.5, -0.5, 1.0])[:, None] * [0.93240737, 0.86473146, 0.0]


def equations(t, state):
    """Newtonian equations in the inertial frame, independent of the Swiftest splitting."""
    r = state[:9].reshape(3, 3)
    dr = r[None, :, :] - r[:, None, :]
    distance = np.linalg.norm(dr, axis=-1)
    np.fill_diagonal(distance, np.inf)
    acceleration = (dr / distance[:, :, None] ** 3).sum(axis=1)
    return np.concatenate((state[9:], acceleration.ravel()))


reference = solve_ivp(equations, (0, period), np.r_[r0.ravel(), v0.ravel()], method="DOP853", rtol=3e-14, atol=1e-15)
if not reference.success:
    raise RuntimeError(reference.message)
endpoint = reference.y[:9, -1].reshape(3, 3)

# %%
# Swiftest stores positions relative to body A. All three masses accelerate,
# including A. Subtract the instantaneous mean position to recover the
# barycentric frame. Only A's missing relative coordinates are replaced by zero.


def integrate(directory, composition, steps):
    sim = swiftest.Simulation(
        simdir=directory,
        integrator="tu",
        composition=composition,
        general_relativity=False,
        rotation=False,
        close_encounter_check=False,
        rmin=0.0,
        qmin=0.0,
        verbose=False,
    )
    for i, name in enumerate(names):
        sim.add_body(name=name, Gmass=1.0, rh=r0[i] - r0[0], vh=v0[i] - v0[0])
    sim.run(dt=period / steps, tstop=period, istep_out=steps // 120, dump_cadence=0)
    ds = sim.to_xarray("data")
    np.testing.assert_allclose(ds.time.values[-1], period, rtol=1e-13)
    r = ds.rh.sel(name=names).transpose("time", "name", "space").values.copy()
    r[:, 0] = 0.0
    if not np.isfinite(r).all():
        raise RuntimeError("An orbit is missing or nonfinite")
    return r - r.mean(axis=1, keepdims=True)


# %%
# Halving the step should reduce the one-period error by about 16. This is a
# convergence test at equal step size. Forest-Ruth takes three force evaluations
# per step, PEFRL four, and Chin 4A three plus one force-gradient evaluation.
# A speed comparison would require timings at matched error.
steps = np.array([120, 240, 480, 960])
schemes = {"FOREST_RUTH": "Forest–Ruth", "PEFRL": "PEFRL", "CHIN4": "Chin 4A"}
errors = {}
with TemporaryDirectory() as tmp:
    for scheme, label in schemes.items():
        errors[scheme] = []
        for n in steps:
            orbit = integrate(Path(tmp) / f"{scheme}_{n}", scheme, int(n))
            errors[scheme].append(np.linalg.norm(orbit[-1] - endpoint, axis=1).max())
        order = np.log2(errors[scheme][-2] / errors[scheme][-1])
        print(f"{label:14s}  final error {errors[scheme][-1]:.3e}  observed order {order:.3f}")

# %%
# The three colored arcs cover the first third of the orbit in the finest
# Chin run. Dots mark the starting positions.
fig, (path, error) = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
for i, color in enumerate(["#0072B2", "#D55E00", "#009E73"]):
    path.plot(*orbit[:41, i, :2].T, lw=2.5, color=color)
    path.scatter(*orbit[0, i, :2], color=color, zorder=3)
    path.annotate(names[i], orbit[0, i, :2], xytext=(0, 9), textcoords="offset points", ha="center")
path.set(
    aspect="equal",
    xlabel="Barycentric x",
    ylabel="Barycentric y",
    title="One third of a period",
    xlim=(-1.2, 1.2),
    ylim=(-0.53, 0.53),
)
for (scheme, label), marker in zip(schemes.items(), ["o", "s", "^"], strict=True):
    error.loglog(steps, errors[scheme], marker=marker, label=label)
error.loglog(steps, 4 * errors["FOREST_RUTH"][0] * (steps[0] / steps) ** 4, "k--", label="Fourth order")
error.set(xticks=steps, xticklabels=steps, xlabel="Steps per period", ylabel="Maximum position error", title="After one period")
error.minorticks_off()
error.legend(frameon=False)
plt.show()
