r"""
YORP Spin Evolution on a Circular Orbit
=======================================

YORP torques can change both the rotation period and the obliquity of an
asteroid. This example supplies a torque table through Python and checks
Swiftest's spin against an analytic solution on a circular orbit. The
table has a constant axial rate and a flat tilt-torque segment. The
flat segment gives an exact solution while the spin remains within it.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Configure the Torque Table
# --------------------------
#
# Each row gives obliquity in degrees and two signed rates in rad/s² at
# 2.5 au, a 1 km radius and a bulk density of 2500 kg/m³. Swiftest scales the
# rates to the orbit and body and applies the supplied efficiency. The
# rates here illustrate the calculation. A physical prediction needs rates
# for the asteroid's shape and thermal properties.

radius_m = 100.0
density = 2500.0
initial_tilt = np.radians(60)
initial_speed = 2 * np.pi / (6 * 3600)
efficiency = 0.33
axial_rate = 7e-20
tilt_rate = -1e-18
torques = np.array(
    [
        [0, axial_rate, 0],
        [30, axial_rate, tilt_rate],
        [45, axial_rate, tilt_rate],
        [60, axial_rate, tilt_rate],
        [75, axial_rate, tilt_rate],
        [90, axial_rate, tilt_rate],
        [180, axial_rate, 0],
    ]
)

with (
    tempfile.TemporaryDirectory() as tmpdir,
    swiftest.Simulation(
        simdir=tmpdir, integrator="rmvs", DU="AU", TU="y", MU="Msun", verbose=False, general_relativity=False
    ) as sim,
):
    sim.set_yorp_tables({"Asteroid": torques}, efficiency={"Asteroid": efficiency})
    sim.add_solar_system_body(["Sun"])
    sim.add_body(
        name="Asteroid",
        a=2.5,
        e=0.0,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        mass=(4 * np.pi / 3) * density * radius_m**3 / sim.MU2KG,
        radius=radius_m / sim.DU2M,
        Ip=[0.4] * 3,
        rot=np.degrees(initial_speed * sim.TU2S) * np.array([np.sin(initial_tilt), 0, np.cos(initial_tilt)]),
    )
    sim.run(tstop=1000.0, dt=0.1, tstep_out=5.0, dump_cadence=0)
    frame = sim.to_xarray("data").sel(name="Asteroid")
    years = frame.time.values
    seconds = years * float(sim.TU2S)
    rotation = np.deg2rad(frame.rot.values) / float(sim.TU2S)
    normal = np.cross(frame.rh.values, frame.vh.values)
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)

speed = np.linalg.norm(rotation, axis=1)
tilt = np.arctan2(
    np.linalg.norm(np.cross(normal, rotation), axis=1),
    np.sum(normal * rotation, axis=1),
)

# %%
# Validate Against the Analytic Spin
# ----------------------------------
#
# With the scaled axial rate :math:`f` and tilt torque per unit polar
# moment :math:`g`, the angular speed is :math:`\omega_0+ft` and the
# tilt derivative is :math:`g/\omega`. Integrating gives
# :math:`\epsilon=\epsilon_0+(g/f)\log(1+ft/\omega_0)`.

scale = efficiency * (1000 / radius_m) ** 2
f = scale * axial_rate
g = scale * tilt_rate
expected_speed = initial_speed + f * seconds
expected_tilt = initial_tilt + (g / f) * np.log1p(f * seconds / initial_speed)
np.testing.assert_array_less(np.deg2rad(45), expected_tilt)
np.testing.assert_array_less(expected_tilt, np.deg2rad(75))
np.testing.assert_allclose(speed, expected_speed, rtol=1e-9, atol=0)
np.testing.assert_allclose(tilt, expected_tilt, rtol=0, atol=2e-9)
print(f"Maximum angular-speed error: {np.max(np.abs(speed - expected_speed)):.3g} rad/s")
print(f"Maximum obliquity error: {np.max(np.abs(tilt - expected_tilt)):.3g} rad")

fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 4), layout="constrained")
for ax, predicted, exact, ylabel in (
    (a, 2 * np.pi / speed - 21600, 2 * np.pi / expected_speed - 21600, "Rotation-period change (s)"),
    (b, np.degrees(tilt), np.degrees(expected_tilt), "Obliquity (degrees)"),
):
    ax.plot(years, exact, color="0.25", label="Analytic")
    ax.plot(years[::20], predicted[::20], "o", mfc="white", label="Swiftest")
    ax.set(xlabel="Time (yr)", ylabel=ylabel)
    ax.legend()
plt.show()
