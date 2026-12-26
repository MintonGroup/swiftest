r"""
YORP Spin Evolution on a Circular Orbit
=======================================

YORP torques can change both the rotation period and the obliquity of an
asteroid. This example supplies a torque table through Python and checks
Swiftest's spin against an analytic solution on a circular orbit. The
table has a constant axial torque and a flat tilt-torque segment. The
flat segment gives an exact solution while the spin remains within it.
"""

import tempfile

import astropy.constants as const
import astropy.units as u
import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

import swiftest

# %%
# Configure the Torque Table
# --------------------------
#
# Each row gives obliquity in degrees and two signed, dimensionless torque
# coefficients: the axial and tilt torques in units of :math:`F R^3 / c`, with
# :math:`F` the sunlight's flux averaged over the orbit, :math:`R` the radius and
# :math:`c` the speed of light. Swiftest takes the flux from the Sun's
# luminosity and the orbit, turns the torques into angular accelerations with
# the asteroid's polar moment of inertia, and applies the supplied efficiency.
# The coefficients here illustrate the calculation. A physical prediction needs
# coefficients for the asteroid's shape and thermal properties.

radius = 100.0 * u.m
density = 2500.0 * u.kg / u.m**3
mass = (4 * np.pi / 3) * density * radius**3
initial_obliquity = 60.0
initial_period = 6.0 * u.hour
initial_tilt = np.deg2rad(initial_obliquity)
initial_speed = (2 * np.pi / initial_period).to_value(1 / u.s)  # rad/s
efficiency = 0.33
axial_coefficient = 3e-4
tilt_coefficient = -4e-3
torques = np.array(
    [
        [0, axial_coefficient, 0],
        [30, axial_coefficient, tilt_coefficient],
        [45, axial_coefficient, tilt_coefficient],
        [60, axial_coefficient, tilt_coefficient],
        [75, axial_coefficient, tilt_coefficient],
        [90, axial_coefficient, tilt_coefficient],
        [180, axial_coefficient, 0],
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
        mass=mass,
        radius=radius,
        obliquity=initial_obliquity,
        precession_angle=0.0,
        rotation_period=initial_period,
    )
    sim.run(tstop=1000.0, dt=0.1, tstep_out=5.0)
    trajectory = sim.trajectory("Asteroid", compute_spin_elements=True)
    years = ak.to_numpy(trajectory.time)
    seconds = (years * u.yr).to_value(u.s)
    period = (ak.to_numpy(trajectory.rotation_period) * u.yr).to_value(u.s)
    tilt = np.deg2rad(ak.to_numpy(trajectory.obliquity))

speed = 2 * np.pi / period

# %%
# Validate Against the Analytic Spin
# ----------------------------------
#
# With the axial acceleration :math:`f` and tilt torque per unit polar
# moment :math:`g`, the angular speed is :math:`\omega_0+ft` and the
# tilt derivative is :math:`g/\omega`. Integrating gives
# :math:`\epsilon=\epsilon_0+(g/f)\log(1+ft/\omega_0)`. Both are the
# coefficients times :math:`\eta F R / (c\,C M)`, with :math:`F = L_\odot / (4 \pi a^2)`.

flux = const.L_sun / (4 * np.pi * (2.5 * u.au) ** 2)
scale = (efficiency * flux * radius / (const.c * 0.4 * mass)).to_value(u.s**-2)
f = scale * axial_coefficient
g = scale * tilt_coefficient
expected_speed = initial_speed + f * seconds
expected_tilt = initial_tilt + (g / f) * np.log1p(f * seconds / initial_speed)
np.testing.assert_array_less(np.deg2rad(45), expected_tilt)
np.testing.assert_array_less(expected_tilt, np.deg2rad(75))
np.testing.assert_allclose(speed, expected_speed, rtol=1e-9, atol=0)
np.testing.assert_allclose(tilt, expected_tilt, rtol=0, atol=2e-9)
print(f"Maximum angular-speed error: {np.max(np.abs(speed - expected_speed)):.3g} rad/s")
print(f"Maximum obliquity error: {np.max(np.abs(tilt - expected_tilt)):.3g} rad")

p0 = initial_period.to_value(u.s)
fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 4), layout="constrained")
for ax, predicted, exact, ylabel in (
    (a, period - p0, 2 * np.pi / expected_speed - p0, "Rotation-period change (s)"),
    (b, np.degrees(tilt), np.degrees(expected_tilt), "Obliquity (degrees)"),
):
    ax.plot(years, exact, color="0.25", label="Analytic")
    ax.plot(years[::20], predicted[::20], "o", mfc="white", label="Swiftest")
    ax.set(xlabel="Time (yr)", ylabel=ylabel)
    ax.legend()
plt.show()
