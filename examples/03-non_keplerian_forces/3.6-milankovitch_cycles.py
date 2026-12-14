r"""
Earth's Milankovitch Cycles
===========================

Planetary perturbations change Earth's eccentricity and orbital plane.
Torques also precess its spin axis. Together these changes produce
variations in eccentricity, obliquity and climatic precession. This example
checks their characteristic periods in a shortened Solar System integration
after `Laskar et al. (2011) <https://doi.org/10.1051/0004-6361/201116836>`_
and `Zeebe (2017) <https://doi.org/10.3847/1538-3881/aa8cce>`_.
"""

import tempfile

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks, periodogram

import swiftest

# %%
# Initial Conditions and Effective Spin Precession
# ------------------------------------------------
# Use the J2000 rows of the
# `JPL approximate elements <https://ssd.jpl.nasa.gov/planets/approx_pos.html>`_
# as initial conditions and the
# `DE440 gravitational parameters <https://ssd.jpl.nasa.gov/astro_par.html>`_
# for planetary masses. The table lists GM in km³/s² followed by semimajor
# axis, eccentricity, inclination, mean longitude, perihelion longitude
# and longitude of the ascending node. The Earth orbit is the Earth–Moon
# barycenter.

planets = {
    "Mercury": (22031.868551, 0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593),
    "Venus": (324858.592000, 0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255),
    "Earth": (403503.235625, 1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0),
    "Mars": (42828.375816, 1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891),
    "Jupiter": (126712764.100000, 5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909),
    "Saturn": (37940584.841800, 9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448),
    "Uranus": (5794556.400000, 19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503),
    "Neptune": (6836527.100580, 30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574),
}
sun_gm_si = 1.32712440041279419e20
tilt0 = np.radians(23.4392911)
sidereal_day = 86164.0905

# Calibrate the *effective* oblateness so the initial spin precesses at
# 50.384815 arcseconds/year, the present-day rate used by
# `Zeebe (2022), Table 1 <https://doi.org/10.3847/1538-3881/ac80f8>`_.
# This folds the lunar contribution into a constant coefficient. The
# moments below encode that coefficient, and the Moon's mass is included
# in the barycenter. This is a period benchmark with approximate initial
# conditions and a fixed lunar contribution.

with (
    tempfile.TemporaryDirectory() as tmpdir,
    swiftest.Simulation(
        simdir=tmpdir,
        integrator="whm",
        DU="AU",
        TU="y",
        MU="Msun",
        spin_precession=True,
        general_relativity=True,
        compute_conservation_values=False,
        close_encounter_check=False,
        verbose=False,
    ) as sim,
):
    gm_conversion = float(sim.TU2S**2 / sim.DU2M**3)
    sun_gm = sun_gm_si * gm_conversion
    sim.add_body(name="Sun", Gmass=sun_gm, radius=695700000 / sim.DU2M, rh=[0, 0, 0], vh=[0, 0, 0])
    for body, (gm, a, e, inc, longitude, peri, node) in planets.items():
        if inc < 0.0:
            inc = -inc
            node += 180.0
        spin_state = {}
        if body == "Earth":
            spin_speed = 2 * np.pi * float(sim.TU2S) / sidereal_day
            precession_rate = np.radians(50.384815 / 3600)
            effective_h = 2 * spin_speed * a**3 * (1 - e**2) ** 1.5 * precession_rate / (3 * sun_gm * np.cos(tilt0))
            spin_state = {
                "Ip": [0.4 * (1 - effective_h), 0.4 * (1 - effective_h), 0.4],
                "rot": np.degrees(spin_speed) * np.array([0, np.sin(tilt0), np.cos(tilt0)]),
            }
        sim.add_body(
            name=body,
            Gmass=gm * 1e9 * gm_conversion,
            a=a,
            e=e,
            inc=inc,
            capom=node,
            omega=(peri - node) % 360,
            capm=(longitude - peri) % 360,
            **spin_state,
        )
    sim.run(tstop=1_200_000.0, dt=0.08, tstep_out=200.0, dump_cadence=0)
    frame = sim.to_xarray("data").sel(name="Earth")
    time = frame.time.values / 1000
    r, v, spin = frame.rh.values, frame.vh.values, frame.rot.values
    mu = sun_gm + planets["Earth"][0] * 1e9 * gm_conversion

# %%
# Extract the Orbital and Spin Signals
# ------------------------------------
# The solstitial direction of Earth is opposite the spin projection in the
# orbital plane. The projection of the eccentricity vector onto that
# direction is a climatic precession index. This convention makes the
# index positive when northern summer is near perihelion.

h = np.cross(r, v)
normal = h / np.linalg.norm(h, axis=1, keepdims=True)
pole = spin / np.linalg.norm(spin, axis=1, keepdims=True)
obliquity = np.degrees(np.arctan2(np.linalg.norm(np.cross(normal, pole), axis=1), np.sum(normal * pole, axis=1)))
ecc_vector = np.cross(v, h) / mu - r / np.linalg.norm(r, axis=1, keepdims=True)
eccentricity = np.linalg.norm(ecc_vector, axis=1)
summer = np.cross(normal, np.cross(normal, pole))
summer /= np.linalg.norm(summer, axis=1, keepdims=True)
climatic_precession = np.sum(ecc_vector * summer, axis=1)

# %%
# Check the Characteristic Periods
# --------------------------------
# A Hann window limits spectral leakage. Locate peaks in broad bands around
# the expected cycles. The frequency resolution is set by the 1.2 Myr span.
# Zero-padding samples the windowed spectrum more finely between FFT bins.
# Halving the orbital step from 0.08 to 0.04 yr gives the same peak locations
# at the plotted resolution. The long eccentricity peak is near 418 kyr in
# this finite window. The published solution gives about 405 kyr.

series = [eccentricity, obliquity, climatic_precession]
labels = ["Eccentricity", "Obliquity (degrees)", "Climatic precession"]
bands = [[(85, 135), (355, 460)], [(37, 46)], [(17, 21), (21, 26)]]
fig, axes = plt.subplots(3, 2, figsize=(11, 8), layout="constrained", sharex="col")
for signal, label, windows, (trace, spectrum) in zip(series, labels, bands, axes, strict=True):
    trace.plot(time, signal, lw=1)
    trace.set_ylabel(label)
    frequency, power = periodogram(signal, fs=1 / np.median(np.diff(time)), window="hann", nfft=8 * len(time))
    period = 1 / frequency[1:]
    power = power[1:] / power[1:].max()
    spectrum.semilogx(period, power)
    maxima = find_peaks(power)[0]
    for lower, upper in windows:
        in_band = maxima[(period[maxima] >= lower) & (period[maxima] <= upper)]
        if not in_band.size:
            raise AssertionError(f"No local {label} peak near {lower}–{upper} kyr")
        peak = in_band[np.argmax(power[in_band])]
        if power[peak] <= 0.04:
            raise AssertionError(f"No resolved {label} signal near {lower}–{upper} kyr")
        spectrum.plot(period[peak], power[peak], "o")
        rightmost = period[peak] > 300
        spectrum.annotate(
            f"{period[peak]:.0f} kyr",
            (period[peak], power[peak]),
            xytext=(-4 if rightmost else 4, -14),
            ha="right" if rightmost else "left",
            textcoords="offset points",
        )
        print(f"{label} period near {lower}–{upper} kyr: {period[peak]:.1f} kyr")

axes[0, 0].set_title("Solar System integration")
axes[0, 1].set_title("Normalized spectral power")
axes[-1, 0].set_xlabel("Time from J2000 (kyr)")
axes[-1, 1].set(xlabel="Period (kyr)", xlim=(10, 650))
plt.show()
