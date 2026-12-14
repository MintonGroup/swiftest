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
# Use Swiftest's :meth:`~swiftest.Simulation.add_solar_system_body` to fetch
# the planetary states and Earth's spin from JPL Horizons at a fixed epoch. The name
# ``"Earth"`` selects the Earth–Moon barycenter and the combined mass.

epoch = "2000-01-01"
bodies = ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]

# Calibrate the *effective* oblateness so the initial spin precesses at
# 50.384815 arcseconds/year, the present-day rate used by
# `Zeebe (2022), Table 1 <https://doi.org/10.3847/1538-3881/ac80f8>`_.
# This folds the lunar contribution into a constant coefficient. The
# moments below encode that coefficient, and the Moon's mass is included
# in the barycenter. This is a period benchmark with a fixed lunar contribution.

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
    sim.add_solar_system_body(name=bodies, date=epoch)
    missing = set(bodies) - set(sim.init_cond.name.values)
    if missing:
        raise RuntimeError(f"Horizons did not initialize {', '.join(sorted(missing))} at {epoch}")

    initial = sim.init_cond.isel(time=0)
    earth = initial.sel(name="Earth")
    sun_gm = initial.Gmass.sel(name="Sun").item()
    mu = sun_gm + earth.Gmass.item()
    spin0 = np.deg2rad(earth.rot.values)
    spin_speed = np.linalg.norm(spin0)
    precession_rate = np.radians(50.384815 / 3600)
    r0, v0 = earth.rh.values, earth.vh.values
    h0 = np.cross(r0, v0)
    a = 1 / (2 / np.linalg.norm(r0) - np.dot(v0, v0) / mu)
    semiminor_axis = np.linalg.norm(h0) / np.sqrt(mu / a)
    normal0 = h0 / np.linalg.norm(h0)
    pole0 = spin0 / spin_speed
    effective_h = 2 * spin_speed * semiminor_axis**3 * precession_rate / (3 * sun_gm * np.dot(pole0, normal0))

    # Only Earth's spin is part of this benchmark. Use equal principal moments for
    # the other planets so the secular torque acts only on Earth.
    other_planets = [name for name in bodies if name not in {"Sun", "Earth"}]
    polar_moments = initial.Ip.sel(name=other_planets).values[:, 2]
    sim.modify_body(name=other_planets, Ip=np.repeat(polar_moments[:, None], 3, axis=1))
    polar_moment = earth.Ip.values[2]
    sim.modify_body(name="Earth", Ip=polar_moment * np.array([1 - effective_h, 1 - effective_h, 1.0]))
    sim.run(tstop=1_200_000.0, dt=0.08, tstep_out=200.0, dump_cadence=0)
    frame = sim.to_xarray("data").sel(name="Earth")
    time = frame.time.values / 1000
    r, v, spin = frame.rh.values, frame.vh.values, frame.rot.values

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
axes[-1, 0].set_xlabel(f"Time from {epoch} (kyr)")
axes[-1, 1].set(xlabel="Period (kyr)", xlim=(10, 650))
plt.show()
