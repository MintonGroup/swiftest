"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The thermal state of the Yarkovsky force (VOKROUHLICKY model): ring particles around a luminous Saturn, lit by the Sun
of an external perturber simulation and shadowed by Saturn, against the seasonal planetary Yarkovsky and
Yarkovsky-Schach accelerations of Vokrouhlický, Nesvorný, Dones & Bottke (2007, A&A 471, 717; V07), and restarts that
carry the state.
"""

from __future__ import annotations

import shutil
from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest
from swiftest.core import driver

import swiftest
from swiftest import constants

G = 6.6743e-11
SIGMA, C_LIGHT = 5.670374e-8, 2.99792458e8
R_SAT, GM_SAT = 60268e3, 3.7931187e16
E_V, E_I0 = 15.05, 4.41  # V07: sunlight at Saturn, and Saturn's infrared flux at its surface (W/m^2)
ALPHA_V, ALPHA_I = 0.5, 0.665  # V07 Fig. 2: absorptivities for sunlight and for Saturn's infrared light
RADIUS, DENSITY, HEAT_CAPACITY, CONDUCTIVITY = 0.005, 500.0, 820.0, 1e-4
MASS = 4 / 3 * np.pi * RADIUS**3 * DENSITY
RHOS = (1.6, 2.0, 2.4)
# Six spin axes give the mean of s_i s_j over random orientations, and opposite spins cancel the diurnal terms
AXES = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], dtype=float)
DT = 0.007  # days, 50 steps per orbit at rho = 1.6


def _saturn(simdir: Path, obliquity: float, season: float, tstop: float, sun: bool = True) -> swiftest.Simulation:
    """
    Saturn, luminous in the infrared, with 1 cm ring particles at RHOS (six spin axes and one that does not spin at each)
    and the Sun in an external perturber simulation, on a circular orbit tilted by the obliquity, starting at the
    season of V07 (Eq. 39: cos theta_0 = sin(obliquity) cos(season), with the season 0 at a solstice). Swiftest gives a
    body one albedo, so the particles absorb ALPHA_V and Saturn shines ALPHA_I / ALPHA_V brighter.
    """
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        MU2KG=GM_SAT / G,
        DU2M=R_SAT,
        TU="d",
        tstop=tstop,
        dt=DT,
        istep_out=10,
        dump_cadence=0,
        yarkovsky=True,
        yarkovsky_model="vokrouhlicky",
        general_relativity=False,
        verbose=False,
    )
    to_sim = sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2)
    lum = 4 * np.pi * R_SAT**2 * E_I0 * ALPHA_I / ALPHA_V
    sim.add_body(name="Saturn", mass=1.0, radius=1.0, rh=[0.0] * 3, vh=[0.0] * 3, luminosity=lum * to_sim, verbose=False)
    d = np.sqrt(constants.L_SUN / (4 * np.pi * E_V)) / sim.DU2M  # where the sunlight is E_V
    gm_sun = constants.GMSun * sim.TU2S**2 / sim.DU2M**3
    v = np.sqrt((gm_sun + sim.GU) / d)
    eps = np.deg2rad(obliquity)
    node, along = np.array([1.0, 0.0, 0.0]), np.array([0.0, np.cos(eps), np.sin(eps)])
    lon = np.deg2rad(season - 90.0)  # Saturn's longitude from its equinox
    child = sim.add_external_perturbers(host_rh=d * (np.cos(lon) * node + np.sin(lon) * along),
                                        host_vh=v * (np.cos(lon) * along - np.sin(lon) * node), step_multiplier=4)  # fmt: skip
    child.add_body(name="Sun", Gmass=gm_sun, radius=constants.RSun / sim.DU2M, rh=[0.0] * 3, vh=[0.0] * 3,
                   luminosity=constants.L_SUN * to_sim if sun else 0.0, verbose=False)  # fmt: skip
    props = {
        "radius": RADIUS / sim.DU2M,
        "density": DENSITY * sim.DU2M**3 / sim.MU2KG,
        "albedo": 1 - ALPHA_V,
        "emissivity": 1.0,
        "gamma": np.sqrt(CONDUCTIVITY * DENSITY * HEAT_CAPACITY) * sim.TU2S**2.5 / sim.MU2KG,
        "heat_capacity": HEAT_CAPACITY * sim.TU2S**2 / sim.DU2M**2,
        **dict.fromkeys(("e", "inc", "capom", "omega", "capm"), 0.0),
    }
    for rho in RHOS:
        for k, s in enumerate(AXES):
            sim.add_body(name=f"p{rho}_{k}", a=rho, rot=s * 360.0 * 24, **props)  # one turn an hour
        sim.add_body(name=f"p{rho}_still", a=rho, rot=[0.0, 0.0, 0.0], **props)
    return sim


def _v07(rho: float, obliquity: float, season: float, sun: bool = True) -> tuple[float, float]:
    """
    The orbit-averaged transverse accelerations (m/s^2) at one season, for random spin axes: the planetary Yarkovsky
    effect (the integrand of V07 Eq. 42) and the seasonal Yarkovsky-Schach effect (V07 Eq. 51 averaged over the spins,
    the integrand of Eq. 54), with the mean temperature lowered by the time in the shadow (V07 Eq. 14).
    """
    n = np.sqrt(GM_SAT / (rho * R_SAT) ** 3)
    psi = 2 * (1 - np.sqrt(1 - 1 / rho**2))
    sun_flux = ALPHA_V * E_V if sun else 0.0
    s_star = sun_flux + ALPHA_I * E_I0 * psi
    cos_theta0 = np.sin(np.deg2rad(obliquity)) * np.cos(np.deg2rad(season))
    arg = max(1 - rho**2 * cos_theta0**2, 0.0)
    c0 = 1 - np.arctan2(np.sqrt(arg), np.sqrt(rho**2 - 1)) / np.pi
    omega = (sun_flux * c0 + ALPHA_I * E_I0 * psi) / s_star
    theta = np.sqrt(CONDUCTIVITY * DENSITY * HEAT_CAPACITY * n) / (SIGMA * (s_star / SIGMA) ** 0.75)
    xs = RADIUS / np.sqrt(CONDUCTIVITY / (DENSITY * HEAT_CAPACITY * n))
    z = (1 - 1j) * xs / np.sqrt(2)
    chi = theta / (np.sqrt(2) * omega**0.75 * xs)
    im = np.imag(1 / (1 + chi * (z**2 / (1 - z / np.tan(z)) - 2)))
    phi1 = ALPHA_I * E_I0 / rho**2 * np.pi * RADIUS**2 / (MASS * C_LIGHT)
    phi2 = sun_flux * np.pi * RADIUS**2 / (MASS * C_LIGHT)
    return 4 / 27 * phi1 * im, -4 / (27 * np.pi) * phi2 * im * np.sqrt(arg) / rho


def _measured(sim: swiftest.Simulation) -> dict[float, float]:
    """
    The mean transverse acceleration (m/s^2) of the six spinning particles at each distance over the second half of the
    run, from the drift of their semimajor axes against the particle that does not spin, da/dt = 2 f / n.
    """
    ds = sim.to_xarray("data")
    t = np.asarray(ds.time) * 86400.0
    late = t >= 0.5 * t[-1]
    out = {}
    for rho in RHOS:
        n = np.sqrt(GM_SAT / (rho * R_SAT) ** 3)
        still = np.asarray(ds.a.sel(name=f"p{rho}_still"))
        x = np.column_stack([np.ones_like(t), t] + [f(k * n * t) for k in (1, 2) for f in (np.sin, np.cos)])[late]
        rates = [np.linalg.lstsq(x, (np.asarray(ds.a.sel(name=f"p{rho}_{k}")) - still)[late] * R_SAT, rcond=None)[0][1]
                 for k in range(6)]  # fmt: skip
        out[rho] = float(np.mean(rates)) * n / 2
    return out


def _mid_season(season: float, tstop: float) -> float:
    """The season in the middle of the second half of a run that starts at the given season."""
    year = 2 * np.pi * np.sqrt((constants.L_SUN / (4 * np.pi * E_V)) ** 3 / (constants.GMSun + GM_SAT)) / 86400
    return season + 360.0 * 0.75 * tstop / year


def test_planetary_yarkovsky_effect(tmp_path: Path) -> None:
    """Saturn's infrared light alone drains the orbits as V07 Eq. 42 says, at every distance."""
    tstop = 30.0
    sim = _saturn(tmp_path / "sim", 26.73, 90.0, tstop, sun=False)
    sim.run()
    for rho, f in _measured(sim).items():
        planetary, _ = _v07(rho, 26.73, _mid_season(90.0, tstop), sun=False)
        assert f < 0.0
        assert f == pytest.approx(planetary, rel=0.01)


@pytest.mark.parametrize("season", [90.0, 45.0])
def test_saturn_ring_seasonal_forces(tmp_path: Path, season: float) -> None:
    """
    With the Sun as well, the particles cool in Saturn's shadow, and the Yarkovsky-Schach effect, which pushes them
    outward, joins the planetary effect, which pulls them inward: their sum is the integrand of V07 Fig. 2. At an equinox
    (season 90) the shadow is widest; at season 45 it is narrower and misses the outer orbits for part of each orbit.
    The two effects nearly cancel, so the error is measured against the larger of them.
    """
    tstop = 40.0
    sim = _saturn(tmp_path / "sim", 26.73, season, tstop)
    sim.run()
    for rho, f in _measured(sim).items():
        planetary, schach = _v07(rho, 26.73, _mid_season(season, tstop))
        assert schach > 0.0 > planetary
        assert abs(f - (planetary + schach)) < 0.02 * max(abs(planetary), schach)


def test_thermal_state_restarts_bit_identically(tmp_path: Path) -> None:
    """
    The thermal state is saved with each frame, and a run restarted from any frame continues bit for bit, eclipses and
    all, as if it had never stopped.
    """
    full = _saturn(tmp_path / "full", 26.73, 90.0, 2.1)
    full.run()
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    assert "thermal_state" in full_ds
    times = full_ds.time.values
    part = tmp_path / "part"
    shutil.copytree(full.simdir, part)
    param_file = part / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTART=float(times[len(times) // 2]), RESTART=True), param_file)
    with chdir(part):
        driver("whm", "param.yaml", "QUIET")
    part_ds = swiftest.Simulation(simdir=part, read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(full_ds.time.values, part_ds.time.values)
    names = [f"p{rho}_{k}" for rho in RHOS for k in range(6)]
    for var in ("rh", "vh", "thermal_state"):
        np.testing.assert_array_equal(full_ds[var].sel(name=names).values, part_ds[var].sel(name=names).values)


def test_thermal_layers_set_by_parameter(tmp_path: Path) -> None:
    """
    YARKOVSKY_NLAYER sets the number of layers of each thermal state, which the output carries, and a restart that
    changes it is refused, since the saved states and the streams it appends to have the run's number.
    """
    sim = _saturn(tmp_path, 26.73, 90.0, 0.07)
    sim.set_parameter(yarkovsky_nlayer=8)
    sim.run()
    ds = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data")
    assert ds.thermal_state.sizes["thermal"] == 5 + 8
    restart = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
    restart.set_parameter(yarkovsky_nlayer=16)
    with pytest.raises(RuntimeError, match="YARKOVSKY_NLAYER"):
        restart.run(tstop=0.14, restart=True)
