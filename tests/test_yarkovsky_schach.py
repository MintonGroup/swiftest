"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The Yarkovsky-Schach (eclipse) torque on a ring, lit by luminous bodies: the shadow kernel of the compiled solver, and
runs in which the light comes from the Sun of an external perturber simulation (notes/luminous_bodies_plan.md).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import constants, core

# The shadow kernel


def test_point_source_shadow_coefficient_is_exact() -> None:
    rho = np.linspace(0.02, 1.0, 60)
    for sin_beta in (0.0, 0.2, 0.5):
        c1 = core.radiation_shadow_coefficient(rho, sin_beta, 0.0)
        exact = np.sqrt(np.clip(rho**2 - sin_beta**2, 0.0, None) / (1.0 - sin_beta**2)) / np.pi
        np.testing.assert_allclose(c1, exact, rtol=1e-12, atol=1e-15)


def _spherical_occulted_fraction(alpha_occ: float, alpha_src: float, theta: float, n: int = 400_000) -> float:
    """Fraction of a uniform source cap hidden by an occulting cap, by sampling the source on the sphere."""
    rng = np.random.default_rng(7)
    u, v = rng.random(n), rng.random(n)
    th = np.arccos(1.0 - u * (1.0 - np.cos(alpha_src)))
    ph = 2.0 * np.pi * v
    pts = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=1)
    occ = np.array([np.sin(theta), 0.0, np.cos(theta)])
    return float(((pts @ occ) > np.cos(alpha_occ)).mean())


@pytest.mark.parametrize("theta", [0.0, 0.11, 0.15, 0.2, 0.25, 0.29])
def test_flat_sky_overlap_against_the_sphere(theta: float) -> None:
    # A large source (half the occulter's size), where the flat sky is least accurate
    alpha_occ, alpha_src = np.arcsin(0.2), np.arcsin(0.1)
    flat = float(core.radiation_occulted_fraction(alpha_occ, alpha_src, theta))
    assert flat == pytest.approx(_spherical_occulted_fraction(alpha_occ, alpha_src, theta), abs=3e-3)


@pytest.mark.parametrize("args", [(0.3, 0.1, 0.02), (0.5, 0.3, 0.05), (0.3, 0.29, 0.03), (0.2, 0.0, 0.1)])
def test_disk_source_coefficient_integrates_the_overlap(args: tuple[float, float, float]) -> None:
    rho, sin_beta, sin_alpha = args
    n = 200_000
    phi = (np.arange(n) + 0.5) / n * np.pi
    theta = np.arccos(np.clip(np.cos(phi) * np.sqrt(1.0 - sin_beta**2), -1.0, 1.0))
    frac = core.radiation_occulted_fraction(np.arcsin(rho), np.arcsin(sin_alpha), theta)
    direct = np.sum(frac * np.cos(phi)) / n
    assert float(core.radiation_shadow_coefficient(rho, sin_beta, sin_alpha)) == pytest.approx(direct, rel=1e-5)


def test_penumbra_softens_the_shadow_edge() -> None:
    # Where the source only grazes the occulter, a disk source is partly hidden where a point source is not
    rho, sin_alpha = 0.3, 0.01
    sin_beta = np.linspace(0.29, 0.305, 31)
    point = core.radiation_shadow_coefficient(rho, sin_beta, 0.0)
    disk = core.radiation_shadow_coefficient(rho, sin_beta, sin_alpha)
    assert point[-1] == 0.0 and disk[-1] > 0.0
    assert np.all(np.diff(disk) <= 0.0)
    # Away from the edge the two agree closely
    assert float(core.radiation_shadow_coefficient(rho, 0.1, sin_alpha)) == pytest.approx(
        float(core.radiation_shadow_coefficient(rho, 0.1, 0.0)), rel=2e-3
    )


@pytest.mark.parametrize("degrees", [5.0, 15.0, 26.7, 60.0])
def test_year_average_of_the_instantaneous_shadow(degrees: float) -> None:
    # Averaging the shadow the solver takes at each step over a circular year gives the exact orbit average (the K4
    # analysis): no empirical factor is needed
    sin_eps = np.sin(np.deg2rad(degrees))
    rho = 1.0 / np.linspace(1.05, 20.0, 40)
    lam = (np.arange(20_000) + 0.5) / 20_000 * 2.0 * np.pi
    sin_beta = sin_eps * np.sin(lam)
    year = np.array([np.mean(core.radiation_shadow_coefficient(q, sin_beta, 0.0)) for q in rho]) * np.pi
    np.testing.assert_allclose(year, core.radiation_shadow_orbit_average(rho, sin_eps), rtol=2e-4, atol=1e-9)


def test_eclipse_factor_projects_onto_the_ring_plane() -> None:
    # Vokrouhlicky et al. (2007), Eqs. 50 and 51 (one orbit around the planet, before the paper averages over the year):
    # the torque goes as c1 sin(theta_0), with sin(theta_0) = cos(beta). For a point source that is
    # sqrt(rho**2 - sin(beta)**2) / pi, and 0 where the orbit is never shadowed
    rho = np.linspace(0.05, 1.0, 37)[:, None]
    sin_beta = np.linspace(-0.99, 0.99, 41)[None, :]
    expected = np.sqrt(np.maximum(rho**2 - sin_beta**2, 0.0)) / np.pi
    np.testing.assert_allclose(core.radiation_eclipse_factor(rho, sin_beta, 0.0), expected, rtol=1e-12, atol=1e-15)
    # A source disk: the same projection of the penumbral shadow coefficient
    sin_alpha = 0.01
    c1 = core.radiation_shadow_coefficient(rho, sin_beta, sin_alpha)
    np.testing.assert_allclose(
        core.radiation_eclipse_factor(rho, sin_beta, sin_alpha), c1 * np.sqrt(1.0 - sin_beta**2), rtol=1e-12, atol=1e-15
    )
    # Source over the pole: no shadow and no in-plane component
    assert float(core.radiation_eclipse_factor(0.5, 1.0, 0.0)) == 0.0


def test_seasonal_lag_matches_the_formula() -> None:
    lum, sigma, emis, gamma, albedo = 2.0, 0.3, 0.9, 1.5, 0.07
    period = np.array([0.1, 1.0, 10.0])
    distance = np.array([1.0, 2.0, 5.0])
    c = 0.5 * (sigma / np.pi**5) ** 0.25 * lum**0.75
    expected = np.arctan2(1.0, 1.0 + c * emis**0.25 * np.sqrt(period) / gamma * (1 - albedo) ** 0.75 / distance**1.5)
    np.testing.assert_allclose(core.radiation_seasonal_lag(lum, sigma, emis, gamma, albedo, period, distance), expected)


# Setup


def _mars(simdir: Path, yarkovsky_schach: bool = True, **kwargs) -> swiftest.Simulation:
    m_cb, r_cb = 6.4171e23, 3.3895e6
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": False}},
        MU2KG=m_cb,
        DU2M=r_cb,
        TU="yr",
        yarkovsky_schach=yarkovsky_schach,
        verbose=False,
        **kwargs,
    )
    # The reference plane is Mars's equator: the ring and its seeds lie in it
    sim.add_body(
        name="Mars",
        mass=1.0,
        radius=1.0,
        rh=[0.0] * 3,
        vh=[0.0] * 3,
        rot=[0.0, 0.0, 360.0 * 365.25 / 1.025957],
        Ip=[0.366] * 3,
        k2=0.164,
        Q=99.5,
        verbose=False,
    )
    return sim


def _ring(sim: swiftest.Simulation, **kwargs) -> None:
    sim.ringmoons.set_parameter(
        nbins=32,
        r_outer=8.0,
        particle_radius=0.25 * sim.M2DU,
        particle_density=1500.0 * sim.KG2MU / sim.M2DU**3,
        albedo=0.07,
        emissivity=0.9,
        gamma=1500.0 * sim.TU2S**2.5 / sim.MU2KG,
        rot_k=0.25,
    )
    sim.add_ring(
        mass_distribution={
            "type": "powerlaw",
            "sigma0": (1.05e5 * 2 / 115.7181) * sim.KG2MU / sim.M2DU**2,
            "alpha": -8.0,
            "edge": 8.0,
        },
        verbose=False,
        **kwargs,
    )


def _nested_sun(sim: swiftest.Simulation, obliquity: float, luminous: bool = True) -> swiftest.Simulation:
    """The Sun in an external perturber simulation, with Mars on a circular orbit tilted by the obliquity."""
    d = 1.5237 * constants.AU2M / sim.DU2M
    gm_sun = constants.GMSun * sim.TU2S**2 / sim.DU2M**3
    v = np.sqrt(gm_sun / d)
    eps = np.deg2rad(obliquity)
    # Host position and velocity relative to the Sun: its orbit is inclined to Mars's equator by the obliquity
    child = sim.add_external_perturbers(host_rh=[d, 0.0, 0.0], host_vh=[0.0, v * np.cos(eps), v * np.sin(eps)], step_multiplier=4)
    lum = constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2) if luminous else 0.0
    child.add_body(
        name="Sun",
        Gmass=gm_sun,
        radius=constants.RSun / sim.DU2M,
        rh=[0.0] * 3,
        vh=[0.0] * 3,
        luminosity=lum,
        verbose=False,
    )
    return child


def test_catalogue_sun_shines(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path / "sim", verbose=False)
    sim.add_solar_system_body(["Sun", "Earth"], verbose=False)
    lum = sim.init_cond["luminosity"]
    l_sun = constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2)
    assert float(lum.sel(name="Sun")) == pytest.approx(l_sun)
    assert float(lum.sel(name="Earth")) == 0.0


def test_luminosity_round_trip(tmp_path: Path) -> None:
    sim = _mars(tmp_path / "sim", yarkovsky_schach=False)
    sim.add_body(name="Lamp", mass=1e-20, radius=1.0, a=100.0, luminosity=2.5, verbose=False)
    sim.save(verbose=False)
    again = swiftest.Simulation(simdir=tmp_path / "sim", read_param=True, read_init_cond=True, verbose=False)
    assert float(again.init_cond["luminosity"].sel(name="Lamp")) == pytest.approx(2.5)
    with pytest.raises(ValueError, match="luminosity"):
        sim.modify_body(name="Lamp", luminosity=-1.0)


@pytest.mark.parametrize("argument", ["obliquity", "a_pl", "Y_21", "delta"])
def test_add_ring_rejects_retired_geometry(tmp_path: Path, argument: str) -> None:
    # D1: the geometry now comes from the simulation, and the old torque was wrong, so results change anyway
    sim = _mars(tmp_path / "sim")
    with pytest.raises(TypeError, match="no longer takes"):
        _ring(sim, **{argument: 1.0})


def test_run_needs_a_light_source(tmp_path: Path) -> None:
    sim = _mars(tmp_path / "sim", tstop=0.2, dt=0.01)
    _ring(sim)
    with pytest.raises(ValueError, match="light source other than the central body"):
        sim.run()
    # A Sun that does not shine is no light source either
    _nested_sun(sim, 25.0, luminous=False)
    with pytest.raises(ValueError, match="light source other than the central body"):
        sim.run()


def _final_sigma(simdir: Path, obliquity: float | None) -> np.ndarray:
    sim = _mars(simdir, yarkovsky_schach=obliquity is not None, tstop=0.2, dt=0.01, istep_out=10)
    _ring(sim)
    _nested_sun(sim, 25.0 if obliquity is None else obliquity, luminous=obliquity is not None)
    sim.run()
    return sim.ring["sigma"].isel(time=-1).values


def test_nested_sun_drives_the_ring_torque(tmp_path: Path) -> None:
    # The Sun of the external perturber simulation lights the ring, and Mars's obliquity, read from the geometry of the
    # run, changes the torque
    without = _final_sigma(tmp_path / "off", None)
    tilted = _final_sigma(tmp_path / "tilted", 25.0)
    upright = _final_sigma(tmp_path / "upright", 0.0)
    assert np.all(np.isfinite(tilted))
    assert not np.array_equal(tilted, without)
    assert not np.array_equal(tilted, upright)
