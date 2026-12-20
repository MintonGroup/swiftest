#!/usr/bin/env python3
"""
Copyright 2026 - The Minton Group at Purdue University
This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of the total acceleration of every body (the system's accel_total), which integrators that integrate the equations
of motion directly use in place of the kicks of the splitting integrators. It is checked against the accelerations
computed here from the bodies' initial conditions.
"""

from contextlib import chdir
from math import factorial
from pathlib import Path

import numpy as np
import pytest
from swiftest.core import accel_total, ext_pert_tidal

import swiftest

AU = swiftest.constants.AU2M
MSUN = swiftest.constants.MSun
MARS_M = 6.4171e23 / MSUN
R_MARS = 3389.5e3 / AU
J2 = 1.9555e-3
OBLIQUITY = np.deg2rad(25.19)
P_ROT = 1.025957  # d
MARS_SPIN = np.array([0.0, np.sin(OBLIQUITY), np.cos(OBLIQUITY)]) * 360.0 / P_ROT  # deg / d
C_AU_D = 299792458.0 * 86400 / AU  # speed of light in AU / d


def _make_simulation(simdir: Path, integrator: str, field: str) -> swiftest.Simulation:
    """Mars with Phobos, Deimos and two test particles, perturbed by the Sun and Jupiter, with general relativity."""
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=0.004, dt=0.004,
                              tstep_out=0.004, rotation=True, general_relativity=True, verbose=False)  # fmt: skip
    if field == "j2":
        figure = {"j2rp2": J2 * R_MARS**2}
    else:
        c_lm = np.zeros((2, 3, 3))
        c_lm[0, 0, 0] = 1.0
        c_lm[0, 2, 0] = -J2 / np.sqrt(5.0)
        figure = {"c_lm": c_lm}
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=MARS_SPIN,
                 Ip=[0.366] * 3, **figure)  # fmt: skip
    sim.add_body(name="Phobos", mass=1.0659e16 / MSUN, radius=11.1e3 / AU, a=9376e3 / AU, e=0.0151, inc=1.08, capom=10,
                 omega=20, capm=30)  # fmt: skip
    sim.add_body(name="Deimos", mass=1.4762e15 / MSUN, radius=6.2e3 / AU, a=23463e3 / AU, e=0.0003, inc=1.79, capom=40,
                 omega=50, capm=60)  # fmt: skip
    sim.add_body(name="Tp1", a=15000e3 / AU, e=0.01, inc=30.0, capom=70, omega=80, capm=90)
    sim.add_body(name="Tp2", a=4.0 * R_MARS, e=0.2, inc=60.0, capom=170, omega=10, capm=200)
    mu = np.array([swiftest.constants.GMSun * 86400**2 / AU**3 * (1.0 + MARS_M)])
    host_rh, host_vh = swiftest.core.el2xv(mu, np.array([1.5237]), np.array([0.0934]), np.array([1.85]),
                                           np.array([49.6]), np.array([286.5]), np.array([19.4]))  # fmt: skip
    child = sim.add_external_perturbers(host_rh=np.ravel(host_rh)[:3], host_vh=np.ravel(host_vh)[:3], verbose=False)
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    child.add_body(name="Jupiter", mass=9.5479e-4, radius=7e7 / AU, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                   capm=20)  # fmt: skip
    sim.run()
    return sim


def _j2_field(GM: float, j2rp2: float, pole: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Acceleration at r (rows) from the J2 part of the central body's field, with its pole along the unit vector pole."""
    rmag = np.linalg.norm(r, axis=1)[:, None]
    z = (r @ pole)[:, None]
    return 1.5 * GM * j2rp2 / rmag**5 * ((5 * z**2 / rmag**2 - 1) * r - 2 * z * pole)


def _expected(sim: swiftest.Simulation) -> tuple[dict[int, np.ndarray], np.ndarray]:
    """Heliocentric accelerations of the bodies by id, and the central body's barycentric acceleration."""
    init = sim.to_xarray("data").isel(time=0)
    GU = sim.GU
    GM0 = init.Gmass.sel(name="Mars").item()
    pole = MARS_SPIN / np.linalg.norm(MARS_SPIN)
    names = [str(n) for n in init.name.values if str(n) != "Mars"]
    ids = {n: int(init.id.sel(name=n).item()) for n in names}
    r = {n: init.rh.sel(name=n).values for n in names}
    v = {n: init.vh.sel(name=n).values for n in names}
    gm = {n: float(np.nan_to_num(init.Gmass.sel(name=n).item())) for n in names}
    massive = [n for n in names if gm[n] > 0]

    # The perturbers relative to the central body: relative to the host (the system's barycenter), shifted by the
    # central body's offset from it
    cds = sim.external_perturbers.to_xarray("data").isel(time=0)
    cds["rh"] = cds.rh.fillna(0.0)  # The perturbers' central body sits at their origin
    host = cds.rh.sel(name="Mars").values
    offset = sum(gm[n] * r[n] for n in massive) / (GM0 + sum(gm[n] for n in massive))
    perturbers = [(cds.Gmass.sel(name=k).item(), cds.rh.sel(name=k).values - host + offset) for k in ("Sun", "Jupiter")]

    rall = np.array([r[n] for n in names])
    fig = _j2_field(GM0, J2 * R_MARS**2, pole, rall)
    # The central body's figure is pulled by the massive bodies and by the perturbers; every body takes the reflex
    a_fig_cb = -sum(gm[n] * fig[i] for i, n in enumerate(names) if n in massive) / GM0
    a_fig_cb = a_fig_cb - sum(G * _j2_field(GM0, J2 * R_MARS**2, pole, R[None, :])[0] for G, R in perturbers) / GM0
    aind = -sum(gm[n] * r[n] / np.linalg.norm(r[n]) ** 3 for n in massive)
    inv_c2 = 1.0 / C_AU_D**2

    acc = {}
    for i, n in enumerate(names):
        rn = np.linalg.norm(r[n])
        a = -GM0 * r[n] / rn**3 + aind
        for m in massive:
            if m != n:
                d = r[m] - r[n]
                a = a + gm[m] * d / np.linalg.norm(d) ** 3
        a = a + fig[i] - a_fig_cb
        mu = GM0 + gm[n]
        a = a + mu * inv_c2 / rn**3 * ((4 * mu / rn - v[n] @ v[n]) * r[n] + 4 * (r[n] @ v[n]) * v[n])
        for G, R in perturbers:
            a = a + ext_pert_tidal(G, R, r[n][None, :])[0]
        acc[ids[n]] = a
    acb = -sum(gm[n] * acc[ids[n]] for n in massive) / (GM0 + sum(gm[n] for n in massive))
    assert GU > 0
    return acc, acb


@pytest.mark.parametrize("integrator", ["whm", "helio", "symba", "tu4", "ias15"])
def test_accel_total_matches_direct_sum(tmp_path, integrator):
    """
    The total acceleration of each body relative to Mars (Kepler and indirect terms, the moons' pull, J2 and its reflex,
    general relativity, and the Sun's and Jupiter's tides, including their pull on Mars's bulge) and Mars's acceleration
    relative to the barycenter agree with a direct sum from the initial conditions.
    """
    sim = _make_simulation(tmp_path / "sim", integrator, "j2")
    expected, acb_expected = _expected(sim)
    with chdir(sim.simdir):
        ids, acc, acb = accel_total(sim.integrator, str(sim.param_file), 16)
    assert sorted(ids) == sorted(expected)
    for k, i in enumerate(ids):
        ref = expected[int(i)]
        assert np.linalg.norm(acc[k] - ref) / np.linalg.norm(ref) < 1e-13, f"body {i}"
    assert np.linalg.norm(acb - acb_expected) / np.linalg.norm(acb_expected) < 1e-12


def test_accel_total_spherical_harmonics_match_j2(tmp_path):
    """A field given as the coefficient C20 = -J2 / sqrt(5) gives the same accelerations as J2."""
    out = {}
    for field in ("j2", "c_lm"):
        sim = _make_simulation(tmp_path / field, "whm", field)
        with chdir(sim.simdir):
            ids, acc, _ = accel_total(sim.integrator, str(sim.param_file), 16)
        out[field] = dict(zip(ids.tolist(), acc, strict=True))
    for i, a in out["j2"].items():
        assert np.linalg.norm(out["c_lm"][i] - a) / np.linalg.norm(a) < 1e-13, f"body {i}"


def test_accel_total_can_be_called_again(tmp_path):
    """A second call in the same run directory gives the same accelerations (the first leaves its log closed)."""
    sim = _make_simulation(tmp_path / "sim", "helio", "j2")
    with chdir(sim.simdir):
        first = accel_total(sim.integrator, str(sim.param_file), 16)
        second = accel_total(sim.integrator, str(sim.param_file), 16)
    for a, b in zip(first, second, strict=True):
        np.testing.assert_array_equal(a, b)


def _plm(lmax: int, x: float, s: float) -> np.ndarray:
    """Associated Legendre functions P_lm without the Condon-Shortley phase, from cos(theta) and sin(theta) given apart."""
    p = np.zeros((lmax + 1, lmax + 1))
    for m in range(lmax + 1):
        p[m, m] = np.prod(np.arange(1, 2 * m, 2, dtype=float)) * s**m
        if m < lmax:
            p[m + 1, m] = x * (2 * m + 1) * p[m, m]
        for deg in range(m + 2, lmax + 1):
            p[deg, m] = ((2 * deg - 1) * x * p[deg - 1, m] - (deg + m - 1) * p[deg - 2, m]) / (deg - m)
    return p


def _field_potential(GM: float, R: float, c_lm: np.ndarray, phase: float, rb: np.ndarray) -> float:
    """The potential of the terms of degree 1 and up of a field with 4-pi normalized coefficients, in the body's frame."""
    lmax = c_lm.shape[1] - 1
    rho = np.hypot(rb[0], rb[1])
    r = np.hypot(rho, rb[2])
    p = _plm(lmax, rb[2] / r, rho / r)
    phi = np.arctan2(rb[1], rb[0]) - phase
    u = 0.0
    for deg in range(1, lmax + 1):
        for m in range(deg + 1):
            norm = np.sqrt((2 - (m == 0)) * (2 * deg + 1) * factorial(deg - m) / factorial(deg + m))
            u += (R / r) ** deg * norm * p[deg, m] * (c_lm[0, deg, m] * np.cos(m * phi) + c_lm[1, deg, m] * np.sin(m * phi))
    return GM / r * u


@pytest.mark.parametrize("rotphase", [0.0, 47.0])
def test_accel_total_spherical_harmonics_full_field(tmp_path, rotphase):
    """
    A degree-6 field with every coefficient set, on a body whose spin is tilted and whose prime meridian is turned, gives
    test particles the gradient of its potential, found here by finite differences. Some of the points are on the spin
    axis and close to it, where the azimuthal derivative of the m = 1 terms does not vanish.
    """
    lmax = 6
    rng = np.random.default_rng(3)
    c_lm = np.zeros((2, lmax + 1, lmax + 1))
    c_lm[0, 0, 0] = 1.0
    for deg in range(1, lmax + 1):
        c_lm[0, deg, : deg + 1] = rng.normal(size=deg + 1) * 1e-3 / deg**2
        c_lm[1, deg, 1 : deg + 1] = rng.normal(size=deg) * 1e-3 / deg**2
    spin = np.array([0.3, 0.4, 0.86])
    s = spin / np.linalg.norm(spin)
    node = np.cross([0.0, 0.0, 1.0], s)
    node /= np.linalg.norm(node)
    E = np.array([node, np.cross(s, node), s])  # rows: the body's frame (see shgrav_body_frame)

    pts = rng.normal(size=(16, 3))
    pts = pts / np.linalg.norm(pts, axis=1)[:, None] * rng.uniform(1.2, 5.0, size=(16, 1)) * R_MARS
    pts[0] = [0.0, 0.0, 2.5 * R_MARS]
    pts[1] = 2.0 * R_MARS * s
    for j, th in enumerate([1e-2, 1e-4, 1e-6, 1e-8]):
        pts[2 + j] = 2.0 * R_MARS * (np.cos(th) * s + np.sin(th) * node)

    sim = swiftest.Simulation(simdir=tmp_path / "sim", integrator="whm", MU="Msun", DU="AU", TU="d", tstop=0.004, dt=0.004,
                              tstep_out=0.004, rotation=True, general_relativity=False, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=spin * 350.0,
                 Ip=[0.366] * 3, c_lm=c_lm, rotphase=rotphase)  # fmt: skip
    sim.add_body(name=[f"t{i}" for i in range(len(pts))], rh=pts, vh=np.zeros_like(pts))
    sim.run()
    init = sim.to_xarray("data").isel(time=0)
    GM = float(init.Gmass.sel(name="Mars"))
    with chdir(sim.simdir):
        ids, acc, _ = accel_total(sim.integrator, str(sim.param_file), 64)

    phase = np.deg2rad(rotphase)
    for k, i in enumerate(ids):
        r = init.rh.where(init.id == i, drop=True).values[0]
        rb = E @ r
        h = 1e-6 * np.linalg.norm(rb)
        g = np.array([(_field_potential(GM, R_MARS, c_lm, phase, rb + h * e) -
                       _field_potential(GM, R_MARS, c_lm, phase, rb - h * e)) / (2 * h) for e in np.eye(3)])  # fmt: skip
        field = acc[k] + GM * r / np.linalg.norm(r) ** 3
        assert np.linalg.norm(field - E.T @ g) / np.linalg.norm(g) < 1e-8, f"body {i}"
