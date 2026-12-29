"""
Copyright 2026 - David Minton.
This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Radiation pressure and Poynting-Robertson drag from luminous bodies (issue #218).
"""

from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import constants

C_SI = 299792458.0
DENSITY_SI = 1000.0  # kg/m^3
RADIUS_SI = 10e-6  # m: beta about 0.06 around the Sun


def _beta(sim: swiftest.Simulation, radius_si: float, density_si: float, albedo: float) -> float:
    """Ratio of the radiation pressure to the Sun's gravity on a sphere (Burns et al. 1979), Q_pr = 1 + 4A/9."""
    q_pr = 1.0 + 4.0 * albedo / 9.0
    mass = 4.0 / 3.0 * np.pi * density_si * radius_si**3
    gm_sun = constants.GC * 1.98847e30
    return constants.L_SUN * q_pr * radius_si**2 / (4.0 * mass * C_SI * gm_sun)


def _dust_sim(simdir: Path, integrator: str, dt: float, tstop: float, beta_guess: float) -> swiftest.Simulation:
    """The Sun with one sized test particle on a circular orbit at 1 AU under the Sun's gravity reduced by beta."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=dt,
        tstep_out=tstop,
        dump_cadence=0,
        poynting_robertson=True,
        clean=True,
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    gm = sim.GU * 1.0
    v = np.sqrt(gm * (1.0 - beta_guess))
    sim.add_body(
        name="dust",
        rh=[1.0, 0.0, 0.0],
        vh=[0.0, v, 0.0],
        radius=RADIUS_SI / sim.DU2M,
        density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG,
        albedo=0.0,
    )
    return sim


def _final_state(sim: swiftest.Simulation, name: str) -> tuple[np.ndarray, np.ndarray]:
    ds = sim.to_xarray("data")
    body = ds.sel(name=name).isel(time=-1)
    return np.asarray(body["rh"].values, dtype=float), np.asarray(body["vh"].values, dtype=float)


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs", "symba", "tu4", "ias15"])
def test_poynting_robertson_decay(tmp_path: Path, integrator: str) -> None:
    """
    A dust grain on a circular orbit spirals in at the Poynting-Robertson rate da/dt = -2 beta GM / (c a)
    (Wyatt & Whipple 1950), so that a^2 = a0^2 - 4 beta GM t / c, with its orbit taken about GM (1 - beta).
    """
    tstop = 200.0
    sim0 = swiftest.Simulation(simdir=tmp_path / "units", DU="AU", TU="y", MU="Msun", verbose=False)
    beta = _beta(sim0, RADIUS_SI, DENSITY_SI, 0.0)
    sim = _dust_sim(tmp_path / integrator, integrator, dt=0.005, tstop=tstop, beta_guess=beta)
    sim.run()
    rh, vh = _final_state(sim, "dust")
    gm_eff = sim.GU * (1.0 - beta)
    a = 1.0 / (2.0 / np.linalg.norm(rh) - np.dot(vh, vh) / gm_eff)
    c = C_SI * sim.TU2S / sim.DU2M
    a_expected = np.sqrt(1.0 - 4.0 * beta * sim.GU * tstop / c)
    assert 1.0 - a > 5e-3, "drag too weak to test"
    assert abs((1.0 - a) - (1.0 - a_expected)) / (1.0 - a_expected) < 2e-3


def test_drag_split_is_second_order(tmp_path: Path) -> None:
    """
    WHM kicks with the radiation pressure and applies the drag in half steps at each end of the step. The error of the
    final position should fall as dt^2.
    """
    sim0 = swiftest.Simulation(simdir=tmp_path / "units", DU="AU", TU="y", MU="Msun", verbose=False)
    beta = _beta(sim0, RADIUS_SI, DENSITY_SI, 0.0)
    tstop = 20.0
    final = {}
    for dt in (0.04, 0.02, 0.01, 0.0025):
        sim = _dust_sim(tmp_path / f"dt{dt}", "whm", dt=dt, tstop=tstop, beta_guess=0.5 * beta)
        sim.run()
        final[dt] = _final_state(sim, "dust")[0]
    errs = [np.linalg.norm(final[dt] - final[0.0025]) for dt in (0.04, 0.02, 0.01)]
    assert 3.0 < errs[0] / errs[1] < 5.0
    assert 3.0 < errs[1] / errs[2] < 5.5


@pytest.mark.parametrize("integrator", ["whm", "helio", "symba"])
def test_radiation_ledger_closes_energy(tmp_path: Path, integrator: str) -> None:
    """
    Radiation changes the orbital energy of a small, sized massive body; the radiation ledger entry must account for
    the change, leaving only rounding error. GR is off: it makes the Newtonian energy of an eccentric orbit swing by
    (v/c)^2 over the orbit.
    """
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=200.0,
        dt=0.005,
        istep_out=4000,
        dump_cadence=0,
        poynting_robertson=True,
        compute_conservation_values=True,
        rotation=True,
        general_relativity=False,
        clean=True,
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    radius = 1e-3  # m
    mass = 4.0 / 3.0 * np.pi * DENSITY_SI * radius**3
    sim.add_body(
        name="grain",
        a=1.0,
        e=0.1,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        radius=radius / sim.DU2M,
        mass=mass / sim.MU2KG,
        rot=[0.0, 0.0, 0.0],
        Ip=[0.4, 0.4, 0.4],
        albedo=0.3,
    )
    sim.run()
    cons = sim.conservation
    led = sim.ledger
    rad = led[led.name == "radiation"]
    e_orb = np.asarray(cons["KE_orbit"]) + np.asarray(cons["PE"])
    de = e_orb - e_orb[0]
    scale = abs(e_orb[0])
    assert np.max(np.abs(de)) / scale > 1e-5, "radiation drift too small to test the ledger"
    assert np.max(np.abs(de - np.asarray(rad.E))) / scale < 1e-12


def _shadow_sim(simdir: Path, side: float, poynting_robertson: bool) -> swiftest.Simulation:
    """
    The Sun, an Earth-like planet on a circular orbit at 1 AU, and a sized test particle 2 planet radii from the planet
    along the line to the Sun: behind it (side = 1) or in front of it (side = -1). The particle moves with the planet,
    plus a circular velocity about it out of the orbital plane, so that it stays behind the planet for the run.
    """
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        DU="AU",
        TU="d",
        MU="Msun",
        tstop=0.007,
        dt=1e-4,
        tstep_out=0.007,
        dump_cadence=0,
        poynting_robertson=poynting_robertson,
        general_relativity=False,
        clean=True,
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    m_earth = 5.972e24 / sim.MU2KG
    r_earth = 6.371e6 / sim.DU2M
    v_earth = np.sqrt(sim.GU * (1.0 + m_earth))
    sim.add_body(name="Planet", mass=m_earth, radius=r_earth, rh=[1.0, 0.0, 0.0], vh=[0.0, v_earth, 0.0])
    v_orbit = np.sqrt(sim.GU * m_earth / (2.0 * r_earth))
    sim.add_body(
        name="dust",
        rh=[1.0 + side * 2.0 * r_earth, 0.0, 0.0],
        vh=[0.0, v_earth, v_orbit],
        radius=RADIUS_SI / sim.DU2M,
        density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG,
        albedo=0.0,
    )
    return sim


def test_shadow_blocks_radiation(tmp_path: Path) -> None:
    """A grain in a planet's umbra feels no radiation; one on its day side does."""
    shift = {}
    for side, label in ((1.0, "night"), (-1.0, "day")):
        on = _shadow_sim(tmp_path / f"{label}_on", side, poynting_robertson=True)
        off = _shadow_sim(tmp_path / f"{label}_off", side, poynting_robertson=False)
        on.run()
        off.run()
        shift[label] = np.linalg.norm(_final_state(on, "dust")[0] - _final_state(off, "dust")[0])
    assert shift["day"] > 1e-12
    # The planet itself feels a little radiation, which moves the shadowed grain by far less than light moves the lit one
    assert shift["night"] < 1e-6 * shift["day"]


def test_radiation_needs_a_light_source(tmp_path: Path) -> None:
    sim = swiftest.Simulation(
        simdir=tmp_path, DU="AU", TU="y", MU="Msun", tstop=1.0, dt=0.01, poynting_robertson=True, clean=True, verbose=False
    )
    sim.add_body(name="Star", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="dust", a=1.0, radius=1e-12, density=1e6)
    with pytest.raises(RuntimeError, match="light source"):
        sim.run()


def test_sized_test_particle_needs_density(tmp_path: Path) -> None:
    sim = swiftest.Simulation(
        simdir=tmp_path, DU="AU", TU="y", MU="Msun", tstop=1.0, dt=0.01, poynting_robertson=True, clean=True, verbose=False
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name="dust", a=1.0, radius=1e-12)
    with pytest.raises(RuntimeError, match="density"):
        sim.run()
