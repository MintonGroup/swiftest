"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The Yarkovsky force comes from the bodies that have a luminosity, and acts on test particles that have a radius and a
density as it does on massive bodies.
"""

from pathlib import Path

import numpy as np
import pytest

import swiftest

DENSITY_SI = 1300.0  # kg/m^3
RADIUS_SI = 100.0  # m
GAMMA_SI = 40.0  # thermal inertia, SI
DARK = {"albedo": 0.0, "emissivity": 1.0, "gamma": 1.0, "rot_k": 0.25}  # a central body built by hand, without a luminosity


def _thermal(sim: swiftest.Simulation) -> dict:
    """The size, spin and thermal properties of a 100 m asteroid, in the simulation's units."""
    return {
        "radius": RADIUS_SI / sim.DU2M,
        "rot": np.array([0.0, 0.0, 1.0]) * 360.0 / (6.0 * 3600.0) * sim.TU2S,  # 6 h prograde spin, deg/TU
        "albedo": 0.07,
        "emissivity": 0.9,
        "gamma": GAMMA_SI * (sim.TU2S**2.5) / sim.MU2KG,
        "rot_k": 0.25,
    }


def _asteroid_shift(simdir: Path, integrator: str, as_tp: bool) -> np.ndarray:
    """
    The asteroid's heliocentric position after a year with the Yarkovsky force, minus its position without it: as a
    massive body of its physical mass, or as a test particle with the same radius and density.
    """
    rh = []
    for yarkovsky in (False, True):
        sim = swiftest.Simulation(
            simdir=simdir / f"{integrator}_{as_tp}_{yarkovsky}",
            integrator=integrator,
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=1.0,
            dt=1e-3,
            istep_out=1000,
            dump_cadence=0,
            yarkovsky=yarkovsky,
            general_relativity=False,
            clean=True,
            verbose=False,
        )
        sim.add_solar_system_body("Sun")
        props = _thermal(sim)
        orbit = {"a": 2.5, "e": 0.1, "inc": 0.0, "capom": 0.0, "omega": 0.0, "capm": 0.0}
        if as_tp:
            sim.add_body(name="Asteroid", density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, **orbit, **props)
        else:
            mass = 4.0 / 3.0 * np.pi * DENSITY_SI * RADIUS_SI**3
            sim.add_body(name="Asteroid", mass=mass / sim.MU2KG, Ip=[0.4, 0.4, 0.4], **orbit, **props)
        sim.run()
        frame = sim.frames["tp" if as_tp else "pl"]
        r = frame["rh"][-1]
        rh.append(np.array([float(r.x[0]), float(r.y[0]), float(r.z[0])]))
    return rh[1] - rh[0]


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs", "symba", "tu4", "ias15"])
def test_test_particle_yarkovsky_matches_massive_body(tmp_path: Path, integrator: str) -> None:
    """A test particle with a radius and density drifts as a massive body of the same size and density does."""
    pl = _asteroid_shift(tmp_path, integrator, as_tp=False)
    tp = _asteroid_shift(tmp_path, integrator, as_tp=True)
    assert np.linalg.norm(pl) > 1e-12
    assert np.linalg.norm(tp - pl) < 1e-6 * np.linalg.norm(pl)


def _lamp_shift(simdir: Path, lum: float) -> np.ndarray:
    """
    The displacement of an asteroid by the Yarkovsky force when the only light comes from a luminous massive body (a
    lamp) that orbits a dark central body. The asteroid orbits close to the central body, far from the lamp.
    """
    rh = []
    for yarkovsky in (False, True):
        sim = swiftest.Simulation(
            simdir=simdir / f"lamp_{lum}_{yarkovsky}",
            integrator="whm",
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=0.2,
            dt=1e-4,
            istep_out=2000,
            dump_cadence=0,
            yarkovsky=yarkovsky,
            general_relativity=False,
            clean=True,
            verbose=False,
        )
        sim.add_body(name="Dark", mass=1e-3, radius=5e-4, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], **DARK)
        sim.add_body(
            name="Lamp",
            mass=1.0,
            radius=0.005,
            a=5.0,
            e=0.0,
            inc=0.0,
            capom=0.0,
            omega=0.0,
            capm=0.0,
            luminosity=lum * swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2),
            rot=[0.0, 0.0, 1.0],
            Ip=[0.4, 0.4, 0.4],
            albedo=0.0,
            emissivity=1.0,
            gamma=1.0,
            rot_k=0.25,
        )
        sim.add_body(
            name="Asteroid",
            density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG,
            a=0.02,
            e=0.0,
            inc=0.0,
            capom=0.0,
            omega=0.0,
            capm=0.0,
            **_thermal(sim),
        )
        sim.run()
        r = sim.frames["tp"]["rh"][-1]
        rh.append(np.array([float(r.x[0]), float(r.y[0]), float(r.z[0])]))
    return rh[1] - rh[0]


def test_luminous_massive_body_drives_yarkovsky(tmp_path: Path) -> None:
    """A luminous massive body lights the Yarkovsky force; the shift grows with its luminosity."""
    dim = np.linalg.norm(_lamp_shift(tmp_path, 1.0))
    bright = np.linalg.norm(_lamp_shift(tmp_path, 2.0))
    assert dim > 1e-14
    assert 1.5 < bright / dim < 3.0


def test_yarkovsky_needs_a_light_source(tmp_path: Path) -> None:
    sim = swiftest.Simulation(
        simdir=tmp_path, DU="AU", TU="y", MU="Msun", tstop=1.0, dt=0.01, yarkovsky=True, clean=True, verbose=False
    )
    sim.add_body(name="Star", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], **DARK)
    sim.add_body(name="Asteroid", a=2.5, density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, **_thermal(sim))
    with pytest.raises(RuntimeError, match="Yarkovsky force needs a light source"):
        sim.run()


def test_central_body_needs_no_thermal_properties(tmp_path: Path) -> None:
    """The force does not act on the central body, so it needs no albedo, emissivity or thermal inertia."""
    sim = swiftest.Simulation(simdir=tmp_path, DU="AU", TU="y", MU="Msun", yarkovsky=True, verbose=False)
    sim.add_body(name="Star", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.modify_body(name="Star", luminosity=swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2))
    sim.add_body(name="Asteroid", a=2.5, density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, **_thermal(sim))
    # An orbiting body still needs them
    with pytest.raises(ValueError, match="albedo"):
        sim.add_body(name="Bare", a=3.0, density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, radius=RADIUS_SI / sim.DU2M)


def test_surface_flux_sets_the_luminosity(tmp_path: Path) -> None:
    """surface_flux gives the luminosity 4 pi R^2 F, from the radius given with it or already set."""
    u = pytest.importorskip("astropy.units")
    sim = swiftest.Simulation(simdir=tmp_path, DU="km", TU="d", MU="kg", verbose=False)
    sim.add_body(name="Planet", mass=5.7e26, radius=58232.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.modify_body(name="Planet", surface_flux=4.41 * u.W / u.m**2)
    lum = float(sim.init_cond.luminosity.sel(name="Planet").squeeze()) * sim.MU2KG * sim.DU2M**2 / sim.TU2S**3
    assert lum == pytest.approx(4 * np.pi * 58232e3**2 * 4.41, rel=1e-12)
    sim.add_body(name="Lamp", a=1e6, mass=1e20, radius=10.0, surface_flux=2.0 * u.W / u.m**2)
    lum = float(sim.init_cond.luminosity.sel(name="Lamp").squeeze()) * sim.MU2KG * sim.DU2M**2 / sim.TU2S**3
    assert lum == pytest.approx(4 * np.pi * 10e3**2 * 2.0, rel=1e-12)
    with pytest.raises(ValueError, match="not both"):
        sim.modify_body(name="Lamp", luminosity=1.0, surface_flux=1.0)


def test_thermal_inertia_quantity_in_si_units(tmp_path: Path) -> None:
    """Thermal inertia is accepted in its usual units, J m^-2 K^-1 s^-1/2, as well as without the kelvin."""
    u = pytest.importorskip("astropy.units")
    sim = swiftest.Simulation(simdir=tmp_path, DU="AU", TU="y", MU="Msun", verbose=False)
    sim.add_solar_system_body("Sun", verbose=False)
    sim.add_body(name="A", a=2.0, mass=1e-20, radius=1e-9, gamma=200 * u.J / u.m**2 / u.K / u.s**0.5)
    sim.add_body(name="B", a=2.1, mass=1e-20, radius=1e-9, gamma=200 * u.kg / u.s**2.5)
    gamma = sim.init_cond.gamma.squeeze()
    assert float(gamma.sel(name="A")) == pytest.approx(200 * sim.TU2S**2.5 / sim.MU2KG)
    assert float(gamma.sel(name="A")) == float(gamma.sel(name="B"))
    with pytest.raises(ValueError, match="gamma is given in m"):
        sim.add_body(name="C", a=2.2, gamma=1 * u.m)


def _heat_capacity_drift(simdir: Path, rho_cp: float | None, own_heat_capacity: float | None) -> np.ndarray:
    """
    The heliocentric position of a 1 cm grain, as a test particle, after a year with the Yarkovsky force: with the
    volumetric heat capacity of the run (``yarkovsky_rho_cp``, or the default), or with a heat capacity of its own. The
    grain is about as large as the depth the diurnal heat wave reaches, so its drift depends on its heat capacity.
    """
    u = pytest.importorskip("astropy.units")
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=1.0,
        dt=1e-3,
        istep_out=1000,
        yarkovsky=True,
        general_relativity=False,
        clean=True,
        verbose=False,
        **({} if rho_cp is None else {"yarkovsky_rho_cp": rho_cp}),
    )
    sim.add_solar_system_body("Sun")
    cp = {} if own_heat_capacity is None else {"heat_capacity": own_heat_capacity * u.J / u.kg / u.K}
    props = _thermal(sim) | {"radius": 0.01 / sim.DU2M}
    sim.add_body(name="Grain", a=2.5, e=0.1, density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG, **props, **cp)
    sim.run()
    if own_heat_capacity is not None:
        stored = float(sim.to_xarray()["heat_capacity"].sel(name="Grain"))
        assert stored == pytest.approx(own_heat_capacity * sim.TU2S**2 / sim.DU2M**2)
    r = sim.frames["tp"]["rh"][-1]
    return np.array([float(r.x[0]), float(r.y[0]), float(r.z[0])])


def test_body_heat_capacity_sets_its_thermal_model(tmp_path: Path) -> None:
    """
    A body's own heat capacity, with its density, gives the drift that the deprecated volumetric heat capacity of the
    run gives for the same rho C, and overrides the run's value.
    """
    heat_capacity = 300.0  # J/kg/K, so rho C = 3.9e5 J/m^3/K, far from the default 1.02e6
    own = _heat_capacity_drift(tmp_path / "own", None, heat_capacity)
    with pytest.warns(FutureWarning, match="yarkovsky_rho_cp is deprecated"):
        run = _heat_capacity_drift(tmp_path / "run", DENSITY_SI * heat_capacity, None)
    default = _heat_capacity_drift(tmp_path / "default", None, None)
    with pytest.warns(FutureWarning, match="yarkovsky_rho_cp is deprecated"):
        overridden = _heat_capacity_drift(tmp_path / "overridden", 2.0e6, heat_capacity)
    shift = np.linalg.norm(default - own)
    assert shift > 1e-7  # AU
    assert np.linalg.norm(run - own) < 1e-6 * shift
    assert np.linalg.norm(overridden - own) < 1e-6 * shift


def test_heat_capacity_quantity_in_si_units(tmp_path: Path) -> None:
    """Heat capacity is accepted in J kg^-1 K^-1, as well as without the kelvin; negative values are refused."""
    u = pytest.importorskip("astropy.units")
    sim = swiftest.Simulation(simdir=tmp_path, DU="AU", TU="y", MU="Msun", verbose=False)
    sim.add_solar_system_body("Sun", verbose=False)
    sim.add_body(name="A", a=2.0, mass=1e-20, radius=1e-9, heat_capacity=820 * u.J / u.kg / u.K)
    sim.add_body(name="B", a=2.1, mass=1e-20, radius=1e-9, heat_capacity=820 * u.m**2 / u.s**2)
    cp = sim.init_cond.heat_capacity.squeeze()
    assert float(cp.sel(name="A")) == pytest.approx(820 * sim.TU2S**2 / sim.DU2M**2)
    assert float(cp.sel(name="A")) == float(cp.sel(name="B"))
    with pytest.raises(ValueError, match="heat_capacity must be finite and nonnegative"):
        sim.modify_body(name="A", heat_capacity=-1.0)


@pytest.mark.parametrize("model", ["VOKROUHLICKY", "VERAS"])
def test_shadow_blocks_yarkovsky(tmp_path: Path, model: str) -> None:
    """
    A grain behind a planet (umbra) feels no Yarkovsky recoil; one on its day side feels the full force, and one at
    the horizon of the planet's shadow cone (penumbra, theta ~ alpha_occ -> ~50% lit) feels a partial force. Both
    VOKROUHLICKY and VERAS share the common eclipse/shadow kernel.
    """
    shift = {}
    for label, z_off, side in (("day", 0.0, -1.0), ("penumbra", 1.0, 1.0), ("night", 0.0, 1.0)):
        rh = []
        for yarkovsky in (False, True):
            sim = swiftest.Simulation(
                simdir=tmp_path / f"{model}_{label}_{yarkovsky}",
                integrator="whm",
                DU="AU",
                TU="d",
                MU="Msun",
                tstop=0.05,
                dt=1e-3,
                tstep_out=0.05,
                dump_cadence=0,
                yarkovsky=yarkovsky,
                yarkovsky_model=model,
                poynting_robertson=False,
                general_relativity=False,
                clean=True,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            a_p = 0.2
            m_p = 1e-4
            r_p = 0.002
            v_p = np.sqrt(sim.GU * (1.0 + m_p) / a_p)
            sim.add_body(
                name="Planet",
                mass=m_p,
                radius=r_p,
                Ip=[0.33, 0.33, 0.33],
                rot=[0.0, 0.0, 0.0],
                rh=[a_p, 0.0, 0.0],
                vh=[0.0, v_p, 0.0],
                **DARK,
            )
            dx = side * 2.0 * r_p
            dz = z_off * r_p
            props = _thermal(sim) | {"radius": 0.01 / sim.DU2M}
            sim.add_body(
                name="grain",
                rh=[a_p + dx, 0.0, dz],
                vh=[0.0, v_p, 0.0],
                density=DENSITY_SI * sim.DU2M**3 / sim.MU2KG,
                **props,
            )
            sim.run()
            r = sim.frames["tp"]["rh"][-1]
            rh.append(np.array([float(r.x[0]), float(r.y[0]), float(r.z[0])]))
        shift[label] = float(np.linalg.norm(rh[1] - rh[0]))

    assert shift["day"] > 1e-13
    assert shift["night"] < 1e-6 * shift["day"]
    assert 0.1 * shift["day"] < shift["penumbra"] < 0.9 * shift["day"]
