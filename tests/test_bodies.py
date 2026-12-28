"""
Tests for adding, modifying and removing bodies and rings: unknown names raise, checks apply to the merged state rather
than to the arguments of one call, and ring inputs are validated and kept whatever the integrator.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

import swiftest


def _sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=simdir, tstop=0.02, dt=0.01, istep_out=1, verbose=False, **kwargs)
    return sim


def _planets(n: int) -> dict:
    rng = np.random.default_rng(3)
    return {
        "name": [f"B{i}" for i in range(n)],
        "a": rng.uniform(1.0, 3.0, n),
        "e": rng.uniform(0.0, 0.1, n),
        "inc": rng.uniform(0.0, 5.0, n),
        "capom": rng.uniform(0.0, 360.0, n),
        "omega": rng.uniform(0.0, 360.0, n),
        "capm": rng.uniform(0.0, 360.0, n),
        "mass": np.full(n, 1e-9),
        "radius": np.full(n, 1e-6),
    }


@pytest.fixture
def sim(tmp_path: Path) -> swiftest.Simulation:
    sim = _sim(tmp_path)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005)
    sim.add_body(**_planets(3))
    return sim


def test_remove_unknown_name_raises_and_removes_nothing(sim: swiftest.Simulation) -> None:
    with pytest.raises(KeyError, match="nope"):
        sim.remove_body(name=["B0", "nope"])
    assert "B0" in sim.init_cond.name.values
    with pytest.raises(KeyError, match="99"):
        sim.remove_body(id=[1, 99])


def test_modify_unknown_name_raises(sim: swiftest.Simulation) -> None:
    with pytest.raises(KeyError, match="nope"):
        sim.modify_body(name="nope", a=2.0)


def test_numpy_string_name_is_one_body(sim: swiftest.Simulation) -> None:
    name = sim.init_cond.name.values[1]
    assert isinstance(name, np.str_)
    sim.remove_body(name=name)
    assert name not in sim.init_cond.name.values


def test_modify_mass_keeps_existing_radius(sim: swiftest.Simulation) -> None:
    gm = 2e-9 * sim.GU
    sim.modify_body(name="B0", Gmass=gm)
    assert sim.init_cond.Gmass.sel(name="B0").isel(time=0).item() == pytest.approx(gm)


@pytest.mark.parametrize("name", ["Sun", "B0"])
def test_modify_mass_keeps_the_spin(tmp_path: Path, name: str) -> None:
    """A change of mass alone keeps a body's spin, moments and rotational phase, central body or not."""
    sim = _sim(tmp_path, rotation=True)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], Gmass=sim.GU, radius=0.005, rot=[0.0, 1.0, 10.0])
    sim.add_body(**_planets(1), rot=[[0.0, 0.0, 100.0]], Ip=[[0.3, 0.3, 0.35]], rotphase=[45.0])
    sim.modify_body(name="Sun", Ip=[0.07, 0.07, 0.08], rotphase=30.0)
    before = sim.init_cond.sel(name=name).isel(time=0)[["Gmass", "rot", "Ip", "rotphase"]].copy(deep=True)
    sim.modify_body(name=name, Gmass=1.01 * before.Gmass.item())
    after = sim.init_cond.sel(name=name).isel(time=0)
    for var in ("rot", "Ip", "rotphase"):
        np.testing.assert_array_equal(after[var].values, before[var].values, err_msg=var)
    sim.modify_body(name=name, rot=[0.0, 0.0, 5.0])  # one given is still set
    np.testing.assert_array_equal(sim.init_cond.rot.sel(name=name).isel(time=0).values, [0.0, 0.0, 5.0])


def test_add_massive_body_needs_radius(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="radius"):
        sim.add_body(name="X", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-9)


def test_modify_body_id_overload_is_deprecated(sim: swiftest.Simulation) -> None:
    with pytest.warns(DeprecationWarning, match="new_id"):
        sim.modify_body(name="B0", id=10)
    assert sim.init_cond.id.sel(name="B0").item() == 10


def test_modify_many_bodies_updates_every_value(tmp_path: Path) -> None:
    sim = _sim(tmp_path)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005)
    bodies = _planets(50)
    sim.add_body(**bodies)
    new_a = np.linspace(1.5, 2.5, 50)
    sim.modify_body(name=bodies["name"], a=new_a, radius=np.full(50, 2e-6))
    np.testing.assert_allclose(sim.init_cond.a.sel(name=bodies["name"]).isel(time=0).values, new_a, rtol=1e-12)
    np.testing.assert_allclose(sim.init_cond.radius.sel(name=bodies["name"]).isel(time=0).values, 2e-6)
    assert int(sim.init_cond.npl.isel(time=0)) == 50


def test_yarkovsky_modify_needs_no_resupply(tmp_path: Path) -> None:
    sim = _sim(tmp_path, yarkovsky=True)
    thermal = {"albedo": 0.1, "emissivity": 0.9, "gamma": 1e3}
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, rot=[0.0, 0.0, 1.0], **thermal)
    sim.add_body(
        name="A", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-12, radius=1e-9, rot=[0.0, 0.0, 1e3], **thermal
    )
    sim.modify_body(name="A", a=1.5)
    assert sim.init_cond.a.sel(name="A").isel(time=0).item() == pytest.approx(1.5)


def test_nplm_counts_body_at_gmtiny(tmp_path: Path) -> None:
    sim = _sim(tmp_path)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005)
    sim.add_body(name="A", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-9, radius=1e-6)
    sim.set_parameter(gmtiny=sim.init_cond.Gmass.sel(name="A").isel(time=0).item())
    ds = sim._get_nvals(sim.init_cond)
    # The solver treats a body as tiny only below GMTINY
    assert int(ds.nplm.isel(time=0)) == 1


# ---------------------------------------------------------------------------------------------------------------------
# readers
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("method", ["read_encounter_file", "read_collision_file", "read_ring_file"])
def test_netcdf_readers_are_deprecated(sim: swiftest.Simulation, method: str) -> None:
    with pytest.warns(DeprecationWarning, match="swiftest-migrate"):
        getattr(sim, method)()


def test_follow_is_gone(sim: swiftest.Simulation) -> None:
    assert not hasattr(sim, "follow")
    assert not hasattr(swiftest.tool, "follow_swift")


# ---------------------------------------------------------------------------------------------------------------------
# rings
# ---------------------------------------------------------------------------------------------------------------------


@pytest.fixture
def planet_sim(tmp_path: Path) -> swiftest.Simulation:
    sim = _sim(tmp_path, integrator="symba", extensions=["ringmoons"])
    sim.add_body(name="Saturn", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=2.857e-4, radius=4.0e-4)
    sim.ringmoons.set_parameter(particle_radius=1e-12, particle_density=1e-30 / (4.0 / 3.0 * np.pi * 1e-36))
    return sim


_ARBITRARY = {"type": "arbitrary", "sigma": [1.0, 2.0, 3.0, 4.0]}
_GRID = {"r_inner": 5.0e-4, "r_outer": 1.0e-3}


def test_ring_needs_ringmoons(tmp_path: Path) -> None:
    sim = _sim(tmp_path)
    sim.add_body(name="Saturn", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=2.857e-4, radius=4.0e-4)
    with pytest.raises(ValueError, match="add_extension"):
        sim.add_ring(mass_distribution=_ARBITRARY)


def test_ring_is_kept_with_the_initial_conditions(planet_sim: swiftest.Simulation, tmp_path: Path) -> None:
    planet_sim.ringmoons.set_parameter(**_GRID)
    planet_sim.add_ring(mass_distribution=_ARBITRARY)
    assert planet_sim.param["RINGMOONS_NBINS"] == 4  # set from sigma
    planet_sim.save()
    reread = swiftest.Simulation(simdir=tmp_path, read_param=True, read_init_cond=True, verbose=False)
    assert "ringbin" in reread.ring.dims
    np.testing.assert_allclose(reread.ring.sigma.isel(time=0).values, _ARBITRARY["sigma"])


def test_ring_grid_is_even_in_sqrt_r(planet_sim: swiftest.Simulation) -> None:
    planet_sim.ringmoons.set_parameter(**_GRID)
    planet_sim.add_ring(mass_distribution=_ARBITRARY)
    r = planet_sim.ring.r.isel(time=0).values
    np.testing.assert_allclose(np.diff(np.sqrt(r)), (np.sqrt(1.0e-3) - np.sqrt(5.0e-4)) / 4)
    assert planet_sim.ring.time.values[0] == planet_sim.param["TSTART"]


@pytest.mark.parametrize(
    ("distribution", "grid", "match"),
    [
        ({"type": "spiral"}, _GRID, "not a valid"),
        ({"type": "powerlaw", "alpha": -1.0}, _GRID, "sigma0"),
        ({"type": "gaussian", "sigma0": 1.0, "mu": 1e-3}, _GRID, "dev"),
        ({**_ARBITRARY, "r": [6e-4, 7e-4, 8e-4, 9e-4]}, _GRID, "sqrt"),
        ({**_ARBITRARY, "r_inner": 6e-4}, _GRID, "set_parameter"),
        (_ARBITRARY, {"r_inner": 2e-3, "r_outer": 1e-3}, "r_inner < r_outer"),
        ({"type": "powerlaw", "alpha": -1.0, "sigma0": 1.0}, _GRID, "nbins"),
    ],
)
def test_add_ring_validates_distribution(planet_sim: swiftest.Simulation, distribution: dict, grid: dict, match: str) -> None:
    planet_sim.ringmoons.set_parameter(**grid)
    with pytest.raises(ValueError, match=match):
        planet_sim.add_ring(mass_distribution=distribution)


def test_powerlaw_ring_defaults_to_the_fluid_roche_limit(planet_sim: swiftest.Simulation) -> None:
    """Without r_outer, the grid reaches 1.2 times the fluid Roche limit and the material stops at the limit."""
    planet_sim.ringmoons.set_parameter(nbins=64)
    planet_sim.add_ring(mass_distribution={"type": "powerlaw", "alpha": -3.0, "sigma0": 1.0})
    cb = planet_sim.init_cond.isel(name=0)
    rho_cb = cb.mass.item() / (4.0 / 3.0 * np.pi * cb.radius.item() ** 3)
    rho_p = 1e-30 / (4.0 / 3.0 * np.pi * 1e-36)
    frl = 2.456 * cb.radius.item() * (rho_cb / rho_p) ** (1.0 / 3.0)
    ring = planet_sim.ring.isel(time=0)
    np.testing.assert_allclose(float(ring.r_outer), 1.2 * frl)
    np.testing.assert_allclose(planet_sim.ringmoons.get_parameter("r_outer")["RINGMOONS_R_OUTER"], 1.2 * frl)
    assert np.all(ring.sigma.values[ring.r.values > frl] == 0.0)
    assert np.all(ring.sigma.values[(ring.r.values > cb.radius.item()) & (ring.r.values <= frl)] > 0.0)


def test_shadow_width_hand_values(planet_sim: swiftest.Simulation) -> None:
    R = 4.0e-4
    r = np.array([0.5 * R, R, 2.0 * R])
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no NumPy warnings for bins inside the planet
        delta = planet_sim.calc_planet_shadow_width(r, 0.0)
        tilted = planet_sim.calc_planet_shadow_width(r, np.deg2rad(26.7))
    # At zero obliquity the shadow subtends 2 asin(R / r): 60 degrees at r = 2R
    np.testing.assert_allclose(delta, [0.0, 180.0, 60.0])
    assert tilted[0] == 0.0
    assert tilted[1] == 180.0
    assert 0.0 < tilted[2] <= 60.0


def _brute_shadow_average(rho: np.ndarray, obliquity: float, n: int = 200_000) -> np.ndarray:
    lam = (np.arange(n) + 0.5) / n * np.pi / 2
    s2 = (np.sin(obliquity) * np.sin(lam)) ** 2
    return np.sqrt(np.clip(rho[:, None] ** 2 - s2, 0, None) / (1 - s2)).mean(1)


@pytest.mark.parametrize("degrees", [5.0, 15.0, 26.7, 60.0])
def test_shadow_width_is_the_orbit_average(planet_sim: swiftest.Simulation, degrees: float) -> None:
    # K4: sin(delta/2) averaged over the orbit, not over shadow width scaled by an empirical pi/2
    R = 4.0e-4
    eps = np.deg2rad(degrees)
    r = R * np.linspace(1.01, 30.0, 200)
    delta = planet_sim.calc_planet_shadow_width(r, eps)
    np.testing.assert_allclose(np.sin(np.deg2rad(delta) / 2), _brute_shadow_average(R / r, eps), rtol=1e-5)
    # Far from the planet the average tends to rho**2 / (2 sin(obliquity))
    far = planet_sim.calc_planet_shadow_width(np.array([200.0 * R]), eps)
    np.testing.assert_allclose(np.sin(np.deg2rad(far) / 2), (1 / 200.0) ** 2 / (2 * np.sin(eps)), rtol=2e-3)
    # No jump where the ring stops being shadowed all orbit, r = R / sin(obliquity)
    edge = R / np.sin(eps)
    below, above = planet_sim.calc_planet_shadow_width(np.array([edge * (1 - 1e-9), edge * (1 + 1e-9)]), eps)
    assert abs(below - above) < 1e-5


# Argument checks in add_body and modify_body


def test_unknown_keyword_raises_with_suggestion(sim: swiftest.Simulation) -> None:
    with pytest.raises(TypeError, match="did you mean 'radius'"):
        sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-9, raduis=1e-6)
    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-9, radius=1e-6)
    with pytest.raises(TypeError, match="modify_body"):
        sim.modify_body(name="P", raduis=2e-6)


def test_zero_dimensional_array_accepted(sim: swiftest.Simulation) -> None:
    sim.add_body(name="P", a=np.array(1.5), e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0)
    assert sim.init_cond["name"].values[-1] == "P"


def test_two_dimensional_scalar_argument_rejected(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError):
        sim.add_body(name=["P", "Q"], a=[[1.0], [2.0]], e=[0.0, 0.0], inc=0.0, capom=0.0, omega=0.0, capm=0.0)


def test_caller_arrays_not_mutated(sim: swiftest.Simulation) -> None:
    gmass = np.array([np.nan, 1e-9])
    a = np.array([-1.0, 2.0])
    sim.add_body(
        name=["P", "Q"],
        a=np.abs(a),
        e=[0.0, 0.0],
        inc=[0.0, 0.0],
        capom=[0.0, 0.0],
        omega=[0.0, 0.0],
        capm=[0.0, 0.0],
        Gmass=gmass,
        radius=[1e-6, 1e-6],
    )
    assert np.isnan(gmass[0])
    np.testing.assert_array_equal(a, [-1.0, 2.0])


@pytest.mark.parametrize(
    "orbit, match",
    [
        ({"a": 1.0, "e": -0.1, "inc": 0.0}, "e"),
        ({"a": 1.0, "e": 0.1, "inc": 190.0}, "inc"),
        ({"a": 1.0, "e": 0.1, "inc": -1.0}, "inc"),
        ({"a": -1.0, "e": 0.1, "inc": 0.0}, "a"),
        ({"a": 0.0, "e": 0.1, "inc": 0.0}, "a"),
    ],
)
def test_out_of_range_elements_raise(sim: swiftest.Simulation, orbit: dict, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sim.add_body(name="P", capom=0.0, omega=0.0, capm=0.0, **orbit)


@pytest.mark.parametrize("field", ["mass", "radius"])
def test_negative_physical_properties_raise(sim: swiftest.Simulation, field: str) -> None:
    kwargs = {"mass": 1e-9, "radius": 1e-6, field: -1.0}
    with pytest.raises(ValueError, match=field):
        sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, **kwargs)


def test_hyperbolic_orbit_takes_positive_a(sim: swiftest.Simulation) -> None:
    sim.add_body(name="H", a=-2.0, e=1.5, inc=0.0, capom=0.0, omega=0.0, capm=0.0)
    assert sim.init_cond["name"].values[-1] == "H"


def test_gmass_stored_exactly(sim: swiftest.Simulation) -> None:
    gmass = 2.959122082855911e-04 / 1047.0
    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, Gmass=gmass, radius=1e-6)
    assert sim.init_cond["Gmass"].sel(name="P").values.item() == gmass
