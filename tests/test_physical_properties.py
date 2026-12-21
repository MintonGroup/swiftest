"""Verify the catalog independently of Horizons and round-trip dormant gravity fields."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

import swiftest
from swiftest import init_cond


def test_catalog_physical_values():
    earth = swiftest.get_physical_properties("Earth")
    moon = swiftest.get_physical_properties(301)
    system = swiftest.get_physical_properties(3)
    assert system.primary_id == "399"
    assert system.gm == pytest.approx(earth.gm + moon.gm, rel=1e-12)
    assert earth.mass == pytest.approx(earth.gm / swiftest.GC)
    assert earth.sources["j2"]["url"].startswith("https://")
    assert moon.gravity_radius == 1738000
    assert moon.j2 == pytest.approx(2.03223560871e-4)
    assert moon.j4 == pytest.approx(-9.70434253277103e-6)
    assert swiftest.get_physical_properties("Vesta").j2 == pytest.approx(0.0710609, rel=1e-5)
    assert swiftest.get_physical_properties(10).name == "Sun"
    assert swiftest.get_physical_properties("(10)").name == "Hygiea"
    assert swiftest.get_physical_properties("Pallas").gm_sigma > 0
    assert swiftest.get_physical_properties("Makemake").gm is None
    assert swiftest.get_physical_properties("Sedna").mean_radius > 0

    jupiter = swiftest.get_physical_properties("Jupiter")
    j2r2, j4r4 = jupiter.zonal_moments()
    clm = jupiter.spherical_harmonics()
    assert jupiter.gravity_radius != jupiter.mean_radius
    assert clm[0, 2, 0] == pytest.approx(-j2r2 / (np.sqrt(5) * jupiter.mean_radius**2))
    assert clm[0, 4, 0] == pytest.approx(-j4r4 / (3 * jupiter.mean_radius**4))
    assert system.zonal_moments()[0] * system.gm == pytest.approx(earth.zonal_moments()[0] * earth.gm)
    ip = earth.principal_moments()
    np.testing.assert_allclose(system.principal_moments() * system.gm, ip * earth.gm)
    assert (ip[2] - ip[:2].mean()) / ip[2] == pytest.approx(earth.dynamical_ellipticity)
    assert swiftest.get_physical_properties("Venus").rotation_vector("2000-01-01")[2] < 0


def test_horizons_provides_states_only(monkeypatch):
    queried = []
    vectors = {"x": [1], "y": [0], "z": [0], "vx": [0], "vy": [0.0172], "vz": [0]}

    def query(target, epoch, *, vectors_only, **kwargs):
        assert vectors_only
        queried.append((target, epoch))
        return SimpleNamespace(vectors=lambda: vectors), [target], ["Resolved target"]

    monkeypatch.setattr(init_cond, "horizons_query", query)
    epoch = "2000-01-01"
    earth = init_cond.get_solar_system_body("Earth", ephemerides_start_date=epoch)
    center = init_cond.get_solar_system_body("Earth", ephemeris_id="399", ephemerides_start_date=epoch)
    pluto = init_cond.get_solar_system_body("Pluto", ephemerides_start_date=epoch, gravity_model="shtools")
    assert queried == [("3", epoch), ("399", epoch), ("9", epoch)]
    assert earth["Gmass"] == swiftest.get_physical_properties(3).gm
    assert center["Gmass"] == swiftest.get_physical_properties("Earth").gm
    assert pluto["Gmass"] == swiftest.get_physical_properties(9).gm
    assert np.isfinite(earth["rhill"])
    with pytest.warns(UserWarning, match="catalogue has no mass for Unknown"):
        assert init_cond.get_solar_system_body("Unknown")["Gmass"] is None
    # The Horizons header parser is retired: asking for it warns, and the body still has no physical properties
    with pytest.warns(FutureWarning, match="horizons_physical_fallback is retired"), pytest.warns(UserWarning):
        assert init_cond.get_solar_system_body("Unknown", horizons_physical_fallback=True)["Gmass"] is None


def test_catalogue_states_need_no_network(monkeypatch):
    """At MBCL, a catalogued body relative to a catalogued central body comes from the catalogue's states."""

    def forbidden(*args, **kwargs):
        pytest.fail("A catalogued body at MBCL should not query Horizons")

    monkeypatch.setattr(init_cond, "horizons_query", forbidden)
    epoch = swiftest.constants.MINTON_BCL
    sun = swiftest.get_catalogue_state("Sun", epoch)
    for name, ident in [("Jupiter", "5"), ("Eris", "Eris")]:
        body = init_cond.get_solar_system_body(name, ephemerides_start_date=epoch)
        state = swiftest.get_catalogue_state(ident, epoch)
        np.testing.assert_array_equal(body["rh"], state.rb - sun.rb)
        np.testing.assert_array_equal(body["vh"], state.vb - sun.vb)
    # Relative to another central body (here Jupiter's system barycenter, as include_moons=None resolves it): the
    # difference of the two barycentric states
    io = init_cond.get_solar_system_body("Io", central_body_name="Jupiter", ephemerides_start_date=epoch)
    expected = swiftest.get_catalogue_state("Io", epoch).rb - swiftest.get_catalogue_state("5", epoch).rb
    np.testing.assert_allclose(io["rh"], expected, rtol=1e-12)
    # Another epoch, or a Horizons keyword, goes to Horizons
    with pytest.raises(pytest.fail.Exception):
        init_cond.get_solar_system_body("Jupiter", ephemerides_start_date="2000-01-01")
    with pytest.raises(pytest.fail.Exception):
        init_cond.get_solar_system_body("Jupiter", ephemerides_start_date=epoch, refplane="earth")


def test_largest_asteroids(monkeypatch):
    """The ten most massive asteroids, with sources, and (52) Europa kept apart from Jupiter's moon (#269)."""
    largest = ["Ceres", "Vesta", "Pallas", "Hygiea", "Interamnia", "Eunomia", "Juno", "Davida", "Psyche", "Europa"]
    entries = [swiftest.get_physical_properties(name, small_body=True) for name in largest]
    assert [entry.gm for entry in entries] == sorted((entry.gm for entry in entries), reverse=True)
    for entry in entries:
        assert entry.id == str(2000000 + int(entry.designation))
        assert entry.gm_sigma > 0 and entry.mean_radius > 0
        assert entry.sources["gm"]["url"].startswith("https://doi.org/")
    for name in ["Euphrosyne", "Sylvia", "Cybele"]:
        assert swiftest.get_physical_properties(name).gm < entries[-1].gm
    # Vernazza et al. (2021) Table 1, and Farnocchia et al. (2024) for Psyche
    assert swiftest.get_physical_properties("(704)").mass == pytest.approx(35.2e18)
    assert swiftest.get_physical_properties("Psyche").mass == pytest.approx(2.399e19, rel=1e-3)

    assert swiftest.get_physical_properties("Europa").id == "502"
    for key in ["(52)", "52 Europa"]:
        assert swiftest.get_physical_properties(key).id == "2000052"
    assert swiftest.get_physical_properties("52", small_body=True).id == "2000052"
    assert swiftest.get_physical_properties("Io", small_body=True) is None

    def forbidden(*args, **kwargs):
        pytest.fail("A catalogued body at MBCL should not query Horizons")

    monkeypatch.setattr(init_cond, "horizons_query", forbidden)
    asteroid = init_cond.get_solar_system_body("Europa", id_type="smallbody")
    moon = init_cond.get_solar_system_body("Europa")
    assert asteroid["Gmass"] == swiftest.get_physical_properties("(52)").gm
    assert moon["Gmass"] == swiftest.get_physical_properties(502).gm
    assert np.linalg.norm(asteroid["rh"] - moon["rh"]) > 1e11


def test_catalogue_states_match_horizons():
    """The catalogue's heliocentric states are what Horizons gives relative to the Sun at MBCL (recorded responses)."""
    epoch = swiftest.constants.MINTON_BCL
    sun = swiftest.get_catalogue_state("Sun", epoch)
    for ident in ["599", "301", "2000001"]:
        jpl, _, _ = init_cond.horizons_query(ident, epoch, vectors_only=True)
        table = init_cond._horizons_vectors(jpl)
        rh = np.array([table[k][0] for k in ("x", "y", "z")], dtype=float) * swiftest.constants.AU2M
        vh = np.array([table[k][0] for k in ("vx", "vy", "vz")], dtype=float) * swiftest.constants.AU2M / swiftest.constants.JD2S
        state = swiftest.get_catalogue_state(ident, epoch)
        # The catalogue stores the heliocentric state plus the Sun's, so taking the Sun's back out loses only rounding
        np.testing.assert_allclose(state.rb - sun.rb, rh, rtol=1e-14, atol=1e-3)
        np.testing.assert_allclose(state.vb - sun.vb, vh, rtol=1e-14, atol=1e-12)


@pytest.mark.parametrize("model", ["zonal", "shtools"])
def test_dormant_gravity_field_promotes_on_reload(tmp_path, model):
    sim = swiftest.Simulation(simdir=tmp_path, integrator="whm", rotation=True, verbose=False)
    sim.add_solar_system_body("Sun")
    gravity = swiftest.get_physical_properties("Jupiter")
    clm = gravity.spherical_harmonics()
    field = {"j2rp2": 2e-6, "j4rp4": -3e-9} if model == "zonal" else {"c_lm": clm}
    sim.add_body(name="Secondary", a=2.0, mass=1e-4, radius=0.01, rot=[0, 0, 100], **field)
    sim.run(tstop=0.2, dt=0.01, istep_out=20, dump_cadence=0)

    # The input sidecar contains the secondary's field while the native solver
    # sees only the Sun's field. Loading a frame in Python preserves both.
    with (tmp_path / "init_cond.swiftest" / "body_gravity.json").open() as stream:
        assert set(json.load(stream)["1"]) == field.keys()
    reloaded = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    secondary = reloaded.to_xarray().sel(name="Secondary")
    for key, value in field.items():
        np.testing.assert_allclose(secondary[key], value)

    if model == "shtools":
        reloaded.remove_body(name="Sun")
    else:
        reloaded.modify_body(name="Secondary", mass=1.1)
    reloaded.save()
    with swiftest.SwiftestArrowStore(tmp_path / "init_cond.swiftest") as store:
        assert store.bodies.name[0] == "Secondary"
        if model == "shtools":
            np.testing.assert_allclose(store.c_lm, clm)
        else:
            assert store.frames.cb.j2rp2[0] == pytest.approx(field["j2rp2"])
            assert store.frames.cb.j4rp4[0] == pytest.approx(field["j4rp4"])


def test_catalog_gravity_representations_agree(tmp_path):
    sun = swiftest.get_physical_properties("Sun")
    clm = sun.spherical_harmonics()
    j2r2, j4r4 = sun.zonal_moments()
    assert clm[0, 2, 0] != 0
    assert j2r2 != 0 and j4r4 != 0

    def run(model):
        sim = swiftest.Simulation(simdir=tmp_path / model, integrator="whm", verbose=False)
        sim.add_solar_system_body("Sun", gravity_model=model)
        sim.add_body(name="Probe", a=0.015, e=0.2, inc=30)
        sim.run(tstop=0.01, dt=0.00005, istep_out=20, dump_cadence=0)
        return sim.to_xarray().sel(name="Probe").rh.values

    np.testing.assert_allclose(run("shtools"), run("j2j4"), rtol=1e-11, atol=1e-13)


@pytest.mark.parametrize("name, primary_id, system_id", [("Earth", "399", "3"), ("Pluto", "999", "9"), ("Jupiter", "599", "5")])
def test_include_moons(tmp_path, monkeypatch, name, primary_id, system_id):
    states = {primary_id: 1.001, system_id: 1.0}

    def query(target, epoch, **kwargs):
        x = states[str(target)]
        vectors = {"x": [x], "y": [0], "z": [0], "vx": [0], "vy": [0.0172], "vz": [0]}
        return SimpleNamespace(vectors=lambda: vectors), [str(target)], [name]

    monkeypatch.setattr(init_cond, "horizons_query", query)
    primary = swiftest.get_physical_properties(primary_id)
    system = swiftest.get_physical_properties(system_id)
    for include_moons, entry in ((False, primary), (True, system)):
        sim = swiftest.Simulation(simdir=tmp_path / str(include_moons), rotation=True, verbose=False)
        sim.add_solar_system_body(["Sun", name], include_moons=include_moons, date="2000-01-01")
        body = sim.init_cond.sel(name=name)
        np.testing.assert_allclose(body.Gmass, entry.gm * sim.M2DU**3 / sim.S2TU**2)
        assert body.rh.values[0, 0] == pytest.approx(states[entry.id])
        ip = body.Ip.values.squeeze()
        assert ip[2] == pytest.approx(entry.principal_moments()[2])
        if include_moons:
            assert ip[0] < entry.principal_moments()[0]
        else:
            np.testing.assert_allclose(ip, primary.principal_moments())

    sim = swiftest.Simulation(simdir=tmp_path / "central", verbose=False)
    sim.add_solar_system_body(name, date="2000-01-01")
    assert sim.init_cond.id.item() == 0
    np.testing.assert_allclose(sim.init_cond.Gmass, primary.gm * sim.M2DU**3 / sim.S2TU**2)
    np.testing.assert_allclose(sim.init_cond.Ip.values.squeeze(), primary.principal_moments())
    np.testing.assert_allclose(sim.init_cond.rh, 0)


@pytest.mark.parametrize(
    "planet, periods, tilts, expected",
    [
        ("Jupiter", 11.86, 3.13, 2.45),
        ("Saturn", 29.46, 26.73, 0.78),
        ("Uranus", 84.02, 97.77, 0.045),
        ("Neptune", 164.8, 28.32, 0.012),
    ],
)
def test_outer_planet_precession_rates(planet, periods, tilts, expected):
    system = swiftest.get_physical_properties(f"{planet} system barycenter")
    sun = swiftest.get_physical_properties("Sun")
    n = 2 * np.pi / (periods * swiftest.YR2S)
    a = ((sun.gm + system.gm) / n**2) ** (1 / 3)
    tilt = np.deg2rad(tilts)
    omega = 2 * np.pi / system.rotation_period
    spin = np.rad2deg(omega) * np.array([np.sin(tilt), 0, np.cos(tilt)])
    ip = system.spin_precession_moments(np.array([a, 0, 0]), np.array([0, n * a, 0]), sun.gm, spin)
    ellipticity = 1 - ip[0] / ip[2]
    alpha = 1.5 * n**2 / omega * ellipticity
    assert np.rad2deg(alpha) * 3600 * swiftest.YR2S == pytest.approx(expected, rel=0.08)


def test_explicit_moon_and_central_alias(tmp_path, monkeypatch):
    queried = []
    positions = {"5": 5.0, "599": 5.001, "501": 5.004}

    def query(target, epoch, **kwargs):
        target = "501" if target == "Io" else str(target)
        queried.append(target)
        vectors = {"x": [positions[target]], "y": [0], "z": [0], "vx": [0], "vy": [0.007], "vz": [0]}
        return SimpleNamespace(vectors=lambda: vectors), [target], [target]

    monkeypatch.setattr(init_cond, "horizons_query", query)
    sim = swiftest.Simulation(simdir=tmp_path / "planetocentric", verbose=False)
    # A date other than MBCL, whose states are in the catalogue, so that the states come from Horizons
    sim.add_solar_system_body("Primary", ephemeris_id=599, date="2000-01-01")
    sim.add_solar_system_body("Io", date="2000-01-01")
    assert queried[-2:] == ["501", "599"]
    assert sim.init_cond.sel(name="Io").rh.values[0, 0] == pytest.approx(0.003)

    sim = swiftest.Simulation(simdir=tmp_path / "combined", verbose=False)
    with pytest.raises(ValueError, match="overlaps"):
        sim.add_solar_system_body(["Sun", "Jupiter", "Io"])
