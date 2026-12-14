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

    def forbidden(*args, **kwargs):
        pytest.fail("Cataloged bodies should never scrape the Horizons header")

    monkeypatch.setattr(init_cond, "horizons_query", query)
    monkeypatch.setattr(init_cond, "_read_horizons_physical", forbidden)
    epoch = "2000-01-01"
    earth = init_cond.get_solar_system_body("Earth", ephemerides_start_date=epoch)
    center = init_cond.get_solar_system_body("Earth", ephemeris_id="399", ephemerides_start_date=epoch)
    pluto = init_cond.get_solar_system_body("Pluto", ephemerides_start_date=epoch, gravity_model="shtools")
    assert queried == [("3", epoch), ("399", epoch), ("9", epoch)]
    assert earth["Gmass"] == swiftest.get_physical_properties(3).gm
    assert center["Gmass"] == swiftest.get_physical_properties("Earth").gm
    assert pluto["Gmass"] == swiftest.get_physical_properties(9).gm
    assert np.isfinite(earth["rhill"])
    with pytest.warns(UserWarning, match="No physical GM"):
        assert init_cond.get_solar_system_body("Unknown")["Gmass"] is None
    monkeypatch.setattr(
        init_cond,
        "_read_horizons_physical",
        lambda *args, **kwargs: {"Gmass": 1e10, "radius": 1000, "rot": np.zeros(3)},
    )
    fallback = init_cond.get_solar_system_body("Unknown", horizons_physical_fallback=True)
    assert fallback["Gmass"] == 1e10
    assert fallback["radius"] == 1000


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
        reloaded.modify_body(name="Secondary", mass=1.1, framenum=0)
    reloaded.save(framenum=0)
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
