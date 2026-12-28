"""Exercise noncentral mesh gravity and directed equilibrium tides."""

import numpy as np
import pytest

import swiftest
from swiftest.shape import ShapeModel


def binary(path, *, outer=True, model="CONSTANT_Q", mesh=False, integrator="ias15", lag=None, radius=1000.0):
    sim = swiftest.Simulation(
        simdir=path,
        integrator=integrator,
        DU="m",
        MU="kg",
        TU="s",
        dt=1.0,
        tstop=100.0,
        istep_out=20,
        general_relativity=False,
        rotation=True,
        compute_conservation_values=True,
        tides=not mesh,
        tide_model=model,
        verbose=False,
    )
    origin = np.array([1e7, 0.0, 0.0]) if outer else np.zeros(3)
    speed = np.array([0.0, np.sqrt(10.0), 0.0]) if outer else np.zeros(3)
    if outer:
        sim.add_body(name="Star", Gmass=1e8, radius=1e4, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    props = {"radius": 300.0, "Ip": [0.4] * 3, "k2": 0.3}
    if mesh:
        props = {
            "shape": ShapeModel.from_ellipsoid(600, 460, 380, unit="m", subdivisions=2),
            "shape_gravity": True,
            "shape_lmax": 4,
        }
    sim.add_body(name="Planet", Gmass=1e6, rh=origin, vh=speed, rot=[0.0, 0.0, 6.0], **props)
    sim.add_body(
        name="Moon", Gmass=1e3, radius=10.0, rh=origin + [radius, 0.0, 0.0], vh=speed + [0.0, np.sqrt(1.001e6 / radius), 0.0]
    )
    if lag:
        sim.set_tidal_pairs({("Planet", "Moon"): lag})
    return sim


@pytest.mark.parametrize(("model", "lag"), [("CONSTANT_Q", 10.0), ("CONSTANT_TIME_LAG", 1.0)])
def test_orbital_tides(tmp_path, model, lag):
    changes = []
    for outer in [False, True]:
        sim = binary(tmp_path / str(outer), outer=outer, model=model, lag=lag)
        sim.run()
        data = sim.to_xarray("data")
        spin = data.rot.sel(name="Planet").values[:, 2]
        changes.append(spin[-1] - spin[0])
        assert changes[-1] < 0
        assert sim.ledger[sim.ledger.name == "tides"].E[-1] < 0
    assert changes[1] == pytest.approx(changes[0], rel=1e-6)
    restart = swiftest.Simulation(simdir=tmp_path / "True", read_data=True, verbose=False)
    restart.run(restart_from=2)
    np.testing.assert_allclose(restart.to_xarray("data").rot.sel(name="Planet").values[:, 2], spin, atol=1e-11, rtol=0)


@pytest.mark.parametrize("radius", [790.0, 1040.0, 1400.0])
def test_orbital_mesh(tmp_path, radius):
    orbits = []
    for outer in [False, True]:
        sim = binary(tmp_path / str(outer), outer=outer, mesh=True, radius=radius)
        sim.run()
        data = sim.to_xarray("data")
        energy = sim.to_xarray().TE.values
        np.testing.assert_allclose(energy, energy[0], rtol=1e-9)
        orbits.append(data.rh.sel(name="Moon").values - (data.rh.sel(name="Planet").values if outer else 0))
    np.testing.assert_allclose(orbits[1], orbits[0], rtol=0, atol=1e-4)


def test_tide_selection(tmp_path):
    sim = binary(tmp_path)
    for pair, value in [
        (("Planet", "Planet"), 1),
        (("Planet", "Unknown"), 1),
        (("Moon", "Planet"), 1),
        (("Planet", "Moon"), 0),
        (("Planet", "Moon"), np.inf),
    ]:
        with pytest.raises(ValueError):
            sim.set_tidal_pairs({pair: value})
    sim.set_tidal_pairs({("Planet", "Moon"): 10, ("Planet", "Star"): 30})
    path = tmp_path / sim.param["TIDE_PAIRS_FILE"]
    np.testing.assert_array_equal(np.loadtxt(path, skiprows=1), [[1, 2, 10], [1, 0, 30]])
    sim.set_tidal_pairs(None)
    assert not sim.param["TIDE_PAIRS_FILE"]
