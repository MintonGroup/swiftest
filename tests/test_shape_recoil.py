"""Shared facet calculation for spin YORP and binary YORP."""

import numpy as np
import pytest
import yaml
from scipy.constants import c

import swiftest
from swiftest.shape import ShapeModel


def rock():
    mesh = ShapeModel.from_ellipsoid(12, 10, 8, unit="m", subdivisions=1)
    vertices = mesh.vertices * np.random.default_rng(289).uniform(0.84, 1.16, (mesh.nvert, 1))
    return ShapeModel(vertices, mesh.faces, unit="m").centered()


def test_shared_recoil():
    mesh = rock()
    y, b = mesh.recoil_tables([0, 35, 90, 145, 180])
    np.testing.assert_allclose(y[1, 1:], mesh.yorp_coefficients(35))
    np.testing.assert_allclose(b[1, 1:], mesh.byorp_coefficients(35))
    for table in (y, b):
        np.testing.assert_allclose(table[:, 1], table[::-1, 1], atol=1e-14)
        np.testing.assert_allclose(table[:, 2], -table[::-1, 2], atol=1e-14)
        assert np.all(abs(table[1, 1:]) > 1e-6)
    flipped = mesh.rotated(np.diag([-1.0, -1.0, 1.0]))
    np.testing.assert_allclose(flipped.yorp_coefficients(35), y[1, 1:], atol=1e-14)
    np.testing.assert_allclose(flipped.byorp_coefficients(35), -b[1, 1:], atol=1e-14)
    moved = ShapeModel(7 * mesh.vertices + [11.0, -21.0, 4.0], mesh.faces)
    np.testing.assert_allclose(moved.yorp_coefficients(35), y[1, 1:], atol=1e-14)
    zero = ShapeModel.from_ellipsoid(12, 10, 8, subdivisions=2)
    np.testing.assert_allclose(zero.yorp_coefficients(35), 0.0, atol=1e-14)


def test_spin_torque_against_direct_illumination():
    mesh = rock()
    # Average explicit day-side forces over solar longitude and rotate every facet lever arm to inertial axes.
    i = np.radians(37)
    lon = np.arange(4096) * 2 * np.pi / 4096
    sun = np.stack([np.cos(lon), np.sin(lon) * np.cos(i), np.sin(lon) * np.sin(i)])
    values = []
    for f in np.arange(36) * np.pi / 18:
        cp, sp = np.cos(f), np.sin(f)
        a, b, d = (mesh.vertices[mesh.faces] @ np.array([[cp, sp, 0], [-sp, cp, 0], [0, 0, 1]])).transpose(1, 0, 2)
        av = np.cross(b - a, d - a) / 2
        area = np.linalg.norm(av, axis=1)
        incidence = np.maximum(0.0, (av / area[:, None]) @ sun).mean(axis=1)
        torque = np.cross((a + b + d) / 3, -av * incidence[:, None]).sum(axis=0)
        values.append(torque[[2, 1]])
    np.testing.assert_allclose(mesh.yorp_coefficients(37, nphase=36), np.mean(values, axis=0) / mesh.radius**3, atol=1e-7)


def satellite(path, integrator="whm", mesh=None, light=1.0):
    n = 1e-3
    period = 2 * np.pi / n
    sim = swiftest.Simulation(
        simdir=path,
        integrator=integrator,
        DU="m",
        TU="s",
        MU="kg",
        rotation=True,
        dt=period / 256,
        tstop=period,
        istep_out=32,
        general_relativity=False,
        verbose=False,
    )
    sim.add_body(name="Primary", Gmass=1.0e6 - 1, radius=100, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    props = {"Ip": [0.4] * 3, "radius": 10.0, "attitude": [1.0, 0.0, 0.0, 0.0]} if mesh is None else {"shape": mesh}
    sim.add_body(name="Moon", Gmass=1.0, rh=[1e4, 0.0, 0.0], vh=[0.0, 10.0, 0.0], rot=[0.0, 0.0, np.degrees(n)], **props)
    distance = 1e10
    tilt = np.radians(35.0)
    speed = np.sqrt((1e12 + 1e6) / distance)
    child = sim.add_external_perturbers(
        host_rh=[distance, 0.0, 0.0], host_vh=[0.0, speed * np.cos(tilt), speed * np.sin(tilt)], step_multiplier=1, verbose=False
    )
    lum = light * 4 * np.pi * distance**2 * c * 1e-6 / (sim.GU * 100)
    child.add_body(name="Sun", Gmass=1e12, radius=1e5, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], luminosity=lum)
    return sim


@pytest.mark.parametrize("integrator", ["whm", "ias15", "helio", "symba", "rmvs", "tu4"])
def test_byorp_rates(tmp_path, integrator):
    sim = satellite(tmp_path, integrator)
    table = rock().recoil_tables()[1]
    bt, bi = table[7, 1:]
    sim.set_byorp_tables({"Moon": table})
    sim.run()
    body = sim.to_xarray("data").sel(name="Moon")
    r, v = body.rh.values[-1], body.vh.values[-1]
    h = np.cross(r, v)
    period = 2 * np.pi / 1e-3
    np.testing.assert_allclose(body.a.values[-1] - 1e4, 2 * bt * 1e-6 * period / 1e-3, rtol=1e-3)
    np.testing.assert_allclose(h[1] / h[2], bi * 1e-6 * period / 10, rtol=1e-3)


def test_simulation_tables(tmp_path):
    sim = satellite(tmp_path, mesh=rock())
    sim.set_shape_recoil("Moon", yorp=True, byorp=True, efficiency=2 / 3)
    sim.run()
    assert {"yorp", "byorp"}.issubset(set(sim.ledger.name.to_list()))
    for name in ("yorp", "byorp"):
        assert np.any(np.asarray(sim.ledger[sim.ledger.name == name].E) != 0)
    original = sim.to_xarray("data").vh.values.copy()
    restart = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert restart.param["BYORP_FILE"] == "byorp.python.in"
    restart.run(restart_from=4)
    np.testing.assert_allclose(restart.to_xarray("data").vh.values, original, atol=1e-13, rtol=1e-13)


def test_orbital_torque_emerges_from_facet_forces():
    """No BYORP coefficient, thermal lag or tidal torque enters the direct force sum."""
    mesh = rock()
    angle = np.arange(8192) * (2 * np.pi / 8192)
    # In a coplanar system the Sun sweeps a full circle in the body frame over the annual average.
    force, torque = mesh.radiation_recoil(np.column_stack((np.cos(angle), np.sin(angle), np.zeros_like(angle))))
    mean_force = force.mean(axis=0)
    mean_spin = torque[:, 2].mean()
    assert abs(mean_spin) > 1e-6
    np.testing.assert_allclose(mean_spin, mesh.yorp_coefficients(0)[0], atol=1e-7)

    # For a circular orbit the arm in the rotating frame is (cos psi, -sin psi, 0) in units of a.
    def orbital_torque(psi):
        return np.mean(np.cos(psi) * mean_force[1] + np.sin(psi) * mean_force[0])

    sync = orbital_torque(0.0)
    assert abs(sync) > 1e-6
    np.testing.assert_allclose(sync, mesh.byorp_coefficients(0)[0], atol=1e-7)
    np.testing.assert_allclose(orbital_torque(np.pi), -sync, atol=1e-14)
    np.testing.assert_allclose(orbital_torque(angle), 0.0, atol=1e-14)


def test_byorp_input_checks(tmp_path):
    sim = satellite(tmp_path, light=0)
    table = rock().recoil_tables()[1]
    with pytest.raises(ValueError, match="massive secondary"):
        sim.set_byorp_tables({"Primary": table})
    sim.set_byorp_tables({"Moon": table})
    with pytest.raises(ValueError, match="light source"):
        sim.run()
    sim.set_byorp_tables(None)
    assert not sim.param["BYORP"]
    sim.modify_body(name="Moon", byorp_accel=1.0e-7)
    with pytest.raises(ValueError, match="byorp_accel"):
        sim.set_byorp_tables({"Moon": table})


def illuminated(path, integrator="whm", gamma=0.0, spin=0.0, steps=1, dt=0.1, pressure=1e4, mesh=None, **kwargs):
    sim = swiftest.Simulation(
        simdir=path,
        integrator=integrator,
        DU="m",
        TU="s",
        MU="kg",
        rotation=True,
        dt=dt,
        tstop=steps * dt,
        istep_out=max(1, steps // 4),
        general_relativity=False,
        verbose=False,
        **kwargs,
    )
    sim.add_body(
        name="Star", Gmass=1e12, radius=1e4, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], luminosity=4 * np.pi * 1e18 * c * pressure
    )
    sim.add_body(
        name="Rock",
        mass=1e10,
        shape=rock() if mesh is None else mesh,
        rh=[1e9, 0.0, 0.0],
        vh=[0.0, np.sqrt(1000.0), 0.0],
        rot=[0.0, 0.0, spin],
        gamma=gamma,
        emissivity=0.9,
        albedo=0.1,
    )
    sim.run()
    return sim


@pytest.mark.parametrize("integrator", ["whm", "ias15", "helio", "symba", "rmvs", "tu4"])
def test_automatic_photon_impulse(tmp_path, integrator):
    sim = illuminated(tmp_path, integrator, facet_self_interaction="SHADOW")
    assert "facet_radiation" in sim.ledger.name.to_list()
    body = sim.to_xarray("data").sel(name="Rock")
    mesh = sim.shapes[1].mesh
    a, b, d = mesh.vertices[mesh.faces].transpose(1, 0, 2)
    av = np.cross(b - a, d - a) / 2
    sun = np.array([-1.0, 0, 0])
    # Direct absorption and Lambertian emission. All sun-facing centroids are visible at this orientation.
    df = -np.maximum(av @ sun, 0)[:, None] * (sun + 2 / 3 * av / np.linalg.norm(av, axis=1)[:, None])
    impulse = df * 1e4 * 0.1 / 1e10
    dv = body.vh.values[-1] - body.vh.values[0]
    np.testing.assert_allclose(dv + [1e-7, 0, 0], impulse.sum(axis=0), atol=1e-12)
    ip = sim.init_cond.sel(name="Rock").Ip.values.reshape(3)
    dw = np.cross((a + b + d) / 3, impulse).sum(axis=0) / ip / mesh.radius**2
    np.testing.assert_allclose(np.radians(body.rot.values[-1]), dw, atol=1e-13)


def test_emergent_byorp(tmp_path):
    drift = []
    for i, (rate, phase) in enumerate([(1, 0), (1, 1), (2, 0)]):
        sim = satellite(tmp_path / str(i), mesh=rock(), light=1e-4)
        sim.set_parameter(dt=2 * np.pi / 1e-3 / 1024, istep_out=1024)
        # Equal principal moments isolate the radiative drift from gravitational spin-orbit exchange.
        sim.modify_body(
            name="Moon", Ip=[0.4] * 3, rot=[0.0, 0.0, np.degrees(1e-3 * rate)], attitude=[1.0 - phase, 0.0, 0.0, float(phase)]
        )
        sim.run()
        assert not sim.param["BYORP"] and not sim.param["YORP"]
        body = sim.to_xarray("data").sel(name="Moon")
        drift.append(body.a.values[-1] - body.a.values[0])
    assert drift[0] > 1e-5
    assert drift[1] == pytest.approx(-drift[0], rel=0.01)
    assert abs(drift[2]) < 0.01 * drift[0]


def test_facet_conduction(tmp_path):
    for sign in (1, -1):
        path = tmp_path / str(sign)
        sim = illuminated(path, gamma=250, spin=sign * 0.36, dt=5, steps=1000, pressure=4.5e-6)
        ledger = sim.ledger
        assert sign * ledger[ledger.name == "facet_radiation"].E[-1] > 0
        original = sim.to_xarray("data").rot.values.copy()
        restart = swiftest.Simulation(simdir=path, read_data=True, verbose=False)
        restart.run(restart_from=2)
        np.testing.assert_allclose(restart.to_xarray("data").rot.values, original, atol=1e-16, rtol=1e-14)


def test_facet_selection(tmp_path):
    disabled = illuminated(tmp_path / "off", facet_radiation=False)
    assert "facet_radiation" not in disabled.ledger.name.to_list()
    first = illuminated(tmp_path / "auto")
    second = illuminated(tmp_path / "mixed", radiation=True, yarkovsky=True)
    for key in ("rot", "vh"):
        np.testing.assert_allclose(first.to_xarray("data")[key], second.to_xarray("data")[key], atol=1e-14, rtol=1e-14)


def test_concave_self_shadow(tmp_path):
    base = ShapeModel.from_ellipsoid(12, 10, 8, unit="m", subdivisions=1)
    vertices = base.vertices * np.random.default_rng(9).uniform(0.3, 1.7, (base.nvert, 1))
    sim = illuminated(tmp_path, mesh=ShapeModel(vertices, base.faces, unit="m"), facet_self_interaction="SHADOW")
    mesh = sim.shapes[1].mesh
    a, b, d = mesh.vertices[mesh.faces].transpose(1, 0, 2)
    av = np.cross(b - a, d - a) / 2
    # Project onto the yz plane and independently test which triangles cover each centroid from -x.
    centers = (a + b + d) / 3
    basis = np.stack([b[:, 1:] - a[:, 1:], d[:, 1:] - a[:, 1:]], axis=-1)
    weights = np.einsum("ijk,ilk->ilj", np.linalg.inv(basis), centers[None, :, 1:] - a[:, None, 1:])
    u, v = weights.transpose(2, 0, 1)
    depth = a[:, 0, None] + u * (b - a)[:, 0, None] + v * (d - a)[:, 0, None]
    blocked = ((u > 0) & (v > 0) & (u + v < 1) & (depth < centers[:, 0] - 1e-9)).any(axis=0)
    assert np.any(blocked & (av[:, 0] < 0))
    normal = av / np.linalg.norm(av, axis=1)[:, None]
    df = np.minimum(av[:, 0], 0)[:, None] * ([-1.0, 0.0, 0.0] + 2 / 3 * normal)
    body = sim.to_xarray("data").sel(name="Rock")
    dv = body.vh.values[-1] - body.vh.values[0]
    np.testing.assert_allclose(dv + [1e-7, 0.0, 0.0], df[~blocked].sum(axis=0) * 1e-7, atol=1e-12)


@pytest.mark.parametrize("integrator", ["whm", "ias15"])
def test_illuminated_central_mesh(tmp_path, integrator):
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator=integrator,
        DU="m",
        TU="s",
        MU="kg",
        rotation=True,
        dt=1.0,
        tstop=10.0,
        istep_out=5,
        general_relativity=False,
        verbose=False,
    )
    sim.add_body(
        name="Primary",
        Gmass=1.0,
        shape=rock(),
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=[0.0, 0.0, 0.0],
        gamma=250.0,
        albedo=0.1,
        emissivity=0.9,
    )
    sim.add_body(name="Tracer", rh=[1e3, 0.0, 0.0], vh=[0.0, np.sqrt(0.001), 0.0])
    child = sim.add_external_perturbers(host_rh=[1e10, 0.0, 0.0], host_vh=[0.0, 10.0, 0.0], step_multiplier=1, verbose=False)
    child.add_body(
        name="Sun", Gmass=1e12, radius=1e5, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], luminosity=4 * np.pi * 1e20 * c * 1e-4
    )
    sim.run()
    body = sim.to_xarray("data").sel(name="Primary")
    assert np.linalg.norm(body.rot.values[-1]) > 1e-12
    assert sim.ledger[sim.ledger.name == "facet_radiation"].E[-1] > 0


@pytest.mark.parametrize(("pressure", "given"), [(1e4, None), (0.0, True)])
def test_solver_reads_facet_radiation_as_python_does(tmp_path, pressure, given):
    """
    FACET_RADIATION asks for photon forces on the meshes wherever they apply, in the solver as in Python, so the
    parameter file runs the same from either: left out, it is on for a lit mesh, and asked for with no light to apply,
    it is off rather than an error.
    """
    sim = illuminated(tmp_path, pressure=pressure, steps=4)
    lit = pressure > 0
    assert ("facet_radiation" in sim.ledger.name.to_list()) == lit
    data = sim.to_xarray("data")
    expected = {key: data[key].values.copy() for key in ("rot", "vh")}

    param_file = sim.simdir / sim.param_file
    text = param_file.read_text()
    assert yaml.safe_load(text)["physics"]["facet_radiation"] == lit  # Python writes what it resolved
    lines = [line for line in text.splitlines() if line.strip().split(":")[0] != "facet_radiation"]
    if given is not None:
        lines.insert(lines.index("physics:") + 1, f"  facet_radiation: {str(given).lower()}")
    param_file.write_text("\n".join(lines) + "\n")
    swiftest._solver.run(sim.integrator, param_file, sim.simdir, "quiet")

    again = swiftest.Simulation(simdir=sim.simdir, read_param=True, read_data=True, verbose=False)
    assert ("facet_radiation" in again.ledger.name.to_list()) == lit
    for key, value in expected.items():
        np.testing.assert_array_equal(again.to_xarray("data")[key].values, value)
