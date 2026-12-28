"""Body-frame BYORP recoil of a synchronous secondary (#289)."""

import numpy as np
import pytest

import swiftest


def binary(path, integrator="whm", phase=0, accel=1e-4, energy=True):
    sim = swiftest.Simulation(
        simdir=path,
        integrator=integrator,
        dt=0.002,
        tstop=1.0,
        tstep_out=0.1,
        rotation=True,
        general_relativity=False,
        compute_conservation_values=energy,
        verbose=False,
    )
    sim.add_body(name="Primary", Gmass=4 * np.pi**2 - 1e-4, radius=0.01, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="Moon",
        Gmass=1e-4,
        radius=0.001,
        rh=[1.0, 0.0, 0.0],
        vh=[0.0, 2 * np.pi, 0.0],
        Ip=[0.4] * 3,
        rot=[0.0, 0.0, 360.0],
        attitude=[np.cos(phase / 2), 0.0, 0.0, np.sin(phase / 2)],
        byorp_accel=accel,
    )
    return sim


@pytest.mark.parametrize("integrator", ["whm", "ias15", "symba", "helio", "rmvs", "tu4"])
def test_drift(tmp_path, integrator):
    sim = binary(tmp_path, integrator)
    sim.run()
    moon = sim.to_xarray("data").sel(name="Moon")
    assert float(moon.byorp_accel) == pytest.approx(1e-4)
    # For a circular orbit da/dt = 2 T/n. The spherical figure isolates the recoil.
    np.testing.assert_allclose(moon.a.values[-1] - 1, 1e-4 / np.pi, rtol=2e-4)
    energy = np.asarray(sim.conservation["KE_orbit"]) + np.asarray(sim.conservation["PE"])
    ledger = sim.ledger[sim.ledger.name == "byorp"]
    momentum = np.asarray(sim.conservation["L_orbit"].z)
    np.testing.assert_allclose(momentum - momentum[0], np.asarray(ledger.L.z), atol=1e-10 * abs(momentum[0]))
    work = np.asarray(ledger.E)
    np.testing.assert_allclose(energy - energy[0], work, atol=1e-10 * abs(energy[0]))


@pytest.mark.parametrize(("phase", "accel", "sign"), [(np.pi, 1e-4, -1), (0, -1e-4, -1), (np.pi / 2, 1e-4, 0)])
def test_orientation(tmp_path, phase, accel, sign):
    sim = binary(tmp_path, phase=phase, accel=accel, energy=False)
    sim.run()
    moon = sim.to_xarray("data").sel(name="Moon")
    np.testing.assert_allclose(moon.a.values[-1] - 1, sign * 1e-4 / np.pi, atol=5e-9)


def test_restart(tmp_path):
    sim = binary(tmp_path)
    sim.run()
    original = sim.to_xarray("data").vh.values.copy()
    restart = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    restart.run(restart_from=5)
    np.testing.assert_array_equal(restart.to_xarray("data").vh.values, original)


def test_disable(tmp_path):
    sim = binary(tmp_path)
    sim.modify_body(name="Moon", byorp_accel=0.0)
    assert not sim.param["BYORP"]
    sim.run()
    np.testing.assert_allclose(sim.to_xarray("data").sel(name="Moon").a, 1.0, atol=1e-13, rtol=0)


def test_bad_input(tmp_path):
    with pytest.raises(ValueError, match="finite"):
        binary(tmp_path, accel=np.inf)
    sim = binary(tmp_path)
    with pytest.raises(ValueError, match="massive secondary"):
        sim.modify_body(name="Primary", byorp_accel=0.01)
        sim.save()


def test_shape_coefficients():
    from swiftest.shape import ShapeModel

    sphere = ShapeModel.from_ellipsoid(1, subdivisions=2)
    np.testing.assert_allclose(sphere.byorp_coefficients(35), 0.0, atol=1e-14)
    vertices = sphere.vertices.copy()
    vertices[0] *= 1.4
    mesh = ShapeModel(vertices, sphere.faces)
    b, tilt = mesh.byorp_coefficients(35)
    assert abs(b) > 1e-6 and abs(tilt) > 1e-6
    np.testing.assert_allclose(mesh.scaled(10).byorp_coefficients(145), [b, -tilt], atol=1e-14)
    flipped = mesh.rotated(np.diag([-1.0, -1.0, 1.0]))
    np.testing.assert_allclose(flipped.byorp_coefficients(35), [-b, -tilt], atol=1e-14)
    assert abs(mesh.byorp_coefficients(0)[1]) < 1e-14


def test_shape_against_direct_illumination():
    """Independently sum the illuminated facets over solar longitude and binary phase (Ćuk & Burns, Eqs. 7–8)."""
    from swiftest.shape import ShapeModel

    vertices = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0], [0.0, 0.0, 0.0]])
    mesh = ShapeModel(vertices, [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]])
    inc = np.radians(40.0)
    phi = 2 * np.pi * np.arange(8192) / 8192
    sun = np.column_stack([np.cos(phi), np.sin(phi) * np.cos(inc), np.sin(phi) * np.sin(inc)])
    torques = []
    for f in np.arange(36) * np.pi / 18:
        r = np.array([np.cos(f), np.sin(f), 0.0])
        rotation = np.array([r, [-r[1], r[0], 0.0], [0.0, 0.0, 1.0]])
        a, b, c = (vertices @ rotation)[mesh.faces].transpose(1, 0, 2)
        areas = np.cross(b - a, c - a) / 2
        normals = areas / np.linalg.norm(areas, axis=1)[:, None]
        force = -np.maximum(sun @ normals.T, 0.0).mean(axis=0) @ areas
        torques.append(np.cross(r, force))
    direct = np.mean(torques, axis=0) / mesh.radius**2
    np.testing.assert_allclose(mesh.byorp_coefficients(40, nphase=36), direct[[2, 1]], atol=1e-7)


@pytest.mark.parametrize("integrator", ["ias15", "whm"])
def test_librating_binary_against_planar_equations(tmp_path, integrator):
    """Compare the coupled orbit and triaxial spin to an independent polar-coordinate integration."""
    from scipy.integrate import solve_ivp

    q = 0.336**3
    gm = 1 / (1 + q)
    radius = 0.336
    ip = np.array([0.73, 1.0, 1.0]) * 0.4
    delta = (ip[1] - ip[0]) / ip[2]
    a, e, recoil = 4.5, 0.06, 2e-5
    r0 = a * (1 - e)
    v0 = np.sqrt((1 + e) / r0)
    w0 = 1.27 * a**-1.5
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator=integrator,
        dt=0.01,
        tstop=120.0,
        tstep_out=1.0,
        rotation=True,
        general_relativity=False,
        verbose=False,
    )
    sim.add_body(name="P", Gmass=gm, radius=1.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="S",
        Gmass=q * gm,
        radius=radius,
        rh=[r0, 0.0, 0.0],
        vh=[0.0, v0, 0.0],
        Ip=ip,
        attitude=[0.0, 0.0, 0.0, 1.0],
        rot=[0.0, 0.0, np.degrees(w0)],
        byorp_accel=recoil,
    )
    sim.run()
    body = sim.to_xarray("data").sel(name="S")

    def rhs(t, y):
        r, u, f, h, theta, w = y
        psi = theta - f
        # Full quadrupole including the axisymmetric part. GM_total = 1.
        ir = ip[0] * np.cos(psi) ** 2 + ip[1] * np.sin(psi) ** 2
        radial = -1 / r**2 - 1.5 * radius**2 * (ip.sum() - 3 * ir) / r**4 - recoil * np.sin(psi)
        spin = -1.5 * gm * delta * np.sin(2 * psi) / r**3
        dh = r * recoil * np.cos(psi) - ip[2] * radius**2 * spin / gm
        return [u, h * h / r**3 + radial, h / r**2, dh, w, spin]

    ref = solve_ivp(
        rhs, (0.0, 120.0), [r0, 0.0, 0.0, r0 * v0, np.pi, w0], t_eval=body.time.values, method="DOP853", rtol=1e-12, atol=1e-14
    )
    assert ref.success
    r, _, f, _, theta, w = ref.y
    tol = 2e-9 if integrator == "ias15" else 1e-5
    np.testing.assert_allclose(body.rh.values[:, :2], np.column_stack([r * np.cos(f), r * np.sin(f)]), rtol=0, atol=tol)
    np.testing.assert_allclose(np.radians(body.rot.values[:, 2]), w, rtol=0, atol=tol)
    phi = 2 * np.arctan2(body.attitude.values[:, 3], body.attitude.values[:, 0])
    np.testing.assert_allclose(np.angle(np.exp(1j * (phi - theta))), 0.0, atol=tol)


def test_recoil_rescales_as_acceleration(tmp_path):
    sim = binary(tmp_path, accel=-1e-4)
    expected = -1e-4 * sim.DU2M / sim.TU2S**2
    sim.rescale_units(DU="m", TU="s")
    np.testing.assert_allclose(sim.init_cond.byorp_accel.sel(name="Moon"), expected, rtol=1e-13)


def test_secondary_needs_attitude(tmp_path):
    sim = binary(tmp_path)
    with pytest.raises(ValueError, match="massive secondary"):
        sim.add_body(name="Other", Gmass=1.0e-8, radius=1.0e-5, rh=[2.0, 0.0, 0.0], vh=[0.0, 4.0, 0.0], byorp_accel=1.0e-5)
        sim.save()
