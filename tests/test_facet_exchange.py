"""Light that the facets of a mesh, and of two meshes, exchange: view factors, recaptured momentum and heating."""

import numpy as np
import pytest
from scipy.constants import c

import swiftest
from swiftest._compiled import core
from swiftest.shape import ShapeModel

CHOICES = ("NONE", "SHADOW", "RECAPTURE", "HEATING")


def pitted():
    """A deeply concave body, whose facets see much of each other."""
    base = ShapeModel.from_ellipsoid(12, 10, 8, unit="m", subdivisions=1)
    vertices = base.vertices * np.random.default_rng(9).uniform(0.3, 1.7, (base.nvert, 1))
    return ShapeModel(vertices, base.faces, unit="m").centered()


def corner(n):
    """A prism of L-shaped section, whose two inner walls are unit squares that meet at a right angle."""
    solid = np.zeros((2 * n + 2, n + 2, 2 * n + 2), bool)
    solid[1:-1, 1:-1, 1:-1] = True
    solid[n + 1 : -1, 1:-1, n + 1 : -1] = False
    cells = np.argwhere(solid)
    quads = []
    for axis in range(3):
        for side in (1, -1):
            step = np.eye(3, dtype=int)[axis] * side
            base = cells[~solid[tuple((cells + step).T)]] + np.maximum(step, 0)
            e1, e2 = np.eye(3)[(axis + 1) % 3], np.eye(3)[(axis + 2) % 3]
            quad = np.stack([base, base + e1, base + e1 + e2, base + e2], axis=1)
            quads.append(quad if side > 0 else quad[:, ::-1])
    vertices, index = np.unique(np.concatenate(quads).reshape(-1, 3), axis=0, return_inverse=True)
    index = index.reshape(-1, 4)
    return ShapeModel((vertices - 1) / n, np.concatenate([index[:, [0, 1, 2]], index[:, [0, 2, 3]]]), unit="m")


def recoil(mesh, sun, rays=256):
    return core.mesh_recoil(mesh.vertices - mesh.center_of_mass, mesh.faces, sun, rays)


def test_view_factor_of_perpendicular_squares():
    mesh = corner(8)
    view = recoil(mesh, [[0, 0, 1]])[-1]
    centers = mesh.vertices[mesh.faces].mean(axis=1)
    wall = (abs(centers[:, 0] - 1) < 1e-9) & (centers[:, 2] > 1)
    floor = (abs(centers[:, 2] - 1) < 1e-9) & (centers[:, 0] > 1)
    np.testing.assert_allclose(view[wall].mean(), 0.2000437761, rtol=2e-3)
    # The facets have equal areas, so reciprocity makes the two walls' losses equal to rounding
    np.testing.assert_allclose(view[wall].sum(), view[floor].sum(), rtol=1e-13)
    assert np.all(view[~(wall | floor)] == 0)


def test_convex_body_does_not_exchange():
    mesh = ShapeModel.from_ellipsoid(12, 10, 8, subdivisions=3)
    force, torque, *_, view = recoil(mesh, np.random.default_rng(3).normal(size=(5, 3)))
    assert np.all(view == 0)
    for k in range(1, 4):
        np.testing.assert_allclose(force[:, k], force[:, 0], rtol=1e-13, atol=1e-10)
        np.testing.assert_allclose(torque[:, k], torque[:, 0], rtol=1e-13, atol=1e-10)


def test_recoil_against_photon_paths():
    """Follow photons from the sunlit facets of a concave body until they escape, with an independent ray tracer."""
    mesh = pitted()
    rng = np.random.default_rng(5)
    tri = (mesh.vertices - mesh.center_of_mass)[mesh.faces]
    e1, e2 = tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]
    normal = np.cross(e1, e2)
    area = np.linalg.norm(normal, axis=1) / 2
    normal /= 2 * area[:, None]

    def meet(x, d, own):
        p = np.cross(d[:, None], e2)
        det = np.einsum("fk,nfk->nf", e1, p)
        s = x[:, None] - tri[:, 0]
        q = np.cross(s, e1)
        u, v = np.einsum("nfk,nfk->nf", s, p) / det, np.einsum("nk,nfk->nf", d, q) / det
        t = np.einsum("fk,nfk->nf", e2, q) / det
        t[~((u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0))] = np.inf
        t[np.arange(len(x)), own] = np.inf
        return np.where(np.isfinite(t.min(axis=1)), t.argmin(axis=1), -1)

    sun = np.array([1.0, -2.0, 0.5]) / np.sqrt(5.25)
    n = 200_000
    lit = np.maximum(normal @ sun, 0) * area
    lit[meet(tri.mean(axis=1), np.tile(sun, (len(tri), 1)), np.arange(len(tri))) >= 0] = 0
    own = rng.choice(len(lit), n, p=lit / lit.sum())
    first, every = np.zeros((2, n, 6))
    photon = np.arange(n)
    while len(photon):
        u = rng.random((len(photon), 4))
        s = np.sqrt(u[:, :1])
        x = tri[own, 0] + s * (1 - u[:, 1:2]) * e1[own] + s * u[:, 1:2] * e2[own]
        a = e1[own] / np.linalg.norm(e1[own], axis=1)[:, None]
        phi = 2 * np.pi * u[:, 2:3]
        flat = np.cos(phi) * a + np.sin(phi) * np.cross(normal[own], a)
        d = np.sqrt(u[:, 3:]) * flat + np.sqrt(1 - u[:, 3:]) * normal[own]
        hit = np.concatenate([meet(x[i : i + 10_000], d[i : i + 10_000], own[i : i + 10_000]) for i in range(0, len(x), 10_000)])
        gone = hit < 0
        every[photon[gone]] = -np.hstack([d, np.cross(x, d)])[gone]
        if len(photon) == n:
            first[:] = every
        photon, own = photon[~gone], hit[~gone]

    force, torque, *_, view = recoil(mesh, [sun], 1024)
    assert view.mean() > 0.1
    for k, paths in ((2, first), (3, every)):
        solver = np.concatenate([force[0, k], torque[0, k]])
        error = paths.std(axis=0) / np.sqrt(n) * lit.sum()
        assert np.all(abs(paths.mean(axis=0) * lit.sum() - solver) < 4 * error + 2e-3 * abs(solver).max())
        # The test can tell the choices apart
        others = np.concatenate([force[0, 5 - k], torque[0, 5 - k]])
        assert np.any(abs(others - solver) > 8 * error)


def subdivided(mesh):
    """The same surface with each facet cut in four, for finer shadows."""
    a, b, d = mesh.vertices[mesh.faces].transpose(1, 0, 2)
    ab, bd, da = (a + b) / 2, (b + d) / 2, (d + a) / 2
    corners = np.concatenate([[a, ab, da], [ab, b, bd], [da, bd, d], [ab, bd, da]], axis=1).transpose(1, 0, 2)
    vertices, index = np.unique(corners.reshape(-1, 3).round(12), axis=0, return_inverse=True)
    return ShapeModel(vertices, index.reshape(-1, 3), unit="m")


def shadowed_light(mesh, sun):
    """Force of the light landing on a mesh per unit F / c, from every ray against every facet."""
    corners = (mesh.vertices - mesh.center_of_mass)[mesh.faces]
    e1, e2 = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    normal = np.cross(e1, e2)
    lit = np.maximum(normal @ sun, 0) / 2
    pv = np.cross(sun, e2)
    det = np.einsum("fk,fk->f", e1, pv)
    for f in np.flatnonzero(lit):
        tv = corners[f].mean(axis=0) - corners[:, 0]
        qv = np.cross(tv, e1)
        with np.errstate(divide="ignore", invalid="ignore"):
            u, v, t = np.einsum("fk,fk->f", tv, pv) / det, qv @ sun / det, np.einsum("fk,fk->f", e2, qv) / det
            hit = (u >= 0) & (v >= 0) & (u + v <= 1) & (t >= 0)
        hit[f] = False
        if hit.any():
            lit[f] = 0
    centers = corners.mean(axis=1)
    return -lit.sum() * sun, -np.cross(lit @ centers, sun)


@pytest.mark.parametrize("shape", ["pitted", "rough", "star"])
def test_shadows_against_every_facet(shape):
    """The long facets of the star overfill the grid that sorts facets across the beam, so its rays go through the hierarchy."""
    if shape == "pitted":
        mesh = pitted()
    elif shape == "rough":
        base = ShapeModel.from_ellipsoid(12, 10, 8, unit="m", subdivisions=3)
        vertices = base.vertices * np.random.default_rng(4).uniform(0.8, 1.2, (base.nvert, 1))
        mesh = ShapeModel(vertices, base.faces, unit="m").centered()
    else:
        n = 600
        angle = 2 * np.pi * np.arange(n) / n
        rim = np.stack([np.cos(angle), np.sin(angle), 0 * angle], axis=1) * (8 + 4 * np.cos(7 * angle))[:, None]
        k = np.arange(n)
        sides = [np.stack([k, (k + 1) % n, 0 * k + n], axis=1), np.stack([(k + 1) % n, k, 0 * k + n + 1], axis=1)]
        mesh = ShapeModel(np.concatenate([rim, [[0, 0, 10], [0, 0, -10]]]), np.concatenate(sides), unit="m").centered()
    suns = np.random.default_rng(12).normal(size=(6, 3))
    suns = np.concatenate([suns / np.linalg.norm(suns, axis=1)[:, None], np.eye(3)])
    _, _, force, torque, _ = recoil(mesh, suns, rays=1)
    expected = [shadowed_light(mesh, sun) for sun in suns]
    scale = np.linalg.norm(expected, axis=2).max(axis=0)
    np.testing.assert_allclose(force[:, 1], [e[0] for e in expected], atol=1e-12 * scale[0], rtol=0)
    np.testing.assert_allclose(torque[:, 1], [e[1] for e in expected], atol=1e-11 * scale[1], rtol=0)


def test_no_recoil_in_isotropic_light():
    """
    In light that is the same from every direction a body is in equilibrium, and nothing pushes or turns it. Shadows
    alone, or with recaptured momentum, break this: the energy that lands on the shaded walls is lost.
    """
    n = 1000
    z = 1 - (2 * np.arange(n) + 1) / n
    phi = np.pi * (1 + np.sqrt(5)) * np.arange(n)
    sun = np.column_stack([np.sqrt(1 - z**2) * np.cos(phi), np.sqrt(1 - z**2) * np.sin(phi), z])
    mesh = subdivided(subdivided(subdivided(pitted())))
    force, torque, incident, incident_torque, _ = recoil(mesh, sun)
    for leaving, landing in ((force, incident), (torque, incident_torque)):
        size = [np.linalg.norm((leaving[:, k] + landing[:, min(k, 1)]).mean(axis=0)) for k in range(4)]
        assert size[3] < 0.1 * min(size[1:3])


def light(path, mesh, *, steps=1, dt=0.1, pressure=1e4, spin=0.0, gamma=0.0, others=(), albedo=0.1, **kwargs):
    sim = swiftest.Simulation(
        simdir=path,
        integrator="whm",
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
    for name, offset in (("Rock", [0.0, 0.0, 0.0]), *others):
        sim.add_body(
            name=name,
            mass=1e10,
            shape=mesh,
            rh=np.array([1e9, 0.0, 0.0]) + offset,
            vh=[0.0, 0.0, 0.0],
            rot=[0.0, 0.0, spin],
            gamma=gamma,
            emissivity=0.9,
            albedo=albedo,
        )
    sim.run()
    return sim


def velocity(sim, name="Rock"):
    """Velocity gained over the last output interval, by when the heat columns have left their uniform start."""
    body = sim.to_xarray("data").sel(name=name)
    return body.vh.values[-1] - body.vh.values[-2]


@pytest.mark.parametrize("choice", range(4))
def test_choices_in_a_run(tmp_path, choice):
    sim = light(tmp_path, pitted(), mesh_self_interaction=CHOICES[choice].lower())
    mesh = sim.shapes[1].mesh
    force, torque, incident, incident_torque, _ = recoil(mesh, [[-1, 0, 0]])
    shadow = min(choice, 1)
    np.testing.assert_allclose(
        velocity(sim) + [1e-7, 0, 0], (force[0, choice] + incident[0, shadow]) * 1e4 * 0.1 / 1e10, atol=1e-12
    )
    ip = sim.init_cond.sel(name="Rock").Ip.values.reshape(3)
    dw = (torque[0, choice] + incident_torque[0, shadow]) * 1e4 * 0.1 / 1e10 / ip / mesh.radius**2
    np.testing.assert_allclose(np.radians(sim.to_xarray("data").rot.sel(name="Rock").values[-1]), dw, atol=1e-13)
    if choice == 3:
        assert sim.param["FACET_SELF_INTERACTION"] == "HEATING"
        first = mesh.radiation_recoil([-1, 0, 0], self_interaction="heating")[0]
        np.testing.assert_allclose(2 / 3 * first * mesh.radius**2, force[0, 3], rtol=1e-12)


def test_heat_columns_reach_the_instantaneous_limit(tmp_path):
    """
    The coupled solution for the surface temperatures and the scattered light, with a small thermal inertia, against
    the recoil summed over the bounces beforehand, which knows neither the albedo nor the emissivity.
    """
    expected = velocity(light(tmp_path / "none", pitted(), steps=2))
    for albedo in (0.0, 0.6):
        run = light(tmp_path / str(albedo), pitted(), gamma=1e-6, albedo=albedo, steps=2)
        np.testing.assert_allclose(velocity(run), expected, atol=1e-6 * np.linalg.norm(expected))


def test_restart_with_exchange(tmp_path):
    options = {"gamma": 250, "spin": 0.36, "dt": 5, "steps": 200, "pressure": 4.5e-6, "mesh_mutual_heating": True}
    sim = light(tmp_path, pitted(), others=[("Other", [0.0, 600.0, 0.0])], **options)
    original = sim.to_xarray("data")
    assert np.isfinite(original.rot.sel(name=["Rock", "Other"]).values).all()  # The two do not meet
    expected = {key: original[key].values.copy() for key in ("rot", "vh")}
    restart = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert restart.param["FACET_MUTUAL_HEATING"]
    restart.run(restart_from=2)
    for key, value in expected.items():
        np.testing.assert_allclose(restart.to_xarray("data")[key].values, value, rtol=1e-13, atol=1e-18)


@pytest.mark.parametrize("gamma", [0.0, 1e-6])
def test_mutual_heating_of_two_spheres(tmp_path, gamma):
    """The push of a diffuse sphere at a phase angle of 90 degrees, from Lambert's phase function."""
    mesh = ShapeModel.from_ellipsoid(10, 10, 10, unit="m", subdivisions=4)
    others = [("Other", [0.0, 200.0, 0.0])]
    runs = [light(tmp_path / str(on), mesh, others=others, gamma=gamma, steps=2, mesh_mutual_heating=on) for on in (False, True)]
    push = velocity(runs[1]) - velocity(runs[0])
    flux = 1e4 * (10 / 200) ** 2 * 2 / (3 * np.pi)
    np.testing.assert_allclose(push[1], -flux * np.pi * 100 * (1 + 4 / 9) * 0.1 / 1e10, rtol=0.01)
    np.testing.assert_allclose(push[[0, 2]], 0, atol=0.01 * abs(push[1]))
    other = velocity(runs[1], "Other") - velocity(runs[0], "Other")
    np.testing.assert_allclose(other[1], -push[1], rtol=0.01)


def test_inputs(tmp_path):
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    with pytest.raises(ValueError, match="mesh_self_interaction"):
        sim.set_parameter(mesh_self_interaction="mirrors")
    with pytest.raises(ValueError, match="mesh_view_rays"):
        sim.set_parameter(mesh_view_rays=0)
    with pytest.raises(ValueError, match="closed"):
        core.mesh_recoil(np.eye(3), [[0, 1, 2]], [[1, 0, 0]])
