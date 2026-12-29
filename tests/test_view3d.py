"""The 3D view of a run, swiftest.visualize.view3d."""

import os
import sys

import numpy as np
import pytest

import swiftest
from swiftest.orientation import rotation_from_attitude
from swiftest.shape import ShapeModel

pytest.importorskip("pyvista")
# VTK needs a display on Linux, or a build that does without
pytestmark = pytest.mark.skipif(sys.platform == "linux" and not os.environ.get("DISPLAY"), reason="no display")


def view(sim, *args, **kwargs):
    return swiftest.visualize.view3d(sim, *args, off_screen=True, window_size=(200, 150), **kwargs)


@pytest.fixture(scope="module")
def pair(tmp_path_factory):
    """A mesh that turns about its short axis and an ellipsoid beside the Sun, with two test particles."""
    base = ShapeModel.from_ellipsoid(12, 8, 5, unit="km", subdivisions=2)
    vertices = base.vertices.copy()
    vertices[vertices[:, 0] > 9] *= 1.25
    tilt = [np.cos(0.4), np.sin(0.4), 0.0, 0.0]
    sim = swiftest.Simulation(
        simdir=tmp_path_factory.mktemp("pair"),
        integrator="symba",
        DU="km",
        TU="s",
        MU="kg",
        rotation=True,
        dt=60.0,
        tstop=3600.0,
        istep_out=10,
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    sim.add_body(name="Rock", shape=ShapeModel(vertices, base.faces, unit="km"), mass=5e15, attitude=tilt,
                 rh=[1.5e8, 0.0, 0.0], vh=[0.0, 29.8, 0.0], rot=[0.0, -0.4 * np.sin(0.8), 0.4 * np.cos(0.8)])  # fmt: skip
    sim.add_body(name="Egg", semi_axes=[20.0, 10.0, 8.0], mass=1e16, attitude=tilt,
                 rh=[1.5e8 + 500.0, 0.0, 0.0], vh=[0.0, 29.8, 0.0], rot=[0.0, 0.0, 0.0])  # fmt: skip
    sim.add_body(name=["t1", "t2"], rh=[[1.5e8, 50.0, 0.0], [1.5e8, 0.0, 50.0]], vh=[[0.0, 29.81, 0.0]] * 2)
    sim.run()
    return sim


@pytest.fixture(scope="module")
def impact(tmp_path_factory):
    sim = swiftest.Simulation(simdir=tmp_path_factory.mktemp("impact"), integrator="symba", rotation=True,
                              collision_model="fraggle", encounter_save="both", verbose=False)  # fmt: skip
    sim.add_solar_system_body("Sun")
    sim.add_body(name=["Target", "Projectile"], Gmass=[1e-7, 1e-8], rh=[[1.0, -5e-5, 0.0], [1.0, 5e-5, 0.0]],
                 vh=[[0.0, 6.28, 0.0], [0.0, -1.9, 0.0]], rot=[[0.0, 0.0, 6e4], [0.0, 0.0, 0.0]], density=[3000.0] * 2)  # fmt: skip
    sim.run(dt=5e-6, tstop=1e-4, istep_out=1, gmtiny=1e-11, minimum_fragment_gmass=1e-11)
    return sim


def test_shapes_follow_the_recorded_attitude(pair):
    frames = np.asarray(pair.frames.time)
    scene = view(pair, times=frames)
    rock, egg = (int(pair.body(name).id) for name in ("Rock", "Egg"))
    assert scene.ids == [rock, egg]  # the Sun is left out
    attitude = pair.to_xarray("data").attitude.sel(name="Rock").transpose("time", "quaternion").values
    np.testing.assert_allclose(scene.orientation[:, 0], rotation_from_attitude(attitude).as_matrix(), atol=1e-12)
    # 240 degrees between frames, the long way around: a third of the way is 80 degrees
    third = view(pair, times=[frames[0], frames[0] + (frames[1] - frames[0]) / 3])
    turn = third.orientation[1, 0] @ third.orientation[0, 0].T
    np.testing.assert_allclose(np.degrees(np.arccos((np.trace(turn) - 1) / 2)), 80.0, atol=0.5)

    # What is drawn: the mesh and the ellipsoid, turned and moved, each to scale
    scene.set_frame(4)
    mesh = pair.shapes[rock].mesh
    drawn = scene.plotter.actors[f"mesh_{rock}"]
    expected = mesh.vertices @ scene.orientation[4, 0].T + scene.position[4, 0]
    points = np.asarray(drawn.mapper.dataset.points) @ drawn.user_matrix[:3, :3].T + drawn.user_matrix[:3, 3]
    np.testing.assert_allclose(points, expected, atol=1e-4)
    ellipsoid = scene.plotter.actors[f"ellipsoid_{egg}"].user_matrix
    np.testing.assert_allclose(np.linalg.norm(ellipsoid[:3, :3], axis=0), [20.0, 10.0, 8.0])


def test_center_and_test_particles(pair):
    scene = view(pair, times=5)
    data = pair.to_xarray("data")
    mass = np.array([5e15, 1e16])
    np.testing.assert_allclose(np.einsum("j,ijk->ik", mass, scene.position) / mass.sum(), 0, atol=1e-6)
    assert scene.plotter.actors["particles"].mapper.dataset.n_points == 2
    middle = 0.5 * (pair.frames.time[1] + pair.frames.time[2])
    np.testing.assert_allclose(  # against the massive body next to them, whose path is nearly the same
        scene._particle_positions(middle)[0] - data.rh.sel(name="t1").isel(time=[1, 2]).mean("time").values, 0, atol=10
    )
    np.testing.assert_allclose(scene._particle_positions(pair.frames.time[3]), data.rh.sel(name=["t1", "t2"]).isel(time=3))

    scene = view(pair, times=3, center="Sun", scale=100, test_particles=False, tracks=True)
    assert scene.ids[0] == 0
    assert np.all(scene.position[:, 0] == 0)
    np.testing.assert_allclose(scene.position[0, 1], data.rh.sel(name="Rock").isel(time=0))
    assert scene._scale.tolist() == [1, 100, 100]  # the central body is not enlarged
    assert "particles" not in scene.plotter.actors

    scene = view(pair, "Egg", times=2, center="Rock")
    assert len(scene.ids) == 1
    np.testing.assert_allclose(scene.position[0, 0], [500.0, 0.0, 0.0])


def test_central_body_alone(tmp_path):
    """Ejecta about a shaped central body: it is drawn when there is no other massive body."""
    sim = swiftest.Simulation(simdir=tmp_path, integrator="whm", DU="km", TU="s", MU="kg", rotation=True,
                              dt=20.0, tstop=200.0, istep_out=5, verbose=False)  # fmt: skip
    sim.add_body(name="Ida", shape=ShapeModel.from_ellipsoid(30, 12, 9, unit="km"), mass=4e16,
                 rh=[0.0] * 3, vh=[0.0] * 3, rot=[0.0, 0.0, -0.02])  # fmt: skip
    sim.add_body(name="ejecta", rh=[60.0, 0.0, 0.0], vh=[0.0, 6e-3, 0.0])
    sim.run()
    scene = view(sim, times=3)
    assert scene.ids == [0]
    assert scene.plotter.actors["mesh_0"].visibility
    turn = scene.orientation[-1, 0] @ scene.orientation[0, 0].T
    np.testing.assert_allclose(np.degrees(np.arctan2(turn[1, 0], turn[0, 0])), -4.0, atol=1e-6)


def test_fragments(impact, tmp_path):
    """Bodies come and go at impacts, and the keys step through them."""
    scene = view(impact, times=300)
    first = min(event.time for event in impact.collision_tree)
    assert scene.frame == scene.first_impact
    assert scene.times[scene.first_impact - 1] < first <= scene.times[scene.first_impact]
    count = np.count_nonzero(scene.radius, axis=1)
    assert count[0] == 2
    assert count.max() > 10
    for frame in (0, 299):
        scene.set_frame(frame)
        shown = [name for name, actor in scene.plotter.actors.items() if name.startswith("sphere") and actor.visibility]
        assert len(shown) == count[frame]
    scene.set_frame(1000)
    assert scene.frame == 299
    scene.toggle_velocities()
    assert not any(actor.visibility for name, actor in scene.plotter.actors.items() if name.startswith("velocity"))
    scene.screenshot(tmp_path / "impact.png", frame=scene.first_impact)
    assert (tmp_path / "impact.png").stat().st_size > 0


def test_movie(pair, tmp_path):
    pytest.importorskip("imageio")
    view(pair, times=4).movie(tmp_path / "pair.gif")
    assert (tmp_path / "pair.gif").stat().st_size > 0


def test_view_errors(pair):
    for options, message in [
        ({"times": 0}, "at least 1"),
        ({"times": [0.0, 1e9]}, "within the run's output"),
        ({"times": [60.0, 60.0]}, "must increase"),
        ({"scale": 0}, "scale must be positive"),
        ({"center": "t1"}, "centered on a massive body"),
        ({"bodies": ["t1"]}, "not massive bodies"),
    ]:
        with pytest.raises(ValueError, match=message):
            view(pair, **options)
    with pytest.raises(KeyError):
        view(pair, "Nobody")
