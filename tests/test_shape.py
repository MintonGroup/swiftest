"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of shape models (swiftest.shape) and of the collision geometry that uses them (COLLISION_GEOMETRY).

The collision tests send a small body past an elongated body, an ellipsoid of semi-axes 30 x 10 x 10 km whose sphere
of the same volume has a radius of 14.4 km, on nearly straight lines at 0.05 km/s that cross it at t = 12000 s:

- ``side12`` and ``side8`` along x, 12 and 8 km from the long axis: both inside the sphere, but only ``side8`` reaches
  the ellipsoid while its long axis lies along x;
- ``tip25`` and ``tip35`` along y, 25 and 35 km from the centre: outside the sphere, but ``tip25`` crosses the tip of
  the ellipsoid while its long axis lies along x.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest.arrow_data import read_shape_streams, write_shape_streams
from swiftest.shape import BodyShape, ShapeModel, body_shape_properties, load_shape

A, B, C = 30.0, 10.0, 10.0  # km
R_VOL = (A * B * C) ** (1.0 / 3.0)
X0 = 1.0e5  # km, the elongated body's distance from the central body
V = 0.05  # km/s
FLYBYS = {
    "side12": ([X0 - 600.0, 12.0, 0.0], [V, 0.0, 0.0]),
    "side8": ([X0 - 600.0, 8.0, 0.0], [V, 0.0, 0.0]),
    "tip25": ([X0 + 25.0, -600.0, 0.0], [0.0, V, 0.0]),
    "tip35": ([X0 + 35.0, -600.0, 0.0], [0.0, V, 0.0]),
}


# Shape models


def _write_obj(path: Path, shape: ShapeModel) -> None:
    with Path(path).open("w") as f:
        for v in shape.vertices:
            f.write(f"v {v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n")
        for t in shape.faces + 1:
            f.write(f"f {t[0]} {t[1]} {t[2]}\n")


def _write_plate(path: Path, shape: ShapeModel) -> None:
    with Path(path).open("w") as f:
        f.write(f"{shape.nvert}\n")
        for i, v in enumerate(shape.vertices, start=1):
            f.write(f"{i} {v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n")
        f.write(f"{shape.nface}\n")
        for i, t in enumerate(shape.faces + 1, start=1):
            f.write(f"{i} {t[0]} {t[1]} {t[2]}\n")


def _write_off(path: Path, shape: ShapeModel) -> None:
    with Path(path).open("w") as f:
        f.write(f"OFF\n{shape.nvert} {shape.nface} 0\n")
        for v in shape.vertices:
            f.write(f"{v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n")
        for t in shape.faces:
            f.write(f"3 {t[0]} {t[1]} {t[2]}\n")


def test_ellipsoid_mass_properties() -> None:
    """A fine mesh of an ellipsoid has its volume, moments and gravity field."""
    s = ShapeModel.from_ellipsoid(3.0, 2.0, 1.0, subdivisions=5)
    assert s.volume == pytest.approx(4.0 * math.pi * 6.0 / 3.0, rel=2e-3)
    assert np.allclose(s.center_of_mass, 0.0, atol=1e-12)
    moments, axes = s.principal_axes()
    m = s.volume
    expected = m * np.array([2.0**2 + 1.0, 3.0**2 + 1.0, 3.0**2 + 2.0**2]) / 5.0
    assert np.allclose(moments, expected, rtol=3e-3)
    assert np.allclose(np.abs(axes), np.eye(3), atol=1e-8)
    assert s.inner_radius == pytest.approx(1.0, rel=1e-3)
    assert s.max_radius == pytest.approx(3.0, rel=1e-12)
    # Its exact polyhedron field matches the ellipsoid's (4-pi normalized) to the error of the mesh
    r = s.radius
    clm = s.c_lm(4, ref_radius=r)
    c20 = (2.0 * 1.0**2 - 3.0**2 - 2.0**2) / (10.0 * r**2) / math.sqrt(5.0)
    c22 = (3.0**2 - 2.0**2) / (20.0 * r**2) / math.sqrt(10.0 / 24.0)
    assert clm[0, 2, 0] == pytest.approx(c20, rel=5e-3)
    assert clm[0, 2, 2] == pytest.approx(c22, rel=5e-3)
    assert abs(clm[0, 2, 1]) < 1e-12 and abs(clm[1, 2, 2]) < 1e-12


def test_ellipsoid_fits() -> None:
    """The inertia ellipsoid of an ellipsoid is itself, and the bounding ellipsoid holds every vertex."""
    s = ShapeModel.from_ellipsoid(3.0, 2.0, 1.0, subdivisions=4)
    semi, axes = s.ellipsoid("inertia")
    assert np.allclose(semi, [3.0, 2.0, 1.0], rtol=2e-3)
    semi_b, axes_b = s.ellipsoid("bounding")
    local = (s.vertices - s.center_of_mass) @ axes_b
    assert np.all(np.sum((local / semi_b) ** 2, axis=1) <= 1.0 + 1e-6)
    assert np.allclose(semi_b, [3.0, 2.0, 1.0], rtol=1e-3)
    with pytest.raises(ValueError):
        s.ellipsoid("convex")


@pytest.mark.parametrize("writer,suffix", [(_write_obj, ".obj"), (_write_plate, ".tab"), (_write_off, ".off")])
def test_readers(tmp_path: Path, writer, suffix) -> None:
    """The native readers give back the mesh written, in its unit."""
    s = ShapeModel.from_ellipsoid(3.0, 2.0, 1.0, subdivisions=2)
    path = tmp_path / f"body{suffix}"
    writer(path, s)
    r = load_shape(path, unit="km")
    assert r.nvert == s.nvert and r.nface == s.nface
    assert r.volume == pytest.approx(s.volume, rel=1e-12)
    assert r.to("m").volume == pytest.approx(s.volume * 1e9, rel=1e-12)


def test_reader_repairs(tmp_path: Path) -> None:
    """An inside-out mesh is turned outward, and a missing face is filled with a warning."""
    s = ShapeModel.from_ellipsoid(3.0, 2.0, 1.0, subdivisions=2)
    flipped = ShapeModel(s.vertices, s.faces[:, ::-1], unit="km")
    _write_obj(tmp_path / "flipped.obj", flipped)
    assert load_shape(tmp_path / "flipped.obj").volume == pytest.approx(s.volume, rel=1e-12)
    holed = ShapeModel(s.vertices, s.faces[1:], unit="km")
    _write_obj(tmp_path / "holed.obj", holed)
    with pytest.warns(UserWarning):
        r = load_shape(tmp_path / "holed.obj")
    assert r.volume == pytest.approx(s.volume, rel=1e-12)
    with pytest.raises(ValueError):
        load_shape(tmp_path / "holed.obj", repair=False)


def test_body_frame_is_principal(tmp_path: Path) -> None:
    """Without a field, the mesh is turned into its principal frame and the attitude with it."""
    rot = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])  # 90 deg about z: the long axis along y
    s = ShapeModel.from_ellipsoid(3.0, 2.0, 1.0, subdivisions=3).rotated(rot)
    body, props = body_shape_properties(s, None, du_unit="km")
    assert np.allclose(np.abs(body.mesh.vertices).max(axis=0), [3.0, 2.0, 1.0], atol=1e-9)
    # The identity attitude of the model's frame becomes that of the turned body frame, whose long axis is still along y
    from swiftest.shape import _quat_to_matrix

    att = _quat_to_matrix(body_shape_properties(s, None, du_unit="km", attitude=[1, 0, 0, 0])[1]["attitude"])
    assert abs(att[:, 0] @ [0.0, 1.0, 0.0]) == pytest.approx(1.0, abs=1e-9)
    assert props["Ip"][0] < props["Ip"][1] < props["Ip"][2]
    assert props["radius"] == pytest.approx(s.radius)
    # With a field the frame is the model's own
    body2, props2 = body_shape_properties(s, None, du_unit="km", shape_lmax=2)
    assert np.allclose(body2.mesh.vertices, s.vertices - s.center_of_mass)
    assert props2["c_lm"].shape == (2, 3, 3)


def test_shape_streams_round_trip(tmp_path: Path) -> None:
    """Shapes written to a dataset read back the same."""
    s = ShapeModel.from_ellipsoid(3.0, 2.0, 1.0, subdivisions=2).centered()
    shapes = {
        0: BodyShape(semi_axes=[5.0, 4.0, 3.0]),
        3: BodyShape(mesh=s, semi_axes=[3.0, 2.0, 1.0], ellipsoid_frame=[0.0, 1.0, 0.0, 0.0]),
    }
    write_shape_streams(tmp_path, shapes)
    back = read_shape_streams(tmp_path)
    assert sorted(back) == [0, 3]
    assert back[0].mesh is None and np.allclose(back[0].semi_axes, [5.0, 4.0, 3.0])
    assert np.allclose(back[3].mesh.vertices, s.vertices) and np.array_equal(back[3].mesh.faces, s.faces)
    assert np.allclose(back[3].ellipsoid_frame, [0.0, 1.0, 0.0, 0.0])


# Simulations


def _sim(tmp_path: Path, geom: str, integrator: str = "symba", rotation: bool = False) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, MU2KG=1.0, DU2M=1000.0, TU2S=1.0,
                              collision_geometry=geom, collision_model="MERGE", rotation=rotation, verbose=False)  # fmt: skip
    sim.add_body(name="Speck", mass=1.0e20, radius=1.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    return sim


def _hit(sim: swiftest.Simulation, name: str) -> bool:
    sim.set_parameter(tstop=24000.0, dt=20.0, istep_out=200, rmax=1.0e7)
    sim.run()
    last = sim.data.isel(time=-1)
    return not (name in last.name.values and np.isfinite(last.rh.sel(name=name).values).all())


def test_add_body_with_shape(tmp_path: Path) -> None:
    """A shape gives the body its radius, mass, Ip and attitude, and is written with the initial conditions."""
    sim = _sim(tmp_path, "SHAPE", rotation=True)
    mesh = ShapeModel.from_ellipsoid(A, B, C, subdivisions=3, unit="km")
    sim.add_body(name="Rock", density=2.0e12, shape=mesh, rh=[X0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=[0, 0, 0])
    rock = sim.init_cond.sel(name="Rock").isel(time=0)
    assert float(rock.radius) == pytest.approx(mesh.radius, rel=1e-12)
    assert float(rock.mass) == pytest.approx(2.0e12 * mesh.volume, rel=1e-12)
    assert np.all(np.diff(rock.Ip.values) >= 0.0)
    assert np.isfinite(rock.attitude.values).all()
    rid = int(rock.id)
    assert set(sim.shapes) == {rid}
    sim.save()
    back = read_shape_streams(tmp_path / "init_cond.swiftest")
    assert np.allclose(back[rid].mesh.vertices, sim.shapes[rid].mesh.vertices)
    # Reading the simulation back reads its shapes
    again = swiftest.Simulation(simdir=tmp_path, read_param=True, read_init_cond=True, verbose=False)
    assert set(again.shapes) == {rid}
    with pytest.raises(ValueError):
        sim.add_body(name="Pebble", shape=mesh, rh=[X0, 1e3, 0.0], vh=[0.0, 0.0, 0.0])  # neither mass nor density
    with pytest.raises(ValueError):
        sim.add_body(name=["P1", "P2"], mass=[1.0, 1.0], shape=mesh, rh=[[X0, 1e3, 0.0]] * 2, vh=[[0.0, 0.0, 0.0]] * 2)
    sim.remove_body(name="Rock")
    assert sim.shapes == {}


def test_central_body_shape_sets_rmin(tmp_path: Path) -> None:
    """Rmin follows the largest sphere a central body's shape holds."""
    sim = swiftest.Simulation(simdir=tmp_path, MU2KG=1.0, DU2M=1000.0, TU2S=1.0, verbose=False)
    sim.add_body(name="Rock", mass=2.5e16, semi_axes=[A, B, C], rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    assert float(sim.param["CHK_RMIN"]) == pytest.approx(C)
    assert float(sim.init_cond.radius.isel(time=0).sel(name="Rock")) == pytest.approx(R_VOL)


@pytest.mark.parametrize(
    "geom,expected",
    [("SPHERE", {"side12", "side8"}), ("ELLIPSOID", {"side8", "tip25"}), ("SHAPE", {"side8", "tip25"})],
)
@pytest.mark.parametrize("integrator", ["symba", "ias15"])
def test_massive_bodies_hit_the_shape(tmp_path: Path, geom: str, expected: set[str], integrator: str) -> None:
    """A massive body hits an elongated massive body by its sphere, its ellipsoid or its mesh."""
    hits = set()
    for name, (rh, vh) in FLYBYS.items():
        sim = _sim(tmp_path / name, geom, integrator)
        # Spun slowly about its long axis, which leaves its geometry as it is: IAS15 cannot yet integrate the attitude of
        # a body that does not spin at all
        sim.add_body(name="Rock", mass=2.5e16, shape=ShapeModel.from_ellipsoid(A, B, C, subdivisions=4),
                     rh=[X0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=[0.01, 0.0, 0.0])  # fmt: skip
        sim.add_body(name=name, rh=rh, vh=vh, mass=1.0e9, radius=0.5)
        if _hit(sim, name):
            hits.add(name)
    assert hits == expected


def test_turning_shape(tmp_path: Path) -> None:
    """The shape turns with its body: spun a quarter turn (plus a half) by the crossing, the long axis lies along y."""
    hits = set()
    for name in ("side12", "tip25"):
        rh, vh = FLYBYS[name]
        sim = _sim(tmp_path / name, "SHAPE", rotation=True)
        sim.add_body(name="Rock", mass=2.5e16, shape=ShapeModel.from_ellipsoid(A, B, C, subdivisions=4),
                     rh=[X0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=[0.0, 0.0, 450.0 / 12000.0])  # fmt: skip
        sim.add_body(name=name, rh=rh, vh=vh)  # a test particle, a point
        if _hit(sim, name):
            hits.add(name)
    assert hits == {"side12"}


@pytest.mark.parametrize("integrator", ["whm", "helio", "symba", "ias15"])
def test_central_body_shape(tmp_path: Path, integrator: str) -> None:
    """Test particles hit a central body through its ellipsoid."""
    hits = set()
    for name in ("side12", "tip25"):
        rh, vh = FLYBYS[name]
        sim = swiftest.Simulation(simdir=tmp_path / name, integrator=integrator, MU2KG=1.0, DU2M=1000.0, TU2S=1.0,
                                  collision_geometry="ELLIPSOID", verbose=False)  # fmt: skip
        sim.add_body(name="Rock", mass=2.5e16, semi_axes=[A, B, C], rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(name=name, rh=np.array(rh) - [X0, 0.0, 0.0], vh=vh)
        if _hit(sim, name):
            hits.add(name)
    assert hits == {"tip25"}


def test_restart_keeps_shapes(tmp_path: Path) -> None:
    """A restart reads the shapes back from the output: the tip is still hit after it."""
    sim = _sim(tmp_path, "SHAPE")
    sim.add_body(name="Rock", mass=2.5e16, shape=ShapeModel.from_ellipsoid(A, B, C, subdivisions=3),
                 rh=[X0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])  # fmt: skip
    rh, vh = FLYBYS["tip25"]
    sim.add_body(name="tip25", rh=rh, vh=vh, mass=1.0e9, radius=0.5)
    sim.set_parameter(tstop=8000.0, dt=20.0, istep_out=200, rmax=1.0e7)
    sim.run()
    assert (tmp_path / "data.swiftest" / "shapes.arrows").is_file()
    restart = swiftest.Simulation(simdir=tmp_path, read_data=True, read_param=True, tstop=24000.0, verbose=False)
    assert set(restart.shapes) == set(sim.shapes)
    restart.run(restart_from=-1)
    last = restart.data.isel(time=-1)
    assert not ("tip25" in last.name.values and np.isfinite(last.rh.sel(name="tip25").values).all())
