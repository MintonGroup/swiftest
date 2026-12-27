r"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of the gravity of a central body whose shape model gives it (``shape_gravity``): the exact field of a uniform body
filling the mesh near it, blended into its spherical harmonics farther out.

The central body is a uniform ellipsoid of semi-axes 20 x 15 x 10 km, whose exterior field is known exactly:

$$ \mathbf{a}_i = -G M x_i R_D(a_j^2 + \lambda, a_k^2 + \lambda, a_i^2 + \lambda), \qquad
\sum_i \frac{x_i^2}{a_i^2 + \lambda} = 1 $$

(Carlson's symmetric integral \(R_D\)). Its mesh holds the ellipsoid in a sphere of 20 km about its centre, so the field
is the mesh's inside 30 km and the harmonics' beyond 40 km (the default ``shape_gravity_inner`` and ``_outer``). Inside
20 km the harmonics diverge.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest.arrow_data import read_shape_streams, write_shape_streams
from swiftest.shape import BodyShape, ShapeModel

A, B, C = 20.0, 15.0, 10.0  # km
M = 2.5e16  # kg
G = 6.6743e-20  # km**3 kg**-1 s**-2
GM = G * M
SPIN = 0.0125  # deg/s, a period of 8 h
LOW = (np.array([0.0, 25.0, 3.0]), 1.0)  # an orbit inside the inner radius, 22 to 26 km out
CROSS = (np.array([0.0, 26.0, 2.0]), 1.35)  # an eccentric one that crosses the shell, 26 to 90 km out


def _ellipsoid_acc(x: np.ndarray) -> np.ndarray:
    """Exact acceleration outside a uniform ellipsoid of semi-axes A, B, C along x, y, z (body frame)."""
    from scipy.optimize import brentq
    from scipy.special import elliprd

    ax2 = np.array([A, B, C]) ** 2
    lam = brentq(lambda s: np.sum(x**2 / (ax2 + s)) - 1.0, 0.0, 1.0e4 * ax2.max())
    a2, b2, c2 = ax2 + lam
    return -GM * x * np.array([elliprd(b2, c2, a2), elliprd(a2, c2, b2), elliprd(a2, b2, c2)])


def _reference(r0: np.ndarray, v0: np.ndarray, t: np.ndarray, spin: float) -> np.ndarray:
    """Positions along the orbit about the ellipsoid turning at spin (deg/s) about z, integrated to 1e-12."""
    from scipy.integrate import solve_ivp

    w = np.deg2rad(spin)

    def rhs(time: float, y: np.ndarray) -> np.ndarray:
        c, s = np.cos(w * time), np.sin(w * time)
        rot = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
        return np.concatenate([y[3:], rot @ _ellipsoid_acc(rot.T @ y[:3])])

    sol = solve_ivp(rhs, (0.0, t[-1]), np.concatenate([r0, v0]), t_eval=t, rtol=1e-12, atol=1e-12, method="DOP853")
    return sol.y[:3].T


def _orbit(r0: np.ndarray, fac: float) -> tuple[np.ndarray, float]:
    """Starting velocity, along -x, of fac times the circular speed at r0, and the time of about one orbit."""
    v = np.sqrt(GM / np.linalg.norm(r0)) * fac
    return np.array([-v, 0.0, 0.0]), round(2.0 * np.pi * np.linalg.norm(r0) / v / 100.0) * 100.0


def _sim(path: Path, integrator: str = "whm", **kwargs) -> swiftest.Simulation:
    kwargs.setdefault("rotation", True)
    return swiftest.Simulation(simdir=path, integrator=integrator, MU2KG=1.0, DU2M=1000.0, TU2S=1.0, verbose=False,
                               **kwargs)  # fmt: skip


def _mesh(subdivisions: int = 4) -> ShapeModel:
    return ShapeModel.from_ellipsoid(A, B, C, subdivisions=subdivisions, unit="km")


def _tp_orbit(sim: swiftest.Simulation, r0: np.ndarray, v0: np.ndarray, spin: float, mesh: ShapeModel,
              **shape_kwargs) -> tuple[np.ndarray, np.ndarray]:  # fmt: skip
    sim.add_body(name="Rock", mass=M, shape=mesh, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, spin], **shape_kwargs)
    sim.add_body(name="tp", rh=r0, vh=v0)
    sim.run()
    d = sim.to_xarray().sel(name="tp")
    return d.time.values, d.rh.values


@pytest.mark.parametrize("spin", [0.0, SPIN])
@pytest.mark.parametrize("orbit", ["low", "cross"])
def test_field_is_the_ellipsoids(tmp_path: Path, orbit: str, spin: float) -> None:
    """
    A test particle orbits as about the exact ellipsoid, still or spinning, close to it (where the mesh gives the field)
    and through the shell into the harmonics. The mesh's faces leave an error of the square of their size: 3e-3 of the
    orbit's radius after one orbit inside 26 km with 5120 faces, 3e-4 on the orbit through the shell.
    """
    pytest.importorskip("scipy")
    r0, fac = LOW if orbit == "low" else CROSS
    v0, tstop = _orbit(r0, fac)
    sim = _sim(tmp_path, tstop=tstop, dt=10.0, istep_out=10)
    t, rh = _tp_orbit(sim, r0, v0, spin, _mesh(), shape_gravity=True)
    ref = _reference(r0, v0, t, spin)
    rel = np.max(np.linalg.norm(rh - ref, axis=1)) / np.mean(np.linalg.norm(ref, axis=1))
    assert rel < (5.0e-3 if orbit == "low" else 3.0e-4)
    if spin:
        # The body's turn matters: the orbit about the body turning the other way is far from this one
        wrong = _reference(r0, v0, t, -spin)
        assert np.max(np.linalg.norm(rh - wrong, axis=1)) / np.mean(np.linalg.norm(ref, axis=1)) > 0.1


@pytest.mark.parametrize("integrator", ["rmvs", "helio", "symba", "ias15"])
def test_every_integrator_uses_the_field(tmp_path: Path, integrator: str) -> None:
    """The other integrators follow the orbit through the shell about the spinning ellipsoid as WHM does."""
    pytest.importorskip("scipy")
    r0, fac = CROSS
    v0, tstop = _orbit(r0, fac)
    sim = _sim(tmp_path, integrator, tstop=tstop, dt=10.0, istep_out=10)
    t, rh = _tp_orbit(sim, r0, v0, SPIN, _mesh(3), shape_gravity=True)
    ref = _reference(r0, v0, t, SPIN)
    assert np.max(np.linalg.norm(rh - ref, axis=1)) / np.mean(np.linalg.norm(ref, axis=1)) < 1.5e-3


def test_far_field_is_the_harmonics(tmp_path: Path) -> None:
    """Beyond the outer radius the field is the harmonics' alone: the same orbit as without shape_gravity."""
    r0 = np.array([0.0, 60.0, 3.0])
    v0, _ = _orbit(r0, 1.0)
    orbits = []
    for name, kwargs in (("sh", {"shape_lmax": 16}), ("hybrid", {"shape_gravity": True})):
        sim = _sim(tmp_path / name, tstop=2.0e4, dt=10.0, istep_out=100)
        orbits.append(_tp_orbit(sim, r0, v0, SPIN, _mesh(3), **kwargs)[1])
    assert np.min(np.linalg.norm(orbits[0], axis=-1)) > 2.0 * A
    np.testing.assert_allclose(orbits[1], orbits[0], rtol=0.0, atol=1e-12)


@pytest.mark.parametrize("integrator", ["whm", "symba", "ias15"])
def test_energy_is_conserved_through_the_shell(tmp_path: Path, integrator: str) -> None:
    """
    A moon crossing the shell where the mesh's field is blended into the harmonics, again and again, keeps the energy of
    the system (its orbit and the central body's spin, which it turns): the blend is the gradient of a potential.
    """
    r0, fac = CROSS
    v0, _ = _orbit(r0, fac)
    sim = _sim(tmp_path, integrator, tstop=1.0e5, dt=10.0, istep_out=200, compute_conservation_values=True)
    sim.add_body(name="Rock", mass=M, shape=_mesh(3), shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, SPIN])
    sim.add_body(name="Moon", mass=1.0e13, radius=1.0, rh=r0, vh=v0)
    sim.run()
    r = np.linalg.norm(sim.to_xarray().rh.sel(name="Moon").values, axis=-1)
    assert np.nanmin(r) < 1.5 * A and np.nanmax(r) > 2.0 * A
    te = np.asarray(sim.to_xarray().TE.values, dtype=np.float64)
    assert np.max(np.abs(te - te[0])) < 1e-8 * abs(te[0])


def test_restart_keeps_the_gravity(tmp_path: Path) -> None:
    """The flag is saved with the shape, and a run read back and continued keeps it."""
    mesh = _mesh(2).centered()
    write_shape_streams(tmp_path, {0: BodyShape(mesh=mesh, gravity=True), 3: BodyShape(semi_axes=np.ones(3))})
    shapes = read_shape_streams(tmp_path, "km")
    assert shapes[0].gravity and not shapes[3].gravity

    r0, fac = CROSS
    v0, _ = _orbit(r0, fac)
    sim = _sim(tmp_path / "run", tstop=5.0e3, dt=10.0, istep_out=100)
    sim.add_body(name="Rock", mass=M, shape=_mesh(3), shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, SPIN])
    sim.add_body(name="tp", rh=r0, vh=v0)
    sim.run()
    restart = swiftest.Simulation(simdir=tmp_path / "run", read_data=True, read_param=True, tstop=1.0e4, verbose=False)
    assert restart.shapes[0].gravity
    restart.run(restart_from=-1)
    whole = _sim(tmp_path / "whole", tstop=1.0e4, dt=10.0, istep_out=100)
    _, rh = _tp_orbit(whole, r0, v0, SPIN, _mesh(3), shape_gravity=True)
    np.testing.assert_allclose(restart.to_xarray().rh.sel(name="tp").values[-1], rh[-1], rtol=1e-12)


def test_shape_gravity_errors(tmp_path: Path) -> None:
    """Only the central body's mesh gives its gravity, with rotation on, and the shell must lie outside the mesh."""
    sim = _sim(tmp_path)
    with pytest.raises(ValueError, match="shape model"):
        sim.add_body(name="Rock", mass=M, radius=15.0, shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0])
    sim.add_body(name="Rock", mass=M, shape=_mesh(2), shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, 0])
    with pytest.raises(ValueError, match="only for the central body"):
        sim.add_body(name="Pebble", mass=1.0e9, shape=_mesh(2), shape_gravity=True, rh=[1e3, 0, 0], vh=[0, 0, 0])
    with pytest.raises(ValueError, match="shape_gravity_inner"):
        sim.set_parameter(shape_gravity_inner=0.9)
    with pytest.raises(ValueError, match="shape_gravity_inner"):
        sim.set_parameter(shape_gravity_inner=2.5)  # above the outer radius, 2
    sim.set_parameter(shape_gravity_inner=1.2, shape_gravity_outer=1.8)
    assert sim.param["SHAPE_GRAVITY_INNER"] == 1.2 and sim.param["SHAPE_GRAVITY_OUTER"] == 1.8
    still = _sim(tmp_path / "still", rotation=False)
    with pytest.raises(ValueError, match="rotation"):
        still.add_body(name="Rock", mass=M, shape=_mesh(2), shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0])


# A central body whose figure responds to its spin and the tides (k2_fluid): the mesh is its observed shape, and the near
# field adds the degree-2 field of the change of its figure since the start


def _respond_sim(path: Path, integrator: str = "whm", **kwargs) -> swiftest.Simulation:
    kwargs.setdefault("tstop", 2.0e4)
    kwargs.setdefault("dt", 10.0)
    kwargs.setdefault("istep_out", 10)
    return _sim(path, integrator, **kwargs)


def test_steady_figure_is_the_mesh(tmp_path: Path) -> None:
    """
    With its frozen part worked out at the start, a figure that responds to a steady spin keeps the mesh's shape: a test
    particle near it orbits as about the body that does not respond.
    """
    r0, fac = LOW
    v0, _ = _orbit(r0, fac)
    mesh = _mesh(3)
    rigid = _tp_orbit(_respond_sim(tmp_path / "rigid"), r0, v0, SPIN, mesh, shape_gravity=True)[1]
    fluid = _tp_orbit(_respond_sim(tmp_path / "fluid"), r0, v0, SPIN, mesh, shape_gravity=True, k2_fluid=0.5,
                      relaxation_time=0.0)[1]  # fmt: skip
    np.testing.assert_allclose(fluid, rigid, rtol=0.0, atol=1e-10)


def test_change_of_figure_reaches_the_near_field(tmp_path: Path) -> None:
    """
    A frozen part given off the mesh's shape changes the figure's degree-2 terms from the mesh's, in every one of them.
    Close to the body (28 to 38 km, inside the mesh's field and across the shell) a test particle then orbits as about
    the body of the same response whose field is its harmonics alone, of degree 30, which converge there, and far from
    the orbit about the body that does not respond.
    """
    r0 = np.array([0.0, 28.0, 2.0])
    v0, _ = _orbit(r0, 1.0)
    mesh = _mesh(4).centered()
    observed = mesh.inertia / (mesh.volume * mesh.radius**2)
    off = np.array([[0.02, 0.01, 0.005], [0.01, -0.015, 0.0], [0.005, 0.0, -0.005]])
    respond = {"k2_fluid": 0.5, "relaxation_time": 0.0, "frozen_inertia": observed + off}
    hybrid = _tp_orbit(_respond_sim(tmp_path / "hybrid"), r0, v0, SPIN, mesh, shape_gravity=True, **respond)[1]
    harmonics = _tp_orbit(_respond_sim(tmp_path / "sh"), r0, v0, SPIN, mesh, shape_lmax=30, **respond)[1]
    rigid = _tp_orbit(_respond_sim(tmp_path / "rigid"), r0, v0, SPIN, mesh, shape_gravity=True)[1]
    assert np.max(np.abs(hybrid - harmonics)) < 5e-5
    assert np.max(np.abs(hybrid - rigid)) > 1.0


@pytest.mark.parametrize("integrator", ["whm", "ias15"])
def test_energy_balances_with_a_figure_that_responds(tmp_path: Path, integrator: str) -> None:
    """
    A massive moon crossing the shell raises tides on a Maxwell body with an elastic part, which takes up energy; the
    energy the figure takes is booked to the tides, and what is left is the integrator's own error: that of the rigid
    body for WHM, rounding for IAS15.
    """
    r0, fac = CROSS
    v0, _ = _orbit(r0, fac)
    errors = {}
    for name, respond in (("rigid", {}), ("maxwell", {"k2_fluid": 0.5, "k2_elastic": 0.2, "relaxation_time": 2.0e4})):
        sim = _sim(tmp_path / name, integrator, tstop=5.0e4, dt=10.0, istep_out=200, compute_conservation_values=True)
        sim.add_body(name="Rock", mass=M, shape=_mesh(3), shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0],
                     rot=[0, 0, SPIN], **respond)  # fmt: skip
        sim.add_body(name="Moon", mass=1.0e15, radius=2.0, rh=r0, vh=v0)
        sim.run()
        ds = sim.to_xarray()
        te0 = abs(float(ds.TE.values[0]))
        errors[name] = np.nanmax(np.abs(ds.dE_numerical.values)) / te0
        if respond:
            assert np.nanmax(np.abs(ds.E_tides.values)) > 1e-4 * te0  # the figure takes up energy
    if integrator == "ias15":
        assert errors["maxwell"] < 1e-12
    else:
        assert errors["maxwell"] < 1.5 * errors["rigid"]


def test_restart_of_a_figure_that_responds(tmp_path: Path) -> None:
    """A run continued from a frame in which the figure has changed goes on as the run that was not stopped."""
    r0, fac = CROSS
    v0, _ = _orbit(r0, fac)
    respond = {"k2_fluid": 0.5, "k2_elastic": 0.2, "relaxation_time": 2.0e4}

    def setup(path: Path, tstop: float) -> swiftest.Simulation:
        sim = _sim(path, tstop=tstop, dt=10.0, istep_out=100)
        sim.add_body(name="Rock", mass=M, shape=_mesh(3), shape_gravity=True, rh=[0, 0, 0], vh=[0, 0, 0],
                     rot=[0, 0, SPIN], **respond)  # fmt: skip
        sim.add_body(name="Moon", mass=1.0e15, radius=2.0, rh=r0, vh=v0)
        sim.add_body(name="tp", rh=[0.0, -25.0, 3.0], vh=[_orbit(np.array([0.0, 25.0, 3.0]), 1.0)[0][0] * -1, 0, 0])
        return sim

    part = setup(tmp_path / "part", 5.0e3)
    part.run()
    restart = swiftest.Simulation(simdir=tmp_path / "part", read_data=True, read_param=True, tstop=1.0e4, verbose=False)
    restart.run(restart_from=-1)
    whole = setup(tmp_path / "whole", 1.0e4)
    whole.run()
    for name in ("Moon", "tp"):
        np.testing.assert_allclose(restart.to_xarray().rh.sel(name=name).values[-1],
                                   whole.to_xarray().rh.sel(name=name).values[-1], rtol=1e-10)  # fmt: skip
