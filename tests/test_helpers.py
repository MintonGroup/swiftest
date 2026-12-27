"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The helpers for orientation, body lookup, conservation errors and plots.
"""

import numpy as np
import pytest
import xarray as xr
from scipy.spatial.transform import Rotation

import swiftest
from swiftest import orientation

# ----------------------------------------------------------------------------------------------------------------------
# Orientation
# ----------------------------------------------------------------------------------------------------------------------


def test_attitude_round_trip():
    rotations = Rotation.random(20, random_state=7)
    q = swiftest.attitude_from_rotation(rotations)
    assert q.shape == (20, 4)
    np.testing.assert_allclose(q[:, 0], rotations.as_quat()[:, 3])  # scalar first
    back = swiftest.rotation_from_attitude(q)
    np.testing.assert_allclose(back.as_matrix(), rotations.as_matrix(), atol=1e-14)
    assert swiftest.attitude_from_rotation(rotations[0]).shape == (4,)


def test_rotation_from_attitude_rejects_bad_input():
    with pytest.raises(ValueError, match="shape"):
        swiftest.rotation_from_attitude([1.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="not finite"):
        swiftest.rotation_from_attitude([np.nan] * 4)
    with pytest.raises(TypeError):
        swiftest.attitude_from_rotation([1.0, 0.0, 0.0, 0.0])


def test_principal_axes_are_the_columns_of_the_rotation_matrix():
    rotations = Rotation.random(6, random_state=3)
    q = swiftest.attitude_from_rotation(rotations).reshape(2, 3, 4) * 2.5  # need not be normalized
    axes = orientation.principal_axes_from_attitude(q)
    assert axes.shape == (2, 3, 3, 3)
    np.testing.assert_allclose(axes.reshape(6, 3, 3), np.transpose(rotations.as_matrix(), (0, 2, 1)), atol=1e-14)
    assert np.all(np.isnan(orientation.principal_axes_from_attitude([np.nan] * 4)))


def test_ip_from_ellipsoid():
    np.testing.assert_allclose(swiftest.Ip_from_ellipsoid(2.0, 2.0, 2.0), [0.4, 0.4, 0.4])
    a, b, c = 190.0, 145.0, 114.0
    ip = swiftest.Ip_from_ellipsoid(a, b, c, radius=135.0)
    np.testing.assert_allclose(ip, np.array([b**2 + c**2, a**2 + c**2, a**2 + b**2]) / (5 * 135.0**2))
    # The default radius is that of the sphere of the same volume
    np.testing.assert_allclose(swiftest.Ip_from_ellipsoid(a, b, c), ip * 135.0**2 / (a * b * c) ** (2 / 3))
    with pytest.raises(ValueError):
        swiftest.Ip_from_ellipsoid(1.0, -1.0, 1.0)
    with pytest.raises(ValueError):
        swiftest.Ip_from_ellipsoid(1.0, 1.0, 1.0, radius=0.0)


def test_accessors():
    rotations = Rotation.random(4, random_state=11)
    da = xr.DataArray(
        swiftest.attitude_from_rotation(rotations),
        dims=("name", "quaternion"),
        coords={"name": list("abcd"), "quaternion": ["q0", "q1", "q2", "q3"]},
        name="attitude",
    )
    np.testing.assert_allclose(da.swiftest.rotation().as_matrix(), rotations.as_matrix(), atol=1e-14)
    axes = da.swiftest.principal_axes()
    assert axes.dims == ("name", "axis", "space")
    np.testing.assert_allclose(axes.sel(name="b", axis="z").values, rotations[1].as_matrix()[:, 2], atol=1e-14)
    ds = da.to_dataset()
    xr.testing.assert_allclose(ds.swiftest.principal_axes(), axes)
    with pytest.raises(ValueError, match="at most one dimension"):
        da.expand_dims(time=[0.0, 1.0]).swiftest.rotation()
    with pytest.raises(ValueError, match="no 'attitude'"):
        xr.Dataset().swiftest.principal_axes()


def test_add_body_takes_a_rotation(tmp_path):
    rotation = Rotation.from_euler("zx", [40.0, 25.0], degrees=True)
    stored = {}
    for kind, attitude in (("rotation", rotation), ("quaternion", swiftest.attitude_from_rotation(rotation))):
        sim = swiftest.Simulation(simdir=tmp_path / kind, rotation=True, verbose=False)
        sim.add_solar_system_body("Sun")
        sim.add_body(name="B", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=1e-9, radius=1e-6,
                     rot=[0.0, 0.0, 360.0], attitude=attitude)  # fmt: skip
        stored[kind] = sim.init_cond.attitude.sel(name="B").values.squeeze()
    np.testing.assert_allclose(stored["rotation"], stored["quaternion"])
    np.testing.assert_allclose(swiftest.rotation_from_attitude(stored["rotation"]).as_matrix(), rotation.as_matrix())


# ----------------------------------------------------------------------------------------------------------------------
# A run's body registry and conservation errors
# ----------------------------------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def planets(tmp_path_factory):
    sim = swiftest.Simulation(
        simdir=tmp_path_factory.mktemp("planets"), integrator="symba", compute_conservation_values=True, verbose=False
    )
    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
    sim.run(tstop=20.0, dt=0.05, tstep_out=1.0)
    return sim


def test_body_lookup(planets):
    saturn = planets.body("Saturn")
    assert saturn.name == "Saturn"
    assert planets.body(int(saturn.id)).name == "Saturn"
    assert planets.body(np.int64(saturn.id)).name == "Saturn"
    with pytest.raises(KeyError, match="Did you mean 'Saturn'"):
        planets.body("Saturnn")
    with pytest.raises(KeyError, match="id 999"):
        planets.body(999)
    with pytest.raises(TypeError):
        planets.body(1.5)


def test_conservation_errors(planets):
    errors = planets.conservation_errors()
    assert set(errors.data_vars) == {"energy", "energy_numerical", "energy_modeled", "angular_momentum"}
    assert errors.sizes["time"] == 21
    assert errors.isel(time=0).to_dataarray().values.tolist() == [0.0, 0.0, 0.0, 0.0]
    assert 0.0 < np.abs(errors.energy_numerical).max() < 1e-6
    assert np.all(errors.energy_modeled == 0.0)
    np.testing.assert_allclose(errors.energy, errors.energy_numerical, rtol=1e-6, atol=1e-15)
    assert errors.angular_momentum.max() < 1e-10


# ----------------------------------------------------------------------------------------------------------------------
# Plots
# ----------------------------------------------------------------------------------------------------------------------


@pytest.fixture
def plt():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    yield plt
    plt.close("all")


def test_sim_unit(planets):
    import astropy.units as u

    assert swiftest.visualize.sim_unit(planets, "distance") == u.au
    assert swiftest.visualize.sim_unit(planets, "time") == u.yr
    with pytest.raises(ValueError):
        swiftest.visualize.sim_unit(planets, "charge")


def test_orbit_and_conservation_plots(planets, plt):
    from matplotlib.animation import FuncAnimation

    ax = swiftest.visualize.orbits(planets, ["Jupiter", "Saturn"], plane="xz")
    assert len(ax.lines) == 2
    assert "AU" in ax.get_xlabel()
    with pytest.raises(ValueError):
        swiftest.visualize.orbits(planets, "Jupiter", plane="xx")
    ax = swiftest.visualize.conservation(planets, ["energy", "angular_momentum"])
    assert len(ax.lines) == 2
    with pytest.raises(ValueError, match="Unknown quantities"):
        swiftest.visualize.conservation(planets, "mass")
    ax = swiftest.visualize.element_scatter(planets, "a", "inc", frame=0)
    assert sum(len(c.get_offsets()) for c in ax.collections) == 2
    animation = swiftest.visualize.element_scatter(planets, animate=True, frames=[0, 10, 20])
    assert isinstance(animation, FuncAnimation)
    animation._func(2)
    with pytest.raises(ValueError, match="Unknown element"):
        swiftest.visualize.element_scatter(planets, "a", "b")


def test_element_scatter_color_by(planets, plt):
    """color_by takes any per-body column of the frames: numbers get a colormap and a colorbar, names a legend."""
    from matplotlib.animation import FuncAnimation
    from matplotlib.colors import LogNorm

    ax = swiftest.visualize.element_scatter(planets, "a", "e", color_by="radius", frame=0)
    (points,) = ax.collections
    assert len(points.get_offsets()) == 2
    radius_km = np.sort(np.asarray(planets.frames.pl[0].radius)) * planets.DU2M / 1000
    np.testing.assert_allclose(np.sort(points.get_array()), radius_km)  # radii are plotted in km by default
    assert len(ax.figure.axes) == 2  # the colorbar
    assert "Radius (km)" in ax.figure.axes[1].get_ylabel()

    # The color scale is fixed over the frames drawn, and "log" gives a logarithmic one
    animation = swiftest.visualize.element_scatter(
        planets, "a", "mass", color_by="density", norm="log", animate=True, frames=[0, 10]
    )
    assert isinstance(animation, FuncAnimation)
    (points,) = animation._fig.axes[0].collections
    assert isinstance(points.norm, LogNorm)
    animation._func(1)
    assert "Mass" in animation._fig.axes[0].get_ylabel()

    # Densities are shown in g/cm^3, whatever the simulation's units
    ax = swiftest.visualize.element_scatter(planets, "a", "density", frame=0)
    density = np.sort(np.asarray(planets.frames.pl[0].density)) * planets.MU2KG / planets.DU2M**3 / 1000
    np.testing.assert_allclose(np.sort(np.concatenate([c.get_offsets()[:, 1] for c in ax.collections])), density)
    assert "g\\,cm^{-3}" in ax.get_ylabel()
    assert np.all((density > 0.5) & (density < 6.0))  # planets, in g/cm^3

    # Any quantity with a unit can be plotted in another one
    ax = swiftest.visualize.element_scatter(planets, "a", "radius", units={"a": "km", "radius": "m"}, frame=0)
    offsets = np.concatenate([c.get_offsets() for c in ax.collections])
    a_km = np.sort(np.asarray(planets.frames.pl[0].xv2el().a)) * planets.DU2M / 1000
    np.testing.assert_allclose(np.sort(offsets[:, 0]), a_km)
    np.testing.assert_allclose(np.sort(offsets[:, 1]), radius_km * 1000)
    assert "(km)" in ax.get_xlabel() and "(m)" in ax.get_ylabel()
    with pytest.raises(ValueError, match="not known"):
        swiftest.visualize.element_scatter(planets, color_by="status", units={"status": "km"})

    # Given colors, a column of numbers is drawn as categories
    ax = swiftest.visualize.element_scatter(planets, color_by="status", colors={0: "k"}, frame=0)
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["0"]

    with pytest.raises(ValueError, match="Unknown color_by"):
        swiftest.visualize.element_scatter(planets, color_by="rh")  # a vector, not one number per body
    with pytest.raises(ValueError, match="Unknown element or column"):
        swiftest.visualize.element_scatter(planets, "a", "vh")


def test_collision_movie(tmp_path, plt):
    sim = swiftest.Simulation(simdir=tmp_path, integrator="symba", rotation=True, collision_model="fraggle",
                              encounter_save="both", verbose=False)  # fmt: skip
    sim.add_solar_system_body("Sun")
    sim.add_body(name=["Target", "Projectile"], Gmass=[1e-7, 1e-8], rh=[[1.0, -5e-5, 0.0], [1.0, 5e-5, 0.0]],
                 vh=[[0.04, 6.28, 0.0], [0.05, 6.18, 0.0]], rot=[[0.0, 0.0, 0.0]] * 2, density=[3000.0, 3000.0])  # fmt: skip
    sim.run(dt=1.25e-3, tstop=5e-3, istep_out=1, gmtiny=5e-9, minimum_fragment_gmass=1e-10)
    animation = swiftest.visualize.collision_movie(sim, nframes=20, title="Merger")
    for k in (0, 10, 19):
        bodies, diameters = animation._func(k)
    assert len(bodies.get_offsets()) >= 1


def test_ring_plots(tmp_path, plt):
    from matplotlib.animation import FuncAnimation

    sim = swiftest.Simulation(simdir=tmp_path, extensions=["ringmoons"], MU="kg", DU="m", TU="yr", verbose=False)
    sim.add_solar_system_body(["Saturn"], align_to_central_body_rotation=True)
    sim.ringmoons.set_parameter(nbins=128, particle_radius=0.01, particle_density=900.0)
    sim.add_ring(mass_distribution={"type": "gaussian", "mu": 110e6, "dev": 360e3, "sigma0": 6.15e4})
    sim.run(tstop=1e4, dt=100.0, istep_out=10)
    mass = swiftest.visualize.ring_mass(sim)
    assert mass.shape == (sim.ring.sizes["time"],)
    np.testing.assert_allclose(mass, mass[0], rtol=0.05)  # the ring spreads, but holds its mass
    import astropy.units as u

    ax = swiftest.visualize.ring(sim, "profile", times=3, distance_unit=u.Mm)
    assert len(ax.lines) == 3
    assert ax.lines[0].get_xdata().max() < 200.0  # in Mm, not m
    swiftest.visualize.ring(sim, "spacetime")
    with pytest.raises(ValueError):
        swiftest.visualize.ring(sim, "polar")
    animation = swiftest.visualize.ring_animation(sim, markers={"edge": 1.12e8})
    assert isinstance(animation, FuncAnimation)
    animation._func(1)
