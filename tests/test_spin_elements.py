"""Test the orbital-frame spin interface and its Arrow and Xarray outputs."""

import numpy as np
import pytest

import swiftest


def test_spin_elements_round_trip(tmp_path):
    sim = swiftest.Simulation(simdir=tmp_path, integrator="whm", TU="d", verbose=False, rotation=False)
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=["Inclined", "Coplanar"],
        a=[1, 2],
        inc=[30, 180],
        capom=[40, 0],
        mass=[1e-12, 1e-12],
        radius=[1e-7, 1e-7],
        obliquity=[120, 90],
        precession_angle=[-15, 90],
        rotation_period=0.25,
    )
    ic = sim.init_cond.sel(name=["Inclined", "Coplanar"]).isel(time=0)
    elements = ic.swiftest.spin_elements()
    np.testing.assert_allclose(elements.obliquity, [120, 90], atol=1e-12)
    np.testing.assert_allclose(elements.precession_angle, [345, 90], atol=1e-12)
    np.testing.assert_allclose(elements.rotation_period, 0.25)
    # A retrograde orbit uses the negative y direction as the forward transverse direction.
    np.testing.assert_allclose(ic.rot.sel(name="Coplanar") / (360 / 0.25), [0, -1, 0], atol=1e-12)
    angles = ic.swiftest.xv2el(GMcb=sim.init_cond.Gmass.sel(name="Sun").item()).drop_vars(["rh", "vh"]).swiftest.spin_elements()
    np.testing.assert_allclose(angles.obliquity, elements.obliquity, atol=1e-12)

    sim.modify_body(name="Inclined", obliquity=65, rotation_period=0.5)
    sim.run(tstop=1, dt=0.1, istep_out=5, dump_cadence=0)
    traj = sim.trajectory("Inclined", compute_spin_elements=True)
    assert len(traj) == 3
    np.testing.assert_allclose(traj.obliquity, 65, atol=1e-10)
    np.testing.assert_allclose(traj.precession_angle, 345, atol=1e-10)
    np.testing.assert_allclose(traj.rotation_period, 0.5)
    np.testing.assert_allclose(sim.to_xarray().swiftest.spin_elements().sel(name="Inclined").obliquity, traj.obliquity)


def test_spin_elements_from_cartesian_state(tmp_path):
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    sim.add_solar_system_body("Sun")
    info = {"name": "Polar orbit", "rh": [0, 0, 1], "vh": [1, 0, 0], "radius": 1e-7, "mass": 1e-12}
    # Angular momentum points north along +y. The ascending node lies along -x.
    sim.add_body(**info, obliquity=90, rotation_period=2)
    np.testing.assert_allclose(sim.init_cond.rot.sel(name="Polar orbit").isel(time=0), [-180, 0, 0], atol=1e-12)
    sim.modify_body(name="Polar orbit", obliquity=0)
    pole = sim.init_cond.swiftest.spin_elements().sel(name="Polar orbit")
    np.testing.assert_allclose(pole.obliquity, 0, atol=1e-12)
    assert np.isnan(pole.precession_angle).all()
    np.testing.assert_allclose(pole.rotation_period, 2)
    with pytest.raises(ValueError, match="rot or spin elements"):
        sim.modify_body(name="Polar orbit", rot=[0, 1, 0], obliquity=60)
    with pytest.raises(ValueError, match="between 0 and 180"):
        sim.modify_body(name="Polar orbit", obliquity=181)
    sim.modify_body(name="Polar orbit", rot=[0, 0, 0])
    assert np.isnan(sim.init_cond.swiftest.spin_elements().sel(name="Polar orbit").obliquity).all()
    with pytest.raises(ValueError, match="Supply rotation_period"):
        sim.modify_body(name="Polar orbit", obliquity=45)
