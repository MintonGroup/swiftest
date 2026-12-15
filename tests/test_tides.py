"""Tidal evolution for both models under every integrator, conservation, and Arrow restart."""

import numpy as np
import pytest

import swiftest

INTEGRATORS = ["whm", "rmvs", "helio", "symba", "tu4", "ias15"]


def _run(
    simdir,
    lags,
    dt,
    steps,
    *,
    integrator="whm",
    model="CONSTANT_TIME_LAG",
    quality=(0, 0),
    eccentricity=0.02,
    spin_ratio=2.0,
    orbiters=(),
):
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        dt=dt,
        tstop=steps * dt,
        istep_out=1,
        dump_cadence=1,
        tides=True,
        tide_model=model,
        rotation=True,
        compute_conservation_values=True,
        general_relativity=False,
        verbose=False,
    )
    n = np.sqrt(sim.GU * 1.01)
    sim.add_body(
        name="Primary",
        mass=1.0,
        radius=0.2,
        k2=0.3,
        tidal_time_lag=lags[0],
        Q=quality[0],
        rh=[0, 0, 0],
        vh=[0, 0, 0],
        rot=[0, 0, spin_ratio * np.rad2deg(n)],
        Ip=[0.4] * 3,
    )
    sim.add_body(
        name="Satellite",
        mass=0.01,
        radius=0.1,
        k2=0.3,
        tidal_time_lag=lags[1],
        Q=quality[1],
        a=1.0,
        e=eccentricity,
        rot=[100, 0, 200],
        Ip=[0.4] * 3,
    )
    for orbiter in orbiters:
        sim.add_body(**orbiter)
    sim.run()
    return sim


@pytest.mark.parametrize("integrator", INTEGRATORS)
def test_tide_raised_on_primary(tmp_path, integrator):
    dt = 1e-6
    lag = 0.02
    control = _run(tmp_path / "control", (0, 0), dt, 1, integrator=integrator)
    tides = _run(tmp_path / "tides", (lag, 0), dt, 1, integrator=integrator)
    initial = tides.to_xarray("data").isel(time=0)
    r = initial.rh.sel(name="Satellite").values
    v = initial.vh.sel(name="Satellite").values
    spin = np.deg2rad(initial.rot.sel(name="Primary").values)
    radius = np.linalg.norm(r)
    radial = np.dot(v, r) * r / radius**2
    # REBOUNDx's CTL normalization for the dissipative force on the tide raiser.
    force = -6 * tides.GU * 0.01**2 * 0.3 * lag * 0.2**5 / radius**8 * (v - np.cross(spin, r) + 2 * radial)
    expected_dv = (1 / 0.01 + 1 / 1.0) * force * dt
    expected_dspin = -np.cross(r, force) * dt / (0.4 * 1.0 * 0.2**2)
    actual = tides.to_xarray("data").isel(time=-1)
    baseline = control.to_xarray("data").isel(time=-1)
    dv = (actual.vh - baseline.vh).sel(name="Satellite").values
    dspin = np.deg2rad((actual.rot - baseline.rot).sel(name="Primary").values)
    np.testing.assert_allclose(dv, expected_dv, rtol=1e-4, atol=1e-5 * np.linalg.norm(expected_dv))
    np.testing.assert_allclose(dspin, expected_dspin, rtol=1e-4, atol=1e-5 * np.linalg.norm(expected_dspin))
    assert dv[1] > 0 and dspin[2] < 0


@pytest.mark.parametrize("integrator", INTEGRATORS)
def test_tides_conserve_angular_momentum_and_restart(tmp_path, integrator):
    lags = (0.02, 0.01)
    sim = _run(tmp_path, lags, dt=2e-4, steps=40, integrator=integrator)
    data = sim.to_xarray("data")
    np.testing.assert_array_equal(data.tidal_time_lag, lags)
    c = sim.conservation
    angular_momentum = np.column_stack([c.L_orbit[axis] + c.L_rot[axis] for axis in "xyz"])
    np.testing.assert_allclose(angular_momentum - angular_momentum[0], 0, atol=1e-12)
    assert np.linalg.norm(data.rot.isel(time=-1) - data.rot.isel(time=0)) > 1e-3

    energy = np.asarray(c.TE)
    ledger = sim.ledger[sim.ledger.name == "tides"]
    dissipated = -np.asarray(ledger.E)
    assert np.all(np.diff(dissipated) >= 0)
    assert dissipated[-1] > 0
    np.testing.assert_allclose(energy[-1] + dissipated[-1], energy[0], atol=1e-9, rtol=0)

    restarted = swiftest.Simulation(simdir=tmp_path, read_data=True, param_file=f"param.{20:020d}.in", verbose=False)
    restarted.run()
    restarted_ledger = restarted.ledger[restarted.ledger.name == "tides"]
    np.testing.assert_allclose(restarted_ledger.E, -dissipated, rtol=1e-10, atol=1e-14)
    np.testing.assert_allclose(restarted.to_xarray("data").rot, data.rot, rtol=1e-12, atol=1e-10)


@pytest.mark.parametrize("integrator", INTEGRATORS)
@pytest.mark.parametrize(
    "spin_ratio, semidiurnal_sign, semimajor_axis_coefficient, eccentricity_coefficient",
    [(2.0, 1, 51 / 4, 57 / 8), (1.25, 1, -24, -45 / 4), (0.75, -1, -14, -39 / 4)],
)
def test_constant_q_secular_rates(
    tmp_path, integrator, spin_ratio, semidiurnal_sign, semimajor_axis_coefficient, eccentricity_coefficient
):
    eccentricity = 0.1
    quality = 10.0
    sim = _run(
        tmp_path,
        (0.0, 0.0),
        integrator=integrator,
        dt=2e-4,
        steps=25,
        model="constant_q",
        quality=(quality, 0.0),
        eccentricity=eccentricity,
        spin_ratio=spin_ratio,
    )
    data = sim.to_xarray("data").sel(name="Satellite")
    duration = float(data.time[-1] - data.time[0])
    mean_motion = np.sqrt(sim.GU * 1.01)
    frequency = mean_motion * (0.3 / quality) * 0.01 * 0.2**5
    expected_da = 3 * frequency * (semidiurnal_sign + eccentricity**2 * semimajor_axis_coefficient) * duration
    expected_de = eccentricity * frequency * eccentricity_coefficient * duration
    # The semimajor-axis rate is recovered from angular momentum and eccentricity.
    # Its difference from the independently truncated published rate is O(e**4).
    np.testing.assert_allclose(data.a[-1] - data.a[0], expected_da, rtol=0.008)
    np.testing.assert_allclose(data.e[-1] - data.e[0], expected_de, rtol=0.002)


@pytest.mark.parametrize("integrator", INTEGRATORS)
def test_constant_q_synchronous_circular_orbit(tmp_path, integrator):
    sim = _run(
        tmp_path,
        (0.0, 0.0),
        integrator=integrator,
        dt=2e-4,
        steps=20,
        model="CONSTANT_Q",
        quality=(10.0, 0.0),
        eccentricity=0.0,
        spin_ratio=1.0,
    )
    data = sim.to_xarray("data")
    np.testing.assert_allclose(data.a.sel(name="Satellite"), 1.0, atol=1e-12, rtol=0)
    np.testing.assert_allclose(data.rot.sel(name="Primary").diff("time"), 0.0, atol=1e-10, rtol=0)


@pytest.mark.parametrize("integrator", INTEGRATORS)
def test_constant_q_conservation_and_restart(tmp_path, integrator):
    sim = _run(tmp_path, (0.0, 0.0), dt=2e-4, steps=40, model="CONSTANT_Q", quality=(10.0, 30.0), integrator=integrator)
    data = sim.to_xarray("data")
    c = sim.conservation
    ledger = sim.ledger[sim.ledger.name == "tides"]
    energy = np.asarray(c.TE) - np.asarray(ledger.E)
    np.testing.assert_allclose(energy, energy[0], atol=1e-10, rtol=0)
    assert ledger.E[-1] < 0
    angular_momentum = np.column_stack([c.L_orbit[axis] + c.L_rot[axis] for axis in "xyz"])
    np.testing.assert_allclose(angular_momentum - angular_momentum[0], 0, atol=1e-12)
    assert np.linalg.norm(data.rot.isel(time=-1) - data.rot.isel(time=0)) > 1e-3

    restarted = swiftest.Simulation(simdir=tmp_path, read_data=True, param_file=f"param.{20:020d}.in", verbose=False)
    assert restarted.param["TIDE_MODEL"] == "CONSTANT_Q"
    restarted.run()
    restarted_data = restarted.to_xarray("data")
    np.testing.assert_array_equal(restarted_data.Q, [10.0, 30.0])
    for field in ("rh", "vh", "rot"):
        np.testing.assert_allclose(restarted_data[field], data[field], rtol=1e-12, atol=1e-10)


@pytest.mark.parametrize("integrator", INTEGRATORS)
def test_tides_between_orbiters_with_test_particle(tmp_path, integrator):
    # A second dissipating orbiter exercises the time-lag pair update between two orbiters, and a test particle checks
    # that each integrator carries the central body's tidal recoil into its own coordinates.
    moon = {
        "name": "Moon",
        "mass": 0.005,
        "radius": 0.08,
        "k2": 0.3,
        "tidal_time_lag": 0.01,
        "a": 1.6,
        "e": 0.01,
        "rot": [0, 50, 300],
        "Ip": [0.4] * 3,
    }
    particle = {"name": "Particle", "a": 4.0, "e": 0.05}
    sim = _run(tmp_path, (0.02, 0.01), dt=2e-4, steps=40, integrator=integrator, orbiters=(moon, particle))
    data = sim.to_xarray("data")
    c = sim.conservation
    angular_momentum = np.column_stack([c.L_orbit[axis] + c.L_rot[axis] for axis in "xyz"])
    np.testing.assert_allclose(angular_momentum - angular_momentum[0], 0, atol=1e-12)
    ledger = sim.ledger[sim.ledger.name == "tides"]
    np.testing.assert_allclose(np.asarray(c.TE) - np.asarray(ledger.E), c.TE[0], atol=1e-9, rtol=0)
    assert ledger.E[-1] < 0
    for name in ("Satellite", "Moon"):
        assert np.linalg.norm(data.rot.sel(name=name).isel(time=-1) - data.rot.sel(name=name).isel(time=0)) > 1e-6

    # Without dissipation the test particle must follow the same orbit: the tides move it only through the recoil
    reference = _run(
        tmp_path / "reference",
        (0.0, 0.0),
        dt=2e-4,
        steps=40,
        integrator=integrator,
        orbiters=({**moon, "tidal_time_lag": 0.0}, particle),
    )
    shift = data.rh.sel(name="Particle") - reference.to_xarray("data").rh.sel(name="Particle")
    assert float(np.abs(shift).max()) < 1e-6
