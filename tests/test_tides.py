"""Tidal evolution for both models under every integrator, conservation, and Arrow restart."""

import numpy as np
import pytest

import swiftest

INTEGRATORS = ["whm", "rmvs", "helio", "symba", "tu4", "ias15"]


def _frame_at(sim, t):
    """The index of the output frame at time t."""
    return int(np.argmin(np.abs(np.asarray(sim.frames.time) - t)))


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

    restarted = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    restarted.run(restart_from=_frame_at(restarted, 20 * restarted.param["DT"]))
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

    restarted = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert restarted.param["TIDE_MODEL"] == "CONSTANT_Q"
    restarted.run(restart_from=_frame_at(restarted, 20 * restarted.param["DT"]))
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


def _ringmoons_moon_run(simdir, as_seed, *, model, a0, moon_mass, k2, quality, tlag, spin, tstop, dt):
    """A moon outside a nearly massless Mars ring, kept as a SyMBA body or turned into a Ringmoons seed."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": True}},
        MU2KG=6.4171e23,
        DU2M=3.3895e6,
        TU="yr",
        tstop=tstop,
        dt=dt,
        tstep_out=tstop / 4,
        tide_model=model,
        verbose=False,
    )
    sim.clean()
    sim.add_body(
        name="Mars",
        mass=1.0,
        radius=1.0,
        rh=[0, 0, 0],
        vh=[0, 0, 0],
        rot=[0, 0, np.rad2deg(spin)],
        Ip=[0.366] * 3,
        k2=k2,
        Q=quality,
        tidal_time_lag=tlag,
    )
    r_p = 0.25 * sim.M2DU
    sim.ringmoons.set_parameter(
        nbins=32,
        r_outer=4.0,
        particle_radius=r_p,
        particle_density=1500.0 * sim.KG2MU / sim.M2DU**3,
    )
    sim.add_ring(mass_distribution={"type": "powerlaw", "sigma0": 1e-12 * sim.KG2MU / sim.M2DU**2, "alpha": 0.0, "edge": 4.0})
    sim.add_body(name="Moon", a=a0, e=0.0, inc=0.0, mass=moon_mass, radius=0.05, rot=[0, 0, 0], Ip=[0.4] * 3)
    gm = sim.init_cond["Gmass"].values.ravel()[0]
    # A moon below the minimum fragment mass becomes a seed at the end of the first step
    sim.set_parameter(minimum_fragment_gmass=(10.0 if as_seed else 0.1) * moon_mass * gm, gmtiny=1e-12 * gm, seed=1, verbose=False)
    sim.run()
    return sim


@pytest.mark.parametrize("model", ["CONSTANT_Q", "CONSTANT_TIME_LAG"])
def test_ringmoons_seeds_and_bodies_share_the_tide(tmp_path, model):
    """Ringmoons seeds migrate through the same tide kernel as the massive bodies, in either model, with the same ledger."""
    pa = pytest.importorskip("pyarrow")
    import pyarrow.ipc as ipc

    a0, moon_mass, k2, quality, tstop = 8.0, 1e-4, 0.3, 10.0, 0.2
    # Mars spinning at twice its rate (rad / yr), so that the moon is well outside the synchronous orbit. The time lag
    # gives the same torque as the constant-Q model
    spin = 2 * 2 * np.pi * 365.25 / 1.025957
    units = swiftest.Simulation(simdir=tmp_path / "units", MU2KG=6.4171e23, DU2M=3.3895e6, TU="yr", verbose=False)
    gm = units.GU  # G M of Mars in these units
    n = np.sqrt(gm * (1 + moon_mass) / a0**3)
    tlag = 1 / (4 * quality * (spin - n))
    lconstant_q = model == "CONSTANT_Q"
    kwargs = {
        "model": model,
        "a0": a0,
        "moon_mass": moon_mass,
        "k2": k2,
        "quality": quality if lconstant_q else 0.0,
        "tlag": 0.0 if lconstant_q else tlag,
        "spin": spin,
        "tstop": tstop,
        "dt": 2e-4,
    }
    body = _ringmoons_moon_run(tmp_path / "body", False, **kwargs)
    seed = _ringmoons_moon_run(tmp_path / "seed", True, **kwargs)

    a_body = body.to_xarray("data").a.sel(name="Moon").values
    with pa.memory_map(str(tmp_path / "seed" / "data.swiftest" / "seed_states.arrows")) as f:
        seeds = ipc.open_stream(f).read_all().to_pandas()
    a_seed = seeds[seeds.mass > 0.5 * moon_mass].a.values
    assert len(a_seed) == len(a_body) - 1  # The moon is a seed from the end of its first step on

    # Migration of a circular orbit outside synchronous rotation: da/dt = 2 T / (m n a), with the torque of the
    # constant-Q model (Cheng et al. 2014) or of the constant time lag (Eggleton et al. 1998). Each orbit is checked at
    # its own semimajor axis: the conversion leaves the seed's smaller than the body's by order m / M, so that the
    # system keeps its angular momentum
    def dadt(a):
        n = np.sqrt(gm * (1 + moon_mass) / a**3)
        if lconstant_q:
            torque = 1.5 * gm * moon_mass**2 * (k2 / quality) / a**6
        else:
            torque = 6 * gm * moon_mass**2 * k2 * tlag * (spin - n) / a**6
        return 2 * torque / (moon_mass * n * a)

    interval = tstop / 4
    for a in (a_body, a_seed):
        expected = dadt(0.5 * (a[1:] + a[:-1])) * interval
        np.testing.assert_allclose(np.diff(a), expected, rtol=1e-3)

    # In the seed run, the ledger closes the energy: the tides, the ring ("ringmoons") and the conversion of the moon into
    # a seed ("ringmoons_conversions"). The angular momentum is conserved from the start
    c = seed.conservation
    names = set(seed.ledger.name)
    assert {"tides", "ringmoons", "ringmoons_conversions"} <= names
    ledger_total = sum(np.asarray(seed.ledger[seed.ledger.name == name].E) for name in names)
    closed = np.asarray(c.TE) - ledger_total - np.asarray(c.E_untracked)
    dissipated = -np.asarray(seed.ledger[seed.ledger.name == "tides"].E)
    assert dissipated[-1] > 0
    # TE is dominated by the spin energy of Mars, so its rounding sets the tolerance
    np.testing.assert_allclose(closed - closed[0], 0, atol=1e-13 * abs(closed[0]))
    assert 1e-13 * abs(closed[0]) < 1e-3 * dissipated[-1]
    # The spin of Mars, which holds most of Lz, is kept in degrees, so it rounds by about an ulp at each tide half-step
    Lz = np.asarray(c.L_orbit.z) + np.asarray(c.L_rot.z)
    tolerance = 4 * round(tstop / 2e-4) * np.spacing(abs(Lz[0]))
    np.testing.assert_allclose(Lz - Lz[0], 0, atol=tolerance)
    exchanged = abs(c.L_rot.z[-1] - c.L_rot.z[0])
    assert tolerance < 1e-2 * exchanged
