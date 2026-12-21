"""Verify secular spin torques against fixed-orbit solutions."""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import swiftest

IP = [0.2, 0.3, 0.4]
OMEGA = 2 * np.pi / 21600
RADIUS = 1000
DENSITY = 2500
TILT = np.deg2rad(60)
AXIAL_RATE = 7e-20
TILT_RATE = -1e-18


DT = 0.025
# T+U has no Kepler drift, so it needs a shorter step: at DT its fourth-order error in the orbit would slow the spin's
# precession by about 1e-6
STEP = {"tu4": DT / 8}


def _coefficients(rows, distance_au=2.5, eccentricity=0.2, polar_moment=IP[2], luminosity=swiftest.L_SUN):
    """YORP table coefficients that give the test asteroid the tabulated angular accelerations (rad/s^2) on its orbit."""
    table = np.array(rows, dtype=np.float64)
    table[:, 1:] = swiftest.tool.yorp_torque_coefficients(table[:, 1:], radius=RADIUS, density=DENSITY,
                                                          polar_moment=polar_moment, distance=distance_au * swiftest.AU2M,
                                                          luminosity=luminosity, eccentricity=eccentricity)  # fmt: skip
    return table


def _frame_at(sim, t):
    """The index of the output frame at time t."""
    return int(np.argmin(np.abs(np.asarray(sim.frames.time) - t)))


def _setup(simdir, integrator="rmvs", **kwargs):
    dt = STEP.get(integrator, DT)
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=10.0,
        dt=dt,
        istep_out=round(2.5 / dt),
        dump_cadence=1,
        general_relativity=False,
        verbose=False,
        **kwargs,
    )
    sim.add_solar_system_body(name=["Sun"])
    sim.add_body(
        name="Test asteroid",
        mass=4 * np.pi / 3 * RADIUS**3 * DENSITY / sim.MU2KG,
        radius=RADIUS / sim.DU2M,
        a=2.5,
        e=0.2,
        inc=0,
        capom=0,
        omega=0,
        capm=0,
        Ip=IP,
        rot=np.degrees(OMEGA * sim.TU2S) * np.array([np.sin(TILT), 0, np.cos(TILT)]),
    )
    return sim


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_secular_precession(tmp_path, integrator):
    sim = _setup(tmp_path, integrator=integrator, rotation=True)
    sim.run()
    data = sim.to_xarray("data").sel(name="Test asteroid")
    spin = np.deg2rad(data.rot.values)
    shape = (IP[2] - np.mean(IP[:2])) / IP[2]
    mu = float(sim.init_cond.Gmass.isel(name=0).item())
    alpha = 1.5 * mu * shape / (2.5**3 * (1 - 0.2**2) ** 1.5 * OMEGA * sim.TU2S)
    phase = -alpha * np.cos(TILT) * data.time.values
    expected = (
        OMEGA
        * sim.TU2S
        * np.column_stack([np.sin(TILT) * np.cos(phase), np.sin(TILT) * np.sin(phase), np.full_like(phase, np.cos(TILT))])
    )
    np.testing.assert_allclose(spin, expected, rtol=1e-9, atol=1e-8)


@pytest.mark.parametrize("integrator", ["rmvs", "whm", "tu4", "ias15"])
def test_yorp_precession_and_restart(tmp_path, integrator):
    # Near 60 degrees the two neighboring Hermite polynomials share the tabulated value and slope.
    sim = _setup(tmp_path, integrator=integrator, rotation=True)
    rows = [
        [0, AXIAL_RATE, 0],
        [30, AXIAL_RATE, TILT_RATE],
        [60, AXIAL_RATE, TILT_RATE],
        [90, AXIAL_RATE, TILT_RATE],
        [180, AXIAL_RATE, 0],
    ]
    rows = _coefficients(rows)
    table = sim.set_yorp_tables({"Test asteroid": rows}, efficiency={"Test asteroid": 0.33}, enabled=False)
    assert not sim.param["YORP"]
    sim.set_feature(yorp=True)
    saved_table = table.read_bytes()
    with pytest.raises(ValueError, match="increase strictly"):
        sim.set_yorp_tables({"Test asteroid": rows[::-1]})
    assert table.read_bytes() == saved_table
    sim.run()
    data = sim.to_xarray("data").sel(name="Test asteroid")
    time = data.time.values * float(sim.TU2S)
    shape = (IP[2] - np.mean(IP[:2])) / IP[2]
    mu = float(sim.init_cond.Gmass.isel(name=0).item()) / float(sim.TU2S) ** 2
    coefficient = 1.5 * mu * shape / (2.5**3 * (1 - 0.2**2) ** 1.5)

    def rhs(_, state):
        omega, tilt, _ = state
        return [0.33 * AXIAL_RATE, 0.33 * TILT_RATE / omega, -coefficient * np.cos(tilt) / omega]

    omega, tilt, phase = solve_ivp(rhs, (0, time[-1]), [OMEGA, TILT, 0], t_eval=time, rtol=1e-12, atol=1e-14).y
    expected = omega[:, None] * np.column_stack([np.sin(tilt) * np.cos(phase), np.sin(tilt) * np.sin(phase), np.cos(tilt)])
    spin = np.deg2rad(data.rot.values) / float(sim.TU2S)
    np.testing.assert_allclose(spin, expected, rtol=1e-9, atol=3e-15)

    # The angular impulse ledger must include both contributions to the observed spin change.
    ledger = sim.ledger
    delta_L = []
    for name in ("yorp", "spin_precession"):
        last = ledger[ledger.name == name].L[-1]
        delta_L.append([last.x, last.y, last.z])
    inertia = IP[2] * float(data.mass.values[0]) * (RADIUS / sim.DU2M) ** 2
    np.testing.assert_allclose(np.sum(delta_L, axis=0) / (inertia * sim.TU2S), spin[-1] - spin[0], rtol=2e-7, atol=1e-16)

    istep_restart = round(5.0 / STEP.get(integrator, DT))
    restart = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert restart.param["YORP"] and restart.param["ROTATION"]
    assert restart.param["YORP_FILE"] == table.name
    restart.run(restart_from=_frame_at(restart, istep_restart * STEP.get(integrator, DT)))
    actual = restart.to_xarray("data").sel(name="Test asteroid").rot.values
    np.testing.assert_allclose(actual, data.rot.values, rtol=1e-12, atol=1e-8)


def test_yorp_stall_with_yarkovsky(tmp_path):
    # A deliberately large negative axial rate crosses zero within the first spin update.
    table = tmp_path / "yorp.in"
    big = float(_coefficients([[0, -1e-8, 0], [180, -1e-8, 0]])[0, 1])
    table.write_text(f'1\n"Test asteroid" 1 2\n0 {big!r} 0\n180 {big!r} 0\n')
    sim = _setup(tmp_path, yorp=True, yorp_file=table.name, rotation=True)
    sim.modify_body(name="Test asteroid", albedo=0.1, emissivity=0.9, gamma=40 * sim.TU2S**2.5 / sim.MU2KG)
    sim.set_feature(yarkovsky=True)
    sim.run()
    data = sim.to_xarray("data").sel(name="Test asteroid")
    np.testing.assert_array_equal(data.rot.values[1:], 0.0)
    assert np.isfinite(data.rh.values).all()
    assert np.isfinite(data.vh.values).all()


def test_rotation_disabled_skips_spin_precession(tmp_path):
    sim = _setup(tmp_path, rotation=False, collision_model="MERGE", compute_conservation_values=True)
    assert not sim.param["ROTATION"]
    sim.run()
    assert "rot" not in sim.to_xarray("data")
    if sim.ledger is not None:
        assert "spin_precession" not in sim.ledger.name.to_list()


@pytest.mark.parametrize("event", ["ejection", "test_particle_impact"])
def test_whm_fused_precession_at_output_and_discard(tmp_path, event):
    def run(cadence):
        sim = _setup(tmp_path / str(cadence), integrator="whm", rotation=True, compute_conservation_values=True)
        sim.modify_body(name="Test asteroid", rot=[30.0, 0.0, 20.0], radius=0.001)
        if event == "ejection":
            sim.add_body(name="Escaper", a=3.0, e=0.2, mass=1e-8, radius=1e-4, Ip=IP, rot=[30.0, 0.0, 20.0])
            sim.set_parameter(rmax=3.2, verbose=False)
        else:
            asteroid = sim.init_cond.sel(name="Test asteroid").isel(time=0)
            sim.add_body(name="Tracer", rh=asteroid.rh.values + [0.0001, 0, 0], vh=asteroid.vh.values)
        sim.run(istep_out=cadence)
        return sim

    # Output every step forces synchronized half-kicks throughout the reference.
    # Sparse output allows fusion, except where the unsynchronized spin would
    # be recorded in a discard or impact snapshot.
    dense, sparse = run(1), run(80)
    sparse_data = sparse.to_xarray("data")
    dense_data = dense.to_xarray("data").sel(time=sparse_data.time)
    for field in ("rh", "vh"):
        np.testing.assert_array_equal(sparse_data[field], dense_data[field])
    np.testing.assert_allclose(sparse_data.rot, dense_data.rot, rtol=1e-11, atol=1e-11)

    def impulse(sim):
        ledger = sim.ledger[sim.ledger.name == "spin_precession"]
        sample = ledger.L[np.isin(ledger.time.to_numpy(), sparse_data.time.values)]
        return np.column_stack([sample[component].to_numpy() for component in ("x", "y", "z")])

    dense_impulse = impulse(dense)
    np.testing.assert_allclose(impulse(sparse), dense_impulse, rtol=1e-10, atol=np.abs(dense_impulse).max() * 1e-12)

    sparse_events = sparse.to_xarray("collisions")
    dense_events = dense.to_xarray("collisions")
    assert sparse_events.sizes["collision_id"] == 1
    discard_times = sparse.to_xarray("data").discard_time.values
    assert sparse_events.time.item() == discard_times.min()
    assert sparse_events.time.item() not in sparse_data.time.values
    assert np.isfinite(sparse_events.rot).any()
    np.testing.assert_array_equal(sparse_events.name, dense_events.name)
    np.testing.assert_allclose(sparse_events.rot, dense_events.rot, rtol=1e-11, atol=1e-11)

    restart = swiftest.Simulation(simdir=sparse.simdir, read_data=True, verbose=False)
    restart.run(restart_from=_frame_at(restart, 80 * restart.param["DT"]))
    np.testing.assert_array_equal(restart.to_xarray("data").rot, sparse_data.rot)


def _satellite_yorp(simdir, light=1.0):
    """A moon of a planet lit by the Sun of an external perturber simulation, with a YORP table but no figure torque."""
    sim = swiftest.Simulation(simdir=simdir, integrator="whm", DU="AU", TU="d", MU="Msun", tstop=100.0, dt=0.03,
                              tstep_out=10.0, rotation=True, general_relativity=False, verbose=False)  # fmt: skip
    planet_m = 3.2e-7
    sim.add_body(name="Planet", mass=planet_m, radius=3.4e6 / sim.DU2M, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    # The moon's orbit is tilted 30 degrees from the planet's orbit about the Sun, which lies in the xy plane: the obliquity
    # is measured from the planet's orbit, not the moon's
    sim.add_body(name="Moon", mass=4 * np.pi / 3 * RADIUS**3 * DENSITY / sim.MU2KG, radius=RADIUS / sim.DU2M, a=1e-4,
                 e=0.0, inc=30.0, capom=0.0, omega=0.0, capm=0.0, Ip=[0.4, 0.4, 0.4],
                 rot=np.degrees(OMEGA * sim.TU2S) * np.array([np.sin(TILT), 0, np.cos(TILT)]))  # fmt: skip
    gm_sun = swiftest.constants.GMSun * sim.TU2S**2 / sim.DU2M**3
    mu = np.array([gm_sun * (1.0 + planet_m)])
    rh, vh = swiftest.core.el2xv(mu, np.array([1.5]), *(np.zeros(1) for _ in range(5)))
    child = sim.add_external_perturbers(host_rh=np.ravel(rh)[:3], host_vh=np.ravel(vh)[:3],
                                        step_multiplier=1, verbose=False)  # fmt: skip
    # One perturber step per step: the Sun's velocity then comes from the perturber run, not from the spline's derivative
    luminosity = light * swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2) if light else None
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / sim.DU2M, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                   luminosity=luminosity)  # fmt: skip
    # The 45 and 60 degree nodes both get zero slope, so the table is flat between them, where the tilt stays
    rows = [[0, 1e-13, 0]] + [[tilt, 1e-13, -1e-12] for tilt in (30, 45, 60, 75, 90)] + [[180, 1e-13, 0]]
    # Coefficients that give these angular accelerations (rad/s^2) 1.5 au from the modern Sun on a circular orbit
    sim.set_yorp_tables({"Moon": _coefficients(rows, distance_au=1.5, eccentricity=0.0, polar_moment=0.4)}, efficiency=1.0)
    return sim


@pytest.mark.parametrize("light", [1.0, 0.25])
def test_yorp_on_a_satellite_lit_by_an_external_sun(tmp_path, light):
    # The torque follows the flux at the planet's distance from the Sun, 1.5 au, not at the moon's from the planet, and the
    # Sun's luminosity (a quarter of the modern Sun's in the second case); the tilt is from the planet's orbit normal (z).
    # The flat segment of the table gives the analytic solution of the YORP example.
    sim = _satellite_yorp(tmp_path, light=light)
    sim.run()
    data = sim.to_xarray("data").sel(name="Moon")
    seconds = data.time.values * float(sim.TU2S)
    spin = np.deg2rad(data.rot.values) / float(sim.TU2S)
    speed = np.linalg.norm(spin, axis=1)
    tilt = np.arccos(spin[:, 2] / speed)
    f, g = light * 1e-13, light * -1e-12
    np.testing.assert_allclose(speed, OMEGA + f * seconds, rtol=1e-10)
    np.testing.assert_allclose(tilt, TILT + (g / f) * np.log1p(f * seconds / OMEGA), rtol=0, atol=1e-8)
    assert tilt[-1] < TILT - np.deg2rad(light)


def test_yorp_needs_a_light_source(tmp_path):
    sim = _satellite_yorp(tmp_path, light=0.0)
    with pytest.raises(ValueError, match="YORP needs a light source"):
        sim.run()
