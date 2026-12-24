"""The tides of rubble piles: rheology presets, modes that slip by friction and the Roche-limit check (#291)."""

from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

import swiftest
from swiftest.rheology import flat_q_modes, rubble_pile_modes

# --- The presets ---


def _lag(modes, w):
    wt = np.multiply.outer(w, modes.relaxation_time)
    return (modes.k2_mode * wt / (1 + wt**2)).sum(axis=-1)


def test_flat_q_modes_have_a_flat_lag_over_the_band():
    modes = flat_q_modes(0.01, 1e-3, 0.1, 10.0)
    w = np.geomspace(2 * np.pi / 10.0, 2 * np.pi / 0.1, 500)
    np.testing.assert_allclose(_lag(modes, w), 1e-3, rtol=1e-3)
    assert modes.k2_elastic == 0.01
    assert np.all(modes.k2_mode > 0) and np.all(modes.relaxation_time > 0)
    # Outside the band the lag falls off
    assert _lag(modes, 2 * np.pi / 1e4) < 1e-2 * 1e-3


def test_the_rubble_pile_presets():
    """
    The Love number of Goldreich & Sari (2009, Eq. 26), 1e-5 per km of radius, and the Q / k2 of binary asteroids,
    3e5 per km (Nimmo & Matsuyama 2019, Eq. 8), or the 50 of an excited state (Burnett et al. 2026)
    """
    w = 2 * np.pi / np.geomspace(0.2, 5.0, 50)
    plain = rubble_pile_modes(400.0, 0.1, 10.0)
    assert plain.k2_elastic == pytest.approx(4e-6, rel=1e-12)
    np.testing.assert_allclose(_lag(plain, w), 1 / 1.2e5, rtol=1e-3)
    excited = rubble_pile_modes(80.0, 0.1, 10.0, excited=True)
    assert excited.k2_elastic == pytest.approx(8e-7, rel=1e-12)
    np.testing.assert_allclose(_lag(excited, w), 1 / 50.0, rtol=1e-3)
    given = rubble_pile_modes(80.0, 0.1, 10.0, q_over_k2=1e3)
    np.testing.assert_allclose(_lag(given, w), 1e-3, rtol=1e-3)


def test_add_body_takes_a_rheology_preset(tmp_path):
    """A preset fills the elastic Love number and the modes, flat over 0.1 to 10 spin periods unless a band is given."""
    sim = swiftest.Simulation(simdir=tmp_path, rotation=True, MU="kg", DU="km", TU="d", verbose=False)
    sim.add_body(name="Didymos", mass=5.4e11, radius=0.38, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=[0.0, 0.0, 3600.0],
                 Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], rheology="rubble_pile")  # fmt: skip
    sim.add_body(name="Dimorphos", mass=4.3e9, radius=0.075, a=1.19, rot=[0.0, 0.0, 720.0], Ip=[0.4, 0.4, 0.4],
                 attitude=[1.0, 0.0, 0.0, 0.0], rheology="rubble_pile_excited", tidal_band=[0.05, 2.0])  # fmt: skip
    ic = sim.init_cond
    for name, preset in {
        "Didymos": rubble_pile_modes(380.0, 0.01, 1.0),
        "Dimorphos": rubble_pile_modes(75.0, 0.05, 2.0, excited=True),
    }.items():
        body = ic.sel(name=name)
        love = body.k2_mode.values.ravel()
        tau = body.relaxation_time.values.ravel()
        keep = np.isfinite(love)
        assert float(body.k2_elastic.squeeze()) == pytest.approx(preset.k2_elastic, rel=1e-12)
        np.testing.assert_allclose(love[keep], preset.k2_mode, rtol=1e-12)
        np.testing.assert_allclose(tau[keep], preset.relaxation_time, rtol=1e-12)
        assert float(body.k2_fluid.squeeze()) == pytest.approx(preset.k2_elastic + preset.k2_mode.sum(), rel=1e-12)


@pytest.mark.parametrize(
    "arguments, match",
    [
        ({"rheology": "sandpile", "rot": [0.0, 0.0, 1.0]}, "rheology must be one of"),
        ({"rheology": "rubble_pile"}, "needs the spin"),
        ({"rheology": "rubble_pile", "rot": [0.0, 0.0, 1.0], "k2_fluid": 1.0}, "replaces"),
        ({"q_over_k2": 100.0}, "go with a rheology"),
        ({"k2_mode": [0.5, 1.0], "relaxation_time": [0.0, 0.0], "friction_yield": [0.1]}, "must match"),
        ({"k2_mode": [0.5], "relaxation_time": [0.0], "friction_yield": [-0.1]}, "nonnegative"),
        ({"k2_mode": [0.5], "relaxation_time": [0.1], "friction_yield": [0.1]}, "has no relaxation_time"),
        ({"friction_yield": [0.1]}, "needs relaxation modes"),
    ],
)
def test_the_presets_and_yields_are_checked(tmp_path, arguments, match):
    sim = swiftest.Simulation(simdir=tmp_path, rotation=True, verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    with pytest.raises(ValueError, match=match):
        sim.add_body(name="Moon", mass=1e-6, radius=1e-3, a=1.0, attitude=[1.0, 0.0, 0.0, 0.0], **arguments)


# --- Tidal evolution of a binary (Goldreich & Sari 2009) ---


def _binary_sim(simdir, primary_tide, k_primary=0.3, q=10.0, ratio=0.3, e=0.05, norbit=1000):
    """
    A primary of radius a / 4 and a secondary ``ratio`` times its size, of the same density, in an orbit of eccentricity
    ``e``. Only one of them raises a tide: the primary, spinning at four times the mean motion, or the secondary, in
    synchronous rotation with a large moment of inertia, so that it turns uniformly. Each has a Love number in proportion
    to its radius, k_primary for the primary, and the same flat Q over the frequencies of its tide. Their observed figures
    are spheres.
    """
    radius, a = 0.25, 1.0
    mass = ratio**3
    sim = swiftest.Simulation(simdir=simdir, integrator="whm", DU="AU", TU="y", MU="Msun", general_relativity=False,
                              rotation=True, verbose=False)  # fmt: skip
    n = np.sqrt(sim.GU * (1 + mass) / a**3)
    period = 2 * np.pi / n
    sim.set_parameter(tstop=norbit * period, dt=period / 200, tstep_out=norbit * period / 100)

    def modes(k):
        m = flat_q_modes(k, k / q, period / 20, 3 * period)
        return {"k2_elastic": m.k2_elastic, "k2_mode": m.k2_mode, "relaxation_time": m.relaxation_time}

    if primary_tide:
        sim.add_body(name="Primary", mass=1.0, radius=radius, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                     rot=[0.0, 0.0, np.degrees(4 * n)], Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0],
                     **modes(k_primary))  # fmt: skip
        sim.add_body(name="Secondary", mass=mass, radius=ratio * radius, a=a, e=e)
    else:
        sim.add_body(name="Primary", mass=1.0, radius=radius, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(name="Secondary", mass=mass, radius=ratio * radius, a=a, e=e, rot=[0.0, 0.0, np.degrees(n)],
                     Ip=[40.0, 40.0, 40.0], attitude=[1.0, 0.0, 0.0, 0.0], **modes(k_primary * ratio))  # fmt: skip
    sim.run()
    secondary = sim.to_xarray("data").sel(name="Secondary")
    rate = np.polyfit(secondary.time.values * n, np.log(secondary.e.values), 1)[0]
    return rate, mass, ratio * radius, radius, a


def test_the_eccentricity_of_a_binary_of_rubble_piles_damps_at_19_28(tmp_path):
    """
    The tide on the primary raises the eccentricity at (1/e) de/dt = (57/8) (k_p / Q_p) (M_s / M_p) (R_p / a)^5 n, and
    the tide on the synchronous secondary damps it at (21/2) (k_s / Q_s) (M_p / M_s) (R_s / a)^5 n (Goldreich & Sari
    2009, Eqs. 22-23). With equal densities and Q, and Love numbers in proportion to the radii as those of rubble piles,
    the ratio of the two is 19/28 for any size ratio (Eq. 30), so the eccentricity damps.
    """
    k, q = 0.3, 10.0
    raise_rate, ms, rs, rp, a = _binary_sim(tmp_path / "primary", True, k_primary=k, q=q)
    damp_rate, *_ = _binary_sim(tmp_path / "secondary", False, k_primary=k, q=q)
    assert raise_rate == pytest.approx(57 / 8 * k / q * ms * (rp / a) ** 5, rel=0.02)
    assert damp_rate == pytest.approx(-21 / 2 * k * rs / rp / q / ms * (rs / a) ** 5, rel=0.02)
    assert raise_rate / damp_rate == pytest.approx(-19 / 28, rel=0.02)


# --- Modes that slip by friction ---

M_DIDYMOS, M_DIMORPHOS, A_BINARY = 5.4e11, 4.3e9, 1.19  # kg, kg, km
AXES = np.array([0.090, 0.070, 0.060])  # semi-axes of Dimorphos, km
R_DIMORPHOS = float(np.prod(AXES) ** (1 / 3))
IP_DIMORPHOS = np.array([AXES[1] ** 2 + AXES[2] ** 2, AXES[0] ** 2 + AXES[2] ** 2, AXES[0] ** 2 + AXES[1] ** 2]) / (
    5 * R_DIMORPHOS**2
)


def _iwan(thresholds, k_mode=0.04):
    """
    The Love numbers of modes that slip by friction, each with the yield at which a libration of its threshold (degrees)
    makes the tide of Didymos sweep past it: the tide's size per M R^2 is k_f sqrt(2/3) (M_p / M_s) (R_s / a)^3, turned by
    twice the libration, and the mode's share of it is k_i / k_f.
    """
    tide = np.sqrt(2 / 3) * (M_DIDYMOS / M_DIMORPHOS) * (R_DIMORPHOS / A_BINARY) ** 3
    thresholds = np.radians(np.asarray(thresholds, dtype=float))
    k = np.full(len(thresholds), k_mode)
    return {"k2_elastic": 1e-5 * R_DIMORPHOS, "k2_mode": k, "relaxation_time": np.zeros(len(k)),
            "friction_yield": k * tide * 2 * thresholds}  # fmt: skip


def _librating_dimorphos(simdir, years, integrator="whm", libration=10.0, **response):
    """
    Dimorphos in a circular orbit about a spherical Didymos, its long axis toward it and spinning faster than the mean
    motion, so that it librates freely with an amplitude of ``libration`` degrees. Gives the simulation and the
    libration angle at each output.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="kg", DU="km", TU="d", general_relativity=False,
                              rotation=True, compute_conservation_values=True, verbose=False)  # fmt: skip
    n = np.sqrt(sim.GU * (M_DIDYMOS + M_DIMORPHOS) / A_BINARY**3)
    period = 2 * np.pi / n
    w0 = n * np.sqrt(3 * (IP_DIMORPHOS[1] - IP_DIMORPHOS[0]) / IP_DIMORPHOS[2])
    sim.set_parameter(tstop=years * 365.25, dt=period / 100, tstep_out=12 * period / 100)
    sim.add_body(name="Didymos", mass=M_DIDYMOS, radius=0.38, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Dimorphos", mass=M_DIMORPHOS, radius=R_DIMORPHOS, a=A_BINARY, rot=[0.0, 0.0, np.degrees(n + np.radians(libration) * w0)],
                 Ip=IP_DIMORPHOS, attitude=[0.0, 0.0, 0.0, 1.0], **response)  # fmt: skip
    sim.run()
    return sim, libration_angle(sim)


def libration_angle(sim):
    """The angle of the long axis of Dimorphos from the direction to Didymos (degrees)."""
    body = sim.to_xarray("data").sel(name="Dimorphos")
    long_axis = Rotation.from_quat(body.attitude.values[:, [1, 2, 3, 0]]).apply([1.0, 0.0, 0.0])
    toward = -body.rh.values / np.linalg.norm(body.rh.values, axis=1)[:, np.newaxis]
    return np.degrees(np.arctan2(np.cross(toward, long_axis)[:, 2], np.sum(toward * long_axis, axis=1)))


def _tides(sim):
    led = sim.ledger
    return np.asarray(led[led.name == "tides"].E)


def test_modes_that_slip_by_friction_hold_below_their_yield(tmp_path):
    """
    A libration that sweeps the tide less than the yields of the modes leaves them where they started: they act as a
    frozen figure, take no energy, and the libration goes on undamped as that of a rigid body.
    """
    rigid, lib_rigid = _librating_dimorphos(tmp_path / "rigid", 0.2)
    _, lib = _librating_dimorphos(tmp_path / "held", 0.2, **_iwan([15.0, 30.0]))
    amplitude = np.abs(lib[-80:]).max()
    assert amplitude == pytest.approx(np.abs(lib_rigid[-80:]).max(), rel=0.02)
    assert amplitude == pytest.approx(np.abs(lib[:80]).max(), rel=0.02)


def test_modes_that_slip_by_friction_damp_a_libration_down_to_their_yield(tmp_path):
    """
    Modes that slip by friction damp a libration that sweeps the tide past their yields, until it is below the smallest:
    the libration is then left with an amplitude near that threshold, while a viscous rubble pile damps it on to zero.
    The energy the friction takes is booked to the tides.
    """
    friction, lib_friction = _librating_dimorphos(tmp_path / "friction", 1.0, **_iwan([2.0, 4.0, 8.0]))
    viscous, lib_viscous = _librating_dimorphos(tmp_path / "viscous", 1.0, rheology="rubble_pile_excited")
    late = slice(-400, None)
    assert 2.0 < np.abs(lib_friction[late]).max() < 2.8
    assert np.abs(lib_viscous[late]).max() < 1.0
    tides = _tides(friction)
    assert tides[-1] < 0.0
    # Once the libration is below the smallest yield, the friction takes no more energy
    assert abs(tides[-1] - tides[-10]) < 1e-3 * abs(tides[-1])
    cons = friction.conservation
    assert abs(np.asarray(cons["dE_numerical"])[-1]) < 1e-2 * abs(tides[-1])


def test_ias15_follows_the_friction_of_the_splitting(tmp_path):
    """
    IAS15 integrates the modes that slip by friction with the orbits, and takes the same energy from the libration. Their
    rate jumps where a mode starts to slip, which the quadrature of the power over a sub-step does not resolve, so the
    energy is booked to about a percent.
    """
    response = _iwan([2.0, 4.0, 8.0])
    whm, lib_whm = _librating_dimorphos(tmp_path / "whm", 0.05, **response)
    ias15, lib_ias15 = _librating_dimorphos(tmp_path / "ias15", 0.05, integrator="ias15", **response)
    assert _tides(ias15)[-1] == pytest.approx(_tides(whm)[-1], rel=0.02)
    np.testing.assert_allclose(lib_ias15, lib_whm, rtol=0, atol=0.2)
    cons = ias15.conservation
    assert abs(np.asarray(cons["dE_numerical"])[-1]) < 2e-2 * abs(_tides(ias15)[-1])


@pytest.mark.parametrize("integrator", ["whm", "ias15"])
def test_a_restart_with_modes_that_slip_by_friction_is_exact(tmp_path, integrator):
    """The modes that slip by friction are saved with each frame, and a restart takes the same steps."""
    full, _ = _librating_dimorphos(tmp_path / "full", 0.01, integrator=integrator, **_iwan([2.0, 4.0]))
    # The restart rewrites the output that full has mapped, so full is read first
    a = full.to_xarray("data")
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=10)
    b = restart.to_xarray("data")
    for var in ("rh", "rot", "Ip", "attitude"):
        np.testing.assert_array_equal(b[var].values[-1], a[var].values[-1])


def test_the_output_gives_back_the_yields(tmp_path):
    response = _iwan([2.0, 4.0])
    sim, _ = _librating_dimorphos(tmp_path, 0.002, **response)
    body = sim.to_xarray("data").sel(name="Dimorphos")
    np.testing.assert_array_equal(body.friction_yield.values.ravel(), response["friction_yield"])


# --- The Roche limit ---


def test_a_figure_that_responds_inside_the_roche_limit_is_warned(tmp_path):
    """The response is linear, so a body that starts inside the fluid Roche limit 2.44 R (M / m)^(1/3) is warned."""
    for name, a in (("inside", 2.0), ("outside", 3.0)):
        sim = swiftest.Simulation(simdir=tmp_path / name, rotation=True, MU="kg", DU="km", TU="d", tstop=0.01, dt=0.001,
                                  general_relativity=False, verbose=False)  # fmt: skip
        sim.add_body(name="Primary", mass=1e12, radius=0.5, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        # A secondary of the primary's density and a tenth of its radius has its fluid Roche limit at 2.44 primary radii
        sim.add_body(name="Secondary", mass=1e9, radius=0.05, a=a * 0.5, rot=[0.0, 0.0, 100.0], Ip=[0.4, 0.4, 0.4],
                     attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=1e-3)  # fmt: skip
        sim.run()
        log = (Path(sim.simdir) / "swiftest.log").read_text()
        assert ("fluid Roche limit" in log) == (name == "inside")
