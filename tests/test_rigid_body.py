"""The exact torque-free rigid-body flow and the elliptic functions it is built on (#291)."""

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import integrate, special

import swiftest
from swiftest import core

sys.path.insert(0, str(Path(__file__).parent))
from rigid_body_reference import c_lm_from_tensor, quat_matrix, quat_mul  # noqa: E402

RNG = np.random.default_rng(291)


def _reference(Ip, q, omega, dt):
    """Euler's and the quaternion equations integrated to near machine precision."""
    Ip = np.asarray(Ip, dtype=float)

    def rhs(_, y):
        m, qq = y[:3], y[3:]
        w = m / Ip
        return np.concatenate([np.cross(m, w), 0.5 * quat_mul(qq, np.concatenate([[0.0], w]))])

    y0 = np.concatenate([Ip * omega, q])
    sol = integrate.solve_ivp(rhs, (0.0, dt), y0, method="DOP853", rtol=1e-13, atol=1e-14)
    m, qq = sol.y[:3, -1], sol.y[3:, -1]
    return qq / np.linalg.norm(qq), m / Ip


def _random_quat():
    q = RNG.normal(size=4)
    return q / np.linalg.norm(q)


def _same_attitude(q1, q2):
    """Distance between two attitudes, ignoring the sign of the quaternion."""
    return min(np.abs(q1 - q2).max(), np.abs(q1 + q2).max())


def _assert_converges(errors, integrator, high=4.5):
    """
    Errors at two steps, the second half the first, fall as the square of the step (by up to ``high`` times, for TU4,
    which mixes in its own fourth-order error), except in IAS15, which integrates the rotation with the orbits and holds
    them to round-off.
    """
    if integrator == "ias15":
        assert max(errors) < 1e-13
        return
    assert errors[1] < 1e-7
    assert 3.5 < errors[0] / errors[1] < high


def test_carlson_and_legendre_integrals_match_scipy():
    n = 200
    x, y, z = RNG.uniform(0.0, 3.0, size=(3, n))
    p = RNG.uniform(0.05, 3.0, size=n)
    phi = RNG.uniform(-np.pi / 2, np.pi / 2, size=n)
    m = RNG.uniform(0.0, 0.999, size=n)
    nc = RNG.uniform(-20.0, 0.9, size=n)
    rf, rj, f, _, _ = core.elliptic_integrals(x, y, z, p, phi, nc, m)
    np.testing.assert_allclose(rf, special.elliprf(x, y, z), rtol=1e-14)
    np.testing.assert_allclose(rj, special.elliprj(x, y, z, p), rtol=2e-14)
    np.testing.assert_allclose(f, special.ellipkinc(phi, m), rtol=1e-14, atol=1e-15)


@pytest.mark.parametrize("mc", [1.0, 0.7, 0.1, 1e-6, 1e-12])
def test_integral_of_the_third_kind(mc):
    """Pi(phi, n | m) against quadrature where the integrand is smooth, and against SciPy's Carlson integrals near m = 1."""
    m = 1.0 - mc
    for nc in (-30.0, -1.0, -1e-3, 0.0, 0.5):
        for phi in (-1.2, 0.3, np.pi / 2):
            s, c = np.sin(phi), np.cos(phi)
            dsq = mc + m * c**2
            ref = s * special.elliprf(c**2, dsq, 1.0) + nc / 3 * s**3 * special.elliprj(c**2, dsq, 1.0, 1 - nc * s**2)
            if mc >= 0.1:

                def integrand(t, nc=nc):
                    return 1.0 / ((1 - nc * np.sin(t) ** 2) * np.sqrt(mc + m * np.cos(t) ** 2))

                quad = integrate.quad(integrand, 0.0, phi, epsabs=0, epsrel=1e-13, limit=500)[0]
                assert ref == pytest.approx(quad, rel=1e-12)
            _, _, _, pi3, pic = core.elliptic_integrals(0, 1, 1, 1, phi, nc, m, mc)
            assert pi3 == pytest.approx(ref, rel=1e-14)
            complete = special.elliprf(0.0, mc, 1.0) + nc / 3 * special.elliprj(0.0, mc, 1.0, 1 - nc)
            assert pic == pytest.approx(complete, rel=1e-14)


def test_jacobi_functions_match_scipy():
    u = np.concatenate([RNG.uniform(-10, 10, 300), RNG.uniform(-300, 300, 100)])
    m = RNG.uniform(0.0, 0.99, size=u.size)
    sn, cn, dn, am = core.elliptic_jacobi(u, m)
    rsn, rcn, rdn, rph = special.ellipj(u, m)
    atol = 1e-13 * np.maximum(1.0, np.abs(u))
    for ours, ref in ((sn, rsn), (cn, rcn), (dn, rdn), (am, rph)):
        assert np.all(np.abs(ours - ref) <= atol)
    # Near m = 1, given the complement exactly
    for mc in (1e-6, 1e-10, 1e-14):
        uu = np.linspace(-5, 5, 41)
        sn, cn, dn, _ = core.elliptic_jacobi(uu, 1 - mc, mc)
        np.testing.assert_allclose(sn**2 + cn**2, 1.0, atol=1e-15)
        np.testing.assert_allclose(dn**2, mc + (1 - mc) * cn**2, rtol=1e-12)
        np.testing.assert_allclose(sn, np.tanh(uu), atol=10 * mc + 1e-14)


def _cases():
    """Inertia ratios and spins that cover both regimes, near-separatrix, near-equal and unsorted moments."""
    cases = [
        ([0.3, 0.6, 0.8], [1.0, 0.2, 0.1]),  # circulates around the smallest axis
        ([0.3, 0.6, 0.8], [0.1, 0.3, 2.0]),  # around the largest axis
        ([0.8, 0.3, 0.6], [0.1, 0.3, 2.0]),  # unsorted moments, odd permutation
        ([0.6, 0.8, 0.3], [1.0, -0.4, 0.2]),  # unsorted moments, even permutation
        ([0.3, 0.6, 0.8], [1e-3, 1.0, 1e-3]),  # just off the intermediate axis
        ([0.3, 0.3 + 1e-7, 0.8], [0.7, 0.5, 1.0]),  # nearly axisymmetric
        ([0.05, 0.98, 1.0], [0.4, -0.9, 0.3]),  # very elongated
    ]
    for _ in range(12):
        cases.append((RNG.uniform(0.1, 1.0, 3), RNG.normal(size=3)))
    return cases


@pytest.mark.parametrize(("Ip", "omega"), _cases())
def test_free_flow_matches_direct_integration(Ip, omega):
    q = _random_quat()
    period = 2 * np.pi / np.linalg.norm(omega)
    for dt in (0.37 * period, 3.1 * period, -1.7 * period):
        q1, w1 = core.rigid_body_free_flow(Ip, q, omega, dt)
        qr, wr = _reference(Ip, q, np.asarray(omega, dtype=float), dt)
        assert _same_attitude(q1, qr) < 2e-9
        np.testing.assert_allclose(w1, wr, rtol=0, atol=2e-9 * np.linalg.norm(omega))


@pytest.mark.parametrize(
    ("Ip", "omega"),
    [
        ([0.4, 0.4, 0.4], [0.3, -1.0, 0.5]),  # sphere
        ([0.3, 0.3, 0.8], [0.3, -1.0, 0.5]),  # oblate
        ([0.3, 0.8, 0.8], [0.3, -1.0, 0.5]),  # prolate
        ([0.8, 0.3, 0.8], [0.3, -1.0, 0.5]),  # equal first and third
        ([0.3, 0.6, 0.8], [0.0, 0.0, 2.0]),  # principal axes
        ([0.3, 0.6, 0.8], [0.0, -2.0, 0.0]),
        ([0.3, 0.6, 0.8], [1.5, 0.0, 0.0]),
    ],
)
def test_closed_forms_match_direct_integration(Ip, omega):
    q = _random_quat()
    for dt in (0.6, -2.3, 11.0):
        q1, w1 = core.rigid_body_free_flow(Ip, q, omega, dt)
        qr, wr = _reference(Ip, q, np.asarray(omega, dtype=float), dt)
        assert _same_attitude(q1, qr) < 2e-9
        np.testing.assert_allclose(w1, wr, rtol=0, atol=2e-9)


def test_steps_compose_and_conserve_over_many_rotations():
    """Any step size is exact: one step equals many, and the energy and inertial angular momentum stay fixed."""
    Ip = np.array([0.31, 0.57, 0.83])
    omega = np.array([0.4, 1.3, -0.2])
    q = _random_quat()
    total = 2.0e4 * 2 * np.pi / np.linalg.norm(omega)  # twenty thousand rotations
    q_one, w_one = core.rigid_body_free_flow(Ip, q, omega, total)
    q_many, w_many = q.copy(), omega.copy()
    nstep = 997
    energy0 = 0.5 * Ip @ omega**2
    L0 = quat_matrix(q) @ (Ip * omega)
    for _ in range(nstep):
        q_many, w_many = core.rigid_body_free_flow(Ip, q_many, w_many, total / nstep)
        assert 0.5 * Ip @ w_many**2 == pytest.approx(energy0, rel=1e-13)
        np.testing.assert_allclose(quat_matrix(q_many) @ (Ip * w_many), L0, rtol=0, atol=1e-12)
    # Phase errors grow with the number of rotations, as the rounding of any long phase does
    assert _same_attitude(q_one, q_many) < 1e-8
    np.testing.assert_allclose(w_one, w_many, rtol=0, atol=1e-8)


def test_intermediate_axis_flips():
    """A spin just off the intermediate axis flips over and back with the period 4K / lambda."""
    Ip = np.array([1.0, 2.0, 3.0])
    eps = 1e-6
    omega = np.array([eps, 1.0, eps])
    q = np.array([1.0, 0.0, 0.0, 0.0])
    times = np.linspace(0.0, 120.0, 12001)
    w2 = np.array([core.rigid_body_free_flow(Ip, q, omega, t)[1][1] for t in times])
    flips = np.flatnonzero(np.diff(np.sign(w2)) != 0)
    assert len(flips) >= 2
    w2r = np.array([_reference(Ip, q, omega, t)[1][1] for t in times[flips[0] - 5 : flips[0] + 5]])
    np.testing.assert_allclose(w2[flips[0] - 5 : flips[0] + 5], w2r, atol=1e-7)


# --- Bodies with an attitude in a run (#291) ---
# A central body of 1e-16 solar masses torques the bodies by less than 1e-14 rad / y over these runs, so they rotate
# freely to within the tolerances below.

CB_FREE = 1e-16

IP_TUMBLER = np.array([0.21, 0.33, 0.41])
Q_TUMBLER = np.array([0.9, 0.2, -0.3, 0.25]) / np.linalg.norm([0.9, 0.2, -0.3, 0.25])
W_BODY = np.array([0.6, -1.9, 3.1])  # body-frame angular velocity, rad / y: a few rotations per year, tumbling


def _tumbler_sim(simdir, integrator="whm", tstop=2.0, attitude=Q_TUMBLER, cb_mass=CB_FREE, **kwargs):
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=0.01 if integrator != "tu4" else 0.002,
        tstep_out=0.5,
        dump_cadence=1,
        general_relativity=False,
        compute_conservation_values=True,
        rotation=True,
        verbose=False,
        **kwargs,
    )
    sim.add_body(name="Sun", mass=cb_mass, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rot = np.degrees(quat_matrix(Q_TUMBLER) @ W_BODY)
    sim.add_body(
        name="Tumbler", mass=1e-12 * cb_mass, radius=1e-8, a=1.3, e=0.1, inc=5.0, Ip=IP_TUMBLER, rot=rot, attitude=attitude
    )
    sim.add_body(name="Spinner", mass=1e-12 * cb_mass, radius=1e-8, a=2.1, e=0.05, inc=2.0, Ip=[0.4, 0.4, 0.4], rot=rot)
    return sim


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_a_body_with_an_attitude_rotates_freely(tmp_path, integrator):
    """Without torques a body with an attitude follows the exact torque-free motion, whatever the integrator."""
    sim = _tumbler_sim(tmp_path, integrator)
    assert sim.param["RIGID_ROTATION"]
    sim.run()
    data = sim.to_xarray("data")
    tumbler = data.sel(name="Tumbler")
    for k, t in enumerate(tumbler.time.values):
        q_ref, w_ref = core.rigid_body_free_flow(IP_TUMBLER, Q_TUMBLER, W_BODY, t)
        q = tumbler.attitude.values[k]
        assert _same_attitude(q, q_ref) < 1e-10
        np.testing.assert_allclose(np.radians(tumbler.rot.values[k]), quat_matrix(q_ref) @ w_ref, rtol=0, atol=1e-10)
    # A body without an attitude keeps its spin and has none
    spinner = data.sel(name="Spinner")
    assert np.all(np.isnan(spinner.attitude.values))
    np.testing.assert_array_equal(spinner.rot.values, np.broadcast_to(spinner.rot.values[0], spinner.rot.shape))


@pytest.mark.parametrize("Ip", [[0.4, 0.4, 0.4], IP_TUMBLER.tolist()])
def test_ias15_runs_a_body_with_an_attitude_that_does_not_spin(tmp_path, Ip):
    """The attitude's rate is zero, which gives no timescale for the sub-steps: its round-off once shrank them without limit.

    A rock at rest in the identity attitude, by a small primary, with a small body flying past it. The sphere feels no torque
    (but round-off) and keeps its attitude; the triaxial rock starts to turn.
    """
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator="ias15",
        MU2KG=1.0,
        DU2M=1000.0,
        TU2S=1.0,
        tstop=24000.0,
        dt=20.0,
        istep_out=600,
        rmax=1e7,
        general_relativity=False,
        verbose=False,
    )
    sim.add_body(name="Primary", mass=1.0e20, radius=1.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Rock", mass=2.5e16, radius=14.42, Ip=Ip, rot=[0.0, 0.0, 0.0], attitude=[1.0, 0.0, 0.0, 0.0], rh=[1e5, 0.0, 0.0],
                 vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Pebble", mass=1e9, radius=0.5, rh=[1e5 + 25.0, -600.0, 0.0], vh=[0.0, 0.05, 0.0])
    assert sim.param["RIGID_ROTATION"]
    sim.run()
    rock = sim.to_xarray("data").sel(name="Rock")
    assert rock.time.values[-1] == pytest.approx(24000.0)
    assert np.all(np.isfinite(rock.attitude.values))
    if Ip[0] == Ip[2]:
        np.testing.assert_allclose(rock.rot.values, 0.0, rtol=0, atol=1e-10)
        assert _same_attitude(rock.attitude.values[-1], np.array([1.0, 0.0, 0.0, 0.0])) < 1e-12
    else:
        assert np.abs(rock.rot.values[-1]).max() > 0.0


def test_rotational_energy_and_angular_momentum_are_conserved(tmp_path):
    sim = _tumbler_sim(tmp_path)
    sim.run()
    cons = sim.to_xarray("conservation")
    ke = np.asarray(cons["KE_rot"].values)
    L = np.asarray(cons["L_rot"].values)
    np.testing.assert_allclose(ke, ke[0], rtol=1e-12)
    np.testing.assert_allclose(L, np.broadcast_to(L[0], L.shape), rtol=0, atol=1e-12 * np.abs(L[0]).max())
    # The reported energy uses the full tensor for the tumbler, (1/2) omega . I omega, and Ip[2] for the spinner
    mr2 = 1e-12 * CB_FREE * 1e-8**2
    expected = 0.5 * mr2 * (IP_TUMBLER @ W_BODY**2 + 0.4 * W_BODY @ W_BODY)
    assert ke[0] == pytest.approx(expected, rel=1e-12)


def test_a_restart_continues_the_attitudes_exactly(tmp_path):
    full = _tumbler_sim(tmp_path / "full")
    full.run()
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=2)
    again = _tumbler_sim(tmp_path / "again")
    again.run()
    a = full.to_xarray("data").attitude.values
    b = again.to_xarray("data").attitude.values
    np.testing.assert_array_equal(a, b)
    c = restart.to_xarray("data").attitude.values
    np.testing.assert_array_equal(c[-1], a[-1])


def test_no_attitude_means_no_rigid_rotation(tmp_path):
    sim = _tumbler_sim(tmp_path, attitude=[np.nan] * 4)
    assert not sim.param["RIGID_ROTATION"]
    assert "attitude" not in sim.init_cond
    sim.run()
    assert "attitude" not in sim.to_xarray("data")


def test_modify_body_gives_and_takes_an_attitude(tmp_path):
    sim = _tumbler_sim(tmp_path, attitude=[np.nan] * 4)
    sim.modify_body(name="Tumbler", attitude=[2.0 * c for c in Q_TUMBLER])
    assert sim.param["RIGID_ROTATION"]
    np.testing.assert_allclose(sim.init_cond.attitude.sel(name="Tumbler").values.squeeze(), Q_TUMBLER, rtol=0, atol=1e-15)
    assert np.all(np.isnan(sim.init_cond.attitude.sel(name="Spinner").values))
    sim.modify_body(name="Tumbler", attitude=[np.nan] * 4)
    assert not sim.param["RIGID_ROTATION"]
    with pytest.raises(ValueError):
        sim.modify_body(name="Tumbler", attitude=[0.0] * 4)


# --- Torques of point masses on the figures of bodies with an attitude (#291, second phase) ---


def _torque_kick(Ip, q, w, sources, h):
    """The body-frame angular velocity after a kick of h by the point masses (G m, position relative to the body)."""
    a = quat_matrix(q)
    dw = np.zeros(3)
    for gm, d in sources:
        db = a.T @ d
        dw += 3.0 * gm / np.linalg.norm(d) ** 5 * np.cross(db, Ip * db) / Ip
    return w + dw * h


def _kepler(t, gm, e):
    """Distance and true anomaly on an orbit of a = 1 with its pericenter at t = 0."""
    mean = np.sqrt(gm) * np.asarray(t, dtype=float)
    ecc = mean.copy()
    for _ in range(60):
        ecc = ecc - (ecc - e * np.sin(ecc) - mean) / (1.0 - e * np.cos(ecc))
    f = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(ecc / 2), np.sqrt(1.0 - e) * np.cos(ecc / 2))
    return 1.0 - e * np.cos(ecc), f


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4"])
def test_each_step_is_a_torque_kick_a_free_rotation_and_a_kick(tmp_path, integrator):
    """
    Over each step a body with an attitude takes a half kick from the torques of the central body and the other massive
    bodies at the positions at the start, rotates freely, and takes a half kick at the positions at the end (the
    Lie-Poisson splitting). Rebuilt here from the output of every step, with a companion of a thousandth of the
    central body's mass whose torque is about a tenth of the central body's. IAS15 integrates the rotation with the
    orbits instead, and is the limit of the splitting (test_ias15_is_the_limit_of_the_splitting).
    """
    dt = 0.01
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=20 * dt,
        dt=dt,
        tstep_out=dt,
        general_relativity=False,
        rotation=True,
        verbose=False,
    )
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rot = np.degrees(quat_matrix(Q_TUMBLER) @ W_BODY)
    sim.add_body(name="Tumbler", mass=1e-12, radius=1e-8, a=1.3, e=0.1, inc=5.0, Ip=IP_TUMBLER, rot=rot, attitude=Q_TUMBLER)
    sim.add_body(name="Companion", mass=1e-3, radius=5e-4, a=1.6, e=0.02, inc=1.0, capm=40.0, Ip=[0.4] * 3, rot=[0, 0, 1.0])
    sim.run()
    data = sim.to_xarray("data")
    t = data.sel(name="Tumbler")
    c = data.sel(name="Companion")
    gm_sun = float(data.Gmass.sel(name="Sun").values[0])
    gm_c = float(c.Gmass.values[0])
    assert len(t.time) == 21
    for k in range(len(t.time) - 1):
        q = t.attitude.values[k]
        w = quat_matrix(q).T @ np.radians(t.rot.values[k])
        r0, rc0 = t.rh.values[k], c.rh.values[k]
        w = _torque_kick(IP_TUMBLER, q, w, [(gm_sun, -r0), (gm_c, rc0 - r0)], 0.5 * dt)
        q, w = core.rigid_body_free_flow(IP_TUMBLER, q, w, dt)
        r1, rc1 = t.rh.values[k + 1], c.rh.values[k + 1]
        w = _torque_kick(IP_TUMBLER, q, w, [(gm_sun, -r1), (gm_c, rc1 - r1)], 0.5 * dt)
        assert _same_attitude(q, t.attitude.values[k + 1]) < 1e-13
        np.testing.assert_allclose(quat_matrix(q) @ w, np.radians(t.rot.values[k + 1]), rtol=0, atol=1e-12)


# Hyperion's figure from its Voyager axes, 190 x 145 x 114 km, as a uniform ellipsoid: (B - A) / C = 0.26 and
# omega_0 = sqrt(3 (B - A) / C) = 0.89 (Wisdom, Peale & Mignard 1984). Only the ratios of the moments matter.
HYPERION_AXES = np.array([190.0, 145.0, 114.0])
IP_HYPERION = np.array([np.sum(np.delete(HYPERION_AXES, i) ** 2) for i in range(3)]) / (5 * 150.0**2)
E_HYPERION = 0.1


def _hyperion_sim(simdir, dt, tstop, attitude, w_body, energy=False):
    """A Hyperion on an orbit of a = 1 au, e = 0.1 about a central body of a solar mass, its pericenter at t = 0."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=dt,
        tstep_out=0.05,
        general_relativity=False,
        rotation=True,
        compute_conservation_values=energy,
        verbose=False,
    )
    sim.add_body(name="Saturn", mass=1.0, radius=5e-4, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rot = np.degrees(quat_matrix(attitude) @ np.asarray(w_body))
    sim.add_body(
        name="Hyperion", mass=1e-14, radius=1e-9, a=1.0, e=E_HYPERION, inc=0.0, capom=0.0, omega=0.0, capm=0.0,
        Ip=IP_HYPERION, rot=rot, attitude=attitude,
    )  # fmt: skip
    sim.run()
    data = sim.to_xarray("data")
    gm = float(data.Gmass.sel(name="Saturn").values[0] + data.Gmass.sel(name="Hyperion").values[0])
    return data.sel(name="Hyperion"), gm


def test_planar_spin_orbit_motion_of_hyperion(tmp_path):
    """
    With its largest moment along the orbit normal, Hyperion's long axis at angle theta obeys
    theta'' = -(omega_0^2 / 2) (GM / r^3) sin 2 (theta - f) (Wisdom, Peale & Mignard 1984). Started at pericenter,
    aligned with Saturn and rotating at the mean motion, it librates about synchronous rotation; the run follows the
    equation with the error of a second-order method.
    """
    om2 = 3 * (IP_HYPERION[1] - IP_HYPERION[0]) / IP_HYPERION[2]
    n0 = 2 * np.pi
    errors = []
    for dt in (0.01, 0.005):
        h, gm = _hyperion_sim(tmp_path / f"dt{dt}", dt, 5.0, [1.0, 0.0, 0.0, 0.0], [0.0, 0.0, n0])
        q = h.attitude.values
        # The motion stays in the plane exactly
        assert np.all(q[:, 1:3] == 0.0)
        theta = np.unwrap(2 * np.arctan2(q[:, 3], q[:, 0]))
        t = h.time.values

        def rhs(tt, y, gm=gm):
            r, f = _kepler(tt, gm, E_HYPERION)
            return [y[1], -0.5 * om2 * gm / r**3 * np.sin(2 * (y[0] - f))]

        ref = integrate.solve_ivp(rhs, (0, t[-1]), [0.0, n0], t_eval=t, method="DOP853", rtol=1e-12, atol=1e-12)
        # It librates: the long axis never turns more than a quarter turn away from the direction to Saturn
        r, f = _kepler(t, gm, E_HYPERION)
        assert np.abs(np.angle(np.exp(1j * (ref.y[0] - f)))).max() < 0.5 * np.pi
        errors.append(np.abs(theta - ref.y[0]).max())
        np.testing.assert_allclose(np.radians(h.rot.values[:, 2]), ref.y[1], rtol=0, atol=100 * errors[-1])
    assert errors[0] < 2e-3
    assert 3.5 < errors[0] / errors[1] < 4.5


def test_tumbling_under_a_torque_follows_eulers_equations(tmp_path):
    """
    A tumbling body torqued by the central body follows Euler's equations with the torque
    3 G M d x (I d) / d^5, here integrated directly along the Kepler orbit, to second order in the step.
    """
    errors = []
    for dt in (0.005, 0.0025):
        h, gm = _hyperion_sim(tmp_path / f"dt{dt}", dt, 2.0, Q_TUMBLER, W_BODY)
        t = h.time.values

        def rhs(tt, y, gm=gm):
            m, qq = y[:3], y[3:]
            w = m / IP_HYPERION
            r, f = _kepler(tt, gm, E_HYPERION)
            d = -r * np.array([np.cos(f), np.sin(f), 0.0])
            db = quat_matrix(qq).T @ d
            torque = 3 * gm / r**5 * np.cross(db, IP_HYPERION * db)
            return np.concatenate([np.cross(m, w) + torque, 0.5 * quat_mul(qq, np.concatenate([[0.0], w]))])

        y0 = np.concatenate([IP_HYPERION * W_BODY, Q_TUMBLER])
        ref = integrate.solve_ivp(rhs, (0, t[-1]), y0, t_eval=t, method="DOP853", rtol=1e-12, atol=1e-13)
        err = 0.0
        for k in range(len(t)):
            qr = ref.y[3:, k] / np.linalg.norm(ref.y[3:, k])
            err = max(err, _same_attitude(h.attitude.values[k], qr))
            wr = quat_matrix(qr) @ (ref.y[:3, k] / IP_HYPERION)
            err = max(err, np.abs(np.radians(h.rot.values[k]) - wr).max() / np.linalg.norm(W_BODY))
        errors.append(err)
    assert errors[0] < 1e-3
    assert 3.5 < errors[0] / errors[1] < 4.5


def _massive_tumbler_sim(simdir, integrator, dt, test_particle=False, attitude=Q_TUMBLER, tstop=2.0, **moon):
    """
    A large tumbling moon of a thousandth of the central mass, with a smaller body farther out (or a test particle). The
    moon's Ip, c_lm and so on can be given.
    """
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=dt,
        tstep_out=0.1,
        general_relativity=False,
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
    )
    sim.add_body(name="Primary", mass=1.0, radius=5e-3, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="Moon", mass=1e-3, radius=0.02, a=1.0, e=0.1, inc=0.1, capom=0.0, omega=0.0, capm=0.0,
        rot=np.degrees(quat_matrix(Q_TUMBLER) @ W_BODY), attitude=attitude, **({"Ip": IP_TUMBLER} | moon),
    )  # fmt: skip
    orbit = {"a": 1.7, "e": 0.05, "inc": 0.05, "capom": 1.0, "omega": 2.0, "capm": 3.0}
    if test_particle:
        sim.add_body(name="Other", **orbit)
    else:
        sim.add_body(name="Other", mass=1e-20 if test_particle is None else 3e-4, radius=1e-4, **orbit)
    sim.run()
    return sim


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_the_figures_pull_conserving_angular_momentum_and_energy(tmp_path, integrator):
    """
    The figure of a body with an attitude pulls on the other bodies and they torque it, at fixed positions and attitudes,
    so the total angular momentum, orbital and spin, is conserved to round-off while the spin exchanges much more with
    the orbits; with the figures' potential in it, the energy error is that of a method of at least second order (TU4
    mixes in its own fourth-order error).
    """
    errors = []
    for dt in (0.004, 0.002):
        cons = _massive_tumbler_sim(tmp_path / f"dt{dt}", integrator, dt).conservation
        L = sum(np.column_stack([np.asarray(cons[n][c]) for c in "xyz"]) for n in ("L_orbit", "L_rot"))
        lrot = np.column_stack([np.asarray(cons["L_rot"][c]) for c in "xyz"])
        scale = np.linalg.norm(L[0])
        assert np.abs(lrot - lrot[0]).max() > 1e-4 * scale
        assert np.abs(L - L[0]).max() < 1e-13 * scale
        E = np.asarray(cons["TE"])
        ke = np.asarray(cons["KE_rot"])
        assert np.abs(ke - ke[0]).max() > 1e-4 * abs(E[0])
        errors.append(np.abs(E - E[0]).max() / abs(E[0]))
    _assert_converges(errors, integrator, high=17.0)


def test_the_figures_pull_test_particles(tmp_path):
    """
    A test particle follows the orbit of a massive body too small to matter in the same place, and that orbit is not
    the one without the figure: the figure pulls test particles as it pulls massive bodies. HELIO steps test particles as
    it steps massive bodies (WHM's massive bodies take Jacobi coordinates, its test particles heliocentric ones).
    """

    def other(name, **kwargs):
        return _massive_tumbler_sim(tmp_path / name, "helio", 0.004, **kwargs).to_xarray("data").rh.sel(name="Other").values

    tp = other("tp", test_particle=True)
    assert np.abs(tp - other("pl", test_particle=None)).max() < 1e-12
    assert np.abs(tp - other("none", test_particle=True, attitude=None)).max() > 1e-8


# --- RMVS: the figures in the encounter substeps (#291) ---

Q_FLYBY = np.array([np.cos(0.3), 0.6 * np.sin(0.3), 0.0, 0.8 * np.sin(0.3)])


def _flyby(simdir, integrator, dt, planet_attitude=True, cb_field=None, tstop=0.3):
    """
    A test particle that passes through the inner encounter region of a planet, and another far from it. The planet's
    figure can be turned on, and the central body can have a triaxial field, which tumbles with an attitude (cb_field
    "tumbling") or turns about its spin ("spinning"). Returns the final positions of the two test particles and of the
    planet, and the central body's attitude.
    """
    sim = swiftest.Simulation(
        simdir=simdir, integrator=integrator, DU="AU", TU="y", MU="Msun", tstop=tstop, dt=dt, tstep_out=tstop,
        general_relativity=False, rotation=True, verbose=False,
    )  # fmt: skip
    cb = {"name": "Sun", "mass": 1.0, "radius": 5e-3, "rh": [0.0, 0.0, 0.0], "vh": [0.0, 0.0, 0.0]}
    a_planet, radius, near = 1.0, 0.01, np.array([0.025, -0.3, 0.002])
    if cb_field is not None:
        c_lm = np.zeros((2, 3, 3))
        c_lm[0, 0, 0] = 1.0
        c_lm[0, 2, 0] = -0.05 / np.sqrt(5)
        c_lm[0, 2, 2] = 0.02
        cb |= {"radius": 0.1, "c_lm": c_lm, "Ip": [0.3, 0.32, 0.36], "rot": np.degrees(quat_matrix(Q_FLYBY) @ [0.5, 0.0, 20.0])}
        if cb_field == "tumbling":
            cb["attitude"] = Q_FLYBY
        a_planet, radius, near = 0.3, 0.002, np.array([0.006, -0.1, 0.001])
    sim.add_body(**cb)
    rp = np.array([a_planet, 0.0, 0.0])
    vp = np.array([0.0, 2 * np.pi / np.sqrt(a_planet), 0.0])
    planet = {}
    if planet_attitude:
        planet = {"Ip": [0.25, 0.3, 0.4], "attitude": Q_FLYBY, "rot": np.degrees(quat_matrix(Q_FLYBY) @ [0.0, 0.0, 300.0])}
    sim.add_body(name="Planet", mass=1e-3, radius=radius, rh=rp, vh=vp, **planet)
    sim.add_body(name="Near", rh=rp + near, vh=vp + [0.0, 2.0, 0.0])
    sim.add_body(name="Far", rh=[0.0, 0.7 * a_planet, 0.0], vh=[-2 * np.pi / np.sqrt(0.7 * a_planet), 0.0, 0.0])
    sim.run()
    data = sim.to_xarray("data")
    r = np.array([data.rh.sel(name=k).values[-1] for k in ("Near", "Far", "Planet")])
    q = data.attitude.sel(name="Sun").values[-1] if cb_field == "tumbling" else None
    return r, q


def test_rmvs_test_particles_feel_a_planets_figure_through_an_encounter(tmp_path):
    """
    RMVS gives its test particles the figures' pull in every substep, so a particle that passes close to a planet with
    an attitude follows the path of a step thirty times shorter (the inner substeps), where kicks at the ends of the step
    would sample the planet's near field only twice.
    """
    ref, _ = _flyby(tmp_path / "ref", "whm", 1e-4)
    without, _ = _flyby(tmp_path / "without", "whm", 1e-4, planet_attitude=False)
    rmvs, _ = _flyby(tmp_path / "rmvs", "rmvs", 3e-3)
    effect = np.abs(ref[0] - without[0]).max()
    assert effect > 1e-3
    assert np.abs(rmvs[0] - ref[0]).max() < 3e-3 * effect


def test_rmvs_follows_a_tumbling_central_body(tmp_path):
    """
    A central body with an attitude orients its field by it in the RMVS substeps too: a test particle in an encounter
    follows the path of a step thirty times shorter, and the planet and the central body's rotation are those of WHM,
    which RMVS steps them with.
    """
    kw = {"planet_attitude": False, "cb_field": "tumbling"}
    ref, _ = _flyby(tmp_path / "ref", "whm", 1e-5, **kw)
    whm, q_whm = _flyby(tmp_path / "whm", "whm", 3e-4, **kw)
    rmvs, q_rmvs = _flyby(tmp_path / "rmvs", "rmvs", 3e-4, **kw)
    still, _ = _flyby(tmp_path / "still", "whm", 1e-5, planet_attitude=False, cb_field="spinning")
    assert np.abs(rmvs[0] - ref[0]).max() < 3e-3 * np.abs(ref[0] - still[0]).max()
    np.testing.assert_array_equal(rmvs[2], whm[2])
    np.testing.assert_array_equal(q_rmvs, q_whm)


# --- Spherical harmonic fields of bodies with an attitude (#291) ---

P_FRAME = np.array([0.8, -0.3, 0.4, 0.33]) / np.linalg.norm([0.8, -0.3, 0.4, 0.33])  # principal frame in the body frame


def test_a_field_in_a_body_frame_moves_the_body_as_its_principal_frame(tmp_path):
    """
    A body whose degree-2 field is given in a body frame turned from its principal frame moves as the same body given
    by its principal moments and frame: the field sets the tensor, and the largest moment given is kept.
    """
    pmat = quat_matrix(P_FRAME)
    c_lm = c_lm_from_tensor(pmat @ np.diag(IP_TUMBLER) @ pmat.T)
    q_body = quat_mul(Q_TUMBLER, P_FRAME * [1.0, -1.0, -1.0, -1.0])
    principal = _massive_tumbler_sim(tmp_path / "principal", "whm", 0.004, tstop=1.0)
    body = _massive_tumbler_sim(tmp_path / "body", "whm", 0.004, tstop=1.0, attitude=q_body, Ip=[0.3, 0.3, IP_TUMBLER[2]],
                                c_lm=c_lm)  # fmt: skip
    a = principal.to_xarray("data")
    b = body.to_xarray("data")
    np.testing.assert_allclose(np.sort(b.Ip.sel(name="Moon").values[0]), IP_TUMBLER, rtol=0, atol=1e-14)
    for name in ("Moon", "Other"):
        np.testing.assert_allclose(b.rh.sel(name=name).values, a.rh.sel(name=name).values, rtol=0, atol=1e-12)
    np.testing.assert_allclose(b.rot.sel(name="Moon").values, a.rot.sel(name="Moon").values, rtol=1e-10, atol=0)
    # The body frame stays turned from the principal frame by P
    for qa, qb in zip(a.attitude.sel(name="Moon").values, b.attitude.sel(name="Moon").values, strict=True):
        np.testing.assert_allclose(quat_matrix(qb) @ pmat, quat_matrix(qa), rtol=0, atol=1e-11)


def _high_degree_field(lmax=4, seed=7):
    """A field with degree-2 terms of a triaxial body and small random terms of degree 3 and up."""
    c_lm = c_lm_from_tensor(np.diag(IP_TUMBLER), lmax)
    rng = np.random.default_rng(seed)
    for deg in range(3, lmax + 1):
        c_lm[:, deg, : deg + 1] = 0.02 * rng.standard_normal((2, deg + 1))
        c_lm[1, deg, 0] = 0.0
    return c_lm


def test_a_field_turned_about_its_pole_with_the_body_is_the_same(tmp_path):
    """
    Turning the body frame about its pole by an angle and the field by the opposite angle changes nothing: the terms of
    degree 3 and up are evaluated in the body frame with its phase.
    """
    alpha = 0.7
    c_lm = _high_degree_field()
    turned = c_lm.copy()
    for m in range(c_lm.shape[2]):
        c, s = np.cos(m * alpha), np.sin(m * alpha)
        turned[0, :, m] = c * c_lm[0, :, m] + s * c_lm[1, :, m]
        turned[1, :, m] = c * c_lm[1, :, m] - s * c_lm[0, :, m]
    q_turn = np.array([np.cos(alpha / 2), 0.0, 0.0, np.sin(alpha / 2)])
    kwargs = {"tstop": 1.0, "Ip": IP_TUMBLER}
    a = _massive_tumbler_sim(tmp_path / "a", "whm", 0.004, c_lm=c_lm, **kwargs).to_xarray("data")
    b = _massive_tumbler_sim(tmp_path / "b", "whm", 0.004, c_lm=turned, attitude=quat_mul(Q_TUMBLER, q_turn),
                             **kwargs).to_xarray("data")  # fmt: skip
    for name in ("Moon", "Other"):
        np.testing.assert_allclose(b.rh.sel(name=name).values, a.rh.sel(name=name).values, rtol=0, atol=1e-12)
    np.testing.assert_allclose(b.rot.sel(name="Moon").values, a.rot.sel(name="Moon").values, rtol=1e-10, atol=0)
    # And the terms of degree 3 and up do act
    c = _massive_tumbler_sim(tmp_path / "c", "whm", 0.004, c_lm=c_lm[:, :3, :3], **kwargs).to_xarray("data")
    assert np.abs(c.rh.sel(name="Other").values - a.rh.sel(name="Other").values).max() > 1e-9


def test_ias15_is_the_limit_of_the_splitting(tmp_path):
    """
    IAS15 integrates the rotation of a tumbling moon with the orbits, so the attitude that the Lie-Poisson splitting of
    WHM gives at the end converges on IAS15's as the square of the step.
    """
    ref = _massive_tumbler_sim(tmp_path / "ias15", "ias15", 0.004).data.isel(time=-1).sel(name="Moon")
    diffs = []
    for dt in (0.004, 0.002):
        end = _massive_tumbler_sim(tmp_path / f"whm{dt}", "whm", dt).data.isel(time=-1).sel(name="Moon")
        diffs.append(_same_attitude(end.attitude.values, ref.attitude.values))
    assert diffs[1] < 1e-3
    assert 3.5 < diffs[0] / diffs[1] < 4.5


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_a_high_degree_field_conserves_angular_momentum_and_energy(tmp_path, integrator):
    """
    The terms of degree 3 and up keep the total angular momentum to round-off, and their potential is in the energy, whose
    error is of second order (TU4 mixes in its own fourth-order error).
    """
    errors = []
    for dt in (0.004, 0.002):
        cons = _massive_tumbler_sim(tmp_path / f"dt{dt}", integrator, dt, c_lm=_high_degree_field()).conservation
        L = sum(np.column_stack([np.asarray(cons[n][c]) for c in "xyz"]) for n in ("L_orbit", "L_rot"))
        assert np.abs(L - L[0]).max() < 1e-13 * np.linalg.norm(L[0])
        E = np.asarray(cons["TE"])
        errors.append(np.abs(E - E[0]).max() / abs(E[0]))
    _assert_converges(errors, integrator, high=17.0)


def test_a_restart_with_a_field_is_exact(tmp_path):
    """The field of a body with an attitude is saved with the output, and a restart takes the same steps."""
    full = _massive_tumbler_sim(tmp_path / "full", "whm", 0.004, tstop=1.0, c_lm=_high_degree_field())
    # The restart rewrites the output of the full run, so that is read first
    a = full.to_xarray("data")
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=5)
    b = restart.to_xarray("data")
    np.testing.assert_array_equal(b.rh.values[-1], a.rh.values[-1])
    np.testing.assert_array_equal(b.attitude.values[-1], a.attitude.values[-1])


# --- Figures that respond to their spin and the tides (#291) ---

def _responding_moon_sim(simdir, dt=0.005, tstop=2.0, mass=1e-6, radius=1e-3, relaxation_time=None, c_lm=None, modes=None,
                         integrator="whm", **kwargs):  # fmt: skip
    """
    A moon in a circular orbit spinning at twice its mean motion about the orbit normal, with a spherical frozen figure
    and the fluid Love number of a uniform body. Its relaxation time defaults to the one that maximizes the tidal torque.
    A field ``c_lm`` can be given; its degree-2 terms then set the observed figure. Relaxation modes ``modes`` (a pair
    of Love numbers and times) replace the one Maxwell mode.
    """
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=dt,
        tstep_out=0.1,
        general_relativity=False,
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
        **kwargs,
    )
    n = np.sqrt(sim.GU * (1 + mass))
    if relaxation_time is None:
        relaxation_time = 1 / (2 * n)
    sim.add_body(name="Primary", mass=1.0, radius=5e-3, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="Moon", mass=mass, radius=radius, rh=[1.0, 0.0, 0.0], vh=[0.0, n, 0.0], rot=[0.0, 0.0, np.degrees(2 * n)],
        Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], frozen_inertia=0.4 * np.eye(3), k2=0.3, tidal_time_lag=1e-3,
        c_lm=c_lm,
        **({"k2_fluid": 1.5, "relaxation_time": relaxation_time} if modes is None else {"k2_mode": modes[0],
                                                                                         "relaxation_time": modes[1]}),
    )  # fmt: skip
    sim.run()
    return sim


def test_a_fluid_figure_takes_the_shape_of_its_spin_and_tides(tmp_path):
    """
    Without a relaxation time the figure is the frozen one plus the equilibrium response (Correia et al. 2014, Eqs. 20-22):
    the fluid flattening k_f w^2 R^3 / (3 G M) about the spin and the tidal bulge k_f m R^3 / (M d^3) toward the primary.
    """
    mass, radius = 1e-6, 1e-3
    sim = _responding_moon_sim(tmp_path, relaxation_time=0.0)
    moon = sim.to_xarray("data").sel(name="Moon")
    w = np.radians(moon.rot.values[:, 2])
    d = np.linalg.norm(moon.rh.values, axis=1)
    spin = 1.5 * radius**3 * w**2 / (3 * sim.GU * mass)
    tide = 1.5 * radius**3 / (mass * d**3)
    # The response in the frame of the bulge, the axis perpendicular to it in the orbit plane, and the spin axis
    expected = 0.4 + np.column_stack([-spin / 3 - 2 * tide / 3, -spin / 3 + tide / 3, 2 * spin / 3 + tide / 3])
    # It is exact at the start, and later the figure is that of the state just before the kick that ends a step
    np.testing.assert_allclose(np.sort(moon.Ip.values[0]), expected[0], rtol=0, atol=1e-15)
    np.testing.assert_allclose(np.sort(moon.Ip.values, axis=1), expected, rtol=0, atol=1e-10)
    # A fluid takes no time to respond, so it neither despins nor dissipates
    assert np.abs(w - w[0]).max() < 1e-10 * w[0]


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_tidal_despinning_of_a_maxwell_body(tmp_path, integrator):
    """
    The spin of a Maxwell body in a circular orbit slows at the rate of the secular torque of Correia et al. (2014, Eq. 41),
    -K tau w / (1 + tau^2 w^2) with w = 2 (Omega - n). The flattening of the spin relaxes as it slows, so the polar moment
    C falls with it and the rate is that torque over C + Omega dC/dOmega.
    """
    mass, radius = 1e-6, 1e-3
    sim = _responding_moon_sim(tmp_path, integrator=integrator)
    moon = sim.to_xarray("data").sel(name="Moon")
    t = moon.time.values
    spin = np.radians(moon.rot.values[:, 2])
    late = t >= 0.5  # after the lag has built up, over a few relaxation times
    rate = np.polyfit(t[late], spin[late], 1)[0]
    n = np.sqrt(sim.GU * (1 + mass))
    tau = 1 / (2 * n)
    w = 2 * (spin[late].mean() - n)
    polar = moon.Ip.values[late, 2].mean()
    torque = -1.5 * 3 * sim.GU * radius**3 / (2 * mass) * tau * w / (1 + (tau * w) ** 2)  # per M R^2
    dpolar = 4 / 3 * 1.5 * radius**3 * spin[late].mean() / (3 * sim.GU * mass)
    assert rate == pytest.approx(torque / (polar + spin[late].mean() * dpolar), rel=2e-3)


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_the_response_keeps_angular_momentum_and_books_its_work_to_the_tides(tmp_path, integrator):
    """
    The figure deforms at a fixed spin angular momentum, so the total angular momentum is kept to round-off while the
    spin gives some of it to the orbit. The work done on the figure is booked to the tides to second order in the step,
    so what is left for the integrator falls as dt^2, far below the energy the body dissipates. IAS15 integrates the
    response with the orbits and books its power by quadrature, so almost nothing is left.
    """
    left = []
    for dt in (0.005, 0.0025):
        sim = _responding_moon_sim(tmp_path / f"dt{dt}", dt=dt, mass=1e-3, radius=1e-2, integrator=integrator)
        cons = sim.conservation
        L = sum(np.column_stack([np.asarray(cons[n][c]) for c in "xyz"]) for n in ("L_orbit", "L_rot"))
        lrot = np.column_stack([np.asarray(cons["L_rot"][c]) for c in "xyz"])
        scale = np.linalg.norm(L[0])
        assert np.abs(lrot - lrot[0]).max() > 1e-6 * scale
        assert np.abs(L - L[0]).max() < 1e-13 * scale
        led = sim.ledger
        tides = np.asarray(led[led.name == "tides"].E)
        assert tides[-1] < 0.0
        np.testing.assert_allclose(np.asarray(cons["dE_modeled"]), tides, rtol=1e-12)
        left.append(abs(np.asarray(cons["dE_numerical"])[-1]) / abs(tides[-1]))
    if integrator == "ias15":
        assert max(left) < 1e-8
        return
    assert left[0] < 1e-3
    assert 3.0 < left[0] / left[1] < 5.0


def test_the_old_tides_leave_a_figure_that_responds_alone(tmp_path):
    """A body whose figure responds raises its tides through its figure, so the constant-time-lag tides skip it."""
    a = _responding_moon_sim(tmp_path / "plain").to_xarray("data").sel(name="Moon")
    b = _responding_moon_sim(tmp_path / "tides", tides=True).to_xarray("data").sel(name="Moon")
    np.testing.assert_array_equal(b.rot.values, a.rot.values)
    np.testing.assert_array_equal(b.rh.values, a.rh.values)


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_a_restart_with_a_figure_that_responds_is_exact(tmp_path, integrator):
    """The relaxing part of the deformation and the equilibrium it relaxes to are saved, and a restart takes the same steps."""
    full = _responding_moon_sim(tmp_path / "full", tstop=1.0, integrator=integrator)
    # The restart rewrites the output of the full run, so that is read first
    a = full.to_xarray("data")
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=5)
    b = restart.to_xarray("data")
    for var in ("rh", "rot", "Ip", "attitude"):
        np.testing.assert_array_equal(b[var].values[-1], a[var].values[-1])


def test_a_figure_responds_only_for_a_body_with_an_attitude(tmp_path):
    sim = swiftest.Simulation(simdir=tmp_path, rotation=True, verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    with pytest.raises(ValueError, match="attitude"):
        sim.add_body(name="Moon", mass=1e-6, radius=1e-3, a=1.0, k2_fluid=1.5)
        sim.save()


def test_the_output_gives_back_the_figures(tmp_path):
    """
    The fields of the bodies with an attitude, the parameters of the figures that respond (with the frozen inertia the
    solver worked out) and their deformation are read back from the output, as a run of the solver alone left them.
    """
    sim = _responding_moon_sim(tmp_path, tstop=0.5, c_lm=_high_degree_field())
    (tmp_path / "data.swiftest" / "body_gravity.json").unlink(missing_ok=True)  # as the solver alone writes it
    data = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False).to_xarray("data")
    moon = data.sel(name="Moon")
    np.testing.assert_array_equal(moon.c_lm.values, _high_degree_field())
    assert np.isnan(data.c_lm.sel(name="Primary").values).all()
    assert float(moon.k2_fluid) == 1.5
    assert float(moon.k2_elastic) == 0.0
    assert moon.relaxation_time.item() == pytest.approx(1 / (2 * np.sqrt(sim.GU * (1 + 1e-6))), rel=1e-15)
    assert moon.k2_mode.item() == 1.5
    frozen = moon.frozen_inertia.values
    np.testing.assert_allclose(frozen, frozen.T, rtol=0, atol=0)
    assert np.isnan(data.frozen_inertia.sel(name="Primary").values).all()
    deformation = moon.deformation.values
    assert deformation.shape == (moon.sizes["time"], 18)
    assert np.isfinite(deformation).all()
    assert np.isnan(data.deformation.sel(name="Primary").values).all()


def test_a_run_from_a_frame_continues_the_figures(tmp_path):
    """Initial conditions taken from an output frame carry the fields and the deformation, so the run goes on as before."""
    full = _responding_moon_sim(tmp_path / "full", tstop=1.0, c_lm=_high_degree_field())
    branch = _responding_moon_sim(tmp_path / "branch", tstop=0.5, c_lm=_high_degree_field())
    branch.init_cond_from_frame(-1)
    branch.set_parameter(tstop=1.0, verbose=False)
    branch.run()
    a = full.to_xarray("data").sel(name="Moon")
    b = branch.to_xarray("data").sel(name="Moon")
    for var in ("rh", "rot", "Ip", "deformation"):
        expected = a[var].values[-1]
        np.testing.assert_allclose(b[var].values[-1], expected, rtol=0, atol=1e-13 * np.abs(expected).max())


def test_relaxation_modes_with_one_time_act_as_one(tmp_path):
    """Modes that share a relaxation time relax together, as one mode with the sum of their Love numbers."""
    tau = 0.05
    one = _responding_moon_sim(tmp_path / "one", tstop=1.0, relaxation_time=tau).to_xarray("data").sel(name="Moon")
    two = _responding_moon_sim(tmp_path / "two", tstop=1.0, modes=([0.5, 1.0], [tau, tau])).to_xarray("data")
    two = two.sel(name="Moon")
    for var in ("rot", "Ip", "rh"):
        np.testing.assert_allclose(two[var].values, one[var].values, rtol=1e-12, atol=0)


def test_the_secular_torques_of_relaxation_modes_add_up(tmp_path):
    """
    The Love number k(s) = k_e + sum of k_i / (1 + s tau_i) gives a secular torque that is the sum of the Maxwell torques
    of Correia et al. (2014, Eq. 41), each with its own k_i and tau_i, on a body whose spin slows as in
    test_tidal_despinning_of_a_maxwell_body.
    """
    mass, radius = 1e-6, 1e-3
    n = np.sqrt(swiftest.Simulation(simdir=tmp_path / "units", DU="AU", TU="y", MU="Msun", verbose=False).GU * (1 + mass))
    k2, taus = np.array([0.9, 0.6]), np.array([0.25, 4.0]) / (2 * n)
    sim = _responding_moon_sim(tmp_path / "run", modes=(k2, taus))
    moon = sim.to_xarray("data").sel(name="Moon")
    assert moon.k2_fluid.item() == pytest.approx(1.5, rel=1e-15)
    t = moon.time.values
    spin = np.radians(moon.rot.values[:, 2])
    late = t >= 1.0
    rate = np.polyfit(t[late], spin[late], 1)[0]
    w = 2 * (spin[late].mean() - n)
    polar = moon.Ip.values[late, 2].mean()
    torque = np.sum(-k2 * 3 * sim.GU * radius**3 / (2 * mass) * taus * w / (1 + (taus * w) ** 2))
    dpolar = 4 / 3 * 1.5 * radius**3 * spin[late].mean() / (3 * sim.GU * mass)
    assert rate == pytest.approx(torque / (polar + spin[late].mean() * dpolar), rel=5e-3)


def test_figures_with_different_numbers_of_modes_are_saved_and_restart_exactly(tmp_path):
    """
    The central body and a moon with three and one relaxation modes: the output gives back each one's modes, with NaN
    for those the moon does not have, and their deformation, and a restart takes the same steps.
    """
    sim = swiftest.Simulation(
        simdir=tmp_path, integrator="whm", DU="AU", TU="y", MU="Msun", tstop=1.0, dt=0.0025, tstep_out=0.1,
        general_relativity=False, rotation=True, verbose=False,
    )  # fmt: skip
    n = np.sqrt(sim.GU * 1.5)
    k2, taus = [0.1, 0.9, 0.5], [0.0, 0.05, 2.0]
    sim.add_body(
        name="Primary", mass=1.0, radius=0.1, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=[0.0, 0.0, np.degrees(2 * n)],
        Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], k2_elastic=0.02, k2_mode=k2, relaxation_time=taus,
    )  # fmt: skip
    sim.add_body(
        name="Moon", mass=0.5, radius=1e-2, rh=[1.0, 0.0, 0.0], vh=[0.0, n, 0.0], rot=[0.0, 0.0, np.degrees(3 * n)],
        Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=1.5, relaxation_time=0.1,
    )  # fmt: skip
    sim.run()
    data = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(data.k2_mode.sel(name="Primary").values, k2)
    np.testing.assert_array_equal(data.relaxation_time.sel(name="Primary").values, taus)
    np.testing.assert_array_equal(data.k2_mode.sel(name="Moon").values, [1.5, np.nan, np.nan])
    assert data.k2_fluid.sel(name="Primary").item() == pytest.approx(1.52, rel=1e-15)
    deformation = data.deformation
    assert deformation.sizes["deformation_component"] == 30
    assert np.isfinite(deformation.sel(name="Primary").values).all()
    moon = deformation.sel(name="Moon").values
    assert np.isfinite(moon[:, :12]).all() and np.isnan(moon[:, 12:24]).all() and np.isfinite(moon[:, 24:]).all()
    restart = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    restart.run(restart_from=5)
    b = restart.to_xarray("data")
    for var in ("rh", "rot", "Ip", "attitude", "deformation"):
        np.testing.assert_array_equal(b[var].values[..., -1, :], data[var].values[..., -1, :])


@pytest.mark.parametrize(
    "arguments, match",
    [
        ({"k2_mode": [0.5, 1.0], "relaxation_time": [0.1]}, "must match"),
        ({"k2_mode": [0.5, -0.1], "relaxation_time": [0.1, 0.2]}, "k2_mode must be nonnegative"),
        ({"k2_mode": [0.5, 1.0], "relaxation_time": [0.1, 0.2], "k2_fluid": 1.0}, "sum of k2_mode"),
        ({"k2_fluid": 1.0, "k2_elastic": 1.2}, "must not exceed"),
        ({"k2_mode": [0.5], "relaxation_time": [-0.1]}, "relaxation_time must be nonnegative"),
    ],
)
def test_the_relaxation_modes_are_checked(tmp_path, arguments, match):
    sim = swiftest.Simulation(simdir=tmp_path, rotation=True, verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    with pytest.raises(ValueError, match=match):
        sim.add_body(name="Moon", mass=1e-6, radius=1e-3, a=1.0, attitude=[1.0, 0.0, 0.0, 0.0], **arguments)


def _steady_moon_sim(simdir, e=0.2, spin=1.0, tau=None, tstop=0.0, k2_fluid=1.5):
    """
    A moon at the pericenter of an eccentric orbit about a primary, spinning about the orbit normal at ``spin`` times
    its mean motion, with a spherical observed figure and one relaxation mode of time ``tau`` (orbital periods), whose
    frozen part the solver works out.
    """
    mass, radius, a = 1e-6, 1e-3, 1.0
    sim = swiftest.Simulation(
        simdir=simdir, integrator="whm", DU="AU", TU="y", MU="Msun", tstop=max(tstop, 1e-3), dt=1e-3,
        tstep_out=min(0.05, max(tstop, 1e-3)),
        general_relativity=False, rotation=True, verbose=False,
    )  # fmt: skip
    mu = sim.GU * (1 + mass)
    n = np.sqrt(mu / a**3)
    sim.add_body(name="Primary", mass=1.0, radius=5e-3, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="Moon", mass=mass, radius=radius, rh=[a * (1 - e), 0.0, 0.0], vh=[0.0, np.sqrt(mu * (1 + e) / (a * (1 - e))), 0.0],
        rot=[0.0, 0.0, np.degrees(spin * n)], Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=k2_fluid,
        relaxation_time=tau * 2 * np.pi / n,
    )  # fmt: skip
    sim.run()
    return sim, mass, radius, a, n


def _hansen(e, k):
    """The mean of (a / r)^3 cos(k (f - M)) over an orbit of eccentricity e, by quadrature (X_k^{-3,k})."""
    mean_anomaly = np.linspace(0.0, 2 * np.pi, 4096, endpoint=False)
    ecc_anomaly = mean_anomaly.copy()
    for _ in range(50):
        ecc_anomaly = mean_anomaly + e * np.sin(ecc_anomaly)
    f = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(ecc_anomaly / 2), np.sqrt(1 - e) * np.cos(ecc_anomaly / 2))
    r = 1 - e * np.cos(ecc_anomaly)
    return np.mean(np.cos(k * (f - mean_anomaly)) / r**3)


@pytest.mark.parametrize("e", [0.0, 0.2])
def test_a_synchronous_figure_starts_from_the_mean_tide_in_its_frame(tmp_path, e):
    """
    A slowly relaxing moon in synchronous rotation holds the mean tide of its primary in its own frame, not the tide of
    the moment, so its frozen figure is the observed one less the response to its spin and to that mean,
    a^-3 [X_0 diag(1/6, 1/6, -1/3) + (X_2 / 2) diag(1, -1, 0)] with the Hansen coefficients X_0 = (1 - e^2)^(-3/2) and
    X_2 = 1 - 5 e^2 / 2 + ... (Matsuyama 2013, Eq. 3).
    """
    sim, mass, radius, a, n = _steady_moon_sim(tmp_path, e=e, tau=1e9)
    frozen = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False).to_xarray("data")
    frozen = frozen.frozen_inertia.sel(name="Moon").values
    mean_tide = (_hansen(e, 0) * np.diag([1 / 6, 1 / 6, -1 / 3]) + _hansen(e, 2) / 2 * np.diag([1.0, -1.0, 0.0])) / a**3
    assert _hansen(e, 0) == pytest.approx((1 - e**2) ** -1.5, rel=1e-12)
    spin = n**2 * np.diag([-1 / 3, -1 / 3, 2 / 3]) / (3 * sim.GU * mass)
    expected = 0.4 * np.eye(3) - 1.5 * radius**3 * (spin - mean_tide / mass)
    np.testing.assert_allclose(frozen, expected, rtol=0, atol=1e-9 * np.abs(expected - 0.4 * np.eye(3)).max())


def test_a_figure_out_of_resonance_starts_from_the_mean_tide_about_its_spin(tmp_path):
    """Out of resonance a slow mode holds the tide averaged over the orbit and about the spin axis as well."""
    e = 0.1
    sim, mass, radius, a, n = _steady_moon_sim(tmp_path, e=e, spin=2.3, tau=1e9)
    frozen = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False).to_xarray("data")
    frozen = frozen.frozen_inertia.sel(name="Moon").values
    mean_tide = (1 - e**2) ** -1.5 * np.diag([1 / 6, 1 / 6, -1 / 3]) / a**3
    spin = (2.3 * n) ** 2 * np.diag([-1 / 3, -1 / 3, 2 / 3]) / (3 * sim.GU * mass)
    expected = 0.4 * np.eye(3) - 1.5 * radius**3 * (spin - mean_tide / mass)
    np.testing.assert_allclose(frozen, expected, rtol=0, atol=1e-6 * np.abs(expected - 0.4 * np.eye(3)).max())


def test_a_figure_that_starts_in_its_steady_state_stays_there(tmp_path):
    """
    A synchronous moon on an eccentric orbit whose mode relaxes over a hundred orbits keeps the figure it starts with,
    as its response is already in the steady state of its orbit: it only wobbles by the small part of the tide that the
    mode follows, far less than the difference between the tide of the moment and its mean.
    """
    e = 0.2
    sim, mass, radius, a, n = _steady_moon_sim(tmp_path, e=e, tau=100.0, tstop=3.0)  # three orbits
    Ip = sim.to_xarray("data").sel(name="Moon").Ip.values
    gap = 1.5 * radius**3 / (mass * a**3) * ((1 - e) ** -3 - _hansen(e, 2))  # tide at pericenter less its mean
    assert np.abs(Ip - Ip[0]).max() < 1e-2 * gap


def _core_moon_sim(simdir, tstop=1.0, core_rot=None, core_friction=2.0, integrator="whm", **kwargs):
    """
    An axisymmetric moon in a circular orbit spinning about its polar axis at twice its mean motion, whose figure responds
    weakly, with a fluid core of a tenth of its moment of inertia coupled to the mantle by friction.
    """
    sim = swiftest.Simulation(
        simdir=simdir, integrator=integrator, DU="AU", TU="y", MU="Msun", tstop=tstop, dt=0.002, tstep_out=0.05,
        general_relativity=False, rotation=True, compute_conservation_values=True, verbose=False, **kwargs,
    )  # fmt: skip
    mass, radius = 1e-6, 1e-3
    n = np.sqrt(sim.GU * (1 + mass))
    sim.add_body(name="Primary", mass=1.0, radius=5e-3, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(
        name="Moon", mass=mass, radius=radius, rh=[1.0, 0.0, 0.0], vh=[0.0, n, 0.0], rot=[0.0, 0.0, np.degrees(2 * n)],
        Ip=[0.39, 0.39, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=1e-3, relaxation_time=0.01, core_inertia=0.04,
        core_friction=core_friction, core_rot=core_rot,
    )  # fmt: skip
    sim.run()
    return sim, n


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_a_fluid_core_spins_up_with_the_mantle_by_friction(tmp_path, integrator):
    """
    A core at rest inside a mantle spinning about its polar axis takes up the spin by the friction at their boundary
    (Ragazzo et al. 2022, Eq. 3.19): the difference of their angular velocities decays at the rate k_c (1 / I_m + 1 / c),
    while the total angular momentum, I_m w_m + c w_c, stays the same.
    """
    sim, n = _core_moon_sim(tmp_path, core_rot=[0.0, 0.0, 0.0], integrator=integrator)
    moon = sim.to_xarray("data").sel(name="Moon")
    t = moon.time.values
    wm = moon.rot.values[:, 2]
    wc = moon.core_rot.values[:, 2]
    assert moon.core_inertia.item() == 0.04
    Im, c = 0.4 - 0.04, 0.04
    rate = 2.0 * (1 / Im + 1 / c)
    # Late on the core lags the slow tidal despinning of the mantle by a little
    np.testing.assert_allclose(wm - wc, (wm[0] - wc[0]) * np.exp(-rate * t), rtol=0, atol=1e-6 * (wm[0] - wc[0]))
    total = Im * wm + c * wc  # less the small exchange with the orbit by the weak tides
    np.testing.assert_allclose(total, total[0], rtol=1e-5)


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_the_friction_of_a_core_keeps_angular_momentum_and_books_its_energy_to_the_tides(tmp_path, integrator):
    """The friction exchanges angular momentum within the body and dissipates the energy of their differential rotation."""
    sim, n = _core_moon_sim(tmp_path, core_rot=[0.0, 0.0, 0.0], integrator=integrator)
    cons = sim.conservation
    L = sum(np.column_stack([np.asarray(cons[name][c]) for c in "xyz"]) for name in ("L_orbit", "L_rot"))
    assert np.abs(L - L[0]).max() < 1e-12 * np.linalg.norm(L[0])
    led = sim.ledger
    tides = np.asarray(led[led.name == "tides"].E)
    Im, c, w0 = 0.36, 0.04, 2 * n
    lost = 0.5 * 1e-6 * 1e-3**2 * Im * c / (Im + c) * w0**2  # the energy of the differential rotation, all of it lost
    assert tides[-1] == pytest.approx(-lost, rel=1e-3)
    assert abs(np.asarray(cons["dE_numerical"])[-1]) < 1e-4 * lost


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_a_restart_with_a_fluid_core_is_exact(tmp_path, integrator):
    """The angular velocity of the core is saved with each frame, and a restart takes the same steps."""
    full, _ = _core_moon_sim(tmp_path / "full", core_rot=[0.0, 0.0, 0.0], tstop=0.5, integrator=integrator)
    # The restart rewrites the output of the full run, so that is read first
    a = full.to_xarray("data")
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=4)
    b = restart.to_xarray("data")
    for var in ("rh", "rot", "Ip", "attitude", "core_rot"):
        np.testing.assert_array_equal(b[var].values[..., -1, :], a[var].values[..., -1, :])


def test_only_a_body_whose_figure_responds_has_a_core(tmp_path):
    sim = swiftest.Simulation(simdir=tmp_path, rotation=True, verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Moon", mass=1e-6, radius=1e-3, a=1.0, attitude=[1.0, 0.0, 0.0, 0.0], core_inertia=0.04)
    with pytest.raises(ValueError, match="core"):
        sim.save()


# --- A central body whose figure responds (#291) ---


def _responding_primary_sim(simdir, integrator="whm", dt=0.0025, tstop=2.0, radius=0.1, sat_mass=0.5,
                            relaxation_time=None, frozen=True, spin_ratio=2.0, **primary):  # fmt: skip
    """
    A central body spinning at spin_ratio times the mean motion of a massive satellite in a circular orbit in its
    equator, with the fluid Love number of a uniform body. Its relaxation time defaults to the one that maximizes the
    tidal torque, and its frozen figure to a sphere.
    """
    sim = swiftest.Simulation(
        simdir=simdir, integrator=integrator, DU="AU", TU="y", MU="Msun", tstop=tstop, dt=dt, tstep_out=0.1,
        general_relativity=False, rotation=True, compute_conservation_values=True, verbose=False,
        tides=primary.pop("tides", False),
    )  # fmt: skip
    n = np.sqrt(sim.GU * (1 + sat_mass))
    if relaxation_time is None:
        relaxation_time = 1 / (2 * (spin_ratio - 1) * n)
    if frozen:
        primary["frozen_inertia"] = 0.4 * np.eye(3)
    sim.add_body(
        name="Primary", mass=1.0, radius=radius, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=[0.0, 0.0, np.degrees(spin_ratio * n)],
        Ip=[0.4, 0.4, 0.4], attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=1.5, relaxation_time=relaxation_time, **primary,
    )  # fmt: skip
    sim.add_body(name="Satellite", mass=sat_mass, radius=1e-3, rh=[1.0, 0.0, 0.0], vh=[0.0, n, 0.0])
    sim.run()
    return sim


def test_a_fluid_central_body_takes_the_shape_of_its_spin_and_tides(tmp_path):
    """
    Without a relaxation time the central body's figure is the frozen one plus its equilibrium response, and its field
    follows: the degree-2 terms of the field it starts with are those of that figure.
    """
    sim = _responding_primary_sim(tmp_path, relaxation_time=0.0, tstop=0.2)
    data = sim.to_xarray("data")
    primary = data.sel(name="Primary")
    w = np.radians(primary.rot.values[0, 2])
    d = np.linalg.norm(data.sel(name="Satellite").rh.values[0])
    spin = 1.5 * 0.1**3 * w**2 / (3 * sim.GU)
    tide = 1.5 * 0.5 * 0.1**3 / d**3
    Ip = 0.4 + np.array([-spin / 3 - 2 * tide / 3, -spin / 3 + tide / 3, 2 * spin / 3 + tide / 3])
    np.testing.assert_allclose(np.sort(primary.Ip.values[0]), Ip, rtol=0, atol=1e-15)
    # The bulge points at the satellite, on the x axis: C20 = -J2 and C22 = (B - A) / 4, 4-pi normalized
    c_lm = primary.c_lm.values
    assert c_lm[0, 2, 0] == pytest.approx(-(Ip[2] - (Ip[0] + Ip[1]) / 2) / np.sqrt(5), rel=1e-12)
    assert c_lm[0, 2, 2] == pytest.approx((Ip[1] - Ip[0]) / 4 / np.sqrt(5 / 12), rel=1e-12)
    np.testing.assert_allclose(c_lm[[0, 1], 2, 1], 0.0, atol=1e-18)
    np.testing.assert_allclose(c_lm[1, 2, 2], 0.0, atol=1e-18)


def test_a_central_body_starts_with_its_observed_figure(tmp_path):
    """Given its J2 and no frozen figure, the frozen part is the observed figure less its response, so it starts as given."""
    j2 = 2e-3
    sim = _responding_primary_sim(tmp_path, tstop=0.1, frozen=False, j2rp2=j2 * 0.1**2)
    primary = sim.to_xarray("data").sel(name="Primary")
    Ip = primary.Ip.values[0]
    assert Ip[2] - (Ip[0] + Ip[1]) / 2 == pytest.approx(j2, rel=1e-12)
    assert Ip[2] == pytest.approx(0.4, rel=1e-15)
    # Its zonal field became a field of spherical harmonics, whose degree-2 terms follow its figure
    assert primary.c_lm.values[0, 2, 0] == pytest.approx(-j2 / np.sqrt(5), rel=1e-12)
    assert float(np.nan_to_num(primary.j2rp2.values[0])) == 0.0


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_tidal_despinning_of_a_maxwell_central_body(tmp_path, integrator):
    """
    A satellite despins its central body at the rate of the secular torque of Correia et al. (2014, Eq. 41), whatever the
    integrator: the figure deforms where the field acts, so it does not lag (see test_tidal_despinning_of_a_maxwell_body).
    """
    radius, sat_mass = 0.1, 0.5
    sim = _responding_primary_sim(tmp_path, integrator, dt=0.002 if integrator == "tu4" else 0.0025)
    data = sim.to_xarray("data")
    primary = data.sel(name="Primary")
    sat = data.sel(name="Satellite").rh.values
    t = primary.time.values
    spin = np.radians(primary.rot.values[:, 2])
    late = t >= 0.5
    rate = np.polyfit(t[late], spin[late], 1)[0]
    n = np.polyfit(t[late], np.unwrap(np.arctan2(sat[:, 1], sat[:, 0]))[late], 1)[0]
    d = np.linalg.norm(sat[late], axis=1).mean()
    tau = 1 / (2 * np.sqrt(sim.GU * (1 + sat_mass)))
    w = 2 * (spin[late].mean() - n)
    polar = primary.Ip.values[late, 2].mean()
    torque = -1.5 * 3 * sim.GU * sat_mass**2 * radius**3 / (2 * d**6) * tau * w / (1 + (tau * w) ** 2)  # per M R^2
    dpolar = 4 / 3 * 1.5 * radius**3 * spin[late].mean() / (3 * sim.GU)
    assert rate == pytest.approx(torque / (polar + spin[late].mean() * dpolar), rel=1e-3)


def _despin_rate(sim, tau, late_from=0.5, sat_mass=0.5, radius=0.1):
    """
    The despinning rate of the central body of _responding_primary_sim, with relaxation time tau, and the rate of the
    secular torque of Correia et al. (2014, Eq. 41)
    """
    data = sim.to_xarray("data")
    primary = data.sel(name="Primary")
    sat = data.sel(name="Satellite").rh.values
    t = primary.time.values
    spin = np.radians(primary.rot.values[:, 2])
    late = t >= late_from
    rate = np.polyfit(t[late], spin[late], 1)[0]
    n = np.polyfit(t[late], np.unwrap(np.arctan2(sat[:, 1], sat[:, 0]))[late], 1)[0]
    d = np.linalg.norm(sat[late], axis=1).mean()
    w = 2 * (spin[late].mean() - n)
    polar = primary.Ip.values[late, 2].mean()
    torque = -1.5 * 3 * sim.GU * sat_mass**2 * radius**3 / (2 * d**6) * tau * w / (1 + (tau * w) ** 2)  # per M R^2
    dpolar = 4 / 3 * 1.5 * radius**3 * spin[late].mean() / (3 * sim.GU)
    return rate, torque / (polar + spin[late].mean() * dpolar)


@pytest.mark.parametrize("integrator", ["whm", "helio"])
def test_a_fast_rotator_responds_with_steps_longer_than_its_spin(tmp_path, integrator):
    """
    A central body that spins 40 times per orbit of its satellite, stepped at one spin period and at half of one,
    despins at the secular rate of Correia et al. (2014, Eq. 41): each step relaxes its figure exactly for a uniform
    spin (relax_spinning), so the step need not resolve the spin. With WHM its work is booked to the tides to second
    order; the energy of HELIO at these steps is dominated by its own error in the orbit. Its radius keeps its
    flattening small at this spin, and the satellite is light enough for the democratic splitting.
    """
    spin_ratio, radius, sat_mass = 40.0, 0.01, 0.05
    n = 2 * np.pi * np.sqrt(1 + sat_mass)  # AU, y, Msun
    tau = 1 / (2 * (spin_ratio - 1) * n)
    left = []
    for steps in (40, 80):
        sim = _responding_primary_sim(tmp_path / f"s{steps}", integrator, dt=2 * np.pi / n / steps, radius=radius,
                                      sat_mass=sat_mass, spin_ratio=spin_ratio)  # fmt: skip
        rate, expected = _despin_rate(sim, tau, radius=radius, sat_mass=sat_mass)
        assert rate == pytest.approx(expected, rel=2e-2)
        led = sim.ledger
        tides = np.asarray(led[led.name == "tides"].E)
        left.append(abs(np.asarray(sim.conservation["dE_numerical"])[-1]) / abs(tides[-1]))
    if integrator == "whm":
        assert left[0] < 2e-2
        assert 3.0 < left[0] / left[1] < 6.0


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "ias15"])
def test_a_central_body_that_responds_keeps_angular_momentum_and_books_its_work(tmp_path, integrator):
    """
    The central body's figure deforms at a fixed spin angular momentum, so the total is kept to round-off as its spin
    gives angular momentum to the orbit, and the work done on its figure is booked to the tides to second order.
    """
    left = []
    for dt in (0.005, 0.0025):
        sim = _responding_primary_sim(tmp_path / f"dt{dt}", integrator, dt=dt)
        cons = sim.conservation
        L = sum(np.column_stack([np.asarray(cons[n][c]) for c in "xyz"]) for n in ("L_orbit", "L_rot"))
        lrot = np.column_stack([np.asarray(cons["L_rot"][c]) for c in "xyz"])
        scale = np.linalg.norm(L[0])
        assert np.abs(lrot - lrot[0]).max() > 1e-5 * scale
        assert np.abs(L - L[0]).max() < 1e-13 * scale
        led = sim.ledger
        tides = np.asarray(led[led.name == "tides"].E)
        assert tides[-1] < 0.0
        left.append(abs(np.asarray(cons["dE_numerical"])[-1]) / abs(tides[-1]))
    if integrator == "ias15":
        assert max(left) < 1e-8
        return
    assert left[0] < 3e-3
    assert 3.0 < left[0] / left[1] < 5.0


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "ias15"])
def test_a_restart_with_a_central_body_that_responds_is_exact(tmp_path, integrator):
    """The central body's deformation is saved with each frame, and a restart takes the same steps."""
    full = _responding_primary_sim(tmp_path / "full", integrator, tstop=1.0)
    # The restart rewrites the output of the full run, so that is read first
    a = full.to_xarray("data")
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=5)
    b = restart.to_xarray("data")
    for var in ("rh", "rot", "Ip", "attitude", "deformation"):
        np.testing.assert_array_equal(b[var].values[..., -1, :], a[var].values[..., -1, :])


def test_the_old_tides_leave_a_central_body_that_responds_alone(tmp_path):
    a = _responding_primary_sim(tmp_path / "plain", tstop=0.5).to_xarray("data").sel(name="Primary")
    b = _responding_primary_sim(tmp_path / "tides", tstop=0.5, k2=0.3, tidal_time_lag=1e-3, tides=True)
    b = b.to_xarray("data").sel(name="Primary")
    np.testing.assert_array_equal(b.rot.values, a.rot.values)


def test_a_run_from_a_frame_continues_the_central_body(tmp_path):
    """Initial conditions taken from a frame carry the central body's frozen figure and deformation."""
    full = _responding_primary_sim(tmp_path / "full", tstop=1.0)
    branch = _responding_primary_sim(tmp_path / "branch", tstop=0.5)
    branch.init_cond_from_frame(-1)
    branch.set_parameter(tstop=1.0, verbose=False)
    branch.run()
    a = full.to_xarray("data").sel(name="Primary")
    b = branch.to_xarray("data").sel(name="Primary")
    for var in ("rot", "Ip", "deformation"):
        expected = a[var].values[-1]
        np.testing.assert_allclose(b[var].values[-1], expected, rtol=0, atol=1e-13 * np.abs(expected).max())


def _core_primary_sim(simdir, integrator="whm", tstop=1.0, core_rot=(0.0, 0.0, 0.0), core_friction=2.0):
    """
    The responding central body of _responding_primary_sim, weakly so, with a fluid core of a tenth of its moment of
    inertia at rest inside it, coupled to the mantle by friction.
    """
    return _responding_primary_sim(simdir, integrator, dt=0.002, tstop=tstop, radius=0.01, sat_mass=1e-3,
                                   core_inertia=0.04, core_friction=core_friction, core_rot=list(core_rot))  # fmt: skip


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_the_fluid_core_of_a_central_body_spins_up_by_friction(tmp_path, integrator):
    """
    As in an orbiting body (test_a_fluid_core_spins_up_with_the_mantle_by_friction), the difference of the angular
    velocities of the central body's mantle and core decays at the rate k_c (1 / I_m + 1 / c), keeping I_m w_m + c w_c.
    """
    sim = _core_primary_sim(tmp_path, integrator)
    primary = sim.to_xarray("data").sel(name="Primary")
    t = primary.time.values
    wm = primary.rot.values[:, 2]
    wc = primary.core_rot.values[:, 2]
    Im, c = 0.4 - 0.04, 0.04
    rate = 2.0 * (1 / Im + 1 / c)
    np.testing.assert_allclose(wm - wc, (wm[0] - wc[0]) * np.exp(-rate * t), rtol=0, atol=1e-6 * (wm[0] - wc[0]))
    total = Im * wm + c * wc
    np.testing.assert_allclose(total, total[0], rtol=1e-5)


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba", "tu4", "ias15"])
def test_the_core_of_a_central_body_keeps_angular_momentum_and_books_its_energy_to_the_tides(tmp_path, integrator):
    """The friction in the central body exchanges angular momentum within it and its energy goes to the tides."""
    sim = _core_primary_sim(tmp_path, integrator)
    cons = sim.conservation
    L = sum(np.column_stack([np.asarray(cons[name][c]) for c in "xyz"]) for name in ("L_orbit", "L_rot"))
    assert np.abs(L - L[0]).max() < 1e-12 * np.linalg.norm(L[0])
    primary = sim.to_xarray("data").sel(name="Primary")
    w0 = np.radians(primary.rot.values[0, 2])
    Im, c = 0.36, 0.04
    lost = 0.5 * 0.01**2 * Im * c / (Im + c) * w0**2  # the energy of the differential rotation, all of it lost
    led = sim.ledger
    tides = np.asarray(led[led.name == "tides"].E)
    assert tides[-1] == pytest.approx(-lost, rel=1e-3)
    assert abs(np.asarray(cons["dE_numerical"])[-1]) < 1e-4 * lost


@pytest.mark.parametrize("integrator", ["whm", "helio", "ias15"])
def test_a_restart_with_a_core_in_the_central_body_is_exact(tmp_path, integrator):
    """The angular velocity of the central body's core is saved with each frame, and a restart takes the same steps."""
    full = _core_primary_sim(tmp_path / "full", integrator, tstop=0.5)
    # The restart rewrites the output of the full run, so that is read first
    a = full.to_xarray("data")
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=4)
    b = restart.to_xarray("data")
    for var in ("rh", "rot", "Ip", "attitude", "core_rot"):
        np.testing.assert_array_equal(b[var].values[..., -1, :], a[var].values[..., -1, :])
