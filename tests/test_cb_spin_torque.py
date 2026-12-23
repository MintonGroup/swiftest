"""Angular momentum and energy conservation with a non-spherical central body whose spin is tilted, or that has an attitude.

The central body's J2/J4 or spherical harmonic field torques the orbits of the massive bodies, and the central body's spin
takes the opposite torque, so the spin axis, and with it the axis of the field, precesses. These tests check that

- the total angular momentum (orbits + spins + escaped bodies) is conserved to round-off with every integrator, for J2/J4
  and for a triaxial spherical harmonic field, while the orbits alone change by much more; IAS15 also conserves the energy
  to round-off,
- the change in the central body's spin is the opposite of the change in the orbits' angular momentum,
- the energy error converges at second order in the step, so the potential energy matches the acceleration and the kicks
  use the central body's rotation phase at their own times,
- rotating the whole system (spin and orbits) gives the same motion, rotated, so the field's pole follows the spin,
- J2 and the equivalent spherical harmonic coefficient C20 = -J2/sqrt(5) give the same motion,
- an oblate central body that does not spin keeps its field's pole on the z axis and does not start spinning,
- the case that first showed the drift: the Sun (J2, J4, and a spin tilted from the z axis) with 50 bodies, where the
  orbits' angular momentum used to drift linearly in time.
"""

from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

import swiftest

sys.path.insert(0, str(Path(__file__).parent))
from rigid_body_reference import c_lm_from_tensor, quat_matrix, quat_mul  # noqa: E402

P_FRAME = np.array([0.95, 0.1, -0.2, 0.15]) / np.linalg.norm([0.95, 0.1, -0.2, 0.15])  # principal frame in the body frame

CB_RADIUS = 0.01  # AU
J2 = 1.0e-2
SPIN_RATE = 360.0 * 50  # deg/y
NMOON = 6


def _frame_at(sim, t):
    """The index of the output frame at time t."""
    return int(np.argmin(np.abs(np.asarray(sim.frames.time) - t)))


def _rotation_matrix(axis, angle):
    """Rotation by angle (radians) about axis (Rodrigues)."""
    u = np.asarray(axis, dtype=float)
    u = u / np.linalg.norm(u)
    K = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
    return np.eye(3) + np.sin(angle) * K + (1.0 - np.cos(angle)) * (K @ K)


TILT = _rotation_matrix([np.cos(1.0), np.sin(1.0), 0.0], np.radians(30.0))


def _moons():
    """Positions and velocities of the moons around an untilted central body, from orbital elements."""
    rng = np.random.default_rng(3)
    with tempfile.TemporaryDirectory() as d:
        sim = swiftest.Simulation(simdir=d, integrator="symba", rotation=True, verbose=False, MU="Msun", DU="AU", TU="y")
        sim.add_body(name="CB", mass=1.0, radius=CB_RADIUS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(
            name=[f"m{i}" for i in range(NMOON)],
            a=np.linspace(0.03, 0.08, NMOON),
            e=rng.uniform(0.0, 0.05, NMOON),
            inc=rng.uniform(0.0, 10.0, NMOON),
            capom=rng.uniform(0.0, 360.0, NMOON),
            omega=rng.uniform(0.0, 360.0, NMOON),
            capm=rng.uniform(0.0, 360.0, NMOON),
            mass=np.full(NMOON, 1e-5),
            radius=np.full(NMOON, 1e-5),
        )
        rh = np.asarray(sim.init_cond["rh"].isel(time=0))[1:]
        vh = np.asarray(sim.init_cond["vh"].isel(time=0))[1:]
    return rh, vh


RH0, VH0 = _moons()


def _attitude(Q, Ip=None):
    """
    The attitude of a central body whose principal frame is the frame of its field when its spin is Q times the z axis:
    the node of its equator, the direction 90 degrees ahead of it, and the spin axis (see shgrav_body_frame).
    """
    s = Q[:, 2]
    node = np.cross([0.0, 0.0, 1.0], s)
    node = node / np.linalg.norm(node) if np.linalg.norm(node) > 0 else np.array([1.0, 0.0, 0.0])
    x, y, z, w = Rotation.from_matrix(np.column_stack([node, np.cross(s, node), s])).as_quat()
    return np.array([w, x, y, z])


def _run(simdir, field="j2", integrator="symba", dt=2e-4, tstop=0.5, Q=TILT, C22=0.0, spin=True, attitude=None, Ip=None,
         S22=0.0, massive=True, c_lm=None):  # fmt: skip
    """
    Moons around an oblate central body whose spin is Q times the z axis; the moons' orbits are rotated by Q too. With an
    attitude the central body rotates as a rigid body with principal moments Ip (#291). Without massive moons they are
    test particles, which feel the field but do not turn the central body.
    """
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        tstop=tstop,
        dt=dt,
        tstep_out=tstop / 5,
        compute_conservation_values=True,
        rotation=True,
        # Without general relativity: with true velocities (T+U and IAS15) the Newtonian angular momentum that these
        # tests check is not conserved by the post-Newtonian motion, by about (v/c)^2 of the moons' share
        general_relativity=False,
        verbose=False,
        MU="Msun",
        DU="AU",
        TU="y",
    )
    rot = Q @ np.array([0.0, 0.0, SPIN_RATE]) if spin else np.zeros(3)
    cb = {
        "name": "CB",
        "mass": 1.0,
        "radius": CB_RADIUS,
        "rot": rot,
        "Ip": [0.3, 0.3, 0.3] if Ip is None else Ip,
        "rh": [0.0, 0.0, 0.0],
        "vh": [0.0, 0.0, 0.0],
    }
    if attitude is not None:
        cb["attitude"] = attitude
    if c_lm is not None:
        cb["c_lm"] = c_lm
    elif field == "j2":
        cb["j2rp2"] = J2 * CB_RADIUS**2
    else:
        c_lm = np.zeros((2, 3, 3))
        c_lm[0, 0, 0] = 1.0
        c_lm[0, 2, 0] = -J2 / np.sqrt(5.0)
        c_lm[0, 2, 2] = C22
        c_lm[1, 2, 2] = S22
        cb["c_lm"] = c_lm
    sim.add_body(**cb)
    if massive:
        sim.add_body(
            name=[f"m{i}" for i in range(NMOON)],
            rh=RH0 @ Q.T,
            vh=VH0 @ Q.T,
            mass=np.full(NMOON, 1e-5),
            radius=np.full(NMOON, 1e-5),
            rot=np.zeros((NMOON, 3)),
            Ip=np.full((NMOON, 3), 0.4),
        )
    else:
        sim.add_body(name=[f"m{i}" for i in range(NMOON)], rh=RH0 @ Q.T, vh=VH0 @ Q.T)
    sim.run()
    return sim


def _vec(c, key):
    return np.stack([np.asarray(c[key][x], dtype=float) for x in "xyz"], axis=-1)


def _conservation(sim):
    """Largest relative changes of the total angular momentum, the orbits' angular momentum, and the energy."""
    c = sim.conservation
    L_orbit = _vec(c, "L_orbit")
    L = L_orbit + _vec(c, "L_rot") + _vec(c, "L_escape")
    L0 = np.linalg.norm(L[0])
    TE = np.asarray(c["TE"], dtype=float)
    return (
        np.max(np.linalg.norm(L - L[0], axis=1)) / L0,
        np.max(np.linalg.norm(L_orbit - L_orbit[0], axis=1)) / L0,
        np.max(np.abs(TE - TE[0])) / abs(TE[0]),
    )


def _final_rh(sim):
    return np.asarray(sim.to_xarray("data")["rh"].isel(time=-1))[1:]


def _cb_rot(sim):
    return np.asarray(sim.to_xarray("data")["rot"].isel(name=0))


class TestCentralBodySpinTorque(unittest.TestCase):
    def test_angular_momentum_conserved_with_tilted_j2(self):
        for integrator in ["symba", "helio", "whm", "rmvs", "tu4", "ias15"]:
            with self.subTest(integrator=integrator), tempfile.TemporaryDirectory() as d:
                # T+U's fourth-order error in the moons' energy is 1.1e-7 at the step the others take
                sim = _run(d, "j2", integrator, dt=1e-4 if integrator == "tu4" else 2e-4)
                dL, dL_orbit, dE = _conservation(sim)
                self.assertGreater(dL_orbit, 1e-5, "the oblateness torque should change the orbits' angular momentum")
                self.assertLess(dL, 1e-12, "total angular momentum is not conserved")
                self.assertLess(dE, 1e-7)

    def test_spin_takes_the_opposite_torque(self):
        for integrator in ["symba", "tu4", "ias15"]:
            with self.subTest(integrator=integrator), tempfile.TemporaryDirectory() as d:
                self._check_opposite_torque(_run(d, "j2", integrator))

    def _check_opposite_torque(self, sim):
        c = sim.conservation
        dL_orbit = _vec(c, "L_orbit")[-1] - _vec(c, "L_orbit")[0]
        dL_rot = _vec(c, "L_rot")[-1] - _vec(c, "L_rot")[0]
        np.testing.assert_allclose(dL_rot, -dL_orbit, rtol=0, atol=1e-12 * np.linalg.norm(_vec(c, "L_rot")[0]))
        rot = _cb_rot(sim)
        turn = np.arccos(np.clip(np.dot(rot[0], rot[-1]) / np.linalg.norm(rot[0]) / np.linalg.norm(rot[-1]), -1, 1))
        self.assertGreater(turn, 1e-9, "the central body's spin axis should precess")

    def test_triaxial_field_conserves_angular_momentum_and_energy_converges(self):
        # The spin along z too: there the node of the equator, from which the rotation phase is measured, swings round as
        # soon as the moons tip the axis, and the field must not turn with it (see swiftest_drift_cb_phase_twist)
        for integrator, Q in [("symba", TILT), ("whm", TILT), ("tu4", TILT), ("symba", np.eye(3))]:
            with self.subTest(integrator=integrator, tilted=Q is TILT):
                dE = []
                for dt in [2e-4, 1e-4]:
                    with tempfile.TemporaryDirectory() as d:
                        sim = _run(d, "sh", integrator, dt=dt, C22=1e-3, Q=Q)
                        dL, dL_orbit, e = _conservation(sim)
                        self.assertGreater(dL_orbit, 1e-5)
                        self.assertLess(dL, 1e-12, "total angular momentum is not conserved")
                        dE.append(e)
                # Second order: halving the step divides the energy error by about 4 (by 2 if the end-of-step kicks used
                # the rotation phase of the start of the step, and not at all if the potential did not match the field)
                self.assertGreater(dE[0] / dE[1], 3.0, f"energy errors {dE} do not converge at second order")

    def test_triaxial_field_conserves_angular_momentum_and_energy_in_ias15(self):
        """IAS15 integrates the spin and the rotation phase with the orbits: angular momentum and energy are conserved to
        round-off, with the spin tilted or along z.
        """
        for Q in [TILT, np.eye(3)]:
            with self.subTest(tilted=Q is TILT), tempfile.TemporaryDirectory() as d:
                sim = _run(d, "sh", "ias15", dt=2e-3, C22=1e-3, Q=Q)
                dL, dL_orbit, dE = _conservation(sim)
                self.assertGreater(dL_orbit, 1e-5)
                self.assertLess(dL, 1e-12, "total angular momentum is not conserved")
                self.assertLess(dE, 1e-12, "energy is not conserved")

    def test_restart_with_a_moving_spin_axis_is_bit_identical(self):
        """The rotation phase is saved measured from the spin axis it is saved with, so a restart takes the same steps."""
        for integrator, dt in [("symba", 1e-3), ("tu4", 1e-3), ("ias15", 2e-3)]:
            with self.subTest(integrator=integrator), tempfile.TemporaryDirectory() as d:
                sim = _run(d, "sh", integrator, dt=dt, C22=1e-3)
                istep = round(0.3 / dt)
                restart = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
                restart.run(restart_from=_frame_at(restart, istep * dt))
                np.testing.assert_array_equal(_final_rh(restart), _final_rh(sim))

    def test_field_follows_the_spin_axis(self):
        """Rotating the spin and every orbit by the same rotation gives the same motion, rotated."""
        for field, integrator in [("j2", "symba"), ("sh", "symba"), ("sh", "tu4"), ("sh", "ias15")]:
            with (
                self.subTest(field=field, integrator=integrator),
                tempfile.TemporaryDirectory() as d0,
                tempfile.TemporaryDirectory() as d1,
            ):
                r_untilted = _final_rh(_run(d0, field, integrator, Q=np.eye(3)))
                r_tilted = _final_rh(_run(d1, field, integrator, Q=TILT)) @ TILT
                np.testing.assert_allclose(r_tilted, r_untilted, rtol=0, atol=1e-8)

    def test_j2_and_c20_agree(self):
        with tempfile.TemporaryDirectory() as d0, tempfile.TemporaryDirectory() as d1:
            sim_j2 = _run(d0, "j2")
            sim_sh = _run(d1, "sh")
            np.testing.assert_allclose(_final_rh(sim_sh), _final_rh(sim_j2), rtol=0, atol=1e-8)
            np.testing.assert_allclose(
                np.asarray(sim_sh.conservation["TE"], dtype=float),
                np.asarray(sim_j2.conservation["TE"], dtype=float),
                rtol=1e-9,
            )

    def test_non_spinning_oblate_body_stays_still(self):
        for integrator in ["symba", "tu4", "ias15"]:
            with self.subTest(integrator=integrator), tempfile.TemporaryDirectory() as d:
                sim = _run(d, "j2", integrator, spin=False)
                np.testing.assert_array_equal(_cb_rot(sim), 0.0)

    def test_sun_with_tilted_spin_does_not_drift(self):
        """The case that showed the drift: (L - L0)/|L0| grew linearly to about 8e-12 in 200 y, in L_x and L_y."""
        rng = np.random.default_rng(1)
        with tempfile.TemporaryDirectory() as d:
            sim = swiftest.Simulation(
                simdir=d,
                integrator="symba",
                tstop=200.0,
                dt=0.01,
                tstep_out=50.0,
                compute_conservation_values=True,
                verbose=False,
            )
            sim.add_solar_system_body("Sun")
            n = 50
            sim.add_body(
                name=[f"p{i}" for i in range(n)],
                a=rng.uniform(0.9, 1.1, n),
                e=rng.rayleigh(0.01, n),
                inc=rng.rayleigh(0.5, n),
                capom=rng.uniform(0, 360, n),
                omega=rng.uniform(0, 360, n),
                capm=rng.uniform(0, 360, n),
                mass=np.full(n, 1e-9 * swiftest.MSun / sim.MU2KG),
                radius=np.full(n, 1e-6),
            )
            sim.run()
            dL, _, _ = _conservation(sim)
            self.assertLess(dL, 1e-14)

    def test_rmvs_encounter_in_rotating_field_converges(self):
        """A test particle passing a moon of a fast-spinning triaxial planet converges at second order in RMVS.

        RMVS used to hold the planet's rotation phase still through every step with an encounter, and gave the substeps
        of an encounter the phases of the whole step, so the error fell only in proportion to the step.
        """
        au = swiftest.constants.AU2M
        m_planet = 6.4171e23 / swiftest.constants.MSun
        a_moon = 23463e3 / au
        r_hill = a_moon * (1e-4 / 3) ** (1 / 3)
        c_lm = np.zeros((2, 3, 3))
        c_lm[0, 0, 0] = 1.0
        c_lm[0, 2, 0] = -5e-3 / np.sqrt(5.0)
        c_lm[0, 2, 2] = 2e-3

        def final_tp(dt):
            with tempfile.TemporaryDirectory() as d:
                sim = swiftest.Simulation(simdir=d, integrator="rmvs", MU="Msun", DU="AU", TU="d", tstop=3.0, dt=dt,
                                          tstep_out=3.0, rotation=True, verbose=False)  # fmt: skip
                sim.add_body(name="Planet", mass=m_planet, radius=3389.5e3 / au, rh=[0, 0, 0], vh=[0, 0, 0], c_lm=c_lm,
                             rot=[0, 0, 360.0 / 0.4], Ip=[0.366, 0.366, 0.366])  # fmt: skip
                sim.add_body(name="Moon", mass=1e-4 * m_planet, radius=50e3 / au, a=a_moon, e=0.0, inc=0.0, capom=0,
                             omega=0, capm=15.0, rot=[0, 0, 0], Ip=[0.4, 0.4, 0.4])  # fmt: skip
                sim.add_body(name="Tp", a=a_moon - 2.15 * r_hill, e=0.0, inc=0.0, capom=0, omega=0, capm=0.0)
                sim.run()
                return np.asarray(sim.to_xarray("data").rh.sel(name="Tp").isel(time=-1))

        ref = final_tp(0.004 / 32)
        err = [np.linalg.norm(final_tp(dt) - ref) / np.linalg.norm(ref) for dt in (0.004, 0.002, 0.001)]
        self.assertLess(err[0], 1e-4, f"errors {err}")
        self.assertGreater(err[0] / err[1], 3.0, f"errors {err} do not converge at second order")
        self.assertGreater(err[1] / err[2], 3.0, f"errors {err} do not converge at second order")


class TestOrientedCentralBody(unittest.TestCase):
    """
    A central body with an attitude rotates as a rigid body (#291): its field turns with its principal frame, it rotates
    freely between the kicks of the integrator, and in each kick its spin takes the reaction to the torque of its field.
    """

    def test_the_attitude_orients_the_field(self):
        """
        With test particles the spin does not change, and a central body whose principal frame is the frame of its field
        (spin axis and rotation phase) turns its field exactly as it would without an attitude, tesseral terms included.
        """
        for integrator in ["whm", "helio", "symba", "tu4"]:
            with (
                self.subTest(integrator=integrator),
                tempfile.TemporaryDirectory() as d0,
                tempfile.TemporaryDirectory() as d1,
            ):
                kwargs = {"field": "sh", "integrator": integrator, "C22": 1e-3, "S22": 4e-4, "massive": False, "tstop": 0.2}
                r_spin = _final_rh(_run(d0, **kwargs))
                r_attitude = _final_rh(_run(d1, attitude=_attitude(TILT), **kwargs))
                np.testing.assert_allclose(r_attitude, r_spin, rtol=0, atol=1e-12 * np.abs(r_spin).max())

    def test_a_field_in_a_turned_body_frame_turns_the_central_body_as_its_principal_frame(self):
        """
        A central body whose field is given in a body frame turned from its principal frame moves its moons, and turns,
        as the same body with its field in the principal frame: the field sets the inertia tensor and its frame.
        """
        ip = np.array([0.30, 0.31, 0.33])
        pmat = quat_matrix(P_FRAME)
        q_principal = _attitude(TILT @ _rotation_matrix([1.0, 0.0, 0.0], np.radians(5.0)))
        q_body = quat_mul(q_principal, P_FRAME * [1.0, -1.0, -1.0, -1.0])
        with tempfile.TemporaryDirectory() as d0, tempfile.TemporaryDirectory() as d1:
            kwargs = {"integrator": "whm", "tstop": 0.1, "Ip": [0.2, 0.2, ip[2]]}
            a = _run(d0, attitude=q_principal, c_lm=c_lm_from_tensor(np.diag(ip)), **kwargs)
            b = _run(d1, attitude=q_body, c_lm=c_lm_from_tensor(pmat @ np.diag(ip) @ pmat.T), **kwargs)
            np.testing.assert_allclose(_final_rh(b), _final_rh(a), rtol=0, atol=1e-12 * np.abs(_final_rh(a)).max())
            qa = a.to_xarray("data").attitude.sel(name="CB").values[-1]
            qb = b.to_xarray("data").attitude.sel(name="CB").values[-1]
            np.testing.assert_allclose(quat_matrix(qb) @ pmat, quat_matrix(qa), rtol=0, atol=1e-11)

    def test_tumbling_triaxial_central_body_conserves_angular_momentum_and_energy_converges(self):
        """
        A triaxial central body whose spin is not along a principal axis tumbles, and its field with it; the moons'
        orbits and its spin trade angular momentum, whose total is kept to round-off, and the energy error is of second
        order in the step.
        """
        tumbling = _attitude(TILT @ _rotation_matrix([1.0, 0.0, 0.0], np.radians(5.0)))
        for integrator in ["whm", "helio", "symba", "tu4"]:
            with self.subTest(integrator=integrator):
                dE = []
                for dt in [2e-4, 1e-4]:
                    with tempfile.TemporaryDirectory() as d:
                        sim = _run(d, "sh", integrator, dt=dt, C22=1e-3, attitude=tumbling, Ip=[0.30, 0.32, 0.36])
                        dL, dL_orbit, e = _conservation(sim)
                        self.assertGreater(dL_orbit, 1e-5)
                        self.assertLess(dL, 1e-12, "total angular momentum is not conserved")
                        dE.append(e)
                self.assertGreater(dE[0] / dE[1], 3.0, f"energy errors {dE} do not converge at second order")

    def test_restart_with_an_attitude_is_bit_identical(self):
        tumbling = _attitude(TILT @ _rotation_matrix([1.0, 0.0, 0.0], np.radians(5.0)))
        for integrator in ["symba", "tu4"]:
            with self.subTest(integrator=integrator), tempfile.TemporaryDirectory() as d:
                sim = _run(d, "sh", integrator, dt=1e-3, C22=1e-3, attitude=tumbling, Ip=[0.30, 0.32, 0.36])
                restart = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
                restart.run(restart_from=_frame_at(restart, 0.3))
                np.testing.assert_array_equal(_final_rh(restart), _final_rh(sim))
                a = sim.to_xarray("data").attitude.sel(name="CB").values[-1]
                b = restart.to_xarray("data").attitude.sel(name="CB").values[-1]
                np.testing.assert_array_equal(a, b)

    def test_rmvs_and_ias15_refuse_an_attitude(self):
        """Their substeps turn the field by the rotation phase, which does not follow an attitude yet."""
        for integrator in ["rmvs", "ias15"]:
            with (
                self.subTest(integrator=integrator),
                tempfile.TemporaryDirectory() as d,
                self.assertRaises(swiftest.SolverError),
            ):
                _run(d, "sh", integrator, dt=1e-3, tstop=0.01, C22=1e-3, attitude=_attitude(TILT))


if __name__ == "__main__":
    unittest.main()
