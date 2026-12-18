#!/usr/bin/env python3
"""
Copyright 2026 - The Minton Group at Purdue University
This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of IAS15 ("ias15"), the fifteenth-order integrator with adaptive sub-steps of Rein & Spiegel (2015).
"""

from contextlib import chdir
from pathlib import Path

import numpy as np
from swiftest.core import driver
from test_energy_ledger import _add_veritas, _ledger_entry
from test_tu4 import AU, MARS_M, MARS_SPIN, MSUN, PERIOD_TP, R_MARS, _mars

import swiftest


def _kepler_error(simdir: Path, nstep: int, e: float = 0.3, epsilon: float | None = None) -> float:
    """
    The distance of a test particle on an eccentric orbit about the Sun from where it started, after two orbits at nstep
    steps per orbit, relative to its distance from the Sun.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator="ias15", MU="Msun", DU="AU", TU="d", tstop=2 * PERIOD_TP,
                              dt=PERIOD_TP / nstep, tstep_out=2 * PERIOD_TP, general_relativity=False,
                              verbose=False)  # fmt: skip
    if epsilon is not None:
        sim.set_parameter(ias15_epsilon=epsilon, verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Tp", a=2.0, e=e, inc=10.0, capom=20.0, omega=30.0, capm=40.0)
    sim.run()
    rh = sim.to_xarray("data").rh.sel(name="Tp").values
    return np.linalg.norm(rh[-1] - rh[0]) / np.linalg.norm(rh[0])


def test_ias15_closes_kepler_orbits_to_round_off(tmp_path):
    """
    The adaptive sub-steps keep the error at round-off whatever the step of the run, even at one step per orbit or on a
    very eccentric orbit.
    """
    for nstep in (1, 10, 100):
        assert _kepler_error(tmp_path / f"n{nstep}", nstep) < 1e-13
    assert _kepler_error(tmp_path / "e09", 4, e=0.9) < 1e-13


def test_ias15_fixed_sub_steps_are_high_order(tmp_path):
    """With ias15_epsilon = 0, every sub-step is the step of the run, and the error falls steeply as it is halved."""
    errors = [_kepler_error(tmp_path / f"n{nstep}", nstep, epsilon=0.0) for nstep in (10, 20)]
    assert errors[0] / errors[1] > 2.0**12, f"errors {errors}"


def test_ias15_matches_whm_with_j2_spin_and_perturbers(tmp_path):
    """
    With a non-spherical, spinning central body, external perturbers and general relativity, IAS15 at a step of a day
    follows the orbits of WHM at a short step, to WHM's own error.
    """
    ref = _mars(tmp_path / "whm", "whm", 0.0005).to_xarray("data").isel(time=-1)
    ds = _mars(tmp_path / "ias15", "ias15", 1.0).to_xarray("data").isel(time=-1)
    for name in ("Phobos", "Deimos", "Tp"):
        r, r_ref = ds.rh.sel(name=name).values, ref.rh.sel(name=name).values
        assert np.linalg.norm(r - r_ref) / np.linalg.norm(r_ref) < 2e-6, name


def _mars_alone(simdir: Path, dt: float, integrator: str = "ias15", tstop: float = 20.0):
    """Mars, with its J2 and spin, Phobos, Deimos and a test particle, with general relativity and no perturbers."""
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop, dt=dt,
                              tstep_out=tstop, rotation=True, general_relativity=True, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=MARS_SPIN,
                 Ip=[0.366] * 3, j2rp2=1.9555e-3 * R_MARS**2)  # fmt: skip
    sim.add_body(name="Phobos", mass=1.0659e16 / MSUN, radius=11.1e3 / AU, a=9376e3 / AU, e=0.0151, inc=1.08, capom=10,
                 omega=20, capm=30)  # fmt: skip
    sim.add_body(name="Deimos", mass=1.4762e15 / MSUN, radius=6.2e3 / AU, a=23463e3 / AU, e=0.0003, inc=1.79, capom=40,
                 omega=50, capm=60)  # fmt: skip
    sim.add_body(name="Tp", a=15000e3 / AU, e=0.01, inc=30.0, capom=70, omega=80, capm=90)
    sim.run()
    return sim.to_xarray("data").isel(time=-1)


def test_ias15_central_body_spin_does_not_depend_on_the_step(tmp_path):
    """
    The moons' torque on Mars turns its spin, which IAS15 integrates with the orbits. The spin does not depend on the step
    of the run, and follows WHM's at a short step.
    """
    ref = _mars_alone(tmp_path / "whm", 0.0002, integrator="whm")
    spins = [_mars_alone(tmp_path / f"ias15_{dt}", dt).rot.sel(name="Mars").values for dt in (0.1, 5.0)]
    change = np.linalg.norm(spins[0] - MARS_SPIN)
    assert change > 1e-5
    assert np.linalg.norm(spins[1] - spins[0]) < 1e-6 * change
    assert np.linalg.norm(spins[0] - ref.rot.sel(name="Mars").values) < 1e-6 * change


def test_ias15_spin_under_perturbers_does_not_depend_on_the_step(tmp_path):
    """
    IAS15 integrates the perturbers' torque on Mars's figure with the orbits, so the spin it turns does not depend on the
    step of the run, given the same steps of the perturbers' simulation, over which their positions are interpolated.
    """
    spins = [_mars(tmp_path / f"ias15_{dt}", "ias15", dt, child_dt=32.0).to_xarray("data").isel(time=-1)
             .rot.sel(name="Mars").values for dt in (0.5, 2.0)]  # fmt: skip
    change = np.linalg.norm(spins[0] - MARS_SPIN)
    assert change > 1e-5
    assert np.linalg.norm(spins[1] - spins[0]) < 1e-12 * change


def test_ias15_conserves_energy(tmp_path):
    """The energy of the Sun, Jupiter and Saturn is conserved to round-off over 1000 years at a step of 100 days."""
    tstop = 365000.0
    sim = swiftest.Simulation(simdir=tmp_path, integrator="ias15", MU="Msun", DU="AU", TU="d", tstop=tstop, dt=100.0,
                              tstep_out=tstop / 10, general_relativity=False, compute_conservation_values=True,
                              verbose=False)  # fmt: skip
    sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Jupiter", mass=9.5479e-4, radius=4.7e-4, a=5.2, e=0.048, inc=1.3, capom=100, omega=273, capm=20)
    sim.add_body(name="Saturn", mass=2.8588e-4, radius=4e-4, a=9.58, e=0.056, inc=2.5, capom=113, omega=339, capm=317)
    sim.run()
    te = sim.to_xarray("data").TE.values
    assert np.max(np.abs(te / te[0] - 1.0)) < 1e-14


def test_ias15_restart_is_bit_identical(tmp_path):
    """
    A run stopped and restarted from its restart files matches a run that was not stopped, bit for bit. Both start IAS15
    afresh at the dump.
    """
    full = _mars(tmp_path / "full", "ias15", 0.5, tstop=4.0, tstep_out=2.0)
    part = _mars(tmp_path / "part", "ias15", 0.5, tstop=2.0)
    # Restart from the last frame: the run's own parameter file with RESTART on and a later TSTOP
    param_file = Path(part.simdir) / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTOP=4.0, RESTART=True), param_file)
    with chdir(part.simdir):
        driver("ias15", "param.yaml", "QUIET")
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    part_ds = swiftest.Simulation(simdir=part.simdir, read_data=True,
                                  verbose=False).to_xarray("data")  # fmt: skip
    np.testing.assert_array_equal(full_ds.time.values[-1], part_ds.time.values[-1])
    for name in ("Phobos", "Deimos", "Tp"):
        np.testing.assert_array_equal(full_ds.rh.sel(name=name).values[-1], part_ds.rh.sel(name=name).values[-1])
        np.testing.assert_array_equal(full_ds.vh.sel(name=name).values[-1], part_ds.vh.sel(name=name).values[-1])
    np.testing.assert_array_equal(full_ds.rot.sel(name="Mars").values[-1], part_ds.rot.sel(name="Mars").values[-1])


def test_ias15_general_relativity_precesses_mercury(tmp_path):
    """
    General relativity advances Mercury's perihelion by 43 arcseconds a century. IAS15's own error is too small to
    precess the orbit, even at a step of more than half an orbit (a whole number of steps, so the run ends on time).
    """
    tstop = 3652.5
    sim = swiftest.Simulation(simdir=tmp_path, integrator="ias15", MU="Msun", DU="AU", TU="d", tstop=tstop, dt=tstop / 73,
                              tstep_out=tstop, general_relativity=True, verbose=False)  # fmt: skip
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Mercury", mass=1.66e-7, radius=1.6e-5, a=0.387098, e=0.205630, inc=7.0, capom=48.33,
                 omega=29.12, capm=174.8)  # fmt: skip
    sim.run()
    varpi = sim.to_xarray("data").varpi.sel(name="Mercury").values
    assert abs(10 * (varpi[-1] - varpi[0]) * 3600.0 - 43.0) < 0.1


def test_ias15_yarkovsky_ledger_closes_energy_and_momentum(tmp_path):
    """
    The energy ledger books the work and torque of the Yarkovsky force integrated over IAS15's sub-steps, so it accounts
    for the change in the orbital energy and angular momentum to round-off, at a step of a year.
    """
    sim = swiftest.Simulation(simdir=tmp_path, integrator="ias15", DU="AU", TU="y", MU="Msun", tstop=1e3, dt=1.0,
                              istep_out=100, dump_cadence=0, yarkovsky=True, yarkovsky_model="VERAS",
                              general_relativity=False, verbose=False)  # fmt: skip
    sim.add_solar_system_body(name=["Sun"], align_to_central_body_rotation=True)
    _add_veritas(sim)
    sim.run()
    cons = sim.conservation
    yark = _ledger_entry(sim, "yarkovsky")
    e_orb = np.asarray(cons["KE_orbit"]) + np.asarray(cons["PE"])
    de = e_orb - e_orb[0]
    scale = abs(e_orb[0])
    assert de[-1] / scale > 1e-7
    assert np.max(np.abs(de - np.asarray(yark.E))) / scale < 1e-12
    L = np.array([[v.x, v.y, v.z] for v in cons["L_orbit"]])
    L_yark = np.array([[v.x, v.y, v.z] for v in yark.L])
    dL = L - L[0]
    assert np.linalg.norm(dL[-1]) / np.linalg.norm(L[0]) > 1e-7
    assert np.max(np.linalg.norm(dL - L_yark, axis=1)) / np.linalg.norm(L[0]) < 1e-12


# Two bodies of about the Earth's mass and radius on opposite circular orbits at 1 AU, which meet 0.01 AU from the start
M_BODY = 3.0e-6
R_BODY = 4.26e-5
V_CIRC = 2.0 * np.pi
SEPARATION = 0.01


def _two_bodies(
    simdir: Path,
    model: str = "merge",
    dt: float = 0.01,
    tstop: float = 0.02,
    epsilon: float | None = None,
    offset: float = 0.0,
    tp: bool = False,
    tstep_out: float | None = None,
    seed: int | None = None,
) -> swiftest.Simulation:
    """
    Body A on a prograde circular orbit at 1 AU, and body B (or test particle T) 0.01 AU ahead of it on a retrograde
    one, offset by `offset` outward, so that they meet head on (offset 0) or at impact parameter `offset`.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator="ias15", MU="Msun", DU="AU", TU="y", tstop=tstop, dt=dt,
                              tstep_out=tstep_out or dt, collision_model=model, general_relativity=False,
                              compute_conservation_values=True, verbose=False)  # fmt: skip
    if epsilon is not None:
        sim.set_parameter(ias15_epsilon=epsilon, verbose=False)
    if seed is not None:
        sim.set_parameter(seed=seed, verbose=False)
    sim.add_solar_system_body(["Sun"])
    sim.add_body(name="A", rh=[1.0, 0.0, 0.0], vh=[0.0, V_CIRC, 0.0], mass=M_BODY, radius=R_BODY, Ip=[0.4] * 3,
                 rot=[0.0, 0.0, 0.0])  # fmt: skip
    if tp:
        sim.add_body(name="T", rh=[1.0 + offset, SEPARATION, 0.0], vh=[0.0, -V_CIRC, 0.0])
    else:
        sim.add_body(name="B", rh=[1.0 + offset, SEPARATION, 0.0], vh=[0.0, -V_CIRC, 0.0], mass=M_BODY,
                     radius=R_BODY, Ip=[0.4] * 3, rot=[0.0, 0.0, 0.0])  # fmt: skip
    sim.run()
    return sim


def _contact_time(sim: swiftest.Simulation, tp: bool = False) -> float:
    """
    The time at which A and B (or A and the test particle T) first touch, from an independent integration of the Sun,
    A and B (or T).
    """
    from scipy.integrate import solve_ivp

    gm = np.ravel(sim.init_cond["Gmass"].values)[:3]
    rlim = 2 * R_BODY
    if tp:
        gm = np.array([gm[0], gm[1], 0.0])
        rlim = R_BODY

    def deriv(_t, y):
        r = y[:9].reshape(3, 3)
        a = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                if i != j:
                    d = r[j] - r[i]
                    a[i] += gm[j] * d / np.linalg.norm(d) ** 3
        return np.concatenate([y[9:], a.ravel()])

    def touch(_t, y):
        return np.linalg.norm(y[3:6] - y[6:9]) - rlim

    touch.terminal = True
    y0 = np.concatenate([[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, SEPARATION, 0.0],
                         [0.0, 0.0, 0.0, 0.0, V_CIRC, 0.0, 0.0, -V_CIRC, 0.0]])  # fmt: skip
    sol = solve_ivp(deriv, [0.0, 2 * SEPARATION / V_CIRC], y0, method="DOP853", rtol=1e-13, atol=1e-16, events=touch)
    return float(sol.t_events[0][0])


def test_ias15_merges_bodies_where_they_touch(tmp_path):
    """
    A head-on collision is found at the end of the sub-step in which the bodies touch, part way through a step of the
    run, and the bodies merge. The sub-steps are short in the encounter, so it is found within a microyear of contact.
    """
    sim = _two_bodies(tmp_path)
    events = sim.collision_tree
    assert len(events) == 1
    ev = events[0]
    assert str(ev.regime) == "Merge"
    assert (ev.n_before, ev.n_after) == (2, 1)
    delay = float(ev.time) - _contact_time(sim)
    assert 0.0 <= delay < 1e-6, f"found {delay} after contact"
    dL = float((ev.L_orbit_after + ev.L_rot_after).mag - (ev.L_orbit_before + ev.L_rot_before).mag)
    assert abs(dL) < 1e-12 * float((ev.L_orbit_before + ev.L_rot_before).mag)
    ds = sim.to_xarray("data").isel(time=-1)
    mass = ds.mass.values[np.isfinite(ds.mass.values)]
    assert len(mass) == 2  # the Sun and the merged body
    assert np.isclose(mass[1], 2 * M_BODY, rtol=1e-14)


def test_ias15_finds_bodies_that_pass_through_each_other_in_a_sub_step(tmp_path):
    """
    With fixed sub-steps as long as the step, the bodies pass through each other within one sub-step. They are found
    colliding from their closest approach on their two-body orbit, as in SyMBA.
    """
    sim = _two_bodies(tmp_path, epsilon=0.0)
    events = sim.collision_tree
    assert len(events) == 1
    assert float(events[0].time) == 0.01


def test_ias15_tells_a_graze_from_a_miss(tmp_path):
    """
    Bodies whose closest approach is just inside the sum of their radii collide; those whose closest approach is just
    outside it do not. Their mutual gravity focuses the paths by about 2%.
    """
    hit = _two_bodies(tmp_path / "hit", offset=0.95 * 2 * R_BODY)
    miss = _two_bodies(tmp_path / "miss", offset=1.05 * 2 * R_BODY)
    assert len(hit.collision_tree) == 1
    assert len(miss.collision_tree) == 0


def test_ias15_discards_a_test_particle_that_hits_a_massive_body(tmp_path):
    """A test particle that hits a massive body is discarded at the end of the sub-step in which it hits."""
    sim = _two_bodies(tmp_path, tp=True)
    events = sim.collision_tree
    assert len(events) == 1
    t_hit = float(events[0].time)
    delay = t_hit - _contact_time(sim, tp=True)
    assert 0.0 <= delay < 1e-6, f"found {delay} after contact"
    bodies = sim.bodies
    names = [str(n) for n in bodies.name.to_list()]
    assert bodies.status.to_list()[names.index("T")] != "ACTIVE"
    assert np.asarray(bodies.discard_time)[names.index("T")] == t_hit


def test_ias15_discards_bodies_that_hit_the_central_body_when_they_hit(tmp_path):
    """
    A test particle and a massive body that fall into the Sun are discarded at the end of the sub-step in which they
    reach its surface, part way through a step of the run, close to the time of Kepler's equation.
    """
    sim = swiftest.Simulation(simdir=tmp_path, integrator="ias15", MU="Msun", DU="AU", TU="y", tstop=0.03, dt=0.01,
                              tstep_out=0.01, collision_model="merge", general_relativity=False,
                              verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun"])
    r_sun = float(np.ravel(sim.init_cond["radius"].values)[0])
    a = 0.1
    e = 1.0 - 0.5 * r_sun / a
    sim.add_body(name="Diver", a=a, e=e, inc=0.0, capom=0.0, omega=0.0, capm=180.0)
    sim.add_body(name="Big diver", a=a, e=e, inc=0.0, capom=0.0, omega=180.0, capm=180.0, mass=1e-12, radius=1e-7,
                 Ip=[0.4] * 3, rot=[0.0, 0.0, 0.0])  # fmt: skip
    sim.run()
    events = sim.collision_tree
    assert len(events) == 2
    assert all(str(ev.regime) == "Central Body Impact" for ev in events)
    # The time from apocenter to the surface of the Sun, on the orbit of the test particle
    gm_sun = float(np.ravel(sim.init_cond["Gmass"].values)[0])
    big_e = np.arccos((1.0 - r_sun / a) / e)
    t_surface = (np.pi - (big_e - e * np.sin(big_e))) / np.sqrt(gm_sun / a**3)
    for ev in events:
        assert abs(float(ev.time) - t_surface) < 1e-6, f"{float(ev.time)} vs {t_surface}"


def test_ias15_bounces_bodies_once(tmp_path):
    """
    With the bounce model, bodies that touch bounce once and go their own ways: they are not found colliding again as
    they come apart.
    """
    sim = _two_bodies(tmp_path, model="bounce", offset=R_BODY)
    events = sim.collision_tree
    assert len(events) == 1
    assert (events[0].n_before, events[0].n_after) == (2, 2)
    ds = sim.to_xarray("data").isel(time=-1)
    rh = ds.rh.sel(name=["A", "B"]).values
    assert np.linalg.norm(rh[0] - rh[1]) > 100 * R_BODY


def test_ias15_fragments_are_integrated_from_the_collision(tmp_path):
    """
    Fraggle's fragments are added part way through the step, at the collision, and integrated from there. Two of the
    fragments may meet again soon after, depending on how Fraggle placed them (about one seed in five); those later
    collisions are resolved too, and every body is accounted for.
    """
    sim = _two_bodies(tmp_path, model="fraggle", seed=1)
    events = sim.collision_tree
    assert len(events) >= 1
    assert (events[0].n_before, events[0].n_after > 2) == (2, True)
    assert float(events[0].time) < 0.01
    assert all(float(ev.time) >= float(events[0].time) for ev in events[1:])
    ds = sim.to_xarray("data").isel(time=-1)
    mass = ds.mass.values[np.isfinite(ds.mass.values)]
    assert len(mass) == 1 + 2 + sum(int(ev.n_after) - int(ev.n_before) for ev in events)
    assert np.isclose(mass[1:].sum(), 2 * M_BODY, rtol=1e-12)


def test_ias15_restart_after_a_collision_is_bit_identical(tmp_path):
    """A run restarted after a collision matches a run that was not stopped, bit for bit."""
    full = _two_bodies(tmp_path / "full", tstop=0.04, tstep_out=0.02, offset=R_BODY)
    part = _two_bodies(tmp_path / "part", tstop=0.02, tstep_out=0.02, offset=R_BODY)
    assert len(part.collision_tree) == 1
    # Restart from the last frame: the run's own parameter file with RESTART on and a later TSTOP
    param_file = Path(part.simdir) / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTOP=0.04, RESTART=True), param_file)
    with chdir(part.simdir):
        driver("ias15", "param.yaml", "QUIET")
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data").isel(time=-1)
    part_ds = swiftest.Simulation(simdir=part.simdir, read_data=True,
                                  verbose=False).to_xarray("data").isel(time=-1)  # fmt: skip
    np.testing.assert_array_equal(full_ds.time.values, part_ds.time.values)
    np.testing.assert_array_equal(full_ds.rh.sel(name="A").values, part_ds.rh.sel(name="A").values)
    np.testing.assert_array_equal(full_ds.vh.sel(name="A").values, part_ds.vh.sel(name="A").values)
