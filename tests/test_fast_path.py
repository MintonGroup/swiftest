"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The small-system fast paths of WHM, RMVS, Helio and SyMBA (issue #273) take the steps of a system of at most 16 massive
bodies between output frames, with a kernel compiled for 2, 4, 8 and 16 bodies, and those of WHM and RMVS take its test
particles along. They take the same steps as the normal path, so runs with them (the default) and without them
(SWIFTEST_FAST_PATH=0) agree to roundoff, and discards happen on the same step, because the fast path hands any step that
could discard a body back to the normal path (SyMBA's also hands back any step with a close encounter, and RMVS's any step
in which a test particle may have one). Every test runs with each integrator.
"""

import re
from pathlib import Path

import numpy as np
import pytest

import swiftest

# SyMBA always evolves the spins, and says so when a test asks it not to
pytestmark = pytest.mark.filterwarnings("ignore:SyMBA always tracks rotation")

GM_SUN = 4.0 * np.pi**2
R_SUN = 0.00465047

# Eight planets on orbits like those of the solar system (a in AU, masses in solar masses), and eight small bodies
# beyond them, for the larger kernels
A = [0.387, 0.723, 1.0, 1.524, 5.203, 9.537, 19.19, 30.07, 36.0, 42.0, 49.0, 57.0, 66.0, 77.0, 90.0, 105.0]
E = [0.206, 0.007, 0.017, 0.093, 0.049, 0.054, 0.047, 0.009, 0.02, 0.05, 0.03, 0.08, 0.01, 0.06, 0.04, 0.07]
INC = [7.0, 3.4, 0.0, 1.85, 1.3, 2.5, 0.8, 1.8, 2.0, 4.0, 1.0, 6.0, 3.0, 5.0, 0.5, 2.5]
MASS = [1.66e-7, 2.45e-6, 3.0e-6, 3.2e-7, 9.55e-4, 2.86e-4, 4.37e-5, 5.15e-5] + [1e-8] * 8
NAMES = [f"P{i}" for i in range(1, 17)]


@pytest.fixture(params=["whm", "rmvs", "helio", "symba"])
def integrator(request) -> str:
    """The integrator whose fast path a test runs."""
    return request.param


def _fast_steps(simdir: Path) -> int:
    """The number of steps the fast path took, from the run's log (0 if it took none)."""
    m = re.search(r"Small-system fast path:\s+(\d+) of (\d+) steps", (simdir / "swiftest.log").read_text())
    return int(m.group(1)) if m else 0


def _assert_fast(simdir: Path, integrator: str, nmin: int):
    """
    The fast path took at least nmin steps (all but the frame steps). SyMBA's leaves every step with a close encounter
    to the normal path, and the inner planets and the satellites of these tests have them, so for SyMBA it is enough
    that it took some (test_fast_path_symba_takes_steps_without_encounters checks the count where there are none).
    """
    nfast = _fast_steps(simdir)
    if integrator == "symba":
        assert nfast > 0
    else:
        assert nfast >= nmin, f"the fast path took only {nfast} steps"


def _run(simdir: Path, integrator: str, monkeypatch, lfast: bool, nplanets: int = 8, extra=None, **kwargs) -> swiftest.Simulation:
    """
    Run the Sun and the first nplanets planets (plus the bodies extra adds) with the integrator, with or without the fast path.
    """
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    params = {"integrator": integrator, "tstop": 20.0, "dt": 0.005, "tstep_out": 2.0, "general_relativity": True, "verbose": False}
    params.update(kwargs)
    sim = swiftest.Simulation(simdir=simdir, **params)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], Gmass=GM_SUN, radius=R_SUN)
    rng = np.random.default_rng(273)
    n = nplanets
    sim.add_body(name=NAMES[:n], a=A[:n], e=E[:n], inc=INC[:n], capom=rng.uniform(0, 360, n),
                 omega=rng.uniform(0, 360, n), capm=rng.uniform(0, 360, n), Gmass=[m * GM_SUN for m in MASS[:n]],
                 radius=[1e-5] * n)  # fmt: skip
    if extra is not None:
        extra(sim)
    sim.run()
    return sim


def _frames(sim: swiftest.Simulation):
    """The heliocentric positions and velocities of every frame, by name (NaN where a body is gone)."""
    ds = sim.to_xarray("data", compute_elements=False)
    names = [str(n) for n in ds.name.values]
    return names, ds.rh.values, ds.vh.values


def _compare(fast: swiftest.Simulation, normal: swiftest.Simulation, rtol: float):
    names_f, rh_f, vh_f = _frames(fast)
    names_n, rh_n, vh_n = _frames(normal)
    assert names_f == names_n
    for xf, xn in ((rh_f, rh_n), (vh_f, vh_n)):
        assert np.array_equal(np.isnan(xf), np.isnan(xn)), "a body is gone in one run and not the other"
        # Each vector's differences relative to its largest component (rows of bodies that are gone compare as zeros)
        xf, xn = np.nan_to_num(xf), np.nan_to_num(xn)
        scale = np.max(np.abs(xn), axis=-1, keepdims=True)
        np.testing.assert_array_less(np.abs(xf - xn) / np.where(scale > 0, scale, 1.0), rtol)


@pytest.mark.parametrize("nplanets", [1, 2, 3, 5, 9, 16])
def test_fast_path_every_kernel_matches_normal_path(tmp_path, monkeypatch, integrator, nplanets):
    """Each of the kernels (2, 4, 8 and 16 lanes), full and with spare lanes, agrees with the normal path."""
    fast = _run(tmp_path / "fast", integrator, monkeypatch, True, nplanets=nplanets, tstop=5.0, tstep_out=1.0)
    normal = _run(tmp_path / "normal", integrator, monkeypatch, False, nplanets=nplanets, tstop=5.0, tstep_out=1.0)
    _assert_fast(fast.simdir, integrator, 1000 - 5 - 2)
    _compare(fast, normal, rtol=1e-9)


@pytest.mark.parametrize("lgr, lrot", [(True, True), (False, True), (True, False)], ids=["GR", "no GR", "no rotation"])
def test_fast_path_matches_normal_path(tmp_path, monkeypatch, integrator, lgr, lrot):
    """
    Eight planets for 4000 steps: the fast path takes all but the frame steps, and agrees with the normal path. Spins
    evolving (the default) do not keep it out when no body has an oblate figure.
    """
    fast = _run(tmp_path / "fast", integrator, monkeypatch, True, general_relativity=lgr, rotation=lrot)
    normal = _run(tmp_path / "normal", integrator, monkeypatch, False, general_relativity=lgr, rotation=lrot)
    _assert_fast(fast.simdir, integrator, 4000 - 10 - 2)
    assert _fast_steps(normal.simdir) == 0
    _compare(fast, normal, rtol=1e-9)


def test_fast_path_conserves_energy_like_the_normal_path(tmp_path, monkeypatch, integrator):
    """The energy error of the fast path is that of the normal path."""
    kw = {"compute_conservation_values": True, "tstop": 50.0}
    fast = _run(tmp_path / "fast", integrator, monkeypatch, True, **kw)
    normal = _run(tmp_path / "normal", integrator, monkeypatch, False, **kw)
    assert _fast_steps(fast.simdir) > 0
    de = []
    for sim in (fast, normal):
        ds = sim.to_xarray("data", compute_elements=False)
        te = ds.TE.values
        de.append(np.max(np.abs((te - te[0]) / te[0])))
    assert de[0] < 1e-8
    assert de[0] == pytest.approx(de[1], rel=1e-3, abs=1e-14)


def _escaper(sim):
    sim.add_body(name="Escaper", rh=[0.0, 0.0, 1.0], vh=[0.0, 0.0, 15.0], Gmass=1e-9 * GM_SUN, radius=1e-5)


def _grazer(sim):
    # Pericenter 0.1 AU, first reached after half a year. The orbits of these bodies are not chaotic over the run, so
    # the roundoff by which the two paths differ cannot move a discard to another step.
    sim.add_body(name="Grazer", a=1.0, e=0.9, inc=10.0, capom=30.0, omega=40.0, capm=180.0, Gmass=1e-12 * GM_SUN,
                 radius=1e-6)  # fmt: skip


def _plunger(sim):
    # Pericenter 0.2 AU, inside rmin = 0.3 AU
    sim.add_body(name="Plunger", a=1.0, e=0.8, inc=10.0, capom=30.0, omega=40.0, capm=180.0, Gmass=1e-12 * GM_SUN,
                 radius=1e-6)  # fmt: skip


@pytest.mark.parametrize(
    "extra, name, kwargs, status",
    [
        (_escaper, "Escaper", {"rmax": 50.0}, "DISCARDED_RMAX"),
        (_escaper, "Escaper", {"rmax": 1.0e4, "eject": 50.0}, "DISCARDED_RMAXU"),
        # Massive bodies are never qmin-discarded in WHM and Helio until issue #275 is fixed (SyMBA discards them). Then
        # this becomes "DISCARDED_PERI".
        (_grazer, "Grazer", {"qmin": 0.15, "qmin_range": [0.0, 100.0]}, "ACTIVE"),
        (_plunger, "Plunger", {"rmin": 0.3}, "DISCARDED_RMIN"),
    ],
    ids=["rmax", "eject", "qmin", "rmin"],
)
def test_fast_path_discards_on_the_same_step(tmp_path, monkeypatch, integrator, extra, name, kwargs, status):
    """
    A ninth body that crosses a discard limit has the same fate, at the same time, with and without the fast path, and
    the other bodies the same orbits.
    """
    fast = _run(tmp_path / "fast", integrator, monkeypatch, True, nplanets=7, extra=extra, **kwargs)
    normal = _run(tmp_path / "normal", integrator, monkeypatch, False, nplanets=7, extra=extra, **kwargs)
    assert _fast_steps(fast.simdir) > 0
    fates = []
    for sim in (fast, normal):
        bodies = sim.bodies
        names = [str(n) for n in bodies.name.to_list()]
        i = names.index(name)
        fates.append((bodies.status.to_list()[i], float(np.asarray(bodies.discard_time)[i])))
    if (integrator == "symba") and (name == "Grazer"):
        status = "DISCARDED_PERI"
    assert fates[0][0] == status
    assert fates[0] == fates[1]
    _compare(fast, normal, rtol=1e-8)


def test_fast_path_symba_takes_steps_without_encounters(tmp_path, monkeypatch):
    """
    Jupiter, Uranus and Neptune have no close encounters (Saturn would, at each conjunction with Jupiter, within 6.5
    Hill radii), so SyMBA's fast path takes all but the frame steps, and agrees with the normal path; with all the
    planets it leaves the steps with encounters to the normal path, and still agrees with it.
    """
    for label, names in (("giants", ["Sun", "Jupiter", "Uranus", "Neptune"]),
                         ("all", ["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])):
        sims = []
        for lfast in (True, False):
            monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
            sim = swiftest.Simulation(simdir=tmp_path / f"{label}_{lfast}", integrator="symba", tstop=20.0, dt=0.005,
                                      tstep_out=2.0, verbose=False)  # fmt: skip
            sim.add_solar_system_body(names)
            sim.run()
            sims.append(sim)
        nfast = _fast_steps(sims[0].simdir)
        if label == "giants":
            assert nfast >= 4000 - 10 - 2
        else:
            assert 0 < nfast < 4000 - 10 - 2
        _compare(sims[0], sims[1], rtol=1e-9)


def test_fast_path_symba_semi_interacting_bodies(tmp_path, monkeypatch):
    """
    With the eight small bodies below GMTINY, SyMBA's fast path leaves out their pulls on one another, and its
    encounter checks of their pairs, as the normal path does, and agrees with it.
    """
    kw = {"nplanets": 16, "tstop": 5.0, "tstep_out": 1.0, "gmtiny": 1e-7 * GM_SUN}
    fast = _run(tmp_path / "fast", "symba", monkeypatch, True, **kw)
    normal = _run(tmp_path / "normal", "symba", monkeypatch, False, **kw)
    assert _fast_steps(fast.simdir) > 0
    _compare(fast, normal, rtol=1e-9)


def test_fast_path_skips_systems_it_does_not_cover(tmp_path, monkeypatch, integrator):
    """Seventeen planets: the fast path takes no steps."""

    def seventeen(sim):
        sim.add_body(name="P17", a=125.0, e=0.01, inc=1.0, capom=0.0, omega=0.0, capm=0.0, Gmass=1e-8 * GM_SUN,
                     radius=1e-5)  # fmt: skip

    sim = _run(tmp_path, integrator, monkeypatch, True, nplanets=16, extra=seventeen, tstop=1.0, tstep_out=0.5)
    assert _fast_steps(sim.simdir) == 0


def _solar_system(simdir: Path, integrator: str, monkeypatch, lfast: bool, lrot: bool) -> swiftest.Simulation:
    """The Sun and the eight planets from the catalogue, with the Sun's J2 and J4 and the planets' oblate figures."""
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, tstop=20.0, dt=0.005, tstep_out=2.0, rotation=lrot,
                              compute_conservation_values=True, verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
    sim.run()
    return sim


@pytest.mark.parametrize("lrot", [True, False], ids=["spins evolving", "fixed spins"])
def test_fast_path_solar_system_defaults(tmp_path, monkeypatch, integrator, lrot):
    """
    The solar system as add_solar_system_body sets it up: the Sun's zonal field, whose axis the planets' torque turns
    when spins evolve, and the planets' spins, which the Sun's torque precesses. The fast path takes it, and agrees with
    the normal path in the orbits, the spins and the energy.
    """
    fast = _solar_system(tmp_path / "fast", integrator, monkeypatch, True, lrot)
    normal = _solar_system(tmp_path / "normal", integrator, monkeypatch, False, lrot)
    _assert_fast(fast.simdir, integrator, 4000 - 10 - 2)
    _compare(fast, normal, rtol=1e-9)
    ds_f = fast.to_xarray("data", compute_elements=False)
    ds_n = normal.to_xarray("data", compute_elements=False)
    np.testing.assert_allclose(ds_f.TE.values, ds_n.TE.values, rtol=1e-12, atol=0)
    if lrot:  # spins are output when they evolve
        np.testing.assert_allclose(ds_f.rot.values, ds_n.rot.values, rtol=1e-10, atol=0)
        assert not np.array_equal(ds_f.rot.values[0], ds_f.rot.values[-1]), "the spins did not precess"


def test_fast_path_restart(tmp_path, monkeypatch, integrator):
    """A run restarted from a frame takes the same steps, bit for bit, as the run straight through."""
    full = _solar_system(tmp_path / "full", integrator, monkeypatch, True, True)
    # The frames of the run straight through, read before the restart replaces the files they are read from
    ds_full = full.to_xarray("data", compute_elements=False)
    restart = swiftest.Simulation(simdir=tmp_path / "full", read_data=True, verbose=False)
    restart.run(restart_from=5)
    assert _fast_steps(restart.simdir) > 0
    ds_restart = restart.to_xarray("data", compute_elements=False)
    for v in ("rh", "vh", "rot"):
        np.testing.assert_array_equal(ds_restart[v].values, ds_full[v].values, err_msg=v)


@pytest.mark.parametrize("lfast", [True, False], ids=["fast", "normal"])
def test_output_cadence_does_not_change_the_run(tmp_path, monkeypatch, integrator, lfast):
    """
    The solar system from the catalogue (the Sun's J2, spins evolving, GR) with test particles gives the same final
    orbits, bit for bit, whether it writes a frame every step or every 50 steps, on either path (issue #276): a frame
    changes nothing in the run. WHM and Helio combine the closing spin half-step of each step with the opening one of the
    next, which a frame takes apart, so their spins agree to roundoff; nothing in these runs depends on the spins (the
    spin half-steps are combined only when nothing does). RMVS and SyMBA, which do not combine them, agree bit for bit.
    """
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    final = []
    for nout in (1, 50):
        sim = swiftest.Simulation(simdir=tmp_path / f"out{nout}", integrator=integrator, tstop=2.0, dt=0.005,
                                  istep_out=nout, rotation=True, general_relativity=True, verbose=False)  # fmt: skip
        sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
        _belts(sim, 8)
        sim.run()
        ds = sim.to_xarray("data", compute_elements=False).isel(time=-1)
        final.append((float(ds.time), ds.rh.values, ds.vh.values, ds.rot.values))
    assert final[0][0] == final[1][0] == 2.0
    for x, y, v in zip(final[0][1:3], final[1][1:3], ("rh", "vh"), strict=True):
        np.testing.assert_array_equal(x, y, err_msg=v)
    if integrator in ("whm", "helio"):
        np.testing.assert_allclose(final[0][3], final[1][3], rtol=1e-12, atol=0.0, err_msg="rot")
    else:
        np.testing.assert_array_equal(final[0][3], final[1][3], err_msg="rot")


def _tidal_system(simdir: Path, integrator: str, monkeypatch, lfast: bool, model: str) -> swiftest.Simulation:
    """
    A primary with two satellites and an outer body, all raising and taking tides: the central body's spin, those of
    the satellites, and their orbits all change.
    """
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, dt=1e-3, tstop=2.0, tstep_out=0.2, tides=True,
                              tide_model=model, rotation=True, compute_conservation_values=True,
                              general_relativity=True, verbose=False)  # fmt: skip
    n = np.sqrt(sim.GU * 1.01)
    lag, quality = (0.0, 100.0) if model == "CONSTANT_Q" else (2e-3, 0.0)
    sim.add_body(name="Primary", mass=1.0, radius=0.2, k2=0.3, tidal_time_lag=lag, Q=quality, rh=[0, 0, 0],
                 vh=[0, 0, 0], rot=[0, 10.0, 2 * np.rad2deg(n)], Ip=[0.4] * 3)  # fmt: skip
    for name, a, e, mass in (("Inner", 1.0, 0.02, 0.01), ("Outer", 1.7, 0.05, 0.003), ("Far", 3.1, 0.1, 0.001)):
        sim.add_body(name=name, mass=mass, radius=0.05, k2=0.3, tidal_time_lag=lag, Q=quality, a=a, e=e, inc=3.0,
                     capom=40.0 * a, omega=70.0 * a, capm=100.0 * a, rot=[100, 0, 200], Ip=[0.3, 0.35, 0.4])  # fmt: skip
    sim.run()
    return sim


@pytest.mark.parametrize("model", ["CONSTANT_TIME_LAG", "CONSTANT_Q"])
def test_fast_path_tides(tmp_path, monkeypatch, integrator, model):
    """
    With tides, the fast path takes the steps, and agrees with the normal path in the orbits, the spins and the heat
    the tides raised; a run restarted from a frame takes the same steps, bit for bit.
    """
    fast = _tidal_system(tmp_path / "fast", integrator, monkeypatch, True, model)
    normal = _tidal_system(tmp_path / "normal", integrator, monkeypatch, False, model)
    _assert_fast(fast.simdir, integrator, 2000 - 10 - 2)
    _compare(fast, normal, rtol=1e-9)
    ds_f = fast.to_xarray("data", compute_elements=False)
    ds_n = normal.to_xarray("data", compute_elements=False)
    np.testing.assert_allclose(ds_f.rot.values, ds_n.rot.values, rtol=1e-9, atol=0)
    assert not np.array_equal(ds_f.rot.values[0], ds_f.rot.values[-1]), "the spins did not change"
    heat = [np.asarray(sim.ledger[sim.ledger.name == "tides"].E) for sim in (fast, normal)]
    assert heat[1][-1] < 0
    np.testing.assert_allclose(heat[0], heat[1], rtol=1e-8)

    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1")
    restart = swiftest.Simulation(simdir=tmp_path / "fast", read_data=True, verbose=False)
    restart.run(restart_from=5)
    assert _fast_steps(restart.simdir) > 0
    ds_restart = restart.to_xarray("data", compute_elements=False)
    for v in ("rh", "vh", "rot"):
        np.testing.assert_array_equal(ds_restart[v].values, ds_f[v].values, err_msg=v)



def _nested(simdir: Path, integrator: str, monkeypatch, lfast: bool, tstop: float = 20.0, direct: list[str] | None = None) -> swiftest.Simulation:
    """
    An oblate, spinning Mars with Phobos and Deimos, whose figures precess, perturbed by the Sun and Jupiter in an
    external perturber simulation: no test particles, so the fast path takes the parent's steps.
    """
    from swiftest.core import el2xv

    au = swiftest.constants.AU2M
    msun = swiftest.constants.MSun
    gmsun = swiftest.constants.GMSun * 86400**2 / au**3
    m_mars, m_phobos, m_deimos, r_mars = 6.4171e23 / msun, 1.0659e16 / msun, 1.4762e15 / msun, 3389.5e3 / au
    obliquity = np.deg2rad(25.19)
    spin = np.array([0.0, np.sin(obliquity), np.cos(obliquity)]) * 360.0 / 1.025957
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop, dt=0.01,
                              tstep_out=2.0, rotation=True, general_relativity=True, compute_conservation_values=True,
                              verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=m_mars, radius=r_mars, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                 j2rp2=1.9555e-3 * r_mars**2, j4rp4=-1.5e-5 * r_mars**4, rot=spin, Ip=[0.366, 0.366, 0.366])  # fmt: skip
    sim.add_body(name="Phobos", mass=m_phobos, radius=11.1e3 / au, a=9376e3 / au, e=0.0151, inc=1.08, capom=10,
                 omega=20, capm=30, rot=[0.0, 0.0, 1150.0], Ip=[0.3, 0.35, 0.4])  # fmt: skip
    sim.add_body(name="Deimos", mass=m_deimos, radius=6.2e3 / au, a=23463e3 / au, e=0.0003, inc=1.79, capom=40,
                 omega=50, capm=60, rot=[0.0, 0.0, 285.0], Ip=[0.3, 0.35, 0.4])  # fmt: skip
    mu = np.array([gmsun * (1.0 + m_mars + m_phobos + m_deimos)])
    rh, vh = el2xv(mu, np.array([1.5237]), np.array([0.0934]), np.array([1.85]), np.array([49.6]), np.array([286.5]),
                   np.array([19.4]))  # fmt: skip
    child = sim.add_external_perturbers(host_rh=np.ravel(rh)[:3], host_vh=np.ravel(vh)[:3], direct=direct, verbose=False)
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / au, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    child.add_body(name="Jupiter", mass=9.5479e-4, radius=7e7 / au, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                   capm=20)  # fmt: skip
    sim.run()
    return sim


def test_fast_path_direct_perturbers(tmp_path, monkeypatch, integrator):
    """With only the Sun acting directly (Jupiter still moves Mars in the child), the fast path agrees with the normal one."""
    fast = _nested(tmp_path / "fast", integrator, monkeypatch, True, tstop=4.0, direct=["Sun"])
    normal = _nested(tmp_path / "normal", integrator, monkeypatch, False, tstop=4.0, direct=["Sun"])
    _assert_fast(fast.simdir, integrator, 400 - 2 - 2)
    _compare(fast, normal, rtol=1e-9)


def test_fast_path_external_perturbers(tmp_path, monkeypatch, integrator):
    """
    A nested satellite system takes the fast path, and agrees with the normal path in the orbits, the spins and the
    ledger, which closes the energy and angular momentum budgets; a run restarted from a frame takes the same steps,
    bit for bit.
    """
    fast = _nested(tmp_path / "fast", integrator, monkeypatch, True)
    normal = _nested(tmp_path / "normal", integrator, monkeypatch, False)
    _assert_fast(fast.simdir, integrator, 2000 - 10 - 2)
    _compare(fast, normal, rtol=1e-9)
    ds_f = fast.to_xarray("data", compute_elements=False)
    ds_n = normal.to_xarray("data", compute_elements=False)
    np.testing.assert_allclose(ds_f.rot.values, ds_n.rot.values, rtol=1e-10, atol=0)
    for sim in (fast, normal):
        cons = sim.conservation
        led = sim.ledger
        e_led = sum(np.asarray(led[led.name == name].E) for name in set(led.name.to_list()))
        te = np.asarray(cons["TE"])
        assert np.max(np.abs(te - te[0] - e_led)) / abs(te[0]) < 1e-11
    led_f = fast.ledger[fast.ledger.name == "external_perturbers"]
    led_n = normal.ledger[normal.ledger.name == "external_perturbers"]
    assert abs(np.asarray(led_n.E)[-1]) > 0
    np.testing.assert_allclose(np.asarray(led_f.E), np.asarray(led_n.E), rtol=1e-6)

    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1")
    restart = swiftest.Simulation(simdir=tmp_path / "fast", read_data=True, verbose=False)
    restart.run(restart_from=5)
    assert _fast_steps(restart.simdir) > 0
    ds_restart = restart.to_xarray("data", compute_elements=False)
    for v in ("rh", "vh", "rot"):
        np.testing.assert_array_equal(ds_restart[v].values, ds_f[v].values, err_msg=v)


def _belts(sim, ntp: int = 30):
    """Test particles in the asteroid belt and the Kuiper belt, clear of the planets"""
    rng = np.random.default_rng(1)
    a = np.concatenate([rng.uniform(2.2, 3.3, ntp // 2), rng.uniform(40.0, 48.0, ntp - ntp // 2)])
    sim.add_body(name=[f"T{i}" for i in range(ntp)], a=a, e=rng.uniform(0.0, 0.15, ntp), inc=rng.uniform(0.0, 15.0, ntp),
                 capom=rng.uniform(0, 360, ntp), omega=rng.uniform(0, 360, ntp), capm=rng.uniform(0, 360, ntp))  # fmt: skip


def _solar_system_tp(simdir: Path, integrator: str, monkeypatch, lfast: bool) -> swiftest.Simulation:
    """The solar system of _solar_system, spins evolving, with the test particles of _belts"""
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, tstop=20.0, dt=0.005, tstep_out=2.0, rotation=True,
                              general_relativity=True, verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"])
    _belts(sim)
    sim.run()
    return sim


def test_fast_path_test_particles(tmp_path, monkeypatch, integrator):
    """
    Test particles clear of the planets, with GR and the Sun's zonal field, whose axis the planets' torque turns: the
    fast path takes them along on every step but the frame steps, agrees with the normal path, and a run restarted from a
    frame takes the same steps, bit for bit.
    """
    fast = _solar_system_tp(tmp_path / "fast", integrator, monkeypatch, True)
    normal = _solar_system_tp(tmp_path / "normal", integrator, monkeypatch, False)
    _assert_fast(fast.simdir, integrator, 4000 - 10 - 2)
    _compare(fast, normal, rtol=1e-9)

    # The frames of the run straight through, read before the restart replaces the files they are read from
    ds_f = fast.to_xarray("data", compute_elements=False)
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1")
    restart = swiftest.Simulation(simdir=tmp_path / "fast", read_data=True, verbose=False)
    restart.run(restart_from=5)
    assert _fast_steps(restart.simdir) > 0
    ds_restart = restart.to_xarray("data", compute_elements=False)
    for v in ("rh", "vh"):
        np.testing.assert_array_equal(ds_restart[v].values, ds_f[v].values, err_msg=v)


def _tp_escaper(sim):
    sim.add_body(name="Escaper", rh=[0.0, 0.0, 1.0], vh=[0.0, 0.0, 15.0])


def _tp_grazer(sim):
    # As _grazer, a test particle. Test particles are qmin-discarded.
    sim.add_body(name="Grazer", a=1.0, e=0.9, inc=10.0, capom=30.0, omega=40.0, capm=180.0)


def _tp_plunger(sim):
    sim.add_body(name="Plunger", a=1.0, e=0.8, inc=10.0, capom=30.0, omega=40.0, capm=180.0)


def _tp_impactor(sim):
    # 0.002 AU from the third planet, falling straight at it: it hits in the second step
    ds = sim.init_cond.isel(time=0)
    i = [str(n) for n in ds.name.values].index("P3")
    rp, vp = ds.rh.values[i], ds.vh.values[i]
    sim.add_body(name="Impactor", rh=rp + [2e-3, 0.0, 0.0], vh=vp + [-0.2, 0.0, 0.0])


@pytest.mark.parametrize(
    "extra, name, kwargs",
    [
        (_tp_escaper, "Escaper", {"rmax": 50.0}),
        (_tp_escaper, "Escaper", {"rmax": 1.0e4, "eject": 50.0}),
        (_tp_grazer, "Grazer", {"qmin": 0.15, "qmin_range": [0.0, 100.0]}),
        (_tp_plunger, "Plunger", {"rmin": 0.3}),
        (_tp_impactor, "Impactor", {"close_encounter_check": True}),
    ],
    ids=["rmax", "eject", "qmin", "rmin", "planet"],
)
def test_fast_path_test_particle_discards_on_the_same_step(tmp_path, monkeypatch, integrator, extra, name, kwargs):
    """
    A test particle that crosses a discard limit, or hits a planet, has the same fate, at the same time, with and without
    the fast path, and the other bodies and particles the same orbits.
    """
    def particles(sim):
        _belts(sim, 8)
        extra(sim)

    fast = _run(tmp_path / "fast", integrator, monkeypatch, True, nplanets=7, extra=particles, **kwargs)
    normal = _run(tmp_path / "normal", integrator, monkeypatch, False, nplanets=7, extra=particles, **kwargs)
    assert _fast_steps(fast.simdir) > 0
    fates = []
    for sim in (fast, normal):
        bodies = sim.bodies
        names = [str(n) for n in bodies.name.to_list()]
        i = names.index(name)
        fates.append((bodies.status.to_list()[i], float(np.asarray(bodies.discard_time)[i])))
    assert fates[0][0] != "ACTIVE"
    assert fates[0] == fates[1]
    _compare(fast, normal, rtol=1e-8)


def test_fast_path_rmvs_hands_back_encounters(tmp_path, monkeypatch):
    """
    A test particle that passes near Jupiter: RMVS's fast path leaves the steps of the encounter to the normal path, with
    its substeps about the planet, takes the others, and agrees with the normal path.
    """
    def passer(sim):
        _belts(sim, 8)
        ds = sim.init_cond.isel(time=0)
        i = [str(n) for n in ds.name.values].index("P5")
        rp, vp = ds.rh.values[i], ds.vh.values[i]
        # 1.5 AU outside Jupiter and 0.5 AU ahead of it, falling inward across its orbit at 2 AU/y: it comes within
        # RMVS's 3.5 Hill radii of the planet, and leaves them
        ur, ut = rp / np.linalg.norm(rp), vp / np.linalg.norm(vp)
        sim.add_body(name="Passer", rh=rp + 1.5 * ur + 0.5 * ut, vh=vp - 2.0 * ur)

    fast = _run(tmp_path / "fast", "rmvs", monkeypatch, True, extra=passer, tstop=4.0, tstep_out=0.4)
    normal = _run(tmp_path / "normal", "rmvs", monkeypatch, False, extra=passer, tstop=4.0, tstep_out=0.4)
    nfast = _fast_steps(fast.simdir)
    assert 0 < nfast < 800 - 10 - 2
    _compare(fast, normal, rtol=1e-8)


def test_fast_path_symba_hands_back_test_particle_encounters(tmp_path, monkeypatch):
    """
    Jupiter, Uranus and Neptune, which have no close encounters, and a test particle that comes within SyMBA's encounter
    radius of Jupiter partway through: the fast path takes the steps before, leaves the encounter to the normal path,
    and agrees with it.
    """
    sims = []
    for lfast in (True, False):
        monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
        sim = swiftest.Simulation(simdir=tmp_path / f"{lfast}", integrator="symba", tstop=4.0, dt=0.005, tstep_out=0.4,
                                  verbose=False)  # fmt: skip
        sim.add_solar_system_body(["Sun", "Jupiter", "Uranus", "Neptune"])
        _belts(sim, 8)
        ds = sim.init_cond.isel(time=0)
        i = [str(n) for n in ds.name.values].index("Jupiter")
        rp, vp = ds.rh.values[i], ds.vh.values[i]
        # 3.5 AU outside Jupiter and 0.5 AU ahead of it, falling inward at 2 AU/y: it starts outside the planet's 6.5
        # Hill radii (2.3 AU) and comes within them after about half a year
        ur, ut = rp / np.linalg.norm(rp), vp / np.linalg.norm(vp)
        sim.add_body(name="Passer", rh=rp + 3.5 * ur + 0.5 * ut, vh=vp - 2.0 * ur)
        sim.run()
        sims.append(sim)
    nfast = _fast_steps(sims[0].simdir)
    assert 0 < nfast < 800 - 10 - 2
    _compare(sims[0], sims[1], rtol=1e-9)



def _oblate_tp(simdir: Path, integrator: str, monkeypatch, lfast: bool) -> swiftest.Simulation:
    """
    An oblate, spinning Mars, whose axis the torque of Phobos and Deimos on its figure turns, with test particles in a
    ring at 2 to 6 Mars radii, which feel its zonal field
    """
    au = swiftest.constants.AU2M
    msun = swiftest.constants.MSun
    m_mars, m_phobos, m_deimos, r_mars = 6.4171e23 / msun, 1.0659e16 / msun, 1.4762e15 / msun, 3389.5e3 / au
    obliquity = np.deg2rad(25.19)
    spin = np.array([0.0, np.sin(obliquity), np.cos(obliquity)]) * 360.0 / 1.025957
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=20.0, dt=0.01,
                              tstep_out=2.0, rotation=True, general_relativity=True, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=m_mars, radius=r_mars, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                 j2rp2=1.9555e-3 * r_mars**2, j4rp4=-1.5e-5 * r_mars**4, rot=spin, Ip=[0.366, 0.366, 0.366])  # fmt: skip
    sim.add_body(name="Phobos", mass=m_phobos, radius=11.1e3 / au, a=9376e3 / au, e=0.0151, inc=1.08, capom=10,
                 omega=20, capm=30, rot=[0.0, 0.0, 1150.0], Ip=[0.3, 0.35, 0.4])  # fmt: skip
    sim.add_body(name="Deimos", mass=m_deimos, radius=6.2e3 / au, a=23463e3 / au, e=0.0003, inc=1.79, capom=40,
                 omega=50, capm=60, rot=[0.0, 0.0, 285.0], Ip=[0.3, 0.35, 0.4])  # fmt: skip
    ntp = 12
    rng = np.random.default_rng(5)
    sim.add_body(name=[f"R{i}" for i in range(ntp)], a=np.linspace(2.0, 6.0, ntp) * r_mars, e=rng.uniform(0.0, 0.05, ntp),
                 inc=rng.uniform(0.0, 30.0, ntp), capom=rng.uniform(0, 360, ntp), omega=rng.uniform(0, 360, ntp),
                 capm=rng.uniform(0, 360, ntp))  # fmt: skip
    sim.run()
    return sim


def test_fast_path_test_particles_oblate_central_body(tmp_path, monkeypatch, integrator):
    """
    Test particles about an oblate central body whose axis turns: the fast path takes them along, with the field of the
    axis of each kick, agrees with the normal path, and a run restarted from a frame takes the same steps, bit for bit.
    """
    fast = _oblate_tp(tmp_path / "fast", integrator, monkeypatch, True)
    normal = _oblate_tp(tmp_path / "normal", integrator, monkeypatch, False)
    _assert_fast(fast.simdir, integrator, 2000 - 10 - 2)
    _compare(fast, normal, rtol=1e-9)

    # The frames of the run straight through, read before the restart replaces the files they are read from
    ds_f = fast.to_xarray("data", compute_elements=False)
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1")
    restart = swiftest.Simulation(simdir=tmp_path / "fast", read_data=True, verbose=False)
    restart.run(restart_from=5)
    assert _fast_steps(restart.simdir) > 0
    ds_restart = restart.to_xarray("data", compute_elements=False)
    for v in ("rh", "vh"):
        np.testing.assert_array_equal(ds_restart[v].values, ds_f[v].values, err_msg=v)
