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

Tests of nested simulations: a satellite system (Mars, Phobos, Deimos, and a test particle) perturbed by the Sun and
Jupiter, which are integrated in an external perturber simulation with a longer step.
"""

import re
import shutil
from contextlib import chdir
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from swiftest.core import accel_total, driver, el2xv, ext_pert_tidal

import swiftest

AU = swiftest.constants.AU2M
MSUN = swiftest.constants.MSun
GMSUN = swiftest.constants.GMSun * 86400**2 / AU**3  # AU^3 / d^2
MARS_M = 6.4171e23 / MSUN
PHOBOS_M = 1.0659e16 / MSUN
DEIMOS_M = 1.4762e15 / MSUN
JUPITER_M = 9.5479e-4
R_MARS = 3389.5e3 / AU
J2 = 1.9555e-3
C_MARS = 0.366
OBLIQUITY = np.deg2rad(25.19)
P_ROT = 1.025957  # d
MARS_SPIN = np.array([0.0, np.sin(OBLIQUITY), np.cos(OBLIQUITY)]) * 360.0 / P_ROT  # deg / d
A_MARS, E_MARS = 1.5237, 0.0934
DT = 0.004  # d, about 1/80 of Phobos's period, so that the parent's own error stays below the perturbers' effect


def _mars_heliocentric():
    """Heliocentric position and velocity of the Mars system's barycenter."""
    mu = np.array([GMSUN * (1.0 + MARS_M + PHOBOS_M + DEIMOS_M)])
    rh, vh = el2xv(mu, np.array([1.5237]), np.array([0.0934]), np.array([1.85]), np.array([49.6]),
                   np.array([286.5]), np.array([19.4]))  # fmt: skip
    return np.ravel(rh)[:3], np.ravel(vh)[:3]


def _make_simulation(simdir: Path, integrator: str = "whm", tstop: float = 20.0, perturbers: bool = True,
                     interpolation: str = "hermite", step_multiplier: int | None = None,
                     child_integrator: str = "whm", oblate: bool = False, dt: float = DT,
                     direct: list[str] | None = None, **kwargs) -> swiftest.Simulation:  # fmt: skip
    """
    Mars, Phobos, Deimos, and a test particle; optionally with the Sun and Jupiter as external perturbers. An oblate Mars
    spins about an axis tilted by its obliquity, with its J2, and rotation is tracked.
    """
    extra = {"rotation": True} if (integrator == "symba" or oblate) else {}
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop, dt=dt,
                              tstep_out=1.0, compute_conservation_values=True, verbose=False, **extra,
                              **kwargs)  # fmt: skip
    if oblate:
        sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], j2rp2=J2 * R_MARS**2,
                     rot=MARS_SPIN, Ip=[0.366, 0.366, 0.366])  # fmt: skip
    else:
        sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Phobos", mass=PHOBOS_M, radius=11.1e3 / AU, a=9376e3 / AU, e=0.0151, inc=1.08, capom=10,
                 omega=20, capm=30)  # fmt: skip
    sim.add_body(name="Deimos", mass=DEIMOS_M, radius=6.2e3 / AU, a=23463e3 / AU, e=0.0003, inc=1.79, capom=40,
                 omega=50, capm=60)  # fmt: skip
    sim.add_body(name="Tp", a=15000e3 / AU, e=0.01, inc=5.0, capom=70, omega=80, capm=90)
    if perturbers:
        host_rh, host_vh = _mars_heliocentric()
        child = sim.add_external_perturbers(host_rh=host_rh, host_vh=host_vh, integrator=child_integrator,
                                            interpolation=interpolation, step_multiplier=step_multiplier,
                                            direct=direct, verbose=False)  # fmt: skip
        child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        child.add_body(name="Jupiter", mass=JUPITER_M, radius=7e7 / AU, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                       capm=20)  # fmt: skip
    return sim


def _tidal(GM: float, Rk: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Acceleration of a body at r relative to the central body from a perturber at Rk."""
    d = Rk - r
    return GM * (d / np.linalg.norm(d) ** 3 - Rk / np.linalg.norm(Rk) ** 3)


def _reference(sim: swiftest.Simulation, satellites: list[str] | None = None) -> dict[str, np.ndarray]:
    """
    Integrate the whole system (Sun-centered Mars and the child's other bodies, Mars-centered satellites) with DOP853
    from the initial conditions of the nested run, and return the satellites' Mars-centered positions at its output
    times. Test particles are the satellites without a G*mass.
    """
    ds = sim.to_xarray("data")
    init = ds.isel(time=0)
    cds = sim.external_perturbers.to_xarray("data").isel(time=0)
    GMS = cds.Gmass.sel(name="Sun").item()
    planets = [str(n) for n in cds.name.values if str(n) not in ("Sun", "Mars")]
    GMp = [cds.Gmass.sel(name=n).item() for n in planets]
    host_r = cds.rh.sel(name="Mars").values
    host_v = cds.vh.sel(name="Mars").values

    if satellites is None:
        satellites = ["Phobos", "Deimos", "Tp"]
    gm = np.array([np.nan_to_num(init.Gmass.sel(name=n).item()) for n in satellites])
    mM = init.Gmass.sel(name="Mars").item()
    r0 = np.array([init.rh.sel(name=n).values for n in satellites])
    v0 = np.array([init.vh.sel(name=n).values for n in satellites])
    # The host stands at the barycenter of the Mars system
    gmtot = mM + gm.sum()
    RM0 = host_r - (gm[:, None] * r0).sum(axis=0) / gmtot
    VM0 = host_v - (gm[:, None] * v0).sum(axis=0) / gmtot
    nsat, npla = len(satellites), len(planets)

    def helio(X, m, others):
        a = -(GMS + m) * X / np.linalg.norm(X) ** 3
        for Y, mY in others:
            d = Y - X
            a += mY * (d / np.linalg.norm(d) ** 3 - Y / np.linalg.norm(Y) ** 3)
        return a

    def rhs(t, y):
        s = y.reshape(-1, 3)
        RM, VM = s[0], s[1]
        RP, VP = s[2 : 2 + 2 * npla : 2], s[3 : 3 + 2 * npla : 2]
        r, v = s[2 + 2 * npla :: 2], s[3 + 2 * npla :: 2]
        X = RM + r
        aM = helio(RM, mM, [(X[i], gm[i]) for i in range(nsat)] + [(RP[k], GMp[k]) for k in range(npla)])
        aP = [
            helio(
                RP[k], GMp[k], [(RM, mM)] + [(X[i], gm[i]) for i in range(nsat)] + [(RP[j], GMp[j]) for j in range(npla) if j != k]
            )
            for k in range(npla)
        ]
        a = []
        for i in range(nsat):
            ai = -(mM + gm[i]) * r[i] / np.linalg.norm(r[i]) ** 3 + _tidal(GMS, -RM, r[i])
            for k in range(npla):
                ai += _tidal(GMp[k], RP[k] - RM, r[i])
            for j in range(nsat):
                if j != i and gm[j] > 0:
                    ai += _tidal(gm[j], r[j], r[i])
            a.append(ai)
        out = [VM, aM]
        for k in range(npla):
            out += [VP[k], aP[k]]
        for i in range(nsat):
            out += [v[i], a[i]]
        return np.concatenate(out)

    y0 = [RM0, VM0]
    for n in planets:
        y0 += [cds.rh.sel(name=n).values, cds.vh.sel(name=n).values]
    for i in range(nsat):
        y0 += [r0[i], v0[i]]
    times = ds.time.values
    sol = solve_ivp(rhs, (times[0], times[-1]), np.concatenate(y0), method="DOP853", t_eval=times, rtol=1e-13, atol=1e-20)
    Y = sol.y.T.reshape(len(times), -1, 3)
    return {n: Y[:, 2 + 2 * npla + 2 * i] for i, n in enumerate(satellites)}


def _relative_error(sim: swiftest.Simulation, ref: dict[str, np.ndarray]) -> dict[str, float]:
    """Largest relative position error of each body over the run."""
    out = {}
    for name, r in ref.items():
        rh = sim.to_xarray("data").rh.sel(name=name).values
        out[name] = float(np.max(np.linalg.norm(rh - r, axis=1) / np.linalg.norm(r, axis=1)))
    return out


def _tidal_decimal(GM: float, rpert: np.ndarray, rbody: np.ndarray) -> np.ndarray:
    """The tidal acceleration by direct subtraction, in 50-digit decimal arithmetic."""
    getcontext().prec = 50
    R = [Decimal(float(x)) for x in rpert]
    r = [Decimal(float(x)) for x in rbody]
    d = [a - b for a, b in zip(R, r, strict=True)]
    d3 = sum(x * x for x in d) ** Decimal(1.5)
    R3 = sum(x * x for x in R) ** Decimal(1.5)
    return np.array([float(Decimal(GM) * (a / d3 - b / R3)) for a, b in zip(d, R, strict=True)])


def test_tidal_acceleration_keeps_full_precision():
    """
    For bodies up to 1e-6 of the perturber's distance away, the tidal acceleration matches a 50-digit evaluation of the
    direct difference to a few parts in 1e15, where subtracting in double precision loses up to 6 digits.
    """
    rng = np.random.default_rng(186)
    GM = 2.959122e-4
    for ratio in [1e-1, 1e-3, 1e-5, 1e-6]:
        for _ in range(20):
            rpert = rng.normal(size=3)
            rpert *= 1.5 / np.linalg.norm(rpert)
            rbody = rng.normal(size=3)
            rbody *= ratio * 1.5 / np.linalg.norm(rbody)
            acc = ext_pert_tidal(GM, rpert, rbody[None, :])[0]
            ref = _tidal_decimal(GM, rpert, rbody)
            assert np.linalg.norm(acc - ref) < 4e-15 * np.linalg.norm(ref), f"ratio {ratio}"


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "helio", "symba"])
def test_nested_run_matches_full_integration(tmp_path, integrator):
    """
    The moons and the test particle of the nested run follow a direct integration of the whole system to the accuracy
    of the parent's step, while leaving out the perturbers makes errors a thousand times larger.
    """
    sim = _make_simulation(tmp_path / "nested", integrator)
    sim.run()
    ref = _reference(sim)
    err = _relative_error(sim, ref)
    for name, e in err.items():
        assert e < 5e-7, f"{integrator}: {name} error {e:.3e}"

    bare = _make_simulation(tmp_path / "bare", integrator, perturbers=False)
    bare.run()
    err_bare = _relative_error(bare, ref)
    for name, e in err_bare.items():
        assert e > 100 * err[name], f"{integrator}: {name} error without perturbers {e:.3e}, with {err[name]:.3e}"


def test_hermite_interpolation_beats_linear(tmp_path):
    """
    With a long perturber step, cubic Hermite interpolation of the perturbers' positions tracks a run whose perturbers
    step with the parent (step multiplier 1) much more closely than linear interpolation does.
    """
    base = _make_simulation(tmp_path / "k1", step_multiplier=1)
    base.run()
    dev = {}
    for interp in ["hermite", "linear"]:
        sim = _make_simulation(tmp_path / interp, interpolation=interp, step_multiplier=2000)
        sim.run()
        rel = []
        for name in ["Phobos", "Deimos", "Tp"]:
            r0 = base.to_xarray("data").rh.sel(name=name).values
            r = sim.to_xarray("data").rh.sel(name=name).values
            rel.append(np.max(np.linalg.norm(r - r0, axis=1) / np.linalg.norm(r0, axis=1)))
        dev[interp] = max(rel)
    assert dev["hermite"] < 1e-9
    assert dev["linear"] > 100 * dev["hermite"]


def test_default_step_multiplier(tmp_path):
    """The step multiplier defaults to 1/20 of the shortest perturber period over the parent's step."""
    sim = _make_simulation(tmp_path / "sim")
    sim.run()
    dt_child = sim.external_perturbers.param["DT"]
    assert sim.param["EXT_PERT_NSUB"] == int(np.floor(sim.external_perturbers.suggest_dt() / DT))
    assert dt_child == pytest.approx(sim.param["EXT_PERT_NSUB"] * DT, rel=1e-12)
    assert (Path(sim.simdir) / "external_perturbers" / "swiftest.log").is_file()


def _ledger_closure(sim: swiftest.Simulation) -> np.ndarray:
    """The change of the total energy less every ledger entry, relative to the orbital energy: the integration error."""
    cons = sim.conservation
    E_led, _ = _total_ledger(sim)
    TE = np.asarray(cons["TE"])
    e_orb = abs(float(np.asarray(cons["KE_orbit"])[0] + np.asarray(cons["PE"])[0]))
    return np.abs(TE - TE[0] - E_led) / e_orb


def test_ledger_books_perturber_potential(tmp_path):
    """
    The potential energy in the perturbers' field is part of the total energy, kept in a column of its own, and the
    external_perturbers ledger entry books its change with the perturbers' motion (#288). The total energy less the
    ledger then changes only by integration error, which falls as the square of the step; the ledger also books the
    angular momentum the perturbers put in.
    """
    sim = _make_simulation(tmp_path / "sim", integrator="symba", tstop=50.0)
    sim.run()
    assert "external_perturbers" in set(sim.ledger.name.to_list())
    led = sim.ledger[sim.ledger.name == "external_perturbers"]
    cons = sim.conservation
    pe_ext = np.asarray(cons["PE_external_perturbers"])
    TE = np.asarray(cons["KE_orbit"]) + np.asarray(cons["KE_rot"]) + np.asarray(cons["PE"]) + pe_ext + np.asarray(cons["BE"])
    assert np.asarray(cons["TE"]) == pytest.approx(TE, rel=1e-14)
    scale = abs(float(np.asarray(cons["KE_orbit"])[0] + np.asarray(cons["PE"])[0]))
    assert np.max(np.abs(pe_ext - pe_ext[0])) / scale > 1e-8, "the perturbers' field is too weak to test the ledger"
    assert np.max(np.abs(np.asarray(led.E))) / scale > 1e-8, "the perturbers move too little to test the ledger"
    err = np.max(_ledger_closure(sim))
    assert err < 2e-9

    sim2 = _make_simulation(tmp_path / "half", integrator="symba", tstop=50.0, dt=DT / 2)
    sim2.run()
    assert err / np.max(_ledger_closure(sim2)) > 3.0

    L = np.array([[v.x, v.y, v.z] for v in cons["L_orbit"]])
    L_led = np.array([[v.x, v.y, v.z] for v in led.L])
    L0 = np.linalg.norm(L[0])
    assert np.linalg.norm(L[-1] - L[0]) / L0 > 1e-6
    assert np.max(np.linalg.norm(L - L[0] - L_led, axis=1)) / L0 < 1e-12


def _total_ledger(sim: swiftest.Simulation):
    """Energy and angular momentum booked in all ledger entries, frame by frame."""
    led = sim.ledger
    E = 0.0
    L = 0.0
    for name in set(led.name.to_list()):
        entry = led[led.name == name]
        E = E + np.asarray(entry.E)
        L = L + np.array([[v.x, v.y, v.z] for v in entry.L])
    return E, L


@pytest.mark.parametrize("integrator", ["whm", "symba", "tu4", "ias15"])
def test_ledger_closes_with_oblate_spinning_central_body(tmp_path, integrator):
    """
    With an oblate, spinning Mars, the perturbers also torque its figure and pull on its bulge. The ledger accounts for
    the total energy (orbits, spins, and the oblateness potential, whose axis turns) and angular momentum (orbits and
    spins) they change. T+U takes half the step, which keeps its own error in the energy below the tolerance.
    """
    dt = DT / 2 if integrator == "tu4" else DT
    sim = _make_simulation(tmp_path / "sim", integrator=integrator, tstop=50.0, oblate=True, dt=dt)
    sim.run()
    cons = sim.conservation
    E_led, L_led = _total_ledger(sim)
    TE = np.asarray(cons["TE"])
    # The integrators' own error is about 1e-12 here (SyMBA's sits right at it), and builds that round differently, such
    # as the x86-64-v3 one with fused multiply-adds, move it either way of 1e-12
    assert np.max(np.abs(TE - TE[0] - E_led)) / abs(TE[0]) < 2e-12
    L = np.array([[v.x, v.y, v.z] for v in cons["L_orbit"]]) + np.array([[v.x, v.y, v.z] for v in cons["L_rot"]])
    L0 = np.linalg.norm(L[0])
    assert np.linalg.norm(L[-1] - L[0]) / L0 > 1e-8
    assert np.max(np.linalg.norm(L - L[0] - L_led, axis=1)) / L0 < 1e-14


@pytest.mark.parametrize("integrator", ["whm", "helio"])
@pytest.mark.parametrize("lfast", [True, False], ids=["fast", "normal"])
@pytest.mark.parametrize("oblate", [True, False], ids=["oblate", "point"])
def test_ledger_does_not_drift(tmp_path, monkeypatch, integrator, lfast, oblate):
    """
    Over thousands of steps and many output frames, the total energy less the ledger changes only by the integrator's
    own error, on the small-system fast path and on the normal path (#279, #288): it stays bounded, and halving the step
    divides it by four. With the step a twentieth of Deimos's period, that error is a few parts in 1e7 of the orbital
    energy, from the splitting of the Sun's tidal field. An oblate Mars spins upright on an orbit in the reference
    plane, with Deimos in it too, so the Sun's torque on its figure is only rounding. A point-mass Mars that does not
    rotate lets each step's first kick reuse the accelerations of the last step's end, so the fast path has to carry
    the perturbers' part of them, and the rate of change of their potential, from one stretch of steps to the next.
    """
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1" if lfast else "0")

    def run(name: str, nsplit: int) -> swiftest.Simulation:
        dt = 1.26244 / 20 / nsplit  # a twentieth of Deimos's period, or a fraction of it
        sim = swiftest.Simulation(simdir=tmp_path / name, integrator=integrator, MU="Msun", DU="AU", TU="d",
                                  tstop=730.0, dt=dt, tstep_out=10.0, rotation=oblate,
                                  compute_conservation_values=True, verbose=False)  # fmt: skip
        if oblate:
            sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                         j2rp2=J2 * R_MARS**2, rot=[0.0, 0.0, 360.0 / P_ROT], Ip=[C_MARS, C_MARS, C_MARS])  # fmt: skip
        else:
            sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(name="Deimos", mass=DEIMOS_M, radius=6.2e3 / AU, a=23463e3 / AU, e=0.0003, inc=0.0, capom=0.0,
                     omega=50, capm=60)  # fmt: skip
        _add_sun(sim, step_multiplier=10 * nsplit)
        sim.run()
        return sim

    sim = run("sim", 1)
    cons = sim.conservation
    E_led, L_led = _total_ledger(sim)
    e_orb = abs(float(np.asarray(cons["KE_orbit"])[0] + np.asarray(cons["PE"])[0]))
    assert np.max(np.abs(E_led)) / e_orb > 1e-7, "the perturbers move too little to test the ledger"
    err = np.max(_ledger_closure(sim))
    assert err < 5e-7
    assert err / np.max(_ledger_closure(run("half", 2))) > 3.0
    L = np.array([[v.x, v.y, v.z] for v in cons["L_orbit"]]) + np.array([[v.x, v.y, v.z] for v in cons["L_rot"]])
    assert np.max(np.linalg.norm(L - L[0] - L_led, axis=1)) / np.linalg.norm(L[0]) < 1e-13
    if lfast:
        m = re.search(r"Small-system fast path:\s+(\d+) of (\d+) steps", (Path(sim.simdir) / "swiftest.log").read_text())
        assert m and int(m.group(1)) > 0


def _add_sun(sim: swiftest.Simulation, step_multiplier: int) -> swiftest.Simulation:
    """The Sun as the only external perturber, with Mars on its orbit in the reference plane."""
    mu = np.array([GMSUN * (1.0 + MARS_M)])
    rh, vh = el2xv(mu, np.array([A_MARS]), np.array([E_MARS]), np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(1))
    child = sim.add_external_perturbers(host_rh=np.ravel(rh)[:3], host_vh=np.ravel(vh)[:3],
                                        step_multiplier=step_multiplier, verbose=False)  # fmt: skip
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    return child


@pytest.mark.parametrize(
    ("integrator", "field"), [("whm", "j2"), ("helio", "j2"), ("whm", "c_lm"), ("ias15", "j2"), ("ias15", "c_lm")]
)
def test_sun_precesses_mars_spin_axis(tmp_path, integrator, field):
    """
    The Sun's torque on Mars's equatorial bulge makes its spin axis precess about the orbit normal at
    (3/2) (n^2 / omega) (J2 M R^2 / C) (1 - e^2)^(-3/2) cos(obliquity), retrograde: once in about 171,000 years. The
    obliquity and the length of the spin stay fixed, and the ledger accounts for the spin's change. The field is given
    either as J2 or as the equivalent spherical harmonic coefficient C20 = -J2 / sqrt(5).
    """
    tstop = 1000 * 365.25
    sim = swiftest.Simulation(simdir=tmp_path / "sim", integrator=integrator, MU="Msun", DU="AU", TU="d", tstop=tstop,
                              dt=1.0, tstep_out=tstop / 400, rotation=True, compute_conservation_values=True,
                              verbose=False)  # fmt: skip
    if field == "j2":
        figure = {"j2rp2": J2 * R_MARS**2}
    else:
        c_lm = np.zeros((2, 3, 3))
        c_lm[0, 0, 0] = 1.0
        c_lm[0, 2, 0] = -J2 / np.sqrt(5.0)
        figure = {"c_lm": c_lm}
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], rot=MARS_SPIN,
                 Ip=[C_MARS] * 3, **figure)  # fmt: skip
    sim.add_body(name="Tp", a=10 * R_MARS, e=0.0, inc=25.19, capom=180, omega=0, capm=0)
    _add_sun(sim, step_multiplier=34)
    sim.run()

    ds = sim.to_xarray("data")
    rot = ds.rot.sel(name="Mars").values
    t = ds.time.values
    psi = np.unwrap(np.arctan2(rot[:, 1], rot[:, 0]))
    rate = np.polyfit(t, psi, 1)[0]
    n2 = GMSUN / A_MARS**3
    omega = 2 * np.pi / P_ROT
    expected = -1.5 * n2 / omega * J2 / C_MARS * (1 - E_MARS**2) ** -1.5 * np.cos(OBLIQUITY)
    assert rate == pytest.approx(expected, rel=1e-4)
    spin = np.linalg.norm(rot, axis=1)
    assert np.max(np.abs(spin - spin[0])) / spin[0] < 1e-11
    obliquity = np.arccos(rot[:, 2] / spin)
    assert np.max(np.abs(obliquity - OBLIQUITY)) < 1e-5

    cons = sim.conservation
    _, L_led = _total_ledger(sim)
    L = np.array([[v.x, v.y, v.z] for v in cons["L_orbit"]]) + np.array([[v.x, v.y, v.z] for v in cons["L_rot"]])
    L0 = np.linalg.norm(L[0])
    assert np.linalg.norm(L[-1] - L[0]) / L0 > 1e-3
    assert np.max(np.linalg.norm(L - L[0] - L_led, axis=1)) / L0 < 1e-14


def test_sun_torques_satellite_figure(tmp_path):
    """
    A distant moon in Mars's orbital plane, with its spin tilted, precesses about the orbit normal under the torques of
    Mars and of the Sun on its figure. With the Sun as an external perturber, the extra precession is the Sun's
    (3/2) (n_sun^2 / omega) (C - A)/C (1 - e^2)^(-3/2) cos(obliquity). (Mars's part is known only to about 1e-4 of the
    total here, as the Sun forces the moon's eccentricity, which is 1.6% of the Sun's part.)
    """
    tstop = 20 * 365.25
    eps = np.deg2rad(30.0)
    a_moon = 3.0e8 / AU
    sim = swiftest.Simulation(simdir=tmp_path / "sim", integrator="whm", MU="Msun", DU="AU", TU="d", tstop=tstop,
                              dt=0.5, tstep_out=tstop / 4000, rotation=True, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                 rot=[0.0, 0.0, 360.0 / P_ROT], Ip=[C_MARS] * 3)  # fmt: skip
    sim.add_body(name="Moon", mass=1e-9 * MARS_M, radius=1e4 / AU, a=a_moon, e=0.0, inc=0.0, capom=0, omega=0, capm=0,
                 rot=np.array([0.0, np.sin(eps), np.cos(eps)]) * 360.0, Ip=[0.3, 0.3, 0.4])  # fmt: skip
    _add_sun(sim, step_multiplier=68)
    sim.run()

    ds = sim.to_xarray("data")
    rot = ds.rot.sel(name="Moon").values
    t = ds.time.values
    rate = np.polyfit(t, np.unwrap(np.arctan2(rot[:, 1], rot[:, 0])), 1)[0]
    omega, shape = 2 * np.pi, 1 - 0.3 / 0.4
    GMm = GMSUN * MARS_M
    mu = GMm * (1 + 1e-9)
    rh = ds.rh.sel(name="Moon").values
    vh = ds.vh.sel(name="Moon").values
    h = np.linalg.norm(np.cross(rh, vh), axis=1)
    a_inv = 2 / np.linalg.norm(rh, axis=1) - np.sum(vh**2, axis=1) / mu
    mars_rate = -1.5 * GMm * np.mean((h / np.sqrt(mu * a_inv)) ** -3.0) * shape * np.cos(eps) / omega
    sun_rate = -1.5 * GMSUN / A_MARS**3 * (1 - E_MARS**2) ** -1.5 * shape * np.cos(eps) / omega
    assert (rate - mars_rate) / sun_rate == pytest.approx(1.0, abs=0.05)


def test_figures_that_respond_start_with_the_tides_of_the_perturbers(tmp_path):
    """
    The frozen part of a figure that responds is the observed figure less its equilibrium response at the start, and that
    response includes the tides the external perturbers raise: with the Sun as a perturber, the frozen part of a moon and
    of the central body each differ from the one without it by k_f R^3 (m_sun / M) (d d - 1/3) / d^3, the Sun's tide.
    """
    a_moon, r_moon, m_moon = 3.0e8 / AU, 1e4 / AU, 1e-9 * MARS_M

    def frozen(name: str, sun: bool) -> dict[str, np.ndarray]:
        sim = swiftest.Simulation(simdir=tmp_path / name, integrator="whm", MU="Msun", DU="AU", TU="d", tstop=2.0, dt=0.5,
                                  tstep_out=1.0, rotation=True, verbose=False)  # fmt: skip
        sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0],
                     rot=[0.0, 0.0, 360.0 / P_ROT], Ip=[C_MARS] * 3, attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=1.5,
                     relaxation_time=0.0)  # fmt: skip
        sim.add_body(name="Moon", mass=m_moon, radius=r_moon, a=a_moon, e=0.0, inc=0.0, capom=0, omega=0, capm=0,
                     rot=[0.0, 0.0, 360.0], Ip=[0.4] * 3, attitude=[1.0, 0.0, 0.0, 0.0], k2_fluid=1.5,
                     relaxation_time=0.0)  # fmt: skip
        if sun:
            _add_sun(sim, step_multiplier=4)
        sim.run()
        data = sim.to_xarray("data")
        return {n: data.frozen_inertia.sel(name=n).values for n in ("Mars", "Moon")} | {
            "moon_rh": data.rh.sel(name="Moon").values[0]
        }

    without, with_sun = frozen("alone", False), frozen("sun", True)
    mu = np.array([GMSUN * (1.0 + MARS_M)])
    rh, _ = el2xv(mu, np.array([A_MARS]), np.array([E_MARS]), np.zeros(1), np.zeros(1), np.zeros(1), np.zeros(1))
    sun = -np.ravel(rh)[:3]  # The Sun relative to Mars

    def tide(d: np.ndarray, mass: float, radius: float) -> np.ndarray:
        dist = np.linalg.norm(d)
        return 1.5 * radius**3 / mass * (np.outer(d, d) / dist**2 - np.eye(3) / 3) / dist**3

    for name, d, mass, radius in (("Mars", sun, MARS_M, R_MARS), ("Moon", sun - with_sun["moon_rh"], m_moon, r_moon)):
        expected = tide(d, mass, radius)
        # The frozen parts are near the moments of inertia, so their difference keeps about 8 digits
        np.testing.assert_allclose(with_sun[name] - without[name], expected, rtol=0, atol=1e-8 * np.abs(expected).max())


def test_rmvs_encounters_feel_perturbers(tmp_path):
    """
    A test particle passing within 0.3 Hill radii of a massive moon is integrated relative to the moon during the
    encounter, and feels the perturbers' tidal acceleration about the moon there. It follows a direct integration of
    the whole system to well below the 3e-6 error left when that acceleration was missing.
    """
    a_moon = 23463e3 / AU
    r_hill = a_moon * (1e-4 / 3) ** (1 / 3)
    sim = swiftest.Simulation(simdir=tmp_path / "sim", integrator="rmvs", MU="Msun", DU="AU", TU="d", tstop=6.0,
                              dt=0.002, tstep_out=0.02, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Big", mass=1e-4 * MARS_M, radius=5e4 / AU, a=a_moon, e=0.0, inc=0.0, capom=0, omega=0, capm=15)
    sim.add_body(name="Tp", a=a_moon - 2.15 * r_hill, e=0.0, inc=0.0, capom=0, omega=0, capm=0)
    host_rh, host_vh = _mars_heliocentric()
    child = sim.add_external_perturbers(host_rh=host_rh, host_vh=host_vh, verbose=False)
    child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    child.add_body(name="Jupiter", mass=JUPITER_M, radius=7e7 / AU, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                   capm=20)  # fmt: skip
    sim.run()

    ds = sim.to_xarray("data")
    tp = ds.rh.sel(name="Tp").values
    assert np.min(np.linalg.norm(tp - ds.rh.sel(name="Big").values, axis=1)) < 0.5 * r_hill
    ref = _reference(sim, satellites=["Big", "Tp"])["Tp"]
    assert np.max(np.linalg.norm(tp - ref, axis=1) / np.linalg.norm(ref, axis=1)) < 1e-6


def test_symba_encounter_step_kicks_at_its_end(tmp_path):
    """
    A test particle passing 0.3 Hill radii from a massive moon puts SyMBA's steps around the encounter through its
    encounter step. The test particle cannot pull the moon, so the moon must follow the same path as under Helio, whose
    step SyMBA takes when there is no encounter. The kicks that close the encounter step once saw the perturbers where
    they were at the start of the step, which moved the moon 7e-9 of its distance away from Helio's path.
    """
    a_moon = 23463e3 / AU
    r_hill = a_moon * (1e-4 / 3) ** (1 / 3)
    rh = {}
    for integrator in ("symba", "helio"):
        sim = swiftest.Simulation(simdir=tmp_path / integrator, integrator=integrator, MU="Msun", DU="AU", TU="d",
                                  tstop=6.0, dt=0.002, tstep_out=0.02, verbose=False)  # fmt: skip
        sim.add_body(name="Mars", mass=MARS_M, radius=R_MARS, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(name="Big", mass=1e-4 * MARS_M, radius=5e4 / AU, a=a_moon, e=0.0, inc=0.0, capom=0, omega=0,
                     capm=15)  # fmt: skip
        sim.add_body(name="Tp", a=a_moon - 2.15 * r_hill, e=0.0, inc=0.0, capom=0, omega=0, capm=0)
        host_rh, host_vh = _mars_heliocentric()
        child = sim.add_external_perturbers(host_rh=host_rh, host_vh=host_vh, verbose=False)
        child.add_body(name="Sun", mass=1.0, radius=6.957e8 / AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        child.add_body(name="Jupiter", mass=JUPITER_M, radius=7e7 / AU, a=5.2, e=0.048, inc=1.3, capom=100, omega=273,
                       capm=20)  # fmt: skip
        sim.run()
        ds = sim.to_xarray("data")
        rh[integrator] = ds.rh.sel(name="Big").values
        if integrator == "symba":
            sep = np.linalg.norm(ds.rh.sel(name="Tp").values - rh[integrator], axis=1)
            assert np.min(sep) < 0.5 * r_hill
    err = np.linalg.norm(rh["symba"] - rh["helio"], axis=1) / np.linalg.norm(rh["helio"], axis=1)
    assert np.max(err) < 1e-11


def test_restart_is_bit_identical(tmp_path):
    """A nested run stopped and restarted matches an uninterrupted run bit for bit, perturbers included."""
    full = _make_simulation(tmp_path / "full", integrator="symba", tstop=4.0, step_multiplier=30, child_integrator="helio")
    full.run()

    part = _make_simulation(tmp_path / "part", integrator="symba", tstop=2.0, step_multiplier=30, child_integrator="helio")
    part.run()
    # Restart from the last frame: the run's own parameter file with RESTART on and a later TSTOP
    param_file = Path(part.simdir) / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTOP=4.0, RESTART=True), param_file)
    with chdir(part.simdir):
        driver("symba", "param.yaml", "QUIET")

    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    part_ds = swiftest.Simulation(simdir=part.simdir, read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(full_ds.time.values, part_ds.time.values)
    for name in ["Phobos", "Deimos", "Tp"]:
        np.testing.assert_array_equal(full_ds.rh.sel(name=name).values, part_ds.rh.sel(name=name).values)
        np.testing.assert_array_equal(full_ds.vh.sel(name=name).values, part_ds.vh.sel(name=name).values)

    child_full = Path(full.simdir) / "external_perturbers"
    child_part = Path(part.simdir) / "external_perturbers"
    full_c = swiftest.Simulation(simdir=child_full, read_data=True, verbose=False).to_xarray("data")
    part_c = swiftest.Simulation(simdir=child_part, read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(full_c.time.values, part_c.time.values)
    np.testing.assert_array_equal(full_c.rh.values, part_c.rh.values)


def test_saved_setup_reads_back_and_saves_again(tmp_path):
    """A nested setup that was saved but not run reads back with its perturbers, saves again, and then runs."""
    sim = _make_simulation(tmp_path / "sim", tstop=2.0)
    sim.save()
    reloaded = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
    names = [str(n) for n in reloaded.external_perturbers.init_cond.name.values]
    assert {"Sun", "Jupiter"} <= set(names)
    reloaded.set_parameter(istep_out=50, verbose=False)
    reloaded.save()
    reloaded.run()
    ds = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data")
    assert ds.time.values[-1] == pytest.approx(2.0)


def test_frame_by_frame_dumps_match_buffered(tmp_path):
    """
    Dumping every frame as it comes (DUMP_CADENCE 1) writes the same streams as buffering them, for the run and for its
    perturber simulation, which writes streams of the same names from its own directory. Each dump reopens the streams
    to append to them, from where they ended the last time without reading them again.
    """
    ds = {}
    for cadence in (1, 10):
        sim = _make_simulation(tmp_path / f"cadence{cadence}", tstop=6.0, step_multiplier=5)
        sim.set_parameter(tstep_out=0.1, dump_cadence=cadence, verbose=False)
        sim.run()
        main = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data")
        child = swiftest.Simulation(simdir=Path(sim.simdir) / "external_perturbers", read_data=True,
                                    verbose=False).to_xarray("data")  # fmt: skip
        ds[cadence] = (main, child)
    for one, buffered in zip(ds[1], ds[10], strict=True):
        assert one.time.size > 20
        np.testing.assert_array_equal(one.time.values, buffered.time.values)
        np.testing.assert_array_equal(one.rh.values, buffered.rh.values)
        np.testing.assert_array_equal(one.vh.values, buffered.vh.values)


def _restart_from(src: Path, dst: Path, tstart: float, integrator: str) -> None:
    """Copy a finished nested run and run it again from its frame at tstart, to the same end."""
    shutil.copytree(src, dst)
    param_file = dst / "param.yaml"
    param = swiftest.io.read_yaml_param(param_file, {}, verbose=False)
    swiftest.io.write_yaml_param(dict(param, TSTART=float(tstart), RESTART=True), param_file)
    with chdir(dst):
        driver(integrator, "param.yaml", "QUIET")


def test_restart_from_any_frame_is_bit_identical(tmp_path):
    """
    A nested run restarts from any of its frames, not only its last, and matches the uninterrupted run bit for bit. The
    frames fall inside the perturber simulation's steps (every 25 steps, against 30 per perturber step) and at their
    ends: the perturber simulation restarts from its own frame at the start of the step that holds the restart time,
    which the run had it take for that frame, and takes that step again.
    """
    full = _make_simulation(tmp_path / "full", integrator="symba", tstop=1.2, step_multiplier=30, child_integrator="helio")
    full.set_parameter(tstep_out=0.1, verbose=False)
    full.run()
    full_ds = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("data")
    child_dir = Path(full.simdir) / "external_perturbers"
    full_c = swiftest.Simulation(simdir=child_dir, read_data=True, verbose=False).to_xarray("data")
    times = full_ds.time.values
    child_dt = 30 * DT
    # The perturber simulation has its own frames at the start of each of its steps that holds a frame of the run
    for t in times[:-1]:
        tfloor = np.floor(t / child_dt + 1e-6) * child_dt
        assert np.min(np.abs(full_c.time.values - tfloor)) < 1e-9

    for k in (5, 6):  # 0.5 lies inside a perturber step (0.48 to 0.6), 0.6 at the end of one
        part = tmp_path / f"from{k}"
        _restart_from(Path(full.simdir), part, times[k], "symba")
        part_ds = swiftest.Simulation(simdir=part, read_data=True, verbose=False).to_xarray("data")
        np.testing.assert_array_equal(full_ds.time.values, part_ds.time.values)
        for name in ["Phobos", "Deimos", "Tp"]:
            np.testing.assert_array_equal(full_ds.rh.sel(name=name).values, part_ds.rh.sel(name=name).values)
            np.testing.assert_array_equal(full_ds.vh.sel(name=name).values, part_ds.vh.sel(name=name).values)
        part_c = swiftest.Simulation(simdir=part / "external_perturbers", read_data=True, verbose=False).to_xarray("data")
        np.testing.assert_array_equal(full_c.time.values, part_c.time.values)
        np.testing.assert_array_equal(full_c.rh.values, part_c.rh.values)
        full_p = swiftest.Simulation(simdir=full.simdir, read_data=True, verbose=False).to_xarray("perturbers")
        part_p = swiftest.Simulation(simdir=part, read_data=True, verbose=False).to_xarray("perturbers")
        np.testing.assert_array_equal(full_p.rh.values, part_p.rh.values)


def test_restart_with_a_new_step(tmp_path):
    """
    A nested run restarted with another step starts its grid of steps afresh at the restart time, here 0.5, inside a
    perturber step (0.48 to 0.6): the perturber simulation takes a shorter step to 0.5 and goes on with steps of the new
    length from there. The run ends at 1.1, which is on the new grid, as accurate as one that keeps the old step
    throughout, and a later restart from one of its frames with the new step repeats it bit for bit, so the new grid is
    found again.
    """
    dt2 = 0.003  # 0.5 is not on its grid from 0, while 1.1 is on the grid from 0.5
    tstop = 1.1
    rh = {}
    for label, dt in (("fine", DT / 4), ("old", DT)):
        sim = _make_simulation(tmp_path / label, tstop=tstop, step_multiplier=30, dt=dt)
        sim.set_parameter(tstep_out=0.1, verbose=False)
        sim.run()
        rh[label] = sim.to_xarray("data").rh.sel(name="Phobos").values[-1]

    sim = _make_simulation(tmp_path / "part", tstop=0.5, step_multiplier=30)
    sim.set_parameter(tstep_out=0.1, verbose=False)
    sim.run()
    sim.run(tstop=tstop, dt=dt2, tstep_out=0.099, restart_from=-1)
    part_ds = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data")
    times = part_ds.time.values
    after = times[times > 0.5]
    np.testing.assert_allclose(after[:-1], 0.5 + 0.099 * np.arange(1, after.size), rtol=0, atol=1e-12)
    assert after[-1] == pytest.approx(tstop)
    child_dir = Path(sim.simdir) / "external_perturbers"
    child = swiftest.Simulation(simdir=child_dir, read_data=True, verbose=False).to_xarray("data")
    tc = child.time.values
    assert np.all(np.diff(tc) > 0)
    np.testing.assert_allclose(tc[tc >= 0.5], 0.5 + 30 * dt2 * np.arange(np.sum(tc >= 0.5)), rtol=0, atol=1e-12)

    err_old = np.linalg.norm(rh["old"] - rh["fine"])
    err_part = np.linalg.norm(part_ds.rh.sel(name="Phobos").values[-1] - rh["fine"])
    assert err_part < err_old

    # A restart from a frame of the new grid, with the new step, repeats the run
    again = tmp_path / "again"
    _restart_from(Path(sim.simdir), again, after[3], "whm")
    again_ds = swiftest.Simulation(simdir=again, read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(part_ds.time.values, again_ds.time.values)
    np.testing.assert_array_equal(part_ds.rh.values, again_ds.rh.values)
    again_c = swiftest.Simulation(simdir=again / "external_perturbers", read_data=True, verbose=False).to_xarray("data")
    np.testing.assert_array_equal(child.rh.values, again_c.rh.values)


def test_restart_with_a_new_step_keeps_the_restart_time(tmp_path):
    """
    Without perturbers too, a restart with another step goes on from the restart time: the frames after it are whole
    numbers of the new step from it, where they used to be put on the new step's grid from T0, up to a step later.
    """
    sim = _make_simulation(tmp_path / "sim", tstop=0.5, perturbers=False)
    sim.set_parameter(tstep_out=0.1, verbose=False)
    sim.run()
    sim.run(tstop=1.1, dt=0.003, tstep_out=0.099, restart_from=-1)
    times = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data").time.values
    after = times[times > 0.5]
    # Then the end, 1.1, which is on the new grid
    expected = np.append(0.5 + 0.099 * np.arange(1, after.size), 1.1)
    np.testing.assert_allclose(after, expected, rtol=0, atol=1e-12)


def test_perturber_states_recorded_with_each_frame(tmp_path):
    """
    Each frame of a nested run records the perturbers' states relative to its central body at the frame's time,
    interpolated across the perturber step, as the dataset "perturbers". Where a frame falls at the end of a perturber
    step, they are the perturber simulation's own states relative to the host, shifted to the central body.
    """
    sim = _make_simulation(tmp_path / "sim", tstop=1.2, step_multiplier=30)
    sim.set_parameter(tstep_out=0.1, verbose=False)
    sim.run()
    out = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
    ds = out.to_xarray("data")
    pert = out.to_xarray("perturbers")
    assert set(pert.name.values) == {"Sun", "Jupiter"}
    np.testing.assert_array_equal(pert.time.values, ds.time.values)
    assert pert.Gmass.sel(name="Sun").values == pytest.approx(GMSUN)
    child = swiftest.Simulation(simdir=Path(sim.simdir) / "external_perturbers", read_data=True,
                                verbose=False).to_xarray("data")  # fmt: skip
    host = str(child.name.values[child.id.values == int(out.param["EXT_PERT_HOST_ID"])][0])
    for t in (0.0, 0.6, 1.2):
        c = child.sel(time=t, method="nearest")
        assert float(c.time) == pytest.approx(t)
        p = pert.sel(time=t, method="nearest")
        for name in ("Sun", "Jupiter"):
            # The perturber simulation's central body (the Sun) sits at its origin
            r = np.nan_to_num(c.rh.sel(name=name).values) - c.rh.sel(name=host).values
            v = np.nan_to_num(c.vh.sel(name=name).values) - c.vh.sel(name=host).values
            # The central body sits about 1e-8 of Phobos's distance from the barycenter the host stands for
            np.testing.assert_allclose(p.rh.sel(name=name).values, r, rtol=0, atol=1e-10)
            np.testing.assert_allclose(p.vh.sel(name=name).values, v, rtol=0, atol=1e-10)
    # Between the ends the states move smoothly: the Sun's distance changes little from frame to frame
    dist = np.linalg.norm(pert.rh.sel(name="Sun").values, axis=1)
    assert np.all(np.abs(np.diff(dist)) < 1e-4)


def test_direct_perturbers(tmp_path):
    """
    Only the child's bodies named by ``direct`` act on the system, while the child still integrates them all: naming
    every perturber changes nothing, bit for bit; naming only the Sun leaves the child as it was, records only the Sun
    with each frame, and moves the satellites by about Jupiter's tidal field, far below the Sun's. A run restarted
    from a frame takes the same steps, bit for bit.
    """
    kw = {"tstop": 1.2, "step_multiplier": 30}
    every = _make_simulation(tmp_path / "every", **kw)
    every.set_parameter(tstep_out=0.1, verbose=False)
    every.run()
    named = _make_simulation(tmp_path / "named", direct=["Sun", "Jupiter"], **kw)
    named.set_parameter(tstep_out=0.1, verbose=False)
    named.run()
    sun = _make_simulation(tmp_path / "sun", direct=["Sun"], **kw)
    sun.set_parameter(tstep_out=0.1, verbose=False)
    sun.run()

    def data(sim, product="data"):
        return swiftest.Simulation(simdir=sim if isinstance(sim, Path) else sim.simdir, read_data=True,
                                   verbose=False).to_xarray(product)  # fmt: skip

    def child(sim):
        return data(Path(sim.simdir) / "external_perturbers")

    ds_every, ds_named, ds_sun = data(every), data(named), data(sun)
    for name in ["Phobos", "Deimos", "Tp"]:
        np.testing.assert_array_equal(ds_every.rh.sel(name=name).values, ds_named.rh.sel(name=name).values)
    np.testing.assert_array_equal(child(every).rh.values, child(sun).rh.values)

    out = swiftest.Simulation(simdir=sun.simdir, read_data=True, verbose=False)
    ids = child(sun).id.sel(name="Sun").values
    np.testing.assert_array_equal(np.atleast_1d(out.param["EXT_PERT_DIRECT"]), np.atleast_1d(ids))
    assert set(data(sun, "perturbers").name.values) == {"Sun"}
    assert set(data(every, "perturbers").name.values) == {"Sun", "Jupiter"}

    # Jupiter's tidal acceleration on a satellite, relative to Mars's pull, is (GM_J / GM_Mars) (r / R_J)^3, about 2e-10
    # for Deimos; over n t of about 6 radians in 1.2 days it moves Deimos by about 2e-10 (n t)^2 / 2 of its distance,
    # and Phobos, closer in, by less
    for name in ["Phobos", "Deimos"]:
        d = np.max(np.abs(ds_sun.rh.sel(name=name).values - ds_every.rh.sel(name=name).values))
        r = np.max(np.abs(ds_every.rh.sel(name=name).values))
        assert 0.0 < d < 2e-8 * r

    part = tmp_path / "from5"
    _restart_from(Path(sun.simdir), part, ds_sun.time.values[5], "whm")
    ds_part = data(part)
    for name in ["Phobos", "Deimos", "Tp"]:
        np.testing.assert_array_equal(ds_sun.rh.sel(name=name).values, ds_part.rh.sel(name=name).values)
        np.testing.assert_array_equal(ds_sun.vh.sel(name=name).values, ds_part.vh.sel(name=name).values)


def test_direct_perturbers_must_be_perturbers(tmp_path):
    """``direct`` names bodies of the child other than the host; anything else is an error when the run is written."""
    sim = _make_simulation(tmp_path / "bad", tstop=0.1, direct=["Saturn"])
    with pytest.raises(ValueError, match="Saturn"):
        sim.save()
    sim = _make_simulation(tmp_path / "host", tstop=0.1, direct=["Mars"])
    with pytest.raises(ValueError, match="host"):
        sim.save()


@pytest.mark.parametrize("start", [0.48, 0.5])
def test_upgrade_old_step_grid(tmp_path, start):
    """Change the step at a child boundary or inside a child interval."""
    import pyarrow as pa

    from swiftest.migrate import upgrade_arrow_dataset

    path = tmp_path / "old"
    sim = _make_simulation(path, tstop=start, step_multiplier=30)
    sim.set_parameter(tstep_out=0.08 if start == 0.48 else 0.1)
    sim.run()
    del sim
    for root in (path, path / "external_perturbers"):
        directory = root / "data.swiftest"
        stream = directory / "run_state.arrows"
        with pa.OSFile(str(stream), "rb") as src:
            old = pa.ipc.open_stream(src).read_all().drop(["dt", "tgrid"])
        with pa.OSFile(str(stream), "wb") as dst, pa.ipc.new_stream(dst, old.schema) as writer:
            writer.write_table(old)
        original = stream.read_bytes()
        assert upgrade_arrow_dataset(directory, dry_run=True) == [stream]
        assert stream.read_bytes() == original
        assert upgrade_arrow_dataset(directory) == [stream]
        assert upgrade_arrow_dataset(directory) == []
        with pa.OSFile(str(stream), "rb") as src:
            restored = pa.ipc.open_stream(src).read_all()
        assert restored.drop(["dt", "tgrid"]).equals(old)
    resumed = swiftest.Simulation(simdir=path, read_data=True, verbose=False)
    resumed.run(restart_from=-1, dt=0.003, tstep_out=0.099, tstop=start + 0.6)
    times = resumed.to_xarray("data").time.values
    np.testing.assert_allclose(times[-7:], np.r_[start + 0.099 * np.arange(1, 7), start + 0.6], rtol=0, atol=1e-12)
    child = swiftest.Simulation(simdir=path / "external_perturbers", read_data=True, verbose=False)
    tc = child.to_xarray("data").time.values
    assert np.all(np.diff(tc) > 0)
    np.testing.assert_allclose(tc[tc >= start], start + 0.09 * np.arange(np.sum(tc >= start)), rtol=0, atol=1e-12)


def test_reject_inconsistent_restart_grid(tmp_path):
    """An unknown change of step cannot be reconstructed from the original step alone."""
    import json

    import pyarrow as pa

    from swiftest.migrate import upgrade_arrow_dataset

    (tmp_path / "metadata.json").write_text(json.dumps({"dt": 0.1, "t0": 0.0, "format_version": 3}))
    stream = tmp_path / "run_state.arrows"
    table = pa.table({"frame_id": [0, 1], "time": [0.0, 0.15], "firstkick": [1, 0], "firstenergy": [1, 0], "rng_state": ["", ""]})
    with pa.OSFile(str(stream), "wb") as dst, pa.ipc.new_stream(dst, table.schema) as writer:
        writer.write_table(table, max_chunksize=1)
    before = stream.read_bytes()
    for dry_run in (True, False):
        with pytest.raises(ValueError, match="Cannot infer"):
            upgrade_arrow_dataset(tmp_path, dry_run=dry_run)
        assert stream.read_bytes() == before


@pytest.mark.parametrize(("depth", "direction"), [(3, 1), (4, 1), (3, -1)])
def test_multilevel_perturbers(tmp_path, depth, direction):
    """A massive subsatellite, its moon, the planet and the star, with misaligned output grids."""
    sim = swiftest.Simulation(
        simdir=tmp_path / "moon",
        integrator="whm",
        MU="Msun",
        DU="AU",
        TU="d",
        dt=direction * 0.001,
        general_relativity=False,
        tstop=direction * 0.16,
        istep_out=17,
        verbose=False,
    )
    sim.add_body(name="Moon", mass=4e-8, radius=1e-5, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Satellite", mass=1e-12, radius=1e-7, a=5e-5, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0)
    planet = sim.add_external_perturbers(
        host_rh=[0.00257, 0.0, 0.0],
        host_vh=[0.0, 0.00059, 0.0],
        direct=["Earth"],
        step_multiplier=4,
        tstep_out=0.08,
        simdir="planet",
    )
    planet.add_body(name="Earth", mass=3e-6, radius=4e-5, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    solar = planet.add_external_perturbers(
        host_rh=[1.0, 0.0, 0.0], host_vh=[0.0, 0.0172, 0.0], direct=["Sun"], step_multiplier=5, tstep_out=0.14, simdir="solar"
    )
    solar.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    solar.add_body(name="Jupiter", mass=1e-3, radius=0.0005, rh=[0.0, 5.0, 0.0], vh=[-0.0077, 0.0, 0.0])
    levels = [sim, planet, solar]
    if depth == 4:
        binary = solar.add_external_perturbers(
            host_rh=[10.0, 0.0, 0.0], host_vh=[0.0, 0.0094, 0.0], step_multiplier=2, tstep_out=0.12
        )
        binary.add_body(name="Primary", mass=2.0, radius=0.01, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        levels.append(binary)
    if depth == 3:
        # Compare the actual force on the satellite with independent point-mass tides.
        sim.save()
        with chdir(sim.simdir):
            _, acc, _ = accel_total(sim.integrator, str(sim.param_file), 8)
        r = np.array([5e-5, 0.0, 0.0])
        ref = -sim.init_cond.Gmass.sum().item() * r / np.linalg.norm(r) ** 3
        ref += _tidal(planet.init_cond.Gmass.sel(name="Earth").item(), np.array([-0.00257, 0.0, 0.0]), r)
        ref += _tidal(solar.init_cond.Gmass.sel(name="Sun").item(), np.array([-1.00257, 0.0, 0.0]), r)
        np.testing.assert_allclose(acc[0], ref, rtol=1e-13, atol=1e-18)
    sim.run()
    assert solar.simdir == sim.simdir / "planet" / "solar"
    assert planet.param["DT"] == pytest.approx(direction * 0.004)
    assert solar.param["DT"] == pytest.approx(direction * 0.02)
    assert float(solar.init_cond.mass.sel(name="Earth").item()) == pytest.approx(3e-6 + 4e-8 + 1e-12, rel=1e-12)
    inherited = {"Sun", "Primary"} if depth == 4 else {"Sun"}
    assert set(planet.to_xarray("perturbers").name.values) == inherited
    pert = sim.to_xarray("perturbers")
    assert set(pert.name.values) == inherited | {"Earth"}
    sun = pert.sel(name="Sun").isel(time=0)
    np.testing.assert_allclose(sun.rh, [-1.00257, 0.0, 0.0], atol=1e-15)
    np.testing.assert_allclose(sun.vh, [0.0, -0.01779, 0.0], atol=1e-15)
    expected = [level.to_xarray("data").load() for level in levels]
    # Reconstruct the final solar position from the two barycentric host orbits.
    moon, earth, star = [ds.isel(time=-1) for ds in expected[:3]]
    moon_offset = moon.rh.sel(name="Satellite") * (1e-12 / (4e-8 + 1e-12))
    earth_offset = earth.rh.sel(name="Moon") * ((4e-8 + 1e-12) / (3e-6 + 4e-8 + 1e-12))
    relative = -star.rh.sel(name="Earth") + earth_offset - earth.rh.sel(name="Moon") + moon_offset
    np.testing.assert_allclose(pert.rh.sel(name="Sun").isel(time=-1), relative, rtol=1e-13, atol=1e-15)
    # The same planet and star integrated without a finer level must follow the same orbit.
    standalone_dir = shutil.copytree(planet.simdir, tmp_path / "standalone")
    standalone = swiftest.Simulation(simdir=standalone_dir, integrator="whm", read_data=True, verbose=False)
    standalone.run(tstop=direction * 0.16, restart=False)
    orbit = standalone.to_xarray("data")
    np.testing.assert_allclose(orbit.rh, expected[1].rh.sel(time=orbit.time), rtol=1e-13, atol=1e-18)
    standalone.close()

    sim.run(restart_from=2)
    for level, reference in zip(levels, expected, strict=True):
        actual = level.to_xarray("data")
        np.testing.assert_array_equal(actual.time, reference.time)
        np.testing.assert_array_equal(actual.rh, reference.rh)
        np.testing.assert_array_equal(actual.vh, reference.vh)
    reloaded = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
    assert reloaded.external_perturbers.external_perturbers.simdir == solar.simdir
    sim.close()
    reloaded.clean(deep=True)
    assert not sim.simdir.exists()


@pytest.mark.parametrize("middle", ["whm", "ias15"])
def test_nested_moon_starts_with_solar_tide(tmp_path, middle):
    """The Moon's responding figure in the middle system includes the Sun at initialization."""
    mass, radius = 4e-8, 1.16e-5

    def frozen(label):
        with swiftest.Simulation(
            simdir=tmp_path / label,
            integrator="ias15",
            DU="AU",
            TU="d",
            MU="Msun",
            rotation=True,
            dt=0.0001,
            tstop=0.002,
            istep_out=5,
            verbose=False,
        ) as sim:
            sim.add_body(name="Moon", mass=mass, radius=radius, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
            sim.add_body(name="Orbiter", a=1.3e-5, e=0.0, inc=78.0, capom=0.0, omega=270.0, capm=90.0)
            earth = sim.add_external_perturbers(
                integrator=middle, host_rh=[0.00257, 0.0, 0.0], host_vh=[0.0, 0.00059, 0.0], step_multiplier=4
            )
            earth.set_parameter(rotation=True)
            earth.add_body(name="Earth", mass=3e-6, radius=4e-5, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
            sim.save()
            earth.modify_body(
                name="Moon",
                rot=[0.0, 0.0, 13.0],
                Ip=[0.39] * 3,
                attitude=[1.0, 0.0, 0.0, 0.0],
                k2_elastic=0.02,
                k2_mode=[0.01, 0.1],
                relaxation_time=[12.0, 100.0],
            )
            if label != "no_sun":
                solar = earth.add_external_perturbers(
                    integrator="ias15", host_rh=[1.0, 0.0, 0.0], host_vh=[0.0, 0.0172, 0.0], step_multiplier=5
                )
                solar.set_parameter(rotation=True)
                solar.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
            if label == "standalone":
                earth.run()
            else:
                sim.run()
            return earth.to_xarray("data").frozen_inertia.sel(name="Moon").values.copy()

    nested = frozen("nested")
    np.testing.assert_allclose(nested, frozen("standalone"), rtol=0.0, atol=1e-15)
    assert np.max(np.abs(nested - frozen("no_sun"))) > 1e-10
