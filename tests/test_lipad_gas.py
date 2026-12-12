"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Gas drag in the SyMBA-LIPAD integrator: the orbit of a drag-coupled tracer against an accurate integration of the same
force, the "gas_drag" ledger entry against the energy and angular momentum the system loses, and restarts.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
scipy_integrate = pytest.importorskip("scipy.integrate")

from test_lipad_io import GMTINY, _patch, _read, _run, lipad_sim  # noqa: E402, F401

import swiftest  # noqa: E402

RHO_G0 = 10 * 1.4e-9 * 1.6832e6  # 10 times the Hayashi midplane density at 1 AU, in Msun / AU^3
ALPHA, ZS0, FLARE, GAMMA = 2.75, 0.047, 1.25, 1.4  # Hayashi nebula, as the LIPAD_GAS_* defaults
RHO_P = 3.0 * 1.6832e6  # 3 g/cm^3 in Msun / AU^3
S_PS = 1e-10  # planetesimal radius: 15 m, which damps the orbit over a few years
MFP_COEF = 8.85e-15 / (4 * np.pi**2)  # LIPAD's gas mean free path times density, in Msun / AU^2
# Collisional damping is switched off so that drag is the only statistical process
GAS_KEYS = {
    "LIPAD_GAS_DENSITY0": repr(RHO_G0),
    "LIPAD_DENSITY_PS": repr(RHO_P),
    "LIPAD_RADIUS_PS_INIT": repr(S_PS),
    "LIPAD_COLLISIONAL_DAMPING": "F",
    "LIPAD_VISCOUS_STIRRING": "F",
}


def _drag_coefficient(mach: float, knudsen: float) -> float:
    re = 3 * np.sqrt(0.5 * np.pi * GAMMA) * mach / knudsen
    free = 8 / 3 * np.sqrt(8 / (np.pi * GAMMA)) / mach
    if mach >= 1:
        fluid = 2.0
    elif re > 1e3:
        fluid = 0.44 + 1.56 * mach**2
    else:
        fluid = 2 * mach**2 + (1 - mach**2) * 24 * (1 + 0.15 * re**0.687) / re
    return min(fluid, free)


def _gas_velocity(r: np.ndarray, gmcb: float) -> np.ndarray:
    rcyl = np.hypot(r[0], r[1])
    eta = 0.25 * (ALPHA - 2 * FLARE + 3) * (ZS0 * rcyl ** (FLARE - 1)) ** 2
    return np.sqrt(gmcb / np.linalg.norm(r)) * (1 - eta) * np.array([-r[1] / rcyl, r[0] / rcyl, 0.0])


def _drag_accel(r: np.ndarray, v: np.ndarray, gmcb: float, s: float = S_PS) -> np.ndarray:
    """Gas drag acceleration of a planetesimal of radius s (Levison, Duncan & Thommes 2012, Section 2.4.1)."""
    rcyl = np.hypot(r[0], r[1])
    zs = ZS0 * rcyl**FLARE
    rho = RHO_G0 * rcyl**-ALPHA * np.exp(-((r[2] / zs) ** 2))
    cs = np.sqrt(0.5 * GAMMA * gmcb / rcyl) * zs / rcyl
    u = v - _gas_velocity(r, gmcb)
    umag = np.linalg.norm(u)
    return -3 * _drag_coefficient(umag / cs, MFP_COEF / (rho * s)) * rho * umag / (8 * RHO_P * s) * u


def _elements(r: np.ndarray, v: np.ndarray, gm: float) -> tuple[float, float]:
    h = np.cross(r, v)
    e = np.linalg.norm(np.cross(v, h) / gm - r / np.linalg.norm(r))
    a = 1 / (2 / np.linalg.norm(r) - v @ v / gm)
    return a, e


def _ledger(out: Path, name: str) -> tuple[np.ndarray, np.ndarray]:
    ledger = _read(out / "ledger.arrows").to_pydict()
    rows = [i for i, n in enumerate(ledger["name"]) if n == name]
    return np.array([ledger["E"][i] for i in rows]), np.array([ledger["L"][i] for i in rows])


@pytest.fixture
def single_tracer(tmp_path: Path) -> Path:
    """One tracer on an eccentric, inclined orbit at 1 AU in a dense gas disk."""
    sim = swiftest.Simulation(
        simdir=tmp_path / "sim",
        integrator="symba",
        tstop=10.0,
        dt=0.005,
        istep_out=200,
        dump_cadence=0,
        compute_conservation_values=True,
        gmtiny=GMTINY,
        general_relativity=False,
    )
    sim.clean()
    sim.add_solar_system_body("Sun")
    sim.add_body(name=["T0"], a=[1.0], e=[0.1], inc=[3.0], capom=[20.0], omega=[30.0], capm=[0.0], mass=[1e-12], radius=[1e-8])
    sim.save()
    _patch(sim.simdir / "param.in", {**GAS_KEYS, "LIPAD_NSTAT_RATIO": "1"})
    return sim.simdir


@pytest.mark.parametrize(
    ("radius", "regime"),
    [
        (1e-10, "statistical step"),  # 15 m, t_s ~ 10 y
        (1e-11, "subcycled drift"),  # 1.5 m
        (1e-12, "subcycled drift"),  # 15 cm
        (1e-13, "terminal velocity"),  # 1.5 cm, t_s ~ 6e-5 y
        (2e-16, "terminal velocity"),  # 30 microns, LIPAD's dust size, t_s ~ 1e-7 y
    ],
)
def test_drag_matches_direct_integration(single_tracer, radius, regime):
    """A tracer of any size, from planetesimals to dust, follows an accurate integration of gravity plus drag: the drag
    regimes (statistical step, subcycled drift, terminal velocity) each reproduce the inward drift and the settling.
    """
    _patch(
        single_tracer / "param.in",
        {"LIPAD_RADIUS_PS_INIT": repr(radius), "DT": "0.01", "ISTEP_OUT": "100", "LIPAD_NSTAT_RATIO": "3"},
    )
    run = _run(single_tracer, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr

    out = single_tracer / "data.swiftest"
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows").to_pydict()
    gmcb = frames["cb_Gmass"][0]
    gm = gmcb + states["Gmass"][0]

    def rhs(_, y):
        return np.concatenate([y[3:], -gm * y[:3] / np.linalg.norm(y[:3]) ** 3 + _drag_accel(y[:3], y[3:], gmcb, radius)])

    y0 = np.concatenate([states["rh"][0], states["vh"][0]])
    ref = scipy_integrate.solve_ivp(rhs, (0, frames["time"][-1]), y0, method="Radau", rtol=1e-10, atol=1e-13)
    assert ref.success
    r_ref = ref.y[:3, -1]
    a_ref, _ = _elements(r_ref, ref.y[3:, -1], gm)
    a0, _ = _elements(np.array(states["rh"][0]), np.array(states["vh"][0]), gm)
    r1 = np.array(states["rh"][-1])
    a1, _ = _elements(r1, np.array(states["vh"][-1]), gm)

    # Drag has moved every one of them inward by 3% to 15%
    assert a_ref < 0.97 * a0
    # The semimajor axis is right to 5e-5 AU, and the height above the midplane (settling) to 1e-4 AU
    assert a1 == pytest.approx(a_ref, abs=5e-5)
    assert r1[2] == pytest.approx(r_ref[2], abs=1e-4), regime


@pytest.mark.parametrize("radius", [1e-10, 1e-12, 2e-16])
def test_ledger_accounts_for_drag(lipad_sim, tmp_path, radius):  # noqa: F811 (fixture imported from test_lipad_io)
    """The gas_drag ledger entry holds the energy and angular momentum that drag removes from two embryos and six
    tracers, so what is left matches the error of a gas-free run, and a restart continues the ledger bit for bit.
    """
    gas, _ = lipad_sim
    nogas = tmp_path / "nogas"
    shutil.copytree(gas, nogas)
    nocol = {"LIPAD_COLLISIONAL_DAMPING": "F", "LIPAD_VISCOUS_STIRRING": "F", "LIPAD_RADIUS_PS_INIT": repr(radius)}
    _patch(gas / "param.in", {**nocol, "LIPAD_GAS_DENSITY0": repr(RHO_G0)})
    _patch(nogas / "param.in", nocol)
    split = tmp_path / "split"
    shutil.copytree(gas, split)
    for simdir in (gas, nogas):
        run = _run(simdir, "param.in")
        assert run.returncode == 0, run.stdout + run.stderr

    def changes(out):
        cons = _read(out / "conservation.arrows").to_pydict()
        te = np.array(cons["TE"])
        lt = np.array(cons["L_orbit"]) + np.array(cons["L_rot"]) + np.array(cons["L_escape"])
        if "gas_drag" in _read(out / "ledger.arrows")["name"].to_pylist():
            e_led, l_led = _ledger(out, "gas_drag")
        else:
            e_led, l_led = np.zeros_like(te), np.zeros_like(lt)
        return te - te[0], lt - lt[0], e_led, l_led

    de, dl, e_led, l_led = changes(gas / "data.swiftest")
    de_free, dl_free, e_free, _ = changes(nogas / "data.swiftest")
    assert np.all(e_free == 0)
    # Drag changes the energy and angular momentum by far more than the integration error
    err_e = np.max(np.abs(de_free))
    err_l = np.max(np.linalg.norm(dl_free, axis=1))
    assert abs(de[-1]) > 100 * err_e
    assert np.linalg.norm(dl[-1]) > 100 * err_l
    # Once the ledger is subtracted, the error is that of the gas-free integration
    assert np.max(np.abs(de - e_led)) < 2 * err_e
    assert np.max(np.linalg.norm(dl - l_led, axis=1)) < 2 * err_l

    _patch(split / "param.in", {"TSTOP": "1.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "2.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(split / "data.swiftest" / name).equals(_read(gas / "data.swiftest" / name))


@pytest.mark.parametrize(
    ("updates", "message"),
    [
        ({"LIPAD_GAS_T_SHUTOFF": "1.0"}, "must be given together"),
        ({"LIPAD_GAS_T_SHUTOFF": "1.0", "LIPAD_GAS_DT_SHUTOFF": "0.0"}, "LIPAD_GAS_DT_SHUTOFF must be positive"),
        ({"LIPAD_GAS_RIN": "2.0", "LIPAD_GAS_ROUT": "1.0"}, "smaller than LIPAD_GAS_ROUT"),
        ({"LIPAD_GAS_DRAG": "perhaps"}, "Invalid value for LIPAD parameter LIPAD_GAS_DRAG"),
        ({"LIPAD_DUST": "KEEP"}, "Invalid value for LIPAD parameter LIPAD_DUST"),
        ({"LIPAD_DRAG_TS_TERMINAL": "100"}, "must be shorter than"),
    ],
)
def test_bad_gas_keys_stop_the_run(single_tracer, updates, message):
    _patch(single_tracer / "param.in", updates)
    run = _run(single_tracer, "param.in")
    assert run.returncode != 0
    assert message in " ".join((run.stdout + run.stderr).split())


def test_gas_switches(single_tracer):
    """LIPAD_GAS_DRAG = F turns drag off, and drag stops once the gas disk has been ramped down to nothing."""
    out = single_tracer / "data.swiftest"
    _patch(single_tracer / "param.in", {"TSTOP": "1.0"})
    assert _run(single_tracer, "param.in").returncode == 0
    e_full, _ = _ledger(out, "gas_drag")
    assert e_full[-1] < 0

    _patch(single_tracer / "param.in", {"LIPAD_GAS_DRAG": "F"})
    assert _run(single_tracer, "param.in").returncode == 0
    assert "gas_drag" not in _read(out / "ledger.arrows")["name"].to_pylist()

    # The ramp starts at t = 0, so only the first half statistical step sees any gas
    _patch(
        single_tracer / "param.in",
        {"LIPAD_GAS_DRAG": "", "LIPAD_GAS_T_SHUTOFF": "0.0", "LIPAD_GAS_DT_SHUTOFF": "1e-6", "ISTEP_OUT": "20"},
    )
    assert _run(single_tracer, "param.in").returncode == 0
    e_off, _ = _ledger(out, "gas_drag")
    assert len(e_off) == 11
    assert e_off[1] != 0
    assert np.all(e_off[1:] == e_off[1])


def test_dust_discard(lipad_sim):  # noqa: F811 (fixture imported from test_lipad_io)
    """LIPAD_DUST = DISCARD removes dust tracers as LIPAD's production runs do, booking their energy, angular momentum,
    and mass in the dust_discard ledger entry; LIPAD_DUST = DYNAMIC (the default) keeps and follows them.
    """
    simdir, _ = lipad_sim
    out = simdir / "data.swiftest"
    # T4 and T5 get 1.5 cm planetesimals, below the smallest fragment (1 m), so they are dust
    _patch(simdir / "param.in", {"LIPAD_RADIUS_PS_INIT": "1e-13", "LIPAD_DUST": "DISCARD"})
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr

    frames = _read(out / "frames.arrows").to_pydict()
    bodies = _read(out / "bodies.arrows").to_pydict()
    names = dict(zip(bodies["id"], bodies["name"], strict=True))
    states = _read(out / "pl_states.arrows").to_pydict()
    first = [names[i] for i in states["id"][: frames["npl"][0]]]
    last = [names[i] for i in states["id"][-frames["npl"][-1] :]]
    assert {"T4", "T5"} <= set(first)
    assert not {"T4", "T5"} & set(last)
    assert len(last) == len(first) - 2
    # The bodies that remain keep their own planetesimal sizes (the LIPAD arrays follow the bodies when others leave)
    n0, n1 = frames["npl"][0], frames["npl"][-1]
    size0 = {names[i]: r for i, r in zip(states["id"][:n0], states["radius_ps"][:n0], strict=True)}
    size1 = {names[i]: r for i, r in zip(states["id"][-n1:], states["radius_ps"][-n1:], strict=True)}
    assert all(size1[name] == size0[name] for name in size1)

    gm_dust = sum(
        gm
        for i, gm in zip(states["id"][: frames["npl"][0]], states["Gmass"][: frames["npl"][0]], strict=True)
        if names[i] in ("T4", "T5")
    )
    ledger = _read(out / "ledger.arrows").to_pydict()
    rows = [k for k, n in enumerate(ledger["name"]) if n == "dust_discard"]
    assert ledger["GM"][rows[-1]] == pytest.approx(-gm_dust, rel=1e-14)
    # The energy that left with the dust accounts for the change in the total
    cons = _read(out / "conservation.arrows").to_pydict()
    de = np.array(cons["TE"]) - cons["TE"][0]
    e_led = np.array([ledger["E"][k] for k in rows])
    assert abs(e_led[-1]) > 1e-3 * abs(cons["PE"][0]) * 1e-6
    assert np.max(np.abs(de - e_led)) < 1e-3 * abs(e_led[-1])

    _patch(simdir / "param.in", {"LIPAD_DUST": "DYNAMIC"})
    assert _run(simdir, "param.in").returncode == 0
    states = _read(out / "pl_states.arrows").to_pydict()
    frames = _read(out / "frames.arrows").to_pydict()
    assert frames["npl"][-1] == frames["npl"][0]
