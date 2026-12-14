"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Gaps opened in the gas disk by embryos in the SyMBA-LIPAD integrator (LIPAD_GAPS). As in LIPAD (routines gaps_gen,
gaps_test and gaps_replu), a body that meets the gap-opening criterion of Crida, Morbidelli & Masset (2006) clears the gas
from an annulus around its orbit: there is no gas drag and no Type I migration in it, and, with LIPAD_GAPS_REPULSIVE, the
pressure gradient of the gas just outside the gap is reversed, so solids drifting in from outside are pushed back out.
A Jupiter-mass embryo at 5.2 AU opens a gap; an Earth-mass one at 1 AU does not.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
solve_ivp = pytest.importorskip("scipy.integrate").solve_ivp

from test_lipad_collide import _ledger, _run  # noqa: E402
from test_lipad_io import _patch, _read  # noqa: E402
from test_lipad_type1 import _elements  # noqa: E402

import swiftest  # noqa: E402

AU_CM = 1.495978707e13
MSUN_G = 1.98847e33
RHO0 = 1.4e-9 * AU_CM**3 / MSUN_G  # Hayashi midplane density at 1 AU, in solar masses per cubic AU
ALPHA, ZS0, FLARE, GAMMA = 2.75, 0.047, 1.25, 1.4
VISC = 1e-3  # alpha viscosity of the gap-opening criterion
M_JUP = 9.547919e-4
A_JUP = 5.2
S_GRAIN = 10.0 / AU_CM  # a 10 cm grain, which drifts quickly at 5-7 AU


def _gap(m: float, r: float, gmcb: float = 4 * np.pi**2) -> tuple[bool, float, float, float]:
    """Gap-opening criterion and the gap's edges and repulsive extent, as in LIPAD's gaps_gen, written independently."""
    height = ZS0 * r**FLARE / np.sqrt(2)
    omega = np.sqrt(gmcb / r**3)
    cs = np.sqrt(GAMMA) * height * omega
    q = m  # the central body has unit mass
    capr = (r * omega / cs) ** 2 / VISC
    rhill = r * (q / 3) ** (1 / 3)
    lopen = 0.75 * height / rhill + 50 / (q * capr) < 1
    dgap = 0.29 * q ** (2 / 3) * capr ** (1 / 3) * r
    return lopen, r - dgap, r + dgap, r + 0.8265168 * r * np.sqrt(q * r / height) / VISC**0.25


def _eta_factor(r: float, rout: float, rrep: float) -> float:
    x = 0.5 * (r - rout) / (rrep - rout)
    return 6 * x**2 - 4 * x**3 - 1 if 0 < x < 1 else 1.0


def _jupiter(
    simdir: Path, tstop: float, e: float = 0.0, inc: float = 0.0, grain_a: float | None = None, embryo: bool = True
) -> Path:
    """A Jupiter-mass embryo at 5.2 AU in a Hayashi gas disk with gaps, and optionally a grain on a circular orbit."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="lipad",
        tstop=tstop,
        dt=0.05,
        tstep_out=tstop / 10,
        dump_cadence=0,
        general_relativity=False,
        collision_model="merge",
        seed=[1, 2],
        verbose=False,
    )
    sim.clean()
    sim.set_parameter(gmtiny=sim.GU * 1e-9, verbose=False)
    sim.set_lipad(
        gas_density0=RHO0,
        gas_density_index=ALPHA,
        gas_scale_height0=ZS0,
        gas_flare=FLARE,
        radius_ps_init=S_GRAIN,
        nstat_ratio=1,
        collisional_damping=False,
        viscous_stirring=False,
        migration=False,
        gaps=True,
        gaps_alpha=VISC,
        nbin_r=10,
        nbin_s=10,
    )
    sim.add_solar_system_body("Sun")
    if embryo:
        sim.add_body(name="J", a=A_JUP, e=e, inc=inc, capom=30.0, omega=60.0, capm=0.0, mass=M_JUP, radius=4.67e-4)
    if grain_a is not None:
        # Half an orbit away from the embryo
        sim.add_body(name="T", a=grain_a, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=270.0, mass=1e-14, radius=1e-12)
    sim.save()
    return sim.simdir


def _track(out: Path, body_id: int, col: str) -> np.ndarray:
    """A column of pl_states for one body in each frame."""
    frames = _read(out / "frames.arrows").to_pydict()
    states = _read(out / "pl_states.arrows").to_pydict()
    vals = []
    for off, n in zip(frames["pl_offset"], frames["npl"], strict=True):
        ids = states["id"][off : off + n]
        vals.append(states[col][off + ids.index(body_id)])
    return np.array(vals)


def _variant(src: Path, dst: Path, updates: dict[str, str]) -> Path:
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("data.swiftest"))
    _patch(dst / "param.in", updates)
    run = _run(dst, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    return dst / "data.swiftest"


def _ledger_or_zero(out: Path, name: str) -> np.ndarray:
    if name not in _read(out / "ledger.arrows")["name"].to_pylist():
        return np.zeros(1)
    return _ledger(out, name)[0]


def test_criterion():
    """The embryos of these tests: Jupiter at 5.2 AU opens a gap about 1 AU wide, the Earth at 1 AU does not."""
    lopen, rin, rout, rrep = _gap(M_JUP, A_JUP)
    assert lopen
    assert 4.0 < rin < 4.4 and 6.0 < rout < 6.4 and rrep > 8.0
    assert not _gap(3.0e-6, 1.0)[0]


def test_no_drag_in_a_gap(tmp_path):
    """A grain inside the gap feels no gas drag: it moves exactly as with drag off, while without gaps drag acts on it."""
    simdir = _jupiter(tmp_path / "gap", tstop=10.0, grain_a=6.0)
    assert _gap(M_JUP, A_JUP)[1] < 6.0 < _gap(M_JUP, A_JUP)[2]
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"
    nodrag = _variant(simdir, tmp_path / "nodrag", {"LIPAD_GAS_DRAG": "F"})
    nogap = _variant(simdir, tmp_path / "nogap", {"LIPAD_GAPS": "F"})

    assert np.all(_ledger_or_zero(out, "gas_drag") == 0)
    assert _read(out / "pl_states.arrows").equals(_read(nodrag / "pl_states.arrows"))
    assert _ledger_or_zero(nogap, "gas_drag")[-1] < 0
    assert not np.array_equal(_track(out, 2, "rh"), _track(nogap, 2, "rh"))


def test_repulsive_outer_edge(tmp_path):
    """Just outside the gap, LIPAD_GAPS_REPULSIVE reverses the pressure gradient of the gas: a grain that drifts inward
    without it drifts outward with it, at a rate scaled by the factor f on eta that LIPAD's gaps_replu gives there.

    The embryo perturbs the grain about as much as the pressure gradient does, and drag damps that perturbation whatever
    eta is, so the drifts with and without the repulsive edge are not simply in the ratio f. Their difference is, to
    first order, (f - 1) times the drift of the same grain with no embryo.
    """
    a0 = 7.0
    simdir = _jupiter(tmp_path / "rep", tstop=10.0, grain_a=a0)
    _patch(simdir / "param.in", {"LIPAD_GAPS_REPULSIVE": "T"})
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    rep = simdir / "data.swiftest"
    norep = _variant(simdir, tmp_path / "norep", {"LIPAD_GAPS_REPULSIVE": "F"})
    nodrag = _variant(simdir, tmp_path / "nodrag", {"LIPAD_GAS_DRAG": "F"})

    alone = _jupiter(tmp_path / "alone", tstop=10.0, grain_a=a0, embryo=False)
    run = _run(alone, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr

    def semimajor_axis(out, body_id=2):
        rh, vh = _track(out, body_id, "rh"), _track(out, body_id, "vh")
        return np.array([_elements(r, v, 4 * np.pi**2)[0] for r, v in zip(rh, vh, strict=True)])

    # The drift caused by drag, measured against the same grain without drag, so that the pull of the embryo cancels
    da_rep = semimajor_axis(rep)[-1] - semimajor_axis(nodrag)[-1]
    da_norep = semimajor_axis(norep)[-1] - semimajor_axis(nodrag)[-1]
    a_alone = semimajor_axis(alone / "data.swiftest", body_id=1)
    da_alone = a_alone[-1] - a_alone[0]
    assert da_alone < -1e-3
    assert da_norep < -1e-3
    assert da_rep > 0
    _, _, rout, rrep = _gap(M_JUP, A_JUP)
    assert (da_rep - da_norep) / da_alone == pytest.approx(_eta_factor(a0, rout, rrep) - 1, rel=0.05)

    # Gaps are found anew at the start of each statistical step, so a restart continues the run bit for bit
    split = tmp_path / "split"
    shutil.copytree(simdir, split, ignore=shutil.ignore_patterns("data.swiftest"))
    _patch(split / "param.in", {"TSTOP": "5.0"})
    assert _run(split, "param.in").returncode == 0
    _patch(split / "param.restart.in", {"TSTOP": "10.0"})
    run = _run(split, "param.restart.in")
    assert run.returncode == 0, run.stdout + run.stderr
    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(split / "data.swiftest" / name).equals(_read(rep / name))


def _damping_only(r, v, gm_cb, mu):
    """The Type I acceleration of LIPAD's a_typeI in a gap with lgedamp: damping of e and i, and no migration."""
    gm = gm_cb * (1 + mu)
    rr = np.linalg.norm(r)
    a = 1 / (2 / rr - v @ v / gm)
    e = np.linalg.norm(np.cross(v, np.cross(r, v)) / gm - r / rr)
    zs = ZS0 * a**FLARE
    h = zs / (np.sqrt(2) * a)
    mud = np.sqrt(np.pi) * RHO0 * a**-ALPHA * zs * a**2
    te = h**4 / (0.78 * mu * mud * np.sqrt(gm / a**3)) * (1 + 0.25 * (e / h) ** 3)
    acc = -2 * (v @ r) * r / (rr**2 * te)
    acc[2] -= 2 * v[2] / (1.4 * te)
    return acc


def test_type1_in_a_gap(tmp_path):
    """An embryo that opens a gap does not migrate. With LIPAD_GAPS_EDAMP its eccentricity and inclination are still
    damped, following an accurate integration of the damping alone; without it, Type I leaves the embryo alone.
    """
    tstop = 60.0
    simdir = _jupiter(tmp_path / "edamp", tstop=tstop, e=0.05, inc=1.0)
    _patch(simdir / "param.in", {"LIPAD_TYPE1": "T"})
    run = _run(simdir, "param.in")
    assert run.returncode == 0, run.stdout + run.stderr
    out = simdir / "data.swiftest"
    rh, vh = _track(out, 1, "rh"), _track(out, 1, "vh")
    gu = 4 * np.pi**2
    gm = gu * (1 + M_JUP)

    def rhs(_, y):
        r, v = y[:3], y[3:]
        return np.concatenate([v, -gm * r / np.linalg.norm(r) ** 3 + _damping_only(r, v, gu, M_JUP)])

    ref = solve_ivp(rhs, (0, tstop), np.concatenate([rh[0], vh[0]]), method="DOP853", rtol=1e-11, atol=1e-13)
    a0, e0, i0 = _elements(rh[0], vh[0], gm)
    a_ref, e_ref, i_ref = _elements(ref.y[:3, -1], ref.y[3:, -1], gm)
    a, e, inc = _elements(rh[-1], vh[-1], gm)
    assert e_ref < 0.5 * e0
    assert i_ref < 0.5 * i0
    assert e == pytest.approx(e_ref, rel=0.02)
    assert inc == pytest.approx(i_ref, rel=0.02)
    assert a == pytest.approx(a_ref, abs=0.02 * abs(a0 - a_ref) + 1e-6)

    # Without gaps the embryo migrates inward far faster than the damping alone moves it
    nogap = _variant(simdir, tmp_path / "nogap", {"LIPAD_GAPS": "F"})
    a_nogap = _elements(_track(nogap, 1, "rh")[-1], _track(nogap, 1, "vh")[-1], gm)[0]
    assert a0 - a_nogap > 5 * abs(a0 - a)

    # Without LIPAD_GAPS_EDAMP there is no Type I at all in a gap
    noedamp = _variant(simdir, tmp_path / "noedamp", {"LIPAD_GAPS_EDAMP": "F"})
    off = _variant(simdir, tmp_path / "off", {"LIPAD_TYPE1": "F"})
    assert np.all(_ledger_or_zero(noedamp, "type1") == 0)
    assert _read(noedamp / "pl_states.arrows").equals(_read(off / "pl_states.arrows"))


def test_small_embryo_opens_no_gap(tmp_path):
    """An Earth-mass embryo at 1 AU opens no gap, so turning gaps on changes nothing."""
    from test_lipad_type1 import _embryo

    simdir, _ = _embryo(tmp_path / "earth")
    _patch(simdir / "param.in", {"TSTOP": "200.0"})
    nogap = _variant(simdir, tmp_path / "nogap", {})
    gap = _variant(simdir, tmp_path / "gap", {"LIPAD_GAPS": "T", "LIPAD_GAPS_ALPHA": repr(VISC)})
    for name in ("pl_states.arrows", "ledger.arrows"):
        assert _read(gap / name).equals(_read(nogap / name))


@pytest.mark.parametrize(
    ("updates", "message"),
    [
        ({"LIPAD_GAPS_ALPHA": ""}, "LIPAD_GAPS needs a positive LIPAD_GAPS_ALPHA"),
        ({"LIPAD_GAPS_ALPHA": "0.0"}, "LIPAD_GAPS needs a positive LIPAD_GAPS_ALPHA"),
        ({"LIPAD_TYPE1_GMMAX": "1e-3"}, "LIPAD_TYPE1_GMMAX cannot be used with LIPAD_GAPS"),
        ({"LIPAD_GAPS_REPULSIVE": "sometimes"}, "Invalid value for LIPAD parameter LIPAD_GAPS_REPULSIVE"),
    ],
)
def test_bad_gap_keys_stop_the_run(tmp_path, updates, message):
    simdir = _jupiter(tmp_path / "bad", tstop=1.0)
    _patch(simdir / "param.in", updates)
    run = _run(simdir, "param.in")
    assert run.returncode != 0
    assert message in " ".join((run.stdout + run.stderr).split())
