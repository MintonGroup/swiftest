"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Physics validation of Swiftest against canonical Swift and Swifter runs.

The fixtures in ``tests/fixtures/legacy_validation`` were produced by the legacy codes themselves (see
``generate_fixtures.py`` and ``README.md`` there). Each test converts a legacy run with
:meth:`swiftest.Simulation.from_legacy`, which also migrates the legacy output, re-runs it with Swiftest, and compares
the two. Scenario parameters, tolerances and the documented Swift differences all live in ``scenarios.json``.
"""

from __future__ import annotations

import json
import tempfile
from dataclasses import dataclass
from pathlib import Path

import awkward as ak
import numpy as np
import pytest

import swiftest
from swiftest import legacy

FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "legacy_validation"
MANIFEST = {k: v for k, v in json.loads((FIXTURE_ROOT / "scenarios.json").read_text()).items() if not k.startswith("_")}

SWIFTER_CASES = [pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("swifter")]
SWIFT_EXACT_CASES = [
    pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("swift") and "known_difference" not in sc["swift"]
]
SWIFT_KNOWN_DIFF_CASES = [
    pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("swift") and "known_difference" in sc["swift"]
]


@dataclass
class Frame:
    time: float
    pl_id: np.ndarray
    pl_gm: np.ndarray
    pl_rh: np.ndarray
    pl_vh: np.ndarray
    tp_id: np.ndarray
    tp_rh: np.ndarray
    tp_vh: np.ndarray


def _vec(v: ak.Array, order: np.ndarray) -> np.ndarray:
    if len(order) == 0:
        return np.zeros((0, 3), dtype=np.float64)
    return np.column_stack([ak.to_numpy(v.x), ak.to_numpy(v.y), ak.to_numpy(v.z)])[order]


def _frames(sim: swiftest.Simulation) -> list[Frame]:
    out = []
    for i in range(len(sim.frames)):
        fr = sim.frames[i]
        pl_id = ak.to_numpy(fr.pl.id)
        tp_id = ak.to_numpy(fr.tp.id)
        po = np.argsort(pl_id)
        to = np.argsort(tp_id)
        out.append(
            Frame(
                time=float(fr.time),
                pl_id=pl_id[po],
                pl_gm=ak.to_numpy(fr.pl.Gmass)[po],
                pl_rh=_vec(fr.pl.rh, po),
                pl_vh=_vec(fr.pl.vh, po),
                tp_id=tp_id[to],
                tp_rh=_vec(fr.tp.rh, to),
                tp_vh=_vec(fr.tp.vh, to),
            )
        )
    return out


def _run_from_legacy(src: Path, sc: dict, tmpdir: str, **run_kwargs) -> tuple[list[Frame], list[Frame]]:
    """Convert ``src`` (inputs and outputs), re-run with Swiftest, return (migrated legacy frames, Swiftest frames)."""
    with swiftest.Simulation.from_legacy(
        src,
        output_dir=Path(tmpdir) / "swiftest",
        integrator=sc["integrator"],
        gmtiny=sc["gmtiny"],
        convert_output=True,
        verbose=False,
    ) as sim:
        legacy_frames = _frames(sim)
        sim.run(verbose=False, **run_kwargs)
        new_frames = _frames(sim)
    return legacy_frames, new_frames


def _maxdiff(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.max(np.abs(a - b), initial=0.0))


def _swift_dump(src: Path, sc: dict) -> tuple[dict, dict | None]:
    """
    Read Swift's final double precision state. Swift compacts its arrays when bodies are removed, so the massive body
    entries are in the original relative order but carry no identities: compare them positionally.
    """
    _, pl, _ = legacy.read_swift_pl(
        src / "dump_pl.dat",
        has_j2j4=sc["j2rp2"] != 0.0 or sc["j4rp4"] != 0.0,
        lclose=sc["chk_close"],
        rhill_present=sc["integrator"] == "symba",
    )
    keep = pl["Gmass"] > 0.0
    pl = {k: v[keep] for k, v in pl.items()}
    tp = None
    if (src / "dump_tp.dat").is_file():
        tp = legacy.read_swift_tp(src / "dump_tp.dat", id_offset=len(keep) + 1)
    return pl, tp


class TestSwiftestVsSwifter:
    @pytest.mark.parametrize("scenario", SWIFTER_CASES)
    def test_all_frames_match(self, scenario: str):
        sc = MANIFEST[scenario]
        tol = sc["swifter"]["tol"]
        with tempfile.TemporaryDirectory() as tmpdir:
            ref, new = _run_from_legacy(FIXTURE_ROOT / scenario / "swifter", sc, tmpdir)

        assert len(ref) == round((sc["tstop"] - sc["t0"]) / (sc["dt"] * sc["istep_out"])) + 1
        assert len(new) == len(ref)
        for a, b in zip(ref, new, strict=True):
            assert b.time == pytest.approx(a.time, abs=1e-12)
            np.testing.assert_array_equal(b.pl_id, a.pl_id, err_msg=f"{scenario} t={a.time}: massive body ids differ")
            np.testing.assert_array_equal(b.tp_id, a.tp_id, err_msg=f"{scenario} t={a.time}: test particle ids differ")
            np.testing.assert_allclose(b.pl_gm, a.pl_gm, rtol=1e-14, atol=0.0)
            for label, x, y in (
                ("pl rh", a.pl_rh, b.pl_rh),
                ("pl vh", a.pl_vh, b.pl_vh),
                ("tp rh", a.tp_rh, b.tp_rh),
                ("tp vh", a.tp_vh, b.tp_vh),
            ):
                d = _maxdiff(x, y)
                assert d < tol, f"{scenario} t={a.time}: {label} differs from Swifter by {d:.3e} (tol {tol:.0e})"


class TestSwiftestVsSwift:
    @pytest.mark.parametrize("scenario", SWIFT_EXACT_CASES)
    def test_final_state_matches_dump_and_all_frames_match_binary(self, scenario: str):
        sc = MANIFEST[scenario]
        src = FIXTURE_ROOT / scenario / "swift"
        tol = sc["swift"]["tol"]
        dump_pl, dump_tp = _swift_dump(src, sc)
        with tempfile.TemporaryDirectory() as tmpdir:
            # Output every step: Swift's frame times can slip by one step (see below)
            ref, new = _run_from_legacy(src, sc, tmpdir, istep_out=1)

        # Swift's dump_*.dat files hold the final state in full double precision
        last = new[-1]
        assert last.time == pytest.approx(sc["tstop"], abs=1e-12)
        assert len(last.pl_id) == len(dump_pl["id"])
        np.testing.assert_allclose(last.pl_gm, dump_pl["Gmass"], rtol=1e-15, atol=0.0)
        for label, x, y in (("pl rh", last.pl_rh, dump_pl["rh"]), ("pl vh", last.pl_vh, dump_pl["vh"])):
            d = _maxdiff(x, y)
            assert d < tol, f"{scenario}: final {label} differs from Swift dump by {d:.3e} (tol {tol:.0e})"
        if dump_tp is not None:
            np.testing.assert_array_equal(last.tp_id, dump_tp["id"])
            for label, x, y in (("tp rh", last.tp_rh, dump_tp["rh"]), ("tp vh", last.tp_vh, dump_tp["vh"])):
                d = _maxdiff(x, y)
                assert d < tol, f"{scenario}: final {label} differs from Swift dump by {d:.3e} (tol {tol:.0e})"

        # Swift's bin.dat holds every output frame as REAL*4 orbital elements: checks the migrated output frame by frame.
        # Swift decides when to write a frame by comparing its accumulated floating point time (t = t + dt) against
        # tout, so a frame can be written one step late (e.g. at 2.025 rather than 2.0 with dt=0.025); the migrated
        # frames keep Swift's actual times, and every one of them must land on a step boundary.
        new_by_step = {round((f.time - sc["t0"]) / sc["dt"]): f for f in new}
        assert len(ref) == round((sc["tstop"] - sc["t0"]) / (sc["dt"] * sc["istep_out"])) + 1
        for a in ref:
            step = round((a.time - sc["t0"]) / sc["dt"])
            assert a.time == pytest.approx(sc["t0"] + step * sc["dt"], rel=1e-6), f"Swift frame at t={a.time} is off-step"
            b = new_by_step[step]
            np.testing.assert_array_equal(b.pl_id, a.pl_id)
            np.testing.assert_array_equal(b.tp_id, a.tp_id)
            np.testing.assert_allclose(a.pl_rh, b.pl_rh, rtol=2e-5, atol=1e-6)
            np.testing.assert_allclose(a.tp_rh, b.tp_rh, rtol=2e-5, atol=1e-6)

    @pytest.mark.parametrize("scenario", SWIFT_KNOWN_DIFF_CASES)
    def test_documented_difference_is_bounded(self, scenario: str):
        """
        Swift differs from Swiftest here for a documented reason (see ``scenarios.json`` and README.md). Each difference
        was shown to vanish (to roundoff) when Swift is rebuilt with the corresponding ``generate_fixtures.py`` patch.
        The difference must stay inside its band: falling below ``min`` means the cause changed and the manifest needs
        revisiting; rising above ``max`` is a regression.
        """
        sc = MANIFEST[scenario]
        kd = sc["swift"]["known_difference"]
        src = FIXTURE_ROOT / scenario / "swift"
        dump_pl, dump_tp = _swift_dump(src, sc)
        with tempfile.TemporaryDirectory() as tmpdir:
            _, new = _run_from_legacy(src, sc, tmpdir)
        last = new[-1]
        assert len(last.pl_id) == len(dump_pl["id"])
        np.testing.assert_allclose(last.pl_gm, dump_pl["Gmass"], rtol=1e-15, atol=0.0)
        d = _maxdiff(last.pl_rh, dump_pl["rh"])
        if dump_tp is not None:
            np.testing.assert_array_equal(last.tp_id, dump_tp["id"])
            d = max(d, _maxdiff(last.tp_rh, dump_tp["rh"]))
        assert kd["min"] < d < kd["max"], f"{scenario}: Swift difference {d:.3e} outside [{kd['min']:.0e}, {kd['max']:.0e}]"
