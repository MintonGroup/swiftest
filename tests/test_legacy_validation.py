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
``generate_fixtures.py`` and ``README.md`` there). A handful of scenarios share one designed set of initial conditions
(``design_ics.py``) in which every body has a role and an expected fate, so each run exercises many features at once.
Each test converts a legacy run with :meth:`swiftest.Simulation.from_legacy`, which also migrates the legacy output,
re-runs it with Swiftest, and compares:

* every output frame and every discard (body, status and time) with Swifter. In SyMBA runs with close encounters,
  Swiftest's free-fall encounter shells differ from Swifter's Hill-sphere shells (``encounter_shells``), so those
  frames only have to stay within a band;
* the designed fate of every body;
* Swift's final double precision dump, its single precision ``bin.dat`` frames and its discarded test particles
  (``mode: exact``), or, where Swift differs for a documented reason (``mode: behavior``), the overall outcome: the same
  bodies survive with the same masses and the final state differs by an amount inside the documented band.

Scenario parameters, tolerances and the documented differences all live in ``scenarios.json``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import awkward as ak
import numpy as np
import pytest

import swiftest
from swiftest import legacy

FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "legacy_validation"
MANIFEST = {k: v for k, v in json.loads((FIXTURE_ROOT / "scenarios.json").read_text()).items() if not k.startswith("_")}

SWIFTER_CASES = [pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("swifter")]
SWIFT_EXACT_CASES = [pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("swift", {}).get("mode") == "exact"]
SWIFT_BEHAVIOR_CASES = [
    pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("swift", {}).get("mode") == "behavior"
]
FATE_CASES = [pytest.param(name, id=name) for name, sc in MANIFEST.items() if sc.get("roles")]

#: Statuses of bodies removed in a collision. SyMBA resolves collisions at the time they happen within a step (so that
#: Fraggle can place fragments at the impact site) while Swifter records the end of the step.
COLLISION_STATUSES = {"MERGED", "DISCARDED_PLR", "DISCARDED_PLQ"}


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


@dataclass
class Run:
    """A legacy run converted to Swiftest and re-run with Swiftest."""

    legacy: list[Frame]
    swiftest: list[Frame]
    #: Swiftest's discarded bodies: {id: (status, discard_time)}
    discards: dict[int, tuple[str, float]] = field(default_factory=dict)
    #: Swiftest's status of every body: {id: status}
    status: dict[int, str] = field(default_factory=dict)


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


def _swift_dump_step(sc: dict) -> int:
    """
    The step number of Swift's final dump. Swift advances time by accumulating ``t = t + dt`` and stops when ``t``
    passes ``tstop``, so the accumulated roundoff can carry it one step past ``tstop`` (e.g. to step 301 of a
    300-step run). ``dump_param.dat`` records the time it actually reached.
    """
    t = legacy._fortran_float((FIXTURE_ROOT / sc["name"] / "swift" / "dump_param.dat").read_text().split()[0])
    return round((t - sc["t0"]) / sc["dt"])


class _Runs:
    """Runs each (scenario, legacy code) pair once per module and caches the result."""

    def __init__(self, tmp_path_factory: pytest.TempPathFactory):
        self._tmp = tmp_path_factory
        self._cache: dict[tuple[str, str], Run] = {}

    def __call__(self, scenario: str, code: str) -> Run:
        key = (scenario, code)
        if key not in self._cache:
            sc = MANIFEST[scenario]
            run_kwargs = {}
            if code == "swift":
                # Run up to Swift's final dump (see _swift_dump_step), outputting every step in exact mode to compare
                # the bin.dat frames at whatever step Swift wrote them.
                run_kwargs["tstop"] = sc["t0"] + _swift_dump_step({**sc, "name": scenario}) * sc["dt"]
                if sc["swift"]["mode"] == "exact":
                    run_kwargs["istep_out"] = 1
            with swiftest.Simulation.from_legacy(
                FIXTURE_ROOT / scenario / code,
                output_dir=self._tmp.mktemp(f"{scenario}_{code}"),
                integrator=sc["integrator"],
                gmtiny=sc["gmtiny"],
                convert_output=True,
                verbose=False,
            ) as sim:
                legacy_frames = _frames(sim)
                sim.run(verbose=False, **run_kwargs)
                new_frames = _frames(sim)
                b = sim.bodies
                ids = [int(i) for i in ak.to_list(b.id)]
                statuses = ak.to_list(b.status)
                times = ak.to_list(b.discard_time)
            run = Run(legacy=legacy_frames, swiftest=new_frames)
            for i, s, t in zip(ids, statuses, times, strict=True):
                run.status[i] = s
                if s != "ACTIVE":
                    run.discards[i] = (s, float(t))
            self._cache[key] = run
        return self._cache[key]


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> _Runs:
    return _Runs(tmp_path_factory)


def _maxdiff(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.max(np.abs(a - b), initial=0.0))


def _swift_dump(scenario: str, sc: dict) -> tuple[dict, dict | None]:
    """
    Read Swift's final double precision state. Swift compacts its arrays when bodies are removed, so the massive body
    entries are in the original relative order but carry no identities: compare them positionally.
    """
    src = FIXTURE_ROOT / scenario / "swift"
    has_j2j4 = sc["j2rp2"] != 0.0 or sc["j4rp4"] != 0.0
    _, pl, _ = legacy.read_swift_pl(
        src / "dump_pl.dat", has_j2j4=has_j2j4, lclose=sc["chk_close"], rhill_present=sc["integrator"] == "symba"
    )
    keep = pl["Gmass"] > 0.0
    pl = {k: v[keep] for k, v in pl.items()}
    tp = None
    if (src / "dump_tp.dat").is_file():
        tp = legacy.read_swift_tp(src / "dump_tp.dat", id_offset=_swift_npl0(scenario, sc) + 1)
    return pl, tp


def _swift_npl0(scenario: str, sc: dict) -> int:
    """Number of massive bodies (excluding the central body) at the start of the Swift run: fixes the tp ids."""
    has_j2j4 = sc["j2rp2"] != 0.0 or sc["j4rp4"] != 0.0
    _, pl, _ = legacy.read_swift_pl(
        FIXTURE_ROOT / scenario / "swift" / "pl.in",
        has_j2j4=has_j2j4,
        lclose=sc["chk_close"],
        rhill_present=sc["integrator"] == "symba",
    )
    return len(pl["id"])


class TestSwiftestVsSwifter:
    @pytest.mark.parametrize("scenario", SWIFTER_CASES)
    def test_all_frames_match(self, scenario: str, runs: _Runs):
        sc = MANIFEST[scenario]
        tol = sc["swifter"]["tol"]
        kd = sc["swifter"].get("known_difference")
        run = runs(scenario, "swifter")
        ref, new = run.legacy, run.swiftest

        shells = sc.get("encounter_shells")
        assert len(ref) == round((sc["tstop"] - sc["t0"]) / (sc["dt"] * sc["istep_out"])) + 1
        assert len(new) == len(ref)
        kd_diff = 0.0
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
                if shells is not None:
                    # Swiftest's encounter shells differ from Swifter's (see scenarios.json and README.md): the same
                    # bodies with the same masses, but the trajectories only have to stay close
                    assert d < shells["max"], f"{scenario} t={a.time}: {label} differs from Swifter by {d:.3e}"
                    continue
                if kd is not None and label.startswith(kd["bodies"]):
                    kd_diff = max(kd_diff, d) if label.endswith("rh") else kd_diff
                    assert d < kd["max"], f"{scenario} t={a.time}: {label} differs from Swifter by {d:.3e}"
                    continue
                assert d < tol, f"{scenario} t={a.time}: {label} differs from Swifter by {d:.3e} (tol {tol:.0e})"
        if kd is not None and shells is None:
            # A documented Swifter difference (see scenarios.json and README.md): it must stay inside its band.
            # Falling below ``min`` means the cause changed and the manifest needs revisiting.
            assert kd["min"] < kd_diff < kd["max"], (
                f"{scenario}: Swifter {kd['bodies']} difference {kd_diff:.3e} outside [{kd['min']:.0e}, {kd['max']:.0e}]"
            )

    @pytest.mark.parametrize("scenario", SWIFTER_CASES)
    def test_discards_match(self, scenario: str, runs: _Runs):
        """Swiftest removes the same bodies as Swifter, with the same status, at the same time."""
        sc = MANIFEST[scenario]
        run = runs(scenario, "swifter")
        ref = legacy.read_swifter_discards(FIXTURE_ROOT / scenario / "swifter" / "discard.out")
        assert {i: s for i, (_, s) in ref.items()} == {i: s for i, (s, _) in run.discards.items()}
        for i, (t_ref, status) in ref.items():
            t = run.discards[i][1]
            if sc["integrator"] == "symba" and status in COLLISION_STATUSES:
                # Swiftest records the time of the collision itself, Swifter the end of the step it happened in
                assert t_ref - sc["dt"] < t <= t_ref + 1e-12, f"{scenario}: body {i} {status} at {t}, Swifter {t_ref}"
            else:
                assert t == pytest.approx(t_ref, abs=1e-12), f"{scenario}: body {i} {status} at {t}, Swifter {t_ref}"


class TestDesignedFates:
    @pytest.mark.parametrize("scenario", FATE_CASES)
    def test_every_body_meets_its_designed_fate(self, scenario: str, runs: _Runs):
        """
        Every body in the designed initial conditions (design_ics.py) was placed to exercise one feature: survive, be
        discarded by one particular check, hit a planet or merge. ``DISCARDED_PLANET`` accepts either planet-hit status:
        the WHM-family integrators detect a hit with the closest-approach prediction (``DISCARDED_PLR``) and RMVS with
        the planetocentric periapsis (``DISCARDED_PLQ``).
        """
        run = runs(scenario, "swifter")
        roles = MANIFEST[scenario]["roles"]
        for kind in ("pl", "tp"):
            for sid, r in roles.get(kind, {}).items():
                got = run.status[int(sid)]
                want = {"DISCARDED_PLR", "DISCARDED_PLQ"} if r["fate"] == "DISCARDED_PLANET" else {r["fate"]}
                assert got in want, f"{scenario}: {kind} {sid} ({r['role']}) is {got}, designed to be {r['fate']}"


class TestSwiftestVsSwift:
    @pytest.mark.parametrize("scenario", SWIFT_EXACT_CASES)
    def test_final_state_matches_dump(self, scenario: str, runs: _Runs):
        """Swift's dump_*.dat files hold its final state in full double precision."""
        sc = MANIFEST[scenario]
        tol = sc["swift"]["tol"]
        dump_pl, dump_tp = _swift_dump(scenario, sc)
        last = runs(scenario, "swift").swiftest[-1]
        assert round((last.time - sc["t0"]) / sc["dt"]) == _swift_dump_step({**sc, "name": scenario})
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

    @pytest.mark.parametrize("scenario", SWIFT_EXACT_CASES)
    def test_all_frames_match_binary(self, scenario: str, runs: _Runs):
        """
        Swift's bin.dat holds every output frame as REAL*4 orbital elements: checks the migrated output frame by frame.
        Swift decides when to write a frame by comparing its accumulated floating point time against tout, so a frame
        can be written one step late; the migrated frames keep Swift's actual times, and every one must land on a step.
        """
        sc = MANIFEST[scenario]
        run = runs(scenario, "swift")
        new_by_step = {round((f.time - sc["t0"]) / sc["dt"]): f for f in run.swiftest}
        assert len(run.legacy) == round((sc["tstop"] - sc["t0"]) / (sc["dt"] * sc["istep_out"])) + 1
        for a in run.legacy:
            step = round((a.time - sc["t0"]) / sc["dt"])
            assert a.time == pytest.approx(sc["t0"] + step * sc["dt"], rel=1e-6), f"Swift frame at t={a.time} is off-step"
            b = new_by_step[step]
            np.testing.assert_array_equal(b.pl_id, a.pl_id)
            np.testing.assert_array_equal(b.tp_id, a.tp_id)
            # REAL*4 elements carry ~6e-8 relative precision, amplified by the conversion to positions: compare
            # each body's position error with its distance (a component-wise check fails on near-zero components).
            for label, x, y in (("pl", a.pl_rh, b.pl_rh), ("tp", a.tp_rh, b.tp_rh)):
                rel = np.linalg.norm(x - y, axis=1) / np.linalg.norm(y, axis=1)
                assert np.all(rel < 2e-6), f"{scenario} t={a.time}: {label} differs from bin.dat by {rel.max():.2e}"

    @pytest.mark.parametrize("scenario", SWIFT_EXACT_CASES)
    def test_test_particle_discards_match(self, scenario: str, runs: _Runs):
        """
        Swift keeps discarded test particles in dump_tp.dat with their status and discard time. Swift's discard_peri.f
        does not record the time of a qmin discard, so only the status is compared for those.
        """
        sc = MANIFEST[scenario]
        tp_file = FIXTURE_ROOT / scenario / "swift" / "dump_tp.dat"
        if not tp_file.is_file():
            pytest.skip("Swift's SyMBA (symba5) has no test particles")
        first_tp_id = _swift_npl0(scenario, sc) + 2  # the central body is 1, then the massive bodies
        ref = legacy.read_swift_tp_discards(tp_file, id_offset=first_tp_id - 1)
        run = runs(scenario, "swift")
        tp_discards = {i: v for i, v in run.discards.items() if i >= first_tp_id}
        assert {i: s for i, (_, s) in ref.items()} == {i: s for i, (s, _) in tp_discards.items()}
        for i, (t_ref, status) in ref.items():
            if t_ref is not None:
                assert run.discards[i][1] == pytest.approx(t_ref, abs=1e-9), f"{scenario}: tp {i} {status}"

    @pytest.mark.parametrize("scenario", SWIFT_BEHAVIOR_CASES)
    def test_documented_difference_is_bounded(self, scenario: str, runs: _Runs):
        """
        Swift differs from Swiftest here for a documented reason (see ``scenarios.json`` and README.md). Each difference
        was shown to vanish (to roundoff) when Swift is rebuilt with the corresponding ``generate_fixtures.py`` patch.
        The overall behavior must agree: the same massive bodies survive the same mergers with the same masses. The
        difference in the final state must stay inside its band: falling below ``min`` means the cause changed and the
        manifest needs revisiting; rising above ``max`` is a regression.
        """
        sc = MANIFEST[scenario]
        kd = sc["swift"]["known_difference"]
        dump_pl, dump_tp = _swift_dump(scenario, sc)
        last = runs(scenario, "swift").swiftest[-1]
        assert len(last.pl_id) == len(dump_pl["id"]), f"{scenario}: Swift and Swiftest have different survivors"
        np.testing.assert_allclose(last.pl_gm, dump_pl["Gmass"], rtol=1e-14, atol=0.0)
        d = _maxdiff(last.pl_rh, dump_pl["rh"])
        if dump_tp is not None:
            np.testing.assert_array_equal(last.tp_id, dump_tp["id"])
            d = max(d, _maxdiff(last.tp_rh, dump_tp["rh"]))
        shells = sc.get("encounter_shells")
        if shells is not None and kd["max"] < shells["max"]:
            # The difference in the encounter shells outweighs the documented one, which can no longer be told apart
            assert d < shells["max"], f"{scenario}: Swift difference {d:.3e} above {shells['max']:.0e}"
        else:
            assert kd["min"] < d < kd["max"], (
                f"{scenario}: Swift difference {d:.3e} outside [{kd['min']:.0e}, {kd['max']:.0e}]"
            )
