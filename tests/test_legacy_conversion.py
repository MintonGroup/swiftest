"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

import json
import os
import shutil
import struct
import tempfile
import warnings
from pathlib import Path

import awkward as ak
import numpy as np
import pytest

import swiftest
from swiftest import io, legacy

FIXTURE_ROOT = Path(__file__).resolve().parent / "fixtures" / "legacy_validation"
MANIFEST = {k: v for k, v in json.loads((FIXTURE_ROOT / "scenarios.json").read_text()).items() if not k.startswith("_")}
SWIFT_SCENARIOS = [name for name, sc in MANIFEST.items() if sc.get("swift")]


def _pack_fortran_record(payload: bytes, endian: str = "<") -> bytes:
    marker = struct.pack(f"{endian}i", len(payload))
    return marker + payload + marker


def _pack_xdr_array(values: np.ndarray, dtype_char: str) -> bytes:
    arr = np.ascontiguousarray(values, dtype=f">{dtype_char}")
    return struct.pack(">I", arr.size) + arr.tobytes()


class TestLegacyDetectionAndUnits:
    def test_detect_swift_and_swifter(self):
        swift_info = legacy.detect_legacy_code(FIXTURE_ROOT / "whm_discards" / "swift")
        assert swift_info.codename == "Swift"
        assert swift_info.is_symba is False
        assert swift_info.has_output is True

        symba_swift = legacy.detect_legacy_code(FIXTURE_ROOT / "symba_encounters" / "swift")
        assert symba_swift.codename == "Swift"
        assert symba_swift.is_symba is True
        assert symba_swift.gmtiny == MANIFEST["symba_encounters"]["gmtiny"]
        assert symba_swift.mass_out is not None and symba_swift.mass_out.is_file()

        swifter_info = legacy.detect_legacy_code(FIXTURE_ROOT / "whm_discards" / "swifter")
        assert swifter_info.codename == "Swifter"
        assert swifter_info.is_symba is False
        assert swifter_info.has_output is True

        symba_swifter = legacy.detect_legacy_code(FIXTURE_ROOT / "symba_encounters" / "swifter")
        assert symba_swifter.codename == "Swifter"
        assert symba_swifter.is_symba is True

    def test_detect_swiftest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            with swiftest.Simulation(simdir=tmpdir, verbose=False) as sim:
                sim.add_solar_system_body(["Sun", "Earth"])
                sim.save()
            info = legacy.detect_legacy_code(tmpdir)
            assert info.codename == "Swiftest"

    def test_infer_and_resolve_units(self):
        mu, du, tu, label = legacy.infer_units_from_gmcb(4.0 * np.pi**2)
        assert label == "MSun-AU-yr"
        assert mu == pytest.approx(swiftest.MSun)
        assert du == pytest.approx(swiftest.AU2M)
        assert tu == pytest.approx(swiftest.YR2S)

        _, _, _, label_day = legacy.infer_units_from_gmcb(2.959122082855911e-4)
        assert label_day == "MSun-AU-day"

        _, _, _, label_si = legacy.infer_units_from_gmcb(swiftest.GC * swiftest.MSun)
        assert label_si == "SI"

        _, _, _, label_cgs = legacy.infer_units_from_gmcb(swiftest.GC * 1e3 * swiftest.MSun * 1e3)
        assert label_cgs == "CGS"

        cu = legacy.resolve_unit_scales(1.0, MU2KG=2.0, DU2M=3.0, TU2S=4.0)
        assert cu == (2.0, 3.0, 4.0, "custom")

        # The presets the scale-free warning suggests are accepted
        for gm_cb, label in ((4 * np.pi**2, "MSun-AU-yr"), (2.959122082855911e-4, "MSun-AU-day")):
            suggestion = swiftest.units.suggest_units(gm_cb)
            assert legacy.resolve_unit_scales(gm_cb, units=suggestion)[3] == label


class TestLegacyReaders:
    def test_read_swift_param_pl_tp_and_binary(self):
        sdir = FIXTURE_ROOT / "whm_discards" / "swift"
        sp = legacy.read_swift_param(sdir / "param.in", simdir=sdir, verbose=False)
        assert sp["TSTOP"] == pytest.approx(3.0)
        assert sp["L1"] == "T"
        assert sp["LCLOSE"] == "T"

        cb, pl, has_rhill = legacy.read_swift_pl(sdir / "pl.in", has_j2j4=True, lclose=True)
        assert not has_rhill
        assert cb["Gmass"] > 39.0
        assert len(pl["id"]) == 4

        assert pl["id"].tolist() == [2, 3, 4, 5]
        tp = legacy.read_swift_tp(sdir / "tp.in", id_offset=len(pl["id"]) + 1)
        assert tp["id"].tolist() == list(range(6, 15))

        # dump_tp.dat wraps istat/rstat onto multiple lines per test particle and keeps the discarded ones
        dump_tp = legacy.read_swift_tp(sdir / "dump_tp.dat", id_offset=len(pl["id"]) + 1)
        assert dump_tp["id"].tolist() == [6, 7, 8, 9]
        discards = legacy.read_swift_tp_discards(sdir / "dump_tp.dat", id_offset=len(pl["id"]) + 1)
        assert {i: s for i, (_, s) in discards.items()} == {
            10: "DISCARDED_RMIN",
            11: "DISCARDED_PERI",
            12: "DISCARDED_RMAX",
            13: "DISCARDED_RMAXU",
            14: "DISCARDED_PLR",
        }

        frames = legacy.read_swift_binary(
            sdir / "bin.dat",
            cb_gmass=cb["Gmass"],
            pl_gmass=pl["Gmass"],
            pl_radius=pl["radius"],
            pl_rhill=pl["rhill"],
        )
        assert len(frames) == 31
        assert frames[0].out_form == "EL"
        assert frames[0].time == 0.0
        # Swift's accumulated time carries its last frame one step past tstop (see the fixtures README)
        assert frames[-1].time == pytest.approx(3.01, rel=1e-6)

    def test_read_swift_param_relative_start_file(self):
        """A start file given relative to the working directory must resolve (it used to be joined onto simdir)."""
        sdir = FIXTURE_ROOT / "symba_encounters" / "swift"
        cwd = Path.cwd()
        try:
            os.chdir(sdir.parent.parent)
            rel = Path("symba_encounters") / "swift"
            sp = legacy.read_swift_param(rel / "param.in", startfile=rel / "start.in", simdir=rel, verbose=False)
            assert sp["GMTINY"] == MANIFEST["symba_encounters"]["gmtiny"]
            assert legacy.detect_legacy_code(rel, start_file=rel / "start.in").gmtiny == sp["GMTINY"]
        finally:
            os.chdir(cwd)

    def test_read_swift_tp_filters_discarded_particles(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tppath = Path(tmpdir) / "tp.in"
            tppath.write_text(
                "\n".join(
                    [
                        "2",
                        "1.0 0.0 0.0",
                        "0.0 6.28 0.0",
                        "0 0 0 0 0 0 0 0 0 0 0 0 0",
                        "0.0 0.0 0.0 0.0 0.0 0.0",
                        "0.0 0.0 0.0 0.0 0.0 0.0 0.0",
                        "2.0 0.0 0.0",
                        "0.0 4.44 0.0",
                        "1 0 0 0 0 0 0 0 0 0 0 0 0",
                        "0.0 0.0 0.0 0.0 0.0 0.0",
                        "0.0 0.0 0.0 0.0 0.0 0.0 0.0",
                    ]
                )
            )
            tp = legacy.read_swift_tp(tppath, id_offset=3)
            assert tp["id"].tolist() == [4]
            assert np.allclose(tp["rh"], [[1.0, 0.0, 0.0]])

    @pytest.mark.parametrize("endian", ["<", ">"])
    @pytest.mark.parametrize("out_type", ["REAL4", "REAL8"])
    @pytest.mark.parametrize("out_form", ["XV", "EL"])
    def test_read_swifter_fortran_binary_variants(self, endian: str, out_type: str, out_form: str):
        fchar = "d" if out_type == "REAL8" else "f"
        rtol = 1e-12 if out_type == "REAL8" else 1e-5
        iout_form = 1 if out_form == "EL" else 2
        cb_gm = 39.476926421373
        pl_gm = 3.9476926421373e-5
        mu = cb_gm + pl_gm
        a, e, inc, capom, omega, capm = 1.5, 0.05, 0.1, 0.3, 0.7, 1.1
        rh_ref, vh_ref = swiftest.core.el2xv(
            np.array([mu]),
            np.array([a]),
            np.array([e]),
            np.rad2deg(np.array([inc])),
            np.rad2deg(np.array([capom])),
            np.rad2deg(np.array([omega])),
            np.rad2deg(np.array([capm])),
        )
        vec = np.array([a, e, inc, capom, omega, capm]) if out_form == "EL" else np.concatenate([rh_ref[0], vh_ref[0]])

        with tempfile.TemporaryDirectory() as tmpdir:
            bin_path = Path(tmpdir) / "bin.dat"
            hdr = _pack_fortran_record(struct.pack(f"{endian}{fchar}3i", 0.5, 2, 1, iout_form), endian=endian)
            pl_rec = _pack_fortran_record(
                struct.pack(f"{endian}i8{fchar}", 1, pl_gm, 0.005, *vec.tolist()),
                endian=endian,
            )
            tp_el = np.array([2.2, 0.02, 0.05, 0.4, 0.2, 0.9])
            tp_rh_ref, tp_vh_ref = swiftest.core.el2xv(
                np.array([cb_gm]),
                np.array([tp_el[0]]),
                np.array([tp_el[1]]),
                np.rad2deg(np.array([tp_el[2]])),
                np.rad2deg(np.array([tp_el[3]])),
                np.rad2deg(np.array([tp_el[4]])),
                np.rad2deg(np.array([tp_el[5]])),
            )
            tp_vec = tp_el if out_form == "EL" else np.concatenate([tp_rh_ref[0], tp_vh_ref[0]])
            tp_rec = _pack_fortran_record(struct.pack(f"{endian}i6{fchar}", 2, *tp_vec.tolist()), endian=endian)
            bin_path.write_bytes(hdr + pl_rec + tp_rec)

            frames = legacy.read_swifter_binary(
                bin_path,
                out_type=out_type,
                out_form=out_form,
                cb_gmass=cb_gm,
            )
            assert len(frames) == 1
            fr = frames[0]
            assert np.allclose(fr.pl_rh, rh_ref, rtol=rtol, atol=1e-12)
            assert np.allclose(fr.pl_vh, vh_ref, rtol=rtol, atol=1e-12)
            assert np.allclose(fr.tp_rh, tp_rh_ref, rtol=rtol, atol=1e-12)
            assert np.allclose(fr.tp_vh, tp_vh_ref, rtol=rtol, atol=1e-12)

    @pytest.mark.parametrize("out_type", ["XDR4", "XDR8"])
    def test_read_swifter_xdr_inputs_and_outputs(self, out_type: str):
        is_double = out_type == "XDR8"
        fchar = "d" if is_double else "f"
        dchar = "f8" if is_double else "f4"
        rtol = 1e-12 if is_double else 1e-5
        cb_gm = 39.476926421373
        pl_gm = 3.9476926421373e-4
        pl_rh = np.array([1.2, -0.3, 0.05])
        pl_vh = np.array([0.8, 5.7, -0.1])
        tp_rh = np.array([2.5, 0.4, -0.1])
        tp_vh = np.array([-0.5, 3.9, 0.05])

        with tempfile.TemporaryDirectory() as tmpdir:
            tdir = Path(tmpdir)
            # XDR8 pl.in + tp.in
            pl_bytes = b"".join(
                [
                    struct.pack(">iid", 2, 0, cb_gm),
                    _pack_xdr_array(np.zeros(3), "f8"),
                    _pack_xdr_array(np.zeros(3), "f8"),
                    struct.pack(">iddd", 1, pl_gm, 0.01, 0.002),
                    _pack_xdr_array(pl_rh, "f8"),
                    _pack_xdr_array(pl_vh, "f8"),
                ]
            )
            (tdir / "pl.in").write_bytes(pl_bytes)
            tp_bytes = b"".join(
                [
                    struct.pack(">ii", 1, 2),
                    _pack_xdr_array(tp_rh, "f8"),
                    _pack_xdr_array(tp_vh, "f8"),
                ]
            )
            (tdir / "tp.in").write_bytes(tp_bytes)

            cb_out, pl_out = legacy.read_swifter_pl(tdir / "pl.in", in_type="XDR8", lclose=True, rhill_present=True)
            assert cb_out["Gmass"] == pytest.approx(cb_gm)
            assert np.allclose(pl_out["rh"], [pl_rh])
            tp_out = legacy.read_swifter_tp(tdir / "tp.in", in_type="XDR8")
            assert tp_out["id"].tolist() == [2]
            assert np.allclose(tp_out["rh"], [tp_rh])

            # XDR4 / XDR8 bin.dat
            bin_bytes = b"".join(
                [
                    struct.pack(f">{fchar}", 0.25),
                    _pack_xdr_array(np.array([2, 1, 2], dtype=np.int32), "i4"),
                    struct.pack(f">i2{fchar}", 1, pl_gm, 0.002),
                    _pack_xdr_array(np.concatenate([pl_rh, pl_vh]), dchar),
                    struct.pack(">i", 2),
                    _pack_xdr_array(np.concatenate([tp_rh, tp_vh]), dchar),
                ]
            )
            (tdir / "bin.dat").write_bytes(bin_bytes)
            frames = legacy.read_swifter_binary(
                tdir / "bin.dat",
                out_type=out_type,
                out_form="XV",
                cb_gmass=cb_gm,
                pl_rhill_map={1: 0.01},
            )
            assert len(frames) == 1
            assert frames[0].time == pytest.approx(0.25)
            assert np.allclose(frames[0].pl_rh, [pl_rh], rtol=rtol)
            assert np.allclose(frames[0].tp_vh, [tp_vh], rtol=rtol)


class TestLegacySimulationIntegration:
    @pytest.mark.parametrize("scenario", SWIFT_SCENARIOS)
    def test_swift2swifter_reproduces_canonical_swifter_inputs(self, scenario: str):
        """The Swift fixture inputs were derived from the canonical Swifter files, so converting back must be exact."""
        sc = MANIFEST[scenario]
        with tempfile.TemporaryDirectory() as tmpdir:
            work = Path(tmpdir)
            shutil.copytree(FIXTURE_ROOT / scenario / "swift", work, dirs_exist_ok=True)
            swp = io.read_swift_param(work / "param.in", startfile="start.in", simdir=work, verbose=False)
            swr = io.swift2swifter(swp, "pl.swifter.in", "tp.swifter.in", simdir=work, verbose=False)
            assert swr["PL_IN"] == "pl.swifter.in"
            assert (work / "pl.swifter.in").is_file() and (work / "tp.swifter.in").is_file()
            assert swr["CHK_CLOSE"] == sc["chk_close"]
            assert (swr["J2"], swr["J4"]) == (sc["j2rp2"], sc["j4rp4"])
            if sc["gmtiny"] is not None:
                assert swr["GMTINY"] == sc["gmtiny"]

            canon = FIXTURE_ROOT / scenario / "swifter"
            rhill = sc["integrator"] == "symba"
            cb_a, pl_a = legacy.read_swifter_pl(work / "pl.swifter.in", lclose=sc["chk_close"], rhill_present=rhill)
            cb_b, pl_b = legacy.read_swifter_pl(canon / "pl.in", lclose=sc["chk_close"], rhill_present=rhill)
            assert cb_a["Gmass"] == cb_b["Gmass"]
            for key in ("id", "Gmass", "radius", "rh", "vh") + (("rhill",) if rhill else ()):
                np.testing.assert_array_equal(pl_a[key], pl_b[key], err_msg=key)
            tp_a = legacy.read_swifter_tp(work / "tp.swifter.in")
            tp_b = legacy.read_swifter_tp(canon / "tp.in") if sc["swift"]["driver"] != "swift_symba5" else tp_a
            for key in ("id", "rh", "vh"):
                np.testing.assert_array_equal(tp_a[key], tp_b[key], err_msg=key)

    @pytest.mark.parametrize("scenario", SWIFT_SCENARIOS)
    def test_swift_and_swifter_routes_give_identical_initial_conditions(self, scenario: str):
        sc = MANIFEST[scenario]
        has_tp = sc["swift"]["driver"] != "swift_symba5"
        conds = {}
        with tempfile.TemporaryDirectory() as tmpdir:
            for code in ("swift", "swifter"):
                src = FIXTURE_ROOT / scenario / code
                out = Path(tmpdir) / code
                if code == "swift":
                    param = io.read_swift_param(src / "param.in", startfile="start.in", simdir=src, verbose=False)
                    sp = io.swift2swiftest(
                        param, conversion_questions={"INTEGRATOR": sc["integrator"]}, simdir=src, output_dir=out, verbose=False
                    )
                else:
                    param = io.read_swifter_param(src / "param.in", verbose=False)
                    if not has_tp:
                        param["TP_IN"] = ""  # Swift's SyMBA has no test particles; compare massive bodies only
                    sp = io.swifter2swiftest(
                        param,
                        conversion_questions={"GMTINY": sc["gmtiny"], "INTEGRATOR": sc["integrator"]},
                        simdir=src,
                        output_dir=out,
                        verbose=False,
                    )
                assert sp["IN_TYPE"] == "ARROW" and sp["OUT_TYPE"] == "ARROW"
                assert sp["GMTINY"] == (sc["gmtiny"] or 0.0)
                assert sp["CHK_CLOSE"] == sc["chk_close"]
                meta = json.loads((out / sp["NC_IN"] / "metadata.json").read_text())
                assert meta["migrated_from"] == code
                with swiftest.SwiftestArrowStore(out / sp["NC_IN"]) as store:
                    fr = store.frames[0]
                conds[code] = (
                    ak.to_numpy(fr.pl.id),
                    np.column_stack([ak.to_numpy(fr.pl.rh[c]) for c in "xyz"]),
                    np.column_stack([ak.to_numpy(fr.pl.vh[c]) for c in "xyz"]),
                    ak.to_numpy(fr.pl.Gmass),
                    np.column_stack([ak.to_numpy(fr.tp.rh[c]) for c in "xyz"]) if len(fr.tp.id) else np.zeros((0, 3)),
                    float(fr.cb.j2rp2),
                    float(fr.cb.j4rp4),
                )
        for a, b in zip(conds["swift"], conds["swifter"], strict=True):
            np.testing.assert_array_equal(a, b)

    def test_ascii_and_arrow_inputs_run_identically(self):
        """Swiftest ASCII inputs written by swifter2swiftest must drive the Fortran core exactly like Arrow inputs."""
        from swiftest.core import driver

        scenario = "whm_discards"
        sc = MANIFEST[scenario]
        finals = {}
        with tempfile.TemporaryDirectory() as tmpdir:
            for in_type in ("ARROW", "ASCII"):
                out = Path(tmpdir) / in_type
                param = io.read_swifter_param(FIXTURE_ROOT / scenario / "swifter" / "param.in", verbose=False)
                sp = io.swifter2swiftest(
                    param,
                    "pl.in",
                    "tp.in",
                    "cb.in",
                    conversion_questions={"INTEGRATOR": sc["integrator"]},
                    simdir=FIXTURE_ROOT / scenario / "swifter",
                    in_type=in_type,
                    output_dir=out,
                    verbose=False,
                )
                if in_type == "ASCII":
                    assert (sp["CB_IN"], sp["PL_IN"], sp["TP_IN"]) == ("cb.in", "pl.in", "tp.in")
                    assert all((out / f).is_file() for f in ("cb.in", "pl.in", "tp.in"))
                io.write_labeled_param(sp, out / "param.in")
                cwd = Path.cwd()
                try:
                    os.chdir(out)
                    driver(sc["integrator"], "param.in", "quiet")
                finally:
                    os.chdir(cwd)
                with swiftest.SwiftestArrowStore(out / "data.swiftest") as store:
                    fr = store.frames[-1]
                finals[in_type] = np.column_stack(
                    [ak.to_numpy(fr.pl.rh[c]) for c in "xyz"] + [ak.to_numpy(fr.pl.vh[c]) for c in "xyz"]
                )
        np.testing.assert_array_equal(finals["ASCII"], finals["ARROW"])

    def test_swifter_symba_without_gmtiny_warns(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            with pytest.warns(UserWarning, match="MTINY"):
                legacy.convert_legacy_simulation(
                    FIXTURE_ROOT / "symba_encounters" / "swifter", Path(tmpdir), integrator="symba", verbose=False
                )
            with warnings.catch_warnings():
                warnings.filterwarnings("error", message=".*MTINY.*")
                legacy.convert_legacy_simulation(
                    FIXTURE_ROOT / "symba_encounters" / "swifter",
                    Path(tmpdir) / "b",
                    integrator="symba",
                    gmtiny=MANIFEST["symba_encounters"]["gmtiny"],
                    verbose=False,
                )

    @pytest.mark.parametrize(
        ("scenario", "code", "expected_integrator"),
        [
            ("whm_discards", "swifter", "whm"),
            ("symba_encounters", "swift", "symba"),
        ],
    )
    def test_simulation_autodetect_and_convert(self, scenario: str, code: str, expected_integrator: str):
        src = FIXTURE_ROOT / scenario / code
        with tempfile.TemporaryDirectory() as tmpdir:
            work_src = Path(tmpdir) / "legacy"
            work_dst = Path(tmpdir) / "modern"
            shutil.copytree(src, work_src)

            with swiftest.Simulation(
                simdir=work_src,
                integrator=expected_integrator if scenario == "whm_discards" else None,
                read_param=True,
                read_data=True,
                verbose=False,
            ) as sim:
                expected_codename = "Swifter" if code == "swifter" else "Swift"
                assert sim.codename == expected_codename
                assert sim.integrator == expected_integrator
                assert len(sim.frames) >= 2
                assert len(sim.bodies) >= 4
                # Calling set_parameter must not clobber codename
                sim.set_parameter(tstop=1.0)
                assert sim.codename == expected_codename

                sim.convert(output_dir=work_dst, verbose=False)
                assert sim.codename == "Swiftest"
                assert (work_dst / "param.yaml").is_file()
                assert (work_dst / "init_cond.swiftest" / "frames.arrows").is_file()
                assert (work_dst / "data.swiftest" / "frames.arrows").is_file()

            # Legacy source directory must remain untouched (param.in not overwritten)
            assert (work_src / "param.in").read_text() == (src / "param.in").read_text()

            # Reopen migrated directory as a native Swiftest simulation and run it cleanly
            with swiftest.Simulation(simdir=work_dst, read_param=True, read_data=True, verbose=False) as sim2:
                assert sim2.codename == "Swiftest"
                assert sim2.integrator == expected_integrator
                assert len(sim2.frames) >= 2
                times = ak.to_numpy(sim2.frames.time)
                assert np.all(np.diff(times) > 0)

    def test_from_legacy_classmethod_runs_end_to_end(self):
        src = FIXTURE_ROOT / "helio_discards" / "swifter"
        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir) / "swiftest_helio"
            with swiftest.Simulation.from_legacy(
                src,
                output_dir=out_dir,
                integrator="helio",
                convert_output=True,
                verbose=False,
            ) as sim:
                assert sim.codename == "Swiftest"
                assert sim.integrator == "helio"
                assert len(sim.frames) >= 2
                # Compare pre-migration legacy final frame against a fresh Swiftest run
                legacy_last = sim.frames[-1]
                legacy_pl_rh = np.column_stack(
                    [ak.to_numpy(legacy_last.pl.rh.x), ak.to_numpy(legacy_last.pl.rh.y), ak.to_numpy(legacy_last.pl.rh.z)]
                )

                sim.run(istep_out=10, dump_cadence=0, verbose=False)
                new_pl_rh = np.column_stack(
                    [
                        ak.to_numpy(sim.frames[-1].pl.rh.x),
                        ak.to_numpy(sim.frames[-1].pl.rh.y),
                        ak.to_numpy(sim.frames[-1].pl.rh.z),
                    ]
                )
                # Swiftest uses K_{h/2} L_{h/2} D_h L_{h/2} K_{h/2} whereas Swifter uses L_{h/2} K_{h/2} D_h K_{h/2} L_{h/2};
                # on this oblate (J2 /= 0) fixture their O(h^2 J2) commutator differs by ~3e-12.
                assert np.allclose(new_pl_rh, legacy_pl_rh, rtol=1e-9, atol=1e-11)


def test_legacy_run_without_units_is_scale_free(tmp_path: Path):
    """
    A Swift or Swifter run imported without units is scale-free: its numbers are unchanged, physics that needs units
    refuses to run, and set_unit_system attaches units without changing a number.
    """
    src = FIXTURE_ROOT / "helio_discards" / "swifter"
    with pytest.warns(UserWarning, match="imported scale-free.*units='MSun-AU-y'"):
        sim = swiftest.Simulation.from_legacy(src, output_dir=tmp_path / "scaled", integrator="helio", verbose=False)
    with sim:
        assert sim.is_scale_free
        assert pytest.approx(1.0, rel=1e-12) == sim.GU
        assert (sim.MU_name, sim.DU_name, sim.TU_name) == ("scaled", "scaled", "scaled")
        gmass = sim.init_cond["Gmass"].values.copy()
        rh = sim.init_cond["rh"].values.copy()
        tstop = sim.param["TSTOP"]

        sim.set_parameter(general_relativity=True, verbose=False)
        with pytest.raises(ValueError, match=r"scale-free.*general_relativity.*set_unit_system.*MSun-AU-y"):
            sim.run(verbose=False)

        with pytest.raises(ValueError, match="all three units"):
            sim.set_unit_system(MU="MSun")
        sim.set_unit_system(MU="MSun", DU="AU", TU="y", verbose=False)
        assert not sim.is_scale_free
        assert sim.MU_name == "MSun"
        np.testing.assert_array_equal(sim.init_cond["Gmass"].values, gmass)
        np.testing.assert_array_equal(sim.init_cond["rh"].values, rh)
        assert sim.param["TSTOP"] == tstop
        assert pytest.approx(4 * np.pi**2, rel=1e-3) == sim.GU

    # Given units, the run has them from the start and nothing is said
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*scale-free.*")
        with swiftest.Simulation.from_legacy(
            src, output_dir=tmp_path / "united", integrator="helio", units="MSun-AU-yr", verbose=False
        ) as sim:
            assert not sim.is_scale_free
