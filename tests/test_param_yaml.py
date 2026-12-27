"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The YAML parameter file (param.yaml): the Python writer and reader, and the Fortran reader of the same profile.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

import swiftest
from swiftest import _params, _solver, io
from swiftest.extensions import Extension, _truthy

# These tests write classic param.in files on purpose, to compare them with param.yaml
pytestmark = pytest.mark.filterwarnings("ignore:The classic parameter file:FutureWarning")

YAML_MODULE = Path(__file__).resolve().parents[1] / "src" / "misc" / "param_yaml_module.f90"


def _same(a, b) -> bool:
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(a, b)
    return a == b


def _off_switches(param: dict) -> set[str]:
    """The switches of the extensions that are off, which param.yaml leaves out (a missing extension is off)."""
    switches = {name.upper() for name in Extension.available()}
    return {k for k, v in param.items() if k in switches and not _truthy(v)}


def _new_sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    sim = swiftest.Simulation(
        simdir=simdir, param_file="param.in", tstop=0.1, dt=0.01, tstep_out=0.05, integrator="whm", verbose=False, **kwargs
    )
    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
    return sim


def test_round_trip_keeps_every_value(tmp_path: Path) -> None:
    sim = swiftest.Simulation(
        simdir=tmp_path, integrator="symba", tstop=1.0, dt=0.01, seed=[1, 2, 3], qmin_range=[0.1, 100.0], verbose=False
    )
    param = dict(sim.param)
    param["SOME_EXTENSION_KEY"] = "42"
    io.write_yaml_param(param, tmp_path / "param.yaml")
    back = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    for key, value in param.items():
        if key == "! VERSION" or (isinstance(value, str) and value == "") or key in _off_switches(param):
            continue
        assert _same(back[key], value), key
        assert isinstance(back[key], bool) == isinstance(value, bool), key


def test_round_trip_matches_the_classic_reader(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, integrator="symba", seed=[5, 6], verbose=False)
    io.write_labeled_param(sim.param, tmp_path / "param.in")
    io.write_yaml_param(sim.param, tmp_path / "param.yaml")
    classic = io.read_swiftest_param(tmp_path / "param.in", {}, verbose=False)
    new = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert classic.keys() - _off_switches(classic) == new.keys()
    for key in new:
        assert _same(classic[key], new[key]), key


def test_written_file_is_sectioned_lowercase_yaml(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=2.0, dt=0.1, seed=[1, 2], qmin_range=[0.5, 50.0], verbose=False)
    param = dict(sim.param, NOT_IN_THE_SCHEMA="x")
    io.write_yaml_param(param, tmp_path / "param.yaml")
    text = (tmp_path / "param.yaml").read_text()
    assert text.startswith(f"# Swiftest parameters (schema {_params.schema().version})")
    raw = yaml.safe_load(text)
    assert set(raw) - {"extra"} <= set(_params.schema().sections)
    assert raw["time"]["tstop"] == sim.param["TSTOP"]
    assert raw["random"]["seed"] == [1, 2]
    assert raw["checks"]["chk_qmin_range"] == [0.5, 50.0]
    assert raw["extra"] == {"not_in_the_schema": "x"}
    assert all(key == key.lower() for section in raw.values() for key in section)


@pytest.mark.parametrize(
    "text", ["yes", "no", "null", "2026-12-17", "0x10", "a: b", "# c", " lead", "'q'", 'say "hi"', "back\\slash"]
)
def test_strings_that_need_quotes_survive(tmp_path: Path, text: str) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    param = dict(sim.param, NC_IN=text)
    io.write_yaml_param(param, tmp_path / "param.yaml")
    assert io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)["NC_IN"] == text


@pytest.mark.parametrize("value", [1e-09, 2e20, -3e-5, np.float64(4e-12), 0.5, 1.0])
def test_floats_come_back_floats(tmp_path: Path, value: float) -> None:
    # PyYAML reads ``1e-09`` (no decimal point) as a string; the writer must give every float one.
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    param = dict(sim.param, extra_float_key=value)
    io.write_yaml_param(param, tmp_path / "param.yaml")
    raw = yaml.safe_load((tmp_path / "param.yaml").read_text())
    assert isinstance(raw["extra"]["extra_float_key"], float)
    assert raw["extra"]["extra_float_key"] == value


def test_reader_accepts_hand_written_forms(tmp_path: Path) -> None:
    (tmp_path / "param.yaml").write_text(
        "# a comment\n"
        "time: {tstop: 2.0, dt: 1e-3}   # flow mapping, YAML 1.2 float\n"
        "physics:\n"
        "    gr: false\n"
        "    rotation: YES\n"
        "collisions: {collision_model: merge}\n"
        "random: {seed: [7, 8, 9]}\n"
        "istep_out: 3\n"
        "my_ext:\n"
        "  my_ext_flag: true\n"
        "  my_ext_pair: [1, 2]\n"
    )
    param = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert param["TSTOP"] == 2.0
    assert param["DT"] == 1e-3
    assert param["GR"] is False
    assert param["ROTATION"] is True
    assert param["COLLISION_MODEL"] == "MERGE"
    assert np.array_equal(param["SEED"], [7, 8, 9])
    assert param["ISTEP_OUT"] == 3
    assert param["MY_EXT_FLAG"] == "YES"
    assert param["MY_EXT_PAIR"] == "1 2"


def test_reader_refuses_deep_nesting(tmp_path: Path) -> None:
    (tmp_path / "param.yaml").write_text("time:\n  tstop:\n    deeper: 1\n")
    with pytest.raises(ValueError, match="one level deep"):
        io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)


def test_simulation_reads_and_writes_param_yaml(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, param_file="param.yaml", tstop=3.0, dt=0.5, verbose=False)
    sim.write_param()
    assert (tmp_path / "param.yaml").is_file()
    assert yaml.safe_load((tmp_path / "param.yaml").read_text())["time"]["tstop"] == 3.0
    other = swiftest.Simulation(simdir=tmp_path, param_file="param.yaml", read_param=True, verbose=False)
    assert other.param["TSTOP"] == 3.0
    assert other.param["DT"] == 0.5


@pytest.mark.skipif(not YAML_MODULE.is_file(), reason="needs the Fortran sources")
def test_fortran_core_sections_match_the_schema() -> None:
    text = YAML_MODULE.read_text()
    block = re.search(r"PARAM_YAML_CORE_SECTIONS\(\*\)\s*=\s*\[character\(len=\d+\)\s*::(.*?)\]", text, re.DOTALL)
    assert block is not None
    assert re.findall(r'"([a-z_]+)"', block.group(1)) == list(_params.schema().sections)


def _run_pair(tmp_path: Path, yaml_text: str | None = None) -> tuple[Path, Path]:
    """Run the same simulation from param.in (in a/) and from param.yaml (in b/)."""
    a, b = tmp_path / "a", tmp_path / "b"
    _new_sim(a).save()
    shutil.copytree(a, b)
    if yaml_text is None:
        io.write_yaml_param(io.read_swiftest_param(b / "param.in", {}, verbose=False), b / "param.yaml")
    else:
        (b / "param.yaml").write_text(yaml_text)
    (b / "param.in").unlink()
    _solver.run("whm", a / "param.in", a, "quiet")
    _solver.run("whm", b / "param.yaml", b, "quiet")
    return a, b


def _assert_same_run(a: Path, b: Path) -> None:
    # With no SEED given, each run seeds its random number generator afresh, and the run state records that state
    unseeded = {"run_state.arrows", "param.resolved.in"}
    for f in sorted((a / "data.swiftest").iterdir()):
        if f.name not in unseeded:
            assert f.read_bytes() == (b / "data.swiftest" / f.name).read_bytes(), f.name

    def resolved(d: Path) -> list[str]:
        text = (d / "data.swiftest" / "param.resolved.in").read_text().splitlines()
        return [line for line in text if not line.startswith("SEED")]

    assert resolved(a) == resolved(b)


def test_solver_runs_the_same_from_param_yaml(tmp_path: Path) -> None:
    a, b = _run_pair(tmp_path)
    _assert_same_run(a, b)


def test_solver_reads_hand_written_yaml(tmp_path: Path) -> None:
    a = tmp_path / "a"
    _new_sim(a).save()
    param = io.read_swiftest_param(a / "param.in", {}, verbose=False)
    io.write_yaml_param(param, tmp_path / "ref.yaml")
    raw = yaml.safe_load((tmp_path / "ref.yaml").read_text())
    # The same parameters, written by hand: flow mappings, quotes, comments, top-level keys and an extension block
    lines = ["# hand written", "extra_block: {some_extension_key: 1}"]
    for section, entries in raw.items():
        if section == "time":
            lines.append("time: {" + ", ".join(f"{k}: {v}" for k, v in entries.items()) + "}  # flow")
            continue
        lines.append(f"{section}:")
        for key, value in entries.items():
            value = "true" if value is True else "false" if value is False else value
            if section == "input" and isinstance(value, str):
                value = f'"{value}"'
            lines.append(f"    {key}: {value}   # {key}")
    shutil.rmtree(a)
    a, b = _run_pair(tmp_path, "\n".join(lines) + "\n")
    _assert_same_run(a, b)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("time:\n\ttstop: 1.0\n", "tab"),
        ("time:\n  not_a_key: 1.0\n", "NOT_A_KEY"),
        ("time:\n  tstop:\n    deeper: 1\n", "one level deep"),
        # A misspelled extension stops the run, as a misspelled core key does
        ("extensions:\n  ringmoon: {}\n", "RINGMOON"),
        ("extensions:\n  ringmoons:\n    conversion: true\n", "RINGMOONS_CONVERSION"),
        ("extensions: {ringmoons: {}}\n", "indented block"),
        ("extensions:\n  ringmoons: maybe\n", "true or false"),
        ("extensions:\n  ringmoons:\n    conversions:\n      deeper: 1\n", "do not nest"),
        ("time: {tstop: 1.0\n", "param.yaml:1"),
    ],
)
def test_solver_refuses_bad_yaml(tmp_path: Path, text: str, message: str) -> None:
    sim = _new_sim(tmp_path)
    sim.save()
    (tmp_path / "param.in").unlink()
    io.write_yaml_param(sim.param, tmp_path / "param.yaml")
    (tmp_path / "param.yaml").write_text(text + (tmp_path / "param.yaml").read_text())
    with pytest.raises(_solver.SolverError, match=message):
        _solver.run("whm", tmp_path / "param.yaml", tmp_path, "quiet")


def test_migrate_param_converts_both_ways(tmp_path: Path) -> None:
    from swiftest import migrate

    sim = swiftest.Simulation(simdir=tmp_path, param_file="param.in", tstop=4.0, dt=0.25, seed=[3, 4], verbose=False)
    sim.write_param()
    assert migrate.main(["--param", "-q", str(tmp_path)]) == 0
    classic = io.read_swiftest_param(tmp_path / "param.in", {}, verbose=False)
    new = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert classic.keys() - _off_switches(classic) == new.keys()
    assert all(_same(classic[k], new[k]) for k in new)

    # The source is kept, and an existing target is replaced only with --overwrite
    assert migrate.main(["--param", "-q", str(tmp_path / "param.in")]) == 1
    assert migrate.main(["--param", "-q", "--overwrite", str(tmp_path / "param.in")]) == 0

    (tmp_path / "param.in").unlink()
    assert migrate.main(["--param", "--to-classic", "-q", str(tmp_path / "param.yaml")]) == 0
    back = io.read_swiftest_param(tmp_path / "param.in", {}, verbose=False)
    assert all(_same(classic[k], back[k]) for k in classic.keys() - _off_switches(classic))


def test_migrate_param_refuses_wrong_direction_and_dry_run_writes_nothing(tmp_path: Path) -> None:
    from swiftest import migrate

    swiftest.Simulation(simdir=tmp_path, param_file="param.in", verbose=False).write_param()
    with pytest.raises(ValueError, match="already a classic"):
        migrate.convert_param_file(tmp_path / "param.in", to="classic")
    target = migrate.convert_param_file(tmp_path, dry_run=True, verbose=False)
    assert target == tmp_path / "param.yaml"
    assert not target.exists()
    with pytest.raises(SystemExit):
        migrate.main(["--to-classic", str(tmp_path)])


def test_new_simulation_uses_param_yaml(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    assert str(sim.param_file) == "param.yaml"
    sim.add_solar_system_body(["Sun", "Jupiter"])
    sim.save()
    assert (tmp_path / "param.yaml").is_file()
    assert not (tmp_path / "param.in").exists()


@pytest.mark.filterwarnings("default")
def test_classic_param_in_is_found_and_deprecated(tmp_path: Path) -> None:
    with pytest.warns(FutureWarning, match="swiftest-migrate --param"):
        swiftest.Simulation(simdir=tmp_path, param_file="param.in", tstop=2.0, dt=0.5, verbose=False).write_param()
    # A directory with only a param.in (an older run) reads it, with the warning
    with pytest.warns(FutureWarning, match="classic parameter file"):
        sim = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert str(sim.param_file) == "param.in"
    assert sim.param["TSTOP"] == 2.0
    # Once converted, the YAML file is preferred
    io.write_yaml_param(dict(sim.param, TSTOP=3.0), tmp_path / "param.yaml")
    sim = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert str(sim.param_file) == "param.yaml"
    assert sim.param["TSTOP"] == 3.0


def test_swifter_export_keeps_a_classic_name(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    sim.add_solar_system_body(["Sun", "Jupiter"])
    sim.save(codename="Swifter")
    assert (tmp_path / "param.in").is_file()
    assert not (tmp_path / "param.yaml").exists()


def test_solver_defaults_match_the_schema(tmp_path: Path) -> None:
    """A parameter file that leaves keys out gets the schema's defaults from the solver, as it does from Python."""
    sim = swiftest.Simulation(simdir=tmp_path, integrator="symba", tstop=0.02, dt=0.01, verbose=False)
    sim.add_solar_system_body(["Sun", "Jupiter"])
    sim.save()
    given = ("TSTOP", "DT", "MU2KG", "DU2M", "TU2S", "NC_IN", "GMTINY", "CHK_RMIN")
    io.write_yaml_param({k: sim.param[k] for k in given}, tmp_path / "param.yaml")
    _solver.run("symba", tmp_path / "param.yaml", tmp_path, "quiet")
    echo = io.read_swiftest_param(tmp_path / "data.swiftest" / "param.resolved.in", {}, verbose=False)
    schema = _params.schema()
    derived = {"MIN_GMFRAG"}  # -1 means GMTINY, which the solver writes back
    derived |= {"TSTART", "OUT_STAT", "RESTART"}  # the echo records the run itself
    differ = []
    for key, default in schema.param_defaults().items():
        p = schema.by_key[key]
        if key in given or key in derived or p.run_state or p.retired or key not in echo:
            continue
        value = echo[key]
        if isinstance(value, np.ndarray):
            same = np.array_equal(value, np.fromstring(str(default), sep=" ", dtype=np.int64))
        elif isinstance(default, float):
            same = np.isclose(value, default)
        elif p.type == "float_pair":
            same = np.allclose([float(v) for v in str(value).split()], [float(v) for v in str(default).split()])
        else:
            same = value == default
        if not same:
            differ.append((key, default, value))
    assert differ == []


def test_extensions_block_forms(tmp_path: Path) -> None:
    """An extension is switched on by its entry, empty, as a block or as a flow mapping, or set by a boolean; its
    settings take its prefix.
    """
    text = "time: {tstop: 1.0, dt: 0.01}\nextensions:\n  ringmoons:\n    nbins: 64\n    conversions: true\n"
    (tmp_path / "param.yaml").write_text(text)
    param = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert param["RINGMOONS"] is True
    assert param["RINGMOONS_NBINS"] == 64
    assert param["RINGMOONS_CONVERSIONS"] is True

    for entry in ("ringmoons: {nbins: 64}", "ringmoons: {}", "ringmoons:", "ringmoons: true"):
        (tmp_path / "param.yaml").write_text(f"extensions:\n  {entry}\n")
        assert io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)["RINGMOONS"] is True, entry
    (tmp_path / "param.yaml").write_text("extensions:\n  ringmoons: false\n")
    assert io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)["RINGMOONS"] is False

    sim = swiftest.Simulation(simdir=tmp_path / "sim", integrator="symba", extensions={"ringmoons": {"nbins": 64}}, verbose=False)
    sim.write_param(verbose=False)
    written = yaml.safe_load((tmp_path / "sim" / "param.yaml").read_text())
    assert written["extensions"] == {"ringmoons": {"nbins": 64}}
    off = swiftest.Simulation(simdir=tmp_path / "off", integrator="symba", verbose=False)
    off.write_param(verbose=False)
    assert "extensions" not in yaml.safe_load((tmp_path / "off" / "param.yaml").read_text())
