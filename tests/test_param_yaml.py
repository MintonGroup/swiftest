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
import warnings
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
    assert set(raw) - {"extra", "track_energy_and_momentum"} <= set(_params.schema().sections)
    assert raw["track_energy_and_momentum"] is True
    assert raw["time"]["tstop"] == sim.param["TSTOP"]
    assert raw["random"]["seed"] == [1, 2]
    assert raw["checks"]["qmin_range"] == [0.5, 50.0]
    assert raw["extra"] == {"not_in_the_schema": "x"}
    assert raw["physics"]["collisions"]["model"] == sim.param["COLLISION_MODEL"]
    assert raw["physics"]["rotation"] == {"enabled": True, "rigid": False}
    assert raw["physics"]["radiation"]["sphere_bodies"]["yarkovsky"]["enabled"] is False
    assert raw["physics"]["tides"]["model"] == sim.param["TIDE_MODEL"]
    assert all(key == key.lower() for section in raw.values() if isinstance(section, dict) for key in section)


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
        "    rotation: {enabled: YES}\n"
        "    collisions: {model: merge, fragments: {max: 12}}\n"
        "    tides:\n"
        "          enabled: true   # a group may use an indentation of its own\n"
        "    radiation:\n"
        "      sphere_bodies: {poynting-robertson: {enabled: true}}\n"
        "track_energy_and_momentum: false\n"
        "random: {seed: [7, 8, 9]}\n"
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
    assert param["NFRAG_MAX"] == 12
    assert param["TIDES"] is True
    assert param["RADIATION"] is True
    assert param["ENERGY"] is False
    assert param["MY_EXT_FLAG"] == "YES"
    assert param["MY_EXT_PAIR"] == "1 2"


MISPLACED = [
    ("time:\n  not_a_key: 1.0\n", "unknown setting time.not_a_key"),
    ("tstop: 1.0\n", "unknown setting tstop: it is now time.tstop"),
    ("physics:\n  tides: true\n", "physics.tides is a group of settings"),
    # The names that development versions used before the sections had groups
    ("physics:\n  tide_model: CONSTANT_Q\n", "it is now physics.tides.model.*swiftest-migrate --param"),
    ("checks: {chk_close: true}\n", "it is now checks.close"),
    ("physics: {energy: true}\n", "it is now track_energy_and_momentum"),
    ("track_energy_and_momentum: {enabled: true}\n", "track_energy_and_momentum takes a value"),
]


@pytest.mark.parametrize(("text", "message"), [*MISPLACED, ("time:\n  tstop:\n    deeper: 1\n", "time.tstop takes a value")])
def test_reader_refuses_misplaced_settings(tmp_path: Path, text: str, message: str) -> None:
    (tmp_path / "param.yaml").write_text(text)
    with pytest.raises(ValueError, match=message):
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


@pytest.mark.skipif(not YAML_MODULE.is_file(), reason="needs the Fortran sources")
def test_fortran_paths_match_the_schema() -> None:
    text = YAML_MODULE.read_text()
    block = re.search(r"PARAM_YAML_PATHS\(\*\)\s*=\s*\[character\(len=PATHMAX\)\s*::(.*?)\]", text, re.DOTALL)
    assert block is not None
    assert re.findall(r'"(\S+) +(\S+)"', block.group(1)) == [(p.path, p.key) for p in _params.schema().parameters]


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

    def scalar(value) -> str:
        return "true" if value is True else "false" if value is False else str(value)

    def by_hand(entries: dict, indent: str) -> list[str]:
        out = []
        for key, value in entries.items():
            if isinstance(value, dict) and all(not isinstance(v, dict) for v in value.values()):
                out.append(f"{indent}{key}: {{{', '.join(f'{k}: {scalar(v)}' for k, v in value.items())}}}")
            elif isinstance(value, dict):
                out += [f"{indent}{key}:   # a group", *by_hand(value, indent + "   ")]
            else:
                out.append(f"{indent}{key}: {scalar(value)}   # {key}")
        return out

    # The same parameters, written by hand: flow mappings, quotes, comments and an extension block
    lines = ["# hand written", "extra_block: {some_extension_key: 1}"]
    for section, entries in raw.items():
        if section == "time":
            lines.append("time: {" + ", ".join(f"{k}: {v}" for k, v in entries.items()) + "}  # flow")
            continue
        if not isinstance(entries, dict):
            lines.append(f"{section}: {scalar(entries)}")
            continue
        if section == "input":
            entries = {k: f'"{v}"' if isinstance(v, str) else v for k, v in entries.items()}
        lines += [f"{section}:", *by_hand(entries, "    ")]
    shutil.rmtree(a)
    a, b = _run_pair(tmp_path, "\n".join(lines) + "\n")
    _assert_same_run(a, b)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("time:\n\ttstop: 1.0\n", "tab"),
        *MISPLACED,
        ("time:\n  tstop: 1.0\n    dt: 0.1\n", "same indentation"),
        ("time:\n  tstop:\n    deeper: 1\n", "same indentation"),
        ("time:\n  tstop: {deeper: 1}\n", "time.tstop takes a value"),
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


def test_migrate_rewrites_the_flat_layout(tmp_path: Path) -> None:
    """A param.yaml from before the sections had groups, and that of its external perturbers, move to the present layout."""
    from swiftest import migrate

    flat = (
        "time:\n  tstop: 3.0\n  dt: 0.1\nchecks:\n  chk_close: true\ncollisions:\n  collision_model: MERGE\n  encounter_save: BOTH\n"
        "physics:\n  tides: true\n  tide_model: CONSTANT_Q\n  yarkovsky: true\n  yarkovsky_schach: true\nextensions:\n  ringmoons:\n    nbins: 64\n"
    )
    child = tmp_path / "external_perturbers"
    child.mkdir()
    for simdir in (tmp_path, child):
        (simdir / "param.yaml").write_text(flat)
    with pytest.raises(ValueError, match="swiftest-migrate --param"):
        io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert migrate.main(["--param", "-q", str(tmp_path)]) == 0
    for simdir in (tmp_path, child):
        assert (simdir / "param.flat.yaml").read_text() == flat
        raw = yaml.safe_load((simdir / "param.yaml").read_text())
        assert raw["physics"] == {
            "collisions": {"model": "MERGE"},
            "tides": {"enabled": True, "model": "CONSTANT_Q"},
            "radiation": {"enabled": True, "sphere_bodies": {"yarkovsky": {"enabled": True}}},
        }
        assert raw["output"] == {"encounter_save": "BOTH"}
        assert raw["checks"] == {"close": True}
        assert raw["extensions"] == {"ringmoons": {"nbins": 64, "yarkovsky_schach": True}}
    # A file in the present layout is left alone
    assert migrate.main(["--param", "-q", str(tmp_path / "param.yaml")]) == 1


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
    assert written["extensions"] == {"ringmoons": {"nbins": 64, "yarkovsky_schach": False}}
    off = swiftest.Simulation(simdir=tmp_path / "off", integrator="symba", verbose=False)
    off.write_param(verbose=False)
    assert "extensions" not in yaml.safe_load((tmp_path / "off" / "param.yaml").read_text())


@pytest.mark.parametrize(
    ("changes", "written", "mesh"),
    [
        ({"FACET_RADIATION": False}, {"enabled": False}, False),
        ({"FACET_RADIATION": True}, {"enabled": True}, True),
        ({"YARKOVSKY": True, "FACET_RADIATION": False}, {"enabled": True, "mesh_bodies": {"enabled": False}}, False),
    ],
)
def test_radiation_master_switch(tmp_path: Path, changes: dict, written: dict, mesh: bool) -> None:
    """physics.radiation.enabled is on if any effect of radiation is, and meshes take part unless they are switched off."""
    param = {"RADIATION": False, "YARKOVSKY": False, "YORP": False, "BYORP": False, **changes}
    io.write_yaml_param(param, tmp_path / "param.yaml")
    raw = yaml.safe_load((tmp_path / "param.yaml").read_text())["physics"]["radiation"]
    assert {k: v for k, v in raw.items() if k != "sphere_bodies"} == written
    back = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert back["FACET_RADIATION"] is mesh
    assert {k: back[k] for k in param} == param
    # Switched off by hand, it turns off the effects, whose own switches are kept
    raw["enabled"] = False
    (tmp_path / "param.yaml").write_text(yaml.safe_dump({"physics": {"radiation": raw}}))
    back = io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert not any(_params.radiation_effect(back, key) for key in _params.RADIATION_SWITCHES)
    assert back["YARKOVSKY"] is changes.get("YARKOVSKY", False)


def test_radiation_argument(tmp_path: Path) -> None:
    """radiation=False keeps every effect off, through the file and back; radiation=True needs one that applies."""
    sim = swiftest.Simulation(
        simdir=tmp_path, integrator="whm", tstop=0.02, dt=0.01, yarkovsky=True, mesh_radiation=False, radiation=False, verbose=False
    )
    sim.add_solar_system_body(["Sun", "Jupiter"])  # without the thermal properties that the Yarkovsky effect needs
    sim.run()
    resolved = io.read_swiftest_param(tmp_path / "data.swiftest" / "param.resolved.in", {}, verbose=False)
    assert resolved["YARKOVSKY"] is False
    raw = yaml.safe_load((tmp_path / "param.yaml").read_text())["physics"]["radiation"]
    assert raw["enabled"] is False
    assert raw["sphere_bodies"]["yarkovsky"]["enabled"] is True
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert (back.param["RADIATION_ENABLED"], back.param["YARKOVSKY"], back.param["FACET_RADIATION"]) == (False, True, False)
    with pytest.warns(UserWarning, match="radiation=False keeps"):
        back.set_parameter(poynting_robertson=True)
    back.set_parameter(radiation=True)
    assert _params.radiation_effect(back.param, "RADIATION") is True

    old = swiftest.Simulation(simdir=tmp_path / "old", integrator="whm", tstop=0.02, dt=0.01, radiation=True, verbose=False)
    old.add_solar_system_body(["Sun", "Jupiter"])
    for write in (old.run, old.save):
        with pytest.raises(ValueError, match="poynting_robertson=True"):
            write()


def test_reading_a_run_without_radiation_leaves_it_available(tmp_path: Path) -> None:
    """A file whose effects are all off is not one with radiation=False: an effect can be switched on afterwards."""
    sim = swiftest.Simulation(simdir=tmp_path, integrator="whm", tstop=0.02, dt=0.01, verbose=False)
    sim.add_solar_system_body(["Sun", "Jupiter"])
    sim.save()
    assert yaml.safe_load((tmp_path / "param.yaml").read_text())["physics"]["radiation"]["enabled"] is False
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert "RADIATION_ENABLED" not in back.param
    assert back.param["FACET_RADIATION"] is False
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        back.set_parameter(poynting_robertson=True)
    assert _params.radiation_effect(back.param, "RADIATION") is True


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("facet_radiation", "mesh_radiation"),
        ("facet_view_rays", "mesh_view_rays"),
        ("minimum_fragment_mass", "fragment_min_mass"),
        ("nfrag_max", "fragment_max"),
    ],
)
def test_renamed_arguments_are_refused(tmp_path: Path, old: str, new: str) -> None:
    with pytest.raises(TypeError, match=f"{old} is now {new}"):
        swiftest.Simulation(simdir=tmp_path, verbose=False, **{old: 1})
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    with pytest.raises(TypeError, match=f"{old} is now {new}"):
        sim.set_parameter(**{old: 1})


def test_solver_honors_the_radiation_master_switch(tmp_path: Path) -> None:
    sim = _new_sim(tmp_path)
    sim.save()
    param = io.read_swiftest_param(tmp_path / "param.in", {}, verbose=False)
    io.write_yaml_param(param, tmp_path / "param.yaml")
    raw = yaml.safe_load((tmp_path / "param.yaml").read_text())
    raw["physics"]["radiation"]["sphere_bodies"]["yarkovsky"]["enabled"] = True
    raw["physics"]["radiation"]["enabled"] = False
    (tmp_path / "param.yaml").write_text(yaml.safe_dump(raw, default_flow_style=None, width=1000))
    _solver.run("whm", tmp_path / "param.yaml", tmp_path, "quiet")
    resolved = io.read_swiftest_param(tmp_path / "data.swiftest" / "param.resolved.in", {}, verbose=False)
    assert resolved["YARKOVSKY"] is False
    logged = yaml.safe_load((tmp_path / "swiftest.log").read_text().split("\n\n", 1)[0])
    assert logged["physics"]["radiation"] == {"enabled": False}


def test_yarkovsky_schach_is_a_ringmoons_setting(tmp_path: Path) -> None:
    with pytest.raises(TypeError, match=r"sim\.ringmoons\.set_parameter"):
        swiftest.Simulation(simdir=tmp_path, yarkovsky_schach=True, verbose=False)
    sim = swiftest.Simulation(
        simdir=tmp_path, integrator="symba", extensions={"ringmoons": {"yarkovsky_schach": True}}, verbose=False
    )
    assert sim.param["YARKOVSKY_SCHACH"] is True
    sim.write_param(verbose=False)
    raw = yaml.safe_load((tmp_path / "param.yaml").read_text())
    assert raw["extensions"]["ringmoons"]["yarkovsky_schach"] is True
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert back.param["YARKOVSKY_SCHACH"] is True
    back.remove_extension("ringmoons")
    assert not back.param.get("YARKOVSKY_SCHACH")
