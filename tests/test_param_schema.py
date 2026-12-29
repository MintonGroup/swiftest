"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The parameter schema (swiftest/parameters.yaml, G3, G10, IO5): it agrees with the Fortran reader and is the source of
the Python frontend's parameter maps, defaults, type lists and units.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import _params, io, units

READER = Path(__file__).resolve().parents[1] / "src" / "swiftest" / "swiftest_io.f90"


def _fortran_reader_keys() -> set[str]:
    """The keys of the `select case (param_name)` block of swiftest_io_param_reader."""
    lines = READER.read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if "module subroutine swiftest_io_param_reader" in line)
    block = next(i for i in range(start, len(lines)) if re.search(r"select\s+case\s*\(\s*param_name\s*\)", lines[i]))
    keys: set[str] = set()
    depth = 0
    for line in lines[block:]:
        code = line.split("!", 1)[0]
        if re.search(r"\bselect\s+case\b", code, re.IGNORECASE):
            depth += 1
        elif re.search(r"\bend\s*select\b", code, re.IGNORECASE):
            depth -= 1
            if depth == 0:
                break
        elif depth == 1 and re.match(r"\s*case\s*\(", code, re.IGNORECASE):
            keys.update(re.findall(r'"([A-Z0-9_]+)"', code))
    return keys


@pytest.mark.skipif(not READER.is_file(), reason="needs the Fortran sources")
def test_schema_matches_the_fortran_reader() -> None:
    fortran = _fortran_reader_keys()
    schema = set(_params.schema().by_key)
    assert fortran, "found no keys in the Fortran reader"
    assert schema - fortran == set(), "keys in parameters.yaml that the Fortran reader does not know"
    assert fortran - schema == set(), "keys the Fortran reader knows that parameters.yaml lacks"


def test_new_simulation_starts_from_the_schema_defaults(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    schema = _params.schema()
    assert set(sim.param) - {"! VERSION"} <= set(schema.by_key)
    for key, value in schema.param_defaults().items():
        assert sim.param[key] == value, key
    assert sim.param["CHK_RMIN"] == pytest.approx(swiftest.constants.RSun / swiftest.constants.AU2M)


def test_one_argument_per_key() -> None:
    schema = _params.schema()
    mapping = schema.key_to_argument()
    assert len(set(mapping.values())) == len(mapping)
    assert "OUT_STAT" not in mapping and mapping["RESTART"] == "restart"
    for p in schema.parameters:
        if p.internal or p.run_state or p.retired:
            assert p.argument is None, p.key


def test_python_tables_come_from_the_schema() -> None:
    schema = _params.schema()
    # The core's parameter units are the schema's; the extensions add theirs (their keys carry their prefixes)
    core = {key: expression for key, expression in units.PARAM_UNITS.items() if key in schema.by_key}
    assert core == schema.units()
    assert set(io.bool_param) == {p.key for p in schema.parameters if p.type == "bool"}
    assert set(io.upper_str_param) == {p.key for p in schema.parameters if p.type == "choice"}
    assert "COEFFICIENT_OF_RESTITUTION" in io.newfeaturelist and "TSTOP" not in io.newfeaturelist


def test_every_argument_is_accepted(tmp_path: Path, recwarn: pytest.WarningsRecorder) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    sim.set_parameter(radiation=False, eject=5000.0)
    assert not [w for w in recwarn if "Unrecognized" in str(w.message) or "unexpected keyword" in str(w.message)]


def test_defaults_survive_the_parameter_file(tmp_path: Path) -> None:
    param = _params.schema().param_defaults()
    param["CHK_RMIN"] = 0.005
    param["SEED"] = np.array([1, 2, 3], dtype=np.int64)
    io.write_labeled_param(param, tmp_path / "param.in")
    back = io.read_swiftest_param(tmp_path / "param.in", {})
    for key, value in param.items():
        if key == "SEED":
            np.testing.assert_array_equal(back[key], value)
        elif key in ("YORP_FILE", "BYORP_FILE", "TIDE_PAIRS_FILE"):  # an empty value is not written
            assert key not in back
        elif key == "CHK_QMIN_RANGE":
            assert [float(v) for v in back[key].split()] == [float(v) for v in value.split()]
        else:
            assert back[key] == value, key


def test_schema_rejects_inconsistent_entries() -> None:
    p = _params.Parameter(key="X", argument="x", type="choice", path="time.x", description="", choices=("A",), default="B")
    with pytest.raises(ValueError, match="not one of its choices"):
        _params._check((p,), (), {"time": ""})
    q = _params.Parameter(key="X", argument="y", type="float", path="time.y", description="")
    with pytest.raises(ValueError, match="repeats keys"):
        _params._check((q, q), (), {"time": ""})


SETTERS = [
    "__init__",
    "set_parameter",
    "set_feature",
    "set_simulation_time",
    "set_init_cond_files",
    "set_output_files",
    "set_distance_range",
    "set_integrator",
    "set_unit_system",
]


@pytest.mark.parametrize("method", SETTERS)
def test_documented_defaults_match_the_schema(method: str) -> None:
    import inspect

    doc = inspect.getdoc(getattr(swiftest.Simulation, method)) or ""
    schema = _params.schema()
    for match in re.finditer(r"^(\w+) : .*?, default (\S+)$", doc, re.MULTILINE):
        p = schema.by_argument.get(match.group(1))
        if p is None or p.default is None:
            continue
        text = match.group(2).rstrip(".")
        if isinstance(p.default, bool):
            assert text == str(p.default), match.group(0)
        elif isinstance(p.default, str):
            assert text.strip("\"'") == p.default, match.group(0)
        else:
            try:
                documented = float(text)
            except ValueError:
                continue  # a description rather than a value
            assert documented == pytest.approx(float(p.default)), match.group(0)


def test_reference_lists_every_key() -> None:
    text = _params.reference_rst()
    for p in _params.schema().parameters:
        assert f"``{p.key}``" in text, p.key
        assert f"``{p.path.split('.', 1)[-1]}``" in text, p.path
    for a in _params.schema().arguments:
        assert f"``{a.argument}``" in text, a.argument
