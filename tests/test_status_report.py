"""The run's status report in swiftest.log: a table with one row per frame, its columns named for what they count."""

from pathlib import Path

import numpy as np
import pytest
import yaml

import swiftest


def _table(log: Path) -> tuple[list[str], list[list[str]]]:
    """The header and rows of the status table in a log (the header is repeated every 40 rows)."""
    header, rows = None, []
    for line in log.read_text().splitlines():
        fields = line.split()
        if line.lstrip().startswith("time ("):
            header = ["time"] + fields[2:]
        elif header is not None and len(fields) == len(header) and fields[1].endswith("%"):
            rows.append(fields)
    return header, rows


@pytest.mark.parametrize("integrator", ["whm", "symba"])
def test_status_table(tmp_path, integrator):
    """One row per frame, the last not repeated, with pl, tp (and plm in SyMBA) and the conservation errors."""
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator=integrator,
        tstop=1.0,
        dt=0.01,
        tstep_out=0.25,
        compute_conservation_values=True,
        verbose=False,
    )
    sim.add_solar_system_body(["Sun", "Jupiter", "Saturn"])
    sim.add_body(name="tp1", a=5.5, e=0.05, inc=1.0)
    sim.run()

    header, rows = _table(tmp_path / "swiftest.log")
    counts = ["pl", "plm", "tp"] if integrator == "symba" else ["pl", "tp"]
    assert header == ["time", "done", *counts, "dE_num/|E0|", "dE_mod/|E0|", "dL/L0", "dM/M0", "wall/step", "elapsed", "ETA"]
    assert [float(row[0]) for row in rows] == pytest.approx([0.0, 0.25, 0.5, 0.75, 1.0])
    assert rows[-1][1] == "100.0%"
    assert all(row[header.index("pl")] == "2" and row[header.index("tp")] == "1" for row in rows)
    # Nothing in this run is a modeled source or sink of energy, so all of the change is numerical error
    assert all(float(row[header.index("dE_mod/|E0|")]) == 0.0 for row in rows)
    assert any(float(row[header.index("dE_num/|E0|")]) != 0.0 for row in rows[1:])


def test_status_table_addon_counts(tmp_path):
    """An add-on's counts (Ringmoons' seeds) follow the system's own."""
    from test_ringmoons import DT, _spawning_ring_sim

    sim = _spawning_ring_sim(tmp_path, 8 * DT)
    sim.run()

    header, rows = _table(tmp_path / "swiftest.log")
    assert header[2:6] == ["pl", "plm", "tp", "seeds"]
    assert len(rows) == 5
    assert int(rows[0][header.index("seeds")]) == 0
    assert int(rows[-1][header.index("seeds")]) > 0


def test_status_table_external_perturbers(tmp_path):
    """
    An external perturber simulation writes its own table, with the wall time of its steps but no elapsed time or ETA.
    It reports with the main simulation's frames, at most once per step of its own, a step or less ahead of them.
    """
    from test_external_perturbers import _make_simulation

    sim = _make_simulation(tmp_path, tstop=120.0)
    sim.set_parameter(tstep_out=30.0, verbose=False)
    sim.run()

    header, main = _table(tmp_path / "swiftest.log")
    assert header[-2:] == ["elapsed", "ETA"]
    # The perturbers' field is a modeled source of energy, much larger than the numerical error (#288)
    dE_num = np.array([float(row[header.index("dE_num/|E0|")]) for row in main])
    dE_mod = np.array([float(row[header.index("dE_mod/|E0|")]) for row in main])
    assert np.max(np.abs(dE_mod)) > 100 * np.max(np.abs(dE_num))
    tmain = [float(row[0]) for row in main]
    assert tmain == pytest.approx([0.0, 30.0, 60.0, 90.0, 120.0])

    header, rows = _table(tmp_path / "external_perturbers" / "swiftest.log")
    assert header == ["time", "done", "pl", "tp", "dE_num/|E0|", "dE_mod/|E0|", "dL/L0", "dM/M0", "wall/step"]
    # The child steps 34.348 days at a time. The main frame at 30 days comes before its second step, so it has no child
    # report; each of the others has one, from the child's first step at or after it
    dtc = 34.348
    assert [float(row[0]) for row in rows] == pytest.approx([dtc, 2 * dtc, 3 * dtc, 4 * dtc], rel=1e-4)


def _log_without_timing(path: Path) -> list[str]:
    """The lines of a log with the wall-clock times taken out, which differ from run to run."""
    import re

    lines = []
    for line in path.read_text().splitlines():
        line = re.sub(
            r"(Effective thread team cost =|Serial pair interaction cost =|Total wall time:|Wall time of the steps:).*",
            r"\1",
            line,
        )
        fields = line.split()
        if len(fields) > 2 and fields[1].endswith("%"):
            # A table row: the main table ends with wall/step, elapsed and ETA, an external perturber's with wall/step
            line = " ".join(fields[:-3] if len(fields) >= 10 else fields[:-1])
        lines.append(line)
    return lines


def test_log_is_the_same_for_every_display_style(tmp_path):
    """swiftest.log, the main one and the external perturber simulation's, does not depend on what the terminal shows."""
    import shutil
    import subprocess
    import sys

    from test_external_perturbers import _make_simulation

    base = tmp_path / "base"
    sim = _make_simulation(base, tstop=120.0)
    sim.set_parameter(tstep_out=30.0, verbose=False)
    sim.save()

    logs = {}
    for style in ("CLASSIC", "PROGRESS", "QUIET", "COMPACT"):
        simdir = tmp_path / style
        shutil.copytree(base, simdir)
        code = f"from swiftest.core import driver; driver('whm', 'param.yaml', '{style}')"
        result = subprocess.run([sys.executable, "-c", code], cwd=simdir, capture_output=True, text=True, timeout=600)
        assert result.returncode == 0, result.stdout + result.stderr
        logs[style] = [_log_without_timing(simdir / f) for f in ("swiftest.log", "external_perturbers/swiftest.log")]
        if style == "CLASSIC":
            assert "--- step 0 of" in result.stdout
    assert all(logs[style] == logs["CLASSIC"] for style in logs)
    header, rows = _table(tmp_path / "CLASSIC" / "swiftest.log")
    assert len(rows) == 5


def _log_params(log: Path) -> dict:
    """The parameter file recorded at the top of a log."""
    header = log.read_text().split("\n\n", 1)[0]
    assert header.startswith("# Swiftest parameters in use, from param")
    return yaml.safe_load(header)


@pytest.mark.parametrize("param_file", ["param.yaml", "param.in"])
@pytest.mark.parametrize(
    ("integrator", "features", "shown", "hidden"),
    [
        (
            "whm",
            {},
            {
                "gr": True,
                "extra_force": False,
                "rotation": {"enabled": True, "rigid": False},
                "tides": {"enabled": False},
                "radiation": {"enabled": False},
            },
            ["COLLISION_MODEL", "TIDE_MODEL", "GMTINY", "ENCOUNTER_CHECK_PLPL", "YARKOVSKY", "ENCOUNTER_SAVE"],
        ),
        (
            "symba",
            {"tides": True, "general_relativity": False},
            {"gr": False, "tides": {"enabled": True, "model": "CONSTANT_TIME_LAG"}, "radiation": {"enabled": False}},
            ["YARKOVSKY", "YARKOVSKY_MODEL", "RADIATION", "YORP", "COARRAY"],
        ),
    ],
)
@pytest.mark.filterwarnings("ignore:The classic parameter file:FutureWarning")
def test_log_records_the_parameters_in_use(tmp_path, integrator, features, shown, hidden, param_file):
    """
    The log records the parameter file as nested YAML, from either form of the file, with the features that are
    off shown as off, without their settings; param.resolved.in, which a restart compares against, keeps every parameter.
    """
    sim = swiftest.Simulation(
        simdir=tmp_path, param_file=param_file, integrator=integrator, tstop=0.02, dt=0.01, **features, verbose=False
    )
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, 1.0], Ip=[0.07] * 3)
    sim.add_body(name="Jup", a=5.2, e=0.05, inc=1.0, mass=1e-3, radius=4.7e-4, rot=[0, 0, 1.0], Ip=[0.25] * 3)
    sim.run()

    logged = _log_params(tmp_path / "swiftest.log")
    resolved = swiftest.io.read_swiftest_param(tmp_path / "data.swiftest" / "param.resolved.in", {}, verbose=False)
    assert logged["time"]["tstop"] == 0.02
    assert logged["track_energy_and_momentum"] is True
    assert {k: logged["physics"].get(k) for k in shown} == shown
    assert ("gmtiny" in logged["physics"]) == (integrator == "symba")
    # What is recorded is a parameter file in the present layout
    (tmp_path / "logged.yaml").write_text(yaml.safe_dump(logged))
    logged_keys = swiftest.io.read_yaml_param(tmp_path / "logged.yaml", {}, verbose=False)
    given = (
        swiftest.io.read_swiftest_param(tmp_path / param_file, {}, verbose=False)
        if param_file == "param.in"
        else (swiftest.io.read_yaml_param(tmp_path / param_file, {}, verbose=False))
    )
    for key, value in logged_keys.items():
        if key == "FACET_RADIATION":
            continue  # follows from the master switch of radiation
        assert np.all(value == given[key]), key
    for key in hidden:
        assert key not in logged_keys, key
        assert key in resolved, key
