"""Integration tests for the standalone executable, including its installed layout."""

import csv
import io
import json
import os
import subprocess
from pathlib import Path

import pyarrow as pa
import pytest
import yaml

from swiftest.cli import _resolve_binary_path
from swiftest.io import read_yaml_param

BODIES = '''name,Gmass,radius,x,y,z,vx,vy,vz
Sun,39.476926414,0.00465,0,0,0,0,0,0
Mars,1.27e-5,2.26e-5,1.524,0,0,0,5.09,0
"Test, ""one""",0,0,2,0,0,1,4.44,0
'''
PARAM = """algorithms: {integrator: whm, interaction_loops: triangular}
time: {t0: 0, tstop: 0.04, dt: 0.01, istep_out: 1}
units: {mu2kg: 1.988409870698051e30, du2m: 149597870700, tu2s: 31557600}
input: {in_type: ARROW, in_form: XV, nc_in: init_cond.swiftest}
output: {bin_out: data.swiftest, out_type: ARROW, out_form: XV}
"""


@pytest.fixture
def cli(tmp_path):
    exe = Path(os.environ.get("SWIFTEST_TEST_BINARY") or _resolve_binary_path("swiftest")).resolve()
    env = dict(os.environ, OMP_NUM_THREADS="1")
    if os.name != "nt":
        env["PATH"] = str(tmp_path)
    else:
        from swiftest._solver import environment

        env.update(environment(exe))

    def run(*args, error=False):
        result = subprocess.run([exe, *args], text=True, capture_output=True, cwd=tmp_path, env=env, timeout=30)
        if error:
            assert result.returncode > 0, result
            return result.stderr
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout

    (tmp_path / "bodies.csv").write_text(BODIES)
    (tmp_path / "param.yaml").write_text(PARAM)
    return run


def rows(text):
    return list(csv.DictReader(io.StringIO(text)))


def test_roundtrip(cli, tmp_path):
    cli("--init", "bodies.csv")
    assert [r["name"] for r in rows(cli("--list", "--input", "init_cond.swiftest"))] == ["Sun", "Mars", 'Test, "one"']
    cli("param.yaml", "quiet")
    cli("--follow", "Mars", "--output", "mars.csv")
    mars = rows((tmp_path / "mars.csv").read_text())
    assert [float(r["time"]) for r in mars] == pytest.approx([0, 0.01, 0.02, 0.03, 0.04])
    assert float(mars[0]["x"]) == 1.524
    assert float(mars[-1]["y"]) > 0.2
    assert rows(cli("--left"))[1] == mars[-1]
    assert len(rows(cli("--follow", 'Test, "one"', "--follow", "Mars"))) == 10
    assert "no body" in cli("--follow", "Unknown", "--output", "missing.csv", error=True)
    assert not (tmp_path / "missing.csv").exists()
    cli("--follow", "Sun", "--output", "mars.csv", error=True)
    assert rows((tmp_path / "mars.csv").read_text()) == mars


def test_units_and_errors(cli, tmp_path):
    cli("--init", "bodies.csv", "--units", "1", "1", "1", "--t0", "-2", "--output", "si")
    meta = json.loads((tmp_path / "si/metadata.json").read_text())
    assert meta["GU"] == pytest.approx(6.6743e-11)
    assert "unknown option" in cli("--input", "si", error=True)
    assert rows(cli("--left", "--input", "si"))[0]["time"] == "-2"
    cli("--init", "bodies.csv", "--output", "si", error=True)
    for bad in ("Sun,1", "Mars,nan", "Mars,-1", "Mars,"):
        (tmp_path / "bad.csv").write_text(BODIES.replace("Mars,1.27e-5", bad))
        assert "line 3" in cli("--init", "bad.csv", error=True)
        assert not (tmp_path / "init_cond.swiftest").exists()


def test_classic_migration(cli, tmp_path):
    cli("--init", "bodies.csv")
    original = "INTEGRATOR WHM\nTSTOP 0.02\nDT 0.01\nMU2KG 1.988409870698051e30\nDU2M 149597870700\nTU2S 31557600\nISTEP_OUT 1\n"
    (tmp_path / "classic.in").write_text(original)
    cli("--migrate", "--param", "classic.in")
    assert (tmp_path / "classic.in").read_text() == original
    cli("classic.yaml", "quiet")
    assert len(rows(cli("--follow", "Mars"))) == 3
    (tmp_path / "other.in").write_text(original + "RADIATION YES\nCHK_RMAX 50\nCHK_QMIN_RANGE 1.0 5.0\nFACET_VIEW_RAYS 64\n")
    cli("--migrate", "--param", "other.in")
    nested = yaml.safe_load((tmp_path / "other.yaml").read_text())
    expected = read_yaml_param(tmp_path / "other.yaml", {}, verbose=False)
    assert nested["checks"] == {"rmax": 50, "qmin_range": [1.0, 5.0]}
    assert nested["physics"]["radiation"]["mesh_bodies"] == {"view_rays": 64}
    assert expected["FACET_VIEW_RAYS"] == 64
    assert expected["CHK_QMIN_RANGE"] == "1.0 5.0"
    (tmp_path / "ring.in").write_text(original + "RINGMOONS YES\n")
    assert "swiftest-migrate" in cli("--migrate", "--param", "ring.in", error=True)
    assert not (tmp_path / "ring.yaml").exists()


def test_sharded_test_particles(cli, tmp_path):
    cli("--init", "bodies.csv")
    cli("param.yaml", "quiet")
    expected = rows(cli("--follow", 'Test, "one"'))
    data = tmp_path / "data.swiftest"
    # Split state batches independently from frame batches, as can happen after a restart.
    for src, dst, cols in [
        ("frames", "tp_frames", ["frame_id", "time", "ntp", "tp_offset"]),
        ("tp_states", "tp_states", None),
        ("bodies", "bodies_tp", None),
    ]:
        table = pa.ipc.open_stream(str(data / f"{src}.arrows")).read_all()
        if cols:
            table = table.select(cols)
        with pa.ipc.new_stream(str(data / f"{dst}.part_0001.arrows"), table.schema) as writer:
            writer.write_table(table, max_chunksize=2 if cols else 3)
    (data / "tp_states.arrows").unlink()
    assert rows(cli("--follow", 'Test, "one"')) == expected
    assert rows(cli("--left"))[-1] == expected[-1]


@pytest.mark.parametrize("omitted,remaining", [("Mars,", 'Test, "one"'), ('"Test,', "Mars")])
def test_empty_state_stream(cli, tmp_path, omitted, remaining):
    (tmp_path / "bodies.csv").write_text("\n".join(line for line in BODIES.splitlines() if not line.startswith(omitted)))
    cli("--init", "bodies.csv")
    assert [r["name"] for r in rows(cli("--left", "--input", "init_cond.swiftest"))] == ["Sun", remaining]


def test_discarded_particle(cli, tmp_path):
    # The tracer starts at 2 AU with 1 AU/yr outward velocity. It crosses
    # 2.015 AU on the second step. Have the solver write the actual discard
    # and subsequent empty particle batches, keeping both state streams in sync.
    (tmp_path / "param.yaml").write_text(PARAM.replace("istep_out: 1", "istep_out: 1, dump_cadence: 2") + "checks: {rmax: 2.015}\n")
    cli("--init", "bodies.csv")
    cli("param.yaml", "quiet")
    tracer = rows(cli("--follow", 'Test, "one"'))
    assert [float(r["time"]) for r in tracer] == pytest.approx([0, 0.01])
    final = rows(cli("--left"))
    assert [r["name"] for r in final] == ["Sun", "Mars"]
    assert float(final[0]["time"]) == pytest.approx(0.04)
