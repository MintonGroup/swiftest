"""
Tests for reading and writing parameter and initial-condition files: arguments are honored, writing a file never changes
the simulation's state or the caller's dictionary, and unsupported requests raise instead of doing nothing.
"""

from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

import pytest

import swiftest

LEGACY_FIXTURES = Path(__file__).resolve().parent / "fixtures" / "legacy_validation"


@pytest.fixture
def sim(tmp_path: Path) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, istep_out=10, verbose=False)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005)
    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5)
    return sim


def test_read_init_cond_uses_its_argument(sim: swiftest.Simulation) -> None:
    moved = sim.simdir / "other.swiftest"
    shutil.move(sim.simdir / sim.param["NC_IN"], moved)
    sim.read_init_cond(init_cond_file_name="other.swiftest")
    assert "P" in sim.init_cond.name.values
    sim.read_init_cond(init_cond_file_name=moved)  # absolute paths are used as given


def test_read_init_cond_ascii_raises(sim: swiftest.Simulation) -> None:
    with pytest.raises(NotImplementedError, match="ASCII"):
        sim.read_init_cond(init_cond_file_type="ASCII")


def test_read_methods_return_none(sim: swiftest.Simulation) -> None:
    assert sim.read_param() is None
    assert sim.read_init_cond() is None


def test_write_param_leaves_state_alone(sim: swiftest.Simulation) -> None:
    before = dict(sim.param)
    sim.write_param()
    assert sim.param == before
    custom = dict(sim.param)
    custom_before = dict(custom)
    sim.write_param(param=custom, param_file="custom.in")
    assert custom == custom_before


def test_write_param_unknown_codename_raises(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="Did you mean 'Swifter'"):
        sim.write_param(codename="Swiftr")


def test_save_writes_the_param_it_was_given(sim: swiftest.Simulation) -> None:
    custom = dict(sim.param)
    custom["TSTOP"] = 999.0
    custom_before = dict(custom)
    sim.save(param=custom)
    assert custom == custom_before
    text = (sim.simdir / sim.param_file).read_text()
    assert any(line.split()[:2] == ["TSTOP", "999.0"] for line in text.splitlines())
    assert sim.param["TSTOP"] == 1.0


def test_save_unsupported_codename_raises_before_changing_anything(sim: swiftest.Simulation) -> None:
    init_cond = sim.init_cond
    with pytest.raises(NotImplementedError, match="Swift"):
        sim.save(codename="Swift")
    with pytest.raises(ValueError, match="code name"):
        sim.save(codename="Mercury")
    assert sim.init_cond is init_cond


@pytest.mark.parametrize(
    "kwargs, error, match",
    [
        ({"newcodename": "Swiftest"}, ValueError, "already in Swiftest"),
        ({"newcodename": "Mercury"}, ValueError, "code name"),
        ({"newcodename": "Swifter"}, NotImplementedError, "Swiftest to Swifter"),
        ({"newcodename": "Swifter", "cb_nmae": "Sun"}, TypeError, "did you mean 'cb_name'"),
    ],
)
def test_convert_refusals_raise(sim: swiftest.Simulation, kwargs: dict, error: type, match: str) -> None:
    before = dict(sim.param)
    with pytest.raises(error, match=match):
        sim.convert(**kwargs)
    assert sim.param == before


def test_convert_conversion_questions_deprecated() -> None:
    src = LEGACY_FIXTURES / "whm_discards" / "swifter"
    with tempfile.TemporaryDirectory() as tmpdir:
        work = Path(tmpdir) / "legacy"
        shutil.copytree(src, work)
        with swiftest.Simulation(simdir=work, integrator="whm", read_param=True, verbose=False) as sim:
            with pytest.warns(DeprecationWarning, match=r"convert\(cb_name=\.\.\.\)"):
                param = sim.convert(output_dir=Path(tmpdir) / "modern", conversion_questions={"CNAME": "Sol"}, verbose=False)
            assert sim.codename == "Swiftest"
            assert param == sim.param and param is not sim.param
            assert sim.init_cond.name.values[0] == "Sol"
