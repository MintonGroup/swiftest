"""
Tests for the guards that keep Swiftest from deleting or overwriting files it does not own, and for atomic writes.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import swiftest
from swiftest import _fsutil, migrate
from swiftest import arrow_data as ad


def _small_sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=simdir, tstop=0.1, dt=0.01, verbose=False, **kwargs)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, verbose=False)
    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5, verbose=False)
    sim.save()
    return sim


# ---------------------------------------------------------------------------------------------------------------------
# _fsutil
# ---------------------------------------------------------------------------------------------------------------------


def test_atomic_open_keeps_old_file_on_error(tmp_path: Path):
    path = tmp_path / "param.in"
    path.write_text("old\n")
    with pytest.raises(RuntimeError), _fsutil.atomic_open(path) as f:
        f.write("half written")
        raise RuntimeError("interrupted")
    assert path.read_text() == "old\n"
    assert [p.name for p in tmp_path.iterdir()] == ["param.in"]
    _fsutil.atomic_write_text(path, "new\n")
    assert path.read_text() == "new\n"


def test_replace_dir_swaps_and_restores(tmp_path: Path):
    target = tmp_path / "init_cond.swiftest"
    target.mkdir()
    (target / "metadata.json").write_text("old")
    staging = _fsutil.staging_dir_for(target)
    (staging / "metadata.json").write_text("new")
    _fsutil.replace_dir(staging, target)
    assert (target / "metadata.json").read_text() == "new"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["init_cond.swiftest"]

    # A staging directory that does not exist cannot be renamed: the old target must come back
    with pytest.raises(FileNotFoundError):
        _fsutil.replace_dir(tmp_path / "missing", target)
    assert (target / "metadata.json").read_text() == "new"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["init_cond.swiftest"]


@pytest.mark.parametrize("bad", ["", " ", ".", "..", "../data.swiftest", "a/../b", "/abs/data.swiftest"])
def test_validate_relative_name_rejects(bad: str):
    with pytest.raises(ValueError, match="relative name"):
        _fsutil.validate_relative_name(bad, "init_cond_file_name")


@pytest.mark.parametrize("good", ["init_cond.swiftest", "runs/data.swiftest", "./data.swiftest"])
def test_validate_relative_name_accepts(good: str):
    assert _fsutil.validate_relative_name(good, "x") == good


def test_check_removable_dir(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    work = tmp_path / "work"
    (work / "sim").mkdir(parents=True)
    monkeypatch.chdir(work)
    for bad in (work, tmp_path, Path(), Path(work.anchor)):
        with pytest.raises(ValueError, match="Refusing to delete"):
            _fsutil.check_removable_dir(bad)
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("USERPROFILE", str(tmp_path / "home"))  # Path.home() reads this on Windows
    (tmp_path / "home").mkdir()
    with pytest.raises(ValueError, match="home directory"):
        _fsutil.check_removable_dir(tmp_path / "home")
    assert _fsutil.check_removable_dir(work / "sim") == (work / "sim").resolve()


# ---------------------------------------------------------------------------------------------------------------------
# Simulation.clean (L1, L2) and the simdir setter (L3)
# ---------------------------------------------------------------------------------------------------------------------


def test_clean_deep_refuses_working_directory(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    monkeypatch.chdir(tmp_path)
    keep = tmp_path / "notes.txt"
    keep.write_text("mine")
    with pytest.raises(ValueError, match="current working directory"):
        swiftest.Simulation(simdir=".", clean=True, verbose=False)
    assert keep.read_text() == "mine"


def test_clean_deep_keeps_files_swiftest_did_not_write(tmp_path: Path):
    simdir = tmp_path / "run"
    sim = _small_sim(simdir)
    sim.save()
    (simdir / "param.00000000000000000002.in").write_text("snapshot")
    (simdir / "swiftest.log").write_text("log")
    (simdir / "yorp_table.txt").write_text("user input")
    assert (simdir / "init_cond.swiftest").is_dir()

    with pytest.warns(UserWarning, match="yorp_table.txt"):
        sim.clean(deep=True)
    assert sorted(p.name for p in simdir.iterdir()) == ["yorp_table.txt"]

    (simdir / "yorp_table.txt").unlink()
    sim = _small_sim(simdir)
    sim.clean(deep=True)
    assert not simdir.exists()


def test_clean_is_not_recursive(tmp_path: Path):
    simdir = tmp_path / "run"
    sim = _small_sim(simdir)
    (simdir / "param.00000000000000000002.in").write_text("snapshot")
    nested = simdir / "other_run"
    nested.mkdir()
    (nested / "param.00000000000000000002.in").write_text("another run's snapshot")
    sim.clean()
    assert not (simdir / "param.00000000000000000002.in").exists()
    assert (nested / "param.00000000000000000002.in").exists()


def test_simdir_that_is_a_file(tmp_path: Path):
    afile = tmp_path / "afile"
    afile.write_text("x")
    with pytest.raises(NotADirectoryError, match="a file of that name exists"):
        swiftest.Simulation(simdir=afile, verbose=False)


# ---------------------------------------------------------------------------------------------------------------------
# Initial-condition and output names, and the Arrow writer (AR1)
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("name", [".", "..", "/abs/ic.swiftest"])
def test_init_cond_and_output_names_validated(tmp_path: Path, name: str):
    sim = swiftest.Simulation(simdir=tmp_path / "run", verbose=False)
    with pytest.raises(ValueError, match="relative name"):
        sim.set_parameter(init_cond_file_name=name)
    with pytest.raises(ValueError, match="relative name"):
        sim.set_parameter(output_file_name=name)


def test_external_perturbers_simdir_validated(tmp_path: Path):
    sim = _small_sim(tmp_path / "run")
    for bad in (".", "..", "init_cond.swiftest"):
        with pytest.raises(ValueError, match="external perturbers"):
            sim.add_external_perturbers(name="Jupiter", simdir=bad)
    assert (tmp_path / "run" / "init_cond.swiftest" / "metadata.json").is_file()


def test_arrow_writer_refuses_foreign_directory(tmp_path: Path):
    sim = _small_sim(tmp_path / "run")
    foreign = tmp_path / "foreign"
    foreign.mkdir()
    (foreign / "thesis.tex").write_text("precious")
    with pytest.raises(FileExistsError, match="not a Swiftest Arrow dataset"):
        ad.write_arrow_init_cond(sim.init_cond, sim.param, foreign, verbose=False)
    assert (foreign / "thesis.tex").read_text() == "precious"

    afile = tmp_path / "afile"
    afile.write_text("x")
    with pytest.raises(FileExistsError, match="a file of that name exists"):
        ad.write_arrow_init_cond(sim.init_cond, sim.param, afile, verbose=False)
    assert afile.read_text() == "x"


def test_arrow_writer_failure_keeps_previous_initial_conditions(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    sim = _small_sim(tmp_path / "run")
    icdir = tmp_path / "run" / "init_cond.swiftest"
    before = {p.name: p.read_bytes() for p in icdir.iterdir()}

    def fail(out_path, *args, **kwargs):
        (out_path / "frames.arrows").write_bytes(b"partial")
        raise RuntimeError("write failed")

    monkeypatch.setattr(ad, "_write_arrow_init_cond_into", fail)
    with pytest.raises(RuntimeError, match="write failed"):
        ad.write_arrow_init_cond(sim.init_cond, sim.param, icdir, verbose=False)
    assert {p.name: p.read_bytes() for p in icdir.iterdir()} == before
    assert sorted(p.name for p in icdir.parent.iterdir() if p.name.startswith(".")) == []


# ---------------------------------------------------------------------------------------------------------------------
# Migration (MG1)
# ---------------------------------------------------------------------------------------------------------------------


def test_remove_legacy_requires_verify(tmp_path: Path):
    with pytest.raises(ValueError, match="requires verify=True"):
        migrate.migrate_simulation(tmp_path, remove_legacy=True, verify=False, verbose=False)
    with pytest.raises(SystemExit) as exc:
        migrate.main(["--remove-legacy", "--no-verify", str(tmp_path)])
    assert exc.value.code == 2
