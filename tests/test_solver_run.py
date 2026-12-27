"""
Tests for running the solver: errors raise instead of being swallowed or silently worked around, non-ASCII paths, the
CLI wrapper's exit codes, and the domain of laplace_coefficient.
"""

from __future__ import annotations

import os
import shutil
import signal
import warnings
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import cli, core


def _small_sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=simdir, tstop=0.02, dt=0.01, istep_out=1, verbose=False, **kwargs)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, verbose=False)
    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5, verbose=False)
    return sim


def test_run_legacy_data_raises(tmp_path: Path):
    # R3: run() used to return without doing anything, warning only when verbose
    sim = _small_sim(tmp_path / "run")
    sim._codename = "Swifter"
    with pytest.raises(NotImplementedError, match="convert_legacy_simulation"):
        sim.run(verbose=False)


def test_ringmoons_symba_needs_min_gmfrag(tmp_path: Path):
    # R5: run() used to switch the integrator to ringmoons behind the user's back
    sim = swiftest.Simulation(
        simdir=tmp_path / "run", integrator="symba", extensions={"ringmoons": {"conversions": True}}, verbose=False
    )
    with pytest.raises(ValueError, match="minimum_fragment_gmass"):
        sim.run(verbose=False)
    assert sim.param["RINGMOONS_CONVERSIONS"] is True


def test_run_in_non_ascii_directory(tmp_path: Path):
    # R7: the parameter-file path was encoded as ASCII
    sim = _small_sim(tmp_path / "café ☄")
    sim.run(verbose=False)
    assert len(sim.frames) == 3


def test_accel_total_from_another_directory(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # R6: accel_total needed the caller to change into the simulation directory first
    sim = _small_sim(tmp_path / "ünïcode")
    sim.save()
    monkeypatch.chdir(tmp_path)
    ids, acc, _ = core.accel_total(sim.integrator, sim.simdir / sim.param_file, 4)
    assert len(ids) == 1
    np.testing.assert_allclose(np.linalg.norm(acc[0]), sim.GU * (1.0 + 3e-6), rtol=1e-7)  # G (M + m) / r**2
    assert Path.cwd() == tmp_path


@pytest.mark.parametrize("alpha", [1.0, 1.5, -0.1])
def test_laplace_coefficient_domain(alpha: float):
    # R8: returned inf or nan without complaint
    with pytest.raises(ValueError, match="alpha"):
        core.laplace_coefficient(alpha, 0.5, 1, 0)
    with pytest.raises(ValueError, match="derivative"):
        core.laplace_coefficient(0.5, 0.5, 1, -1)
    assert np.isfinite(core.laplace_coefficient(0.5, 0.5, 1, 0))


@pytest.mark.skipif(os.name == "nt", reason="POSIX wait statuses")
def test_cli_exit_code_from_wait_status():
    # R4: a solver killed by a signal used to look like success
    assert cli._exit_code(0) == 0
    assert cli._exit_code(3 << 8) == 3
    assert cli._exit_code(signal.SIGKILL) == 128 + signal.SIGKILL
    assert cli._exit_code(signal.SIGSEGV) == 128 + signal.SIGSEGV


def test_run_uses_a_subprocess_and_keeps_cwd(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # R1/G7: the solver runs as its own process in the simulation directory; the session's directory is left alone
    sim = _small_sim(tmp_path / "run")
    monkeypatch.chdir(tmp_path)
    called = []
    real_run = swiftest._solver.run
    monkeypatch.setattr(swiftest._solver, "run", lambda *a: called.append(a) or real_run(*a))
    sim.run(verbose=False)
    assert len(called) == 1
    assert Path.cwd() == tmp_path
    assert len(sim.frames) == 3


def test_run_in_process_on_request(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    sim = _small_sim(tmp_path / "run")
    monkeypatch.setattr(swiftest._solver, "run", lambda *a: pytest.fail("the subprocess runner was used"))
    sim.run(verbose=False, in_process=True)
    assert len(sim.frames) == 3


def test_solver_error_raises_with_log_tail(tmp_path: Path):
    # R1: a solver error used to end the Python session
    sim = _small_sim(tmp_path / "run")
    sim.write_param()
    sim.save()
    param = sim.simdir / sim.param_file
    shutil.rmtree(sim.simdir / sim.param["NC_IN"])  # the solver cannot read its initial conditions
    with pytest.raises(swiftest.SolverError) as excinfo:
        swiftest._solver.run(sim.integrator, param, sim.simdir, "quiet")
    assert excinfo.value.returncode != 0
    assert excinfo.value.log_tail
    assert excinfo.value.log_tail in str(excinfo.value)


def test_missing_param_file_is_an_error(tmp_path: Path):
    # The solver used to print "Error reading param file" and run its default parameters, taking no steps
    with pytest.raises(swiftest.SolverError, match="Error reading param") as excinfo:
        swiftest._solver.run("whm", tmp_path / "param.in", tmp_path, "quiet")
    assert excinfo.value.returncode != 0


def test_solver_error_keeps_windows_output_lines(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # The solver built with Intel Fortran on Windows ends its lines with CR LF. Reading the CR as a progress bar's
    # redraw used to blank every line, so an error raised with no message
    import subprocess
    import sys

    script = tmp_path / "fake_solver.py"
    script.write_text(
        "import sys\n"
        "sys.stdout.buffer.write(b'Error reading param file: param.yaml:2: a tab\\r\\n 50%\\r100%\\r\\n')\n"
        "sys.exit(1)\n"
    )
    real_popen = subprocess.Popen
    monkeypatch.setattr(
        swiftest._solver.subprocess, "Popen", lambda args, **kwargs: real_popen([sys.executable, str(script)], **kwargs)
    )
    monkeypatch.setattr(swiftest._solver, "executable", lambda: Path(sys.executable))
    with pytest.raises(swiftest.SolverError, match="param.yaml:2: a tab") as excinfo:
        swiftest._solver.run("whm", tmp_path / "param.in", tmp_path, "quiet")
    assert excinfo.value.log_tail.splitlines() == ["Error reading param file: param.yaml:2: a tab", "100%"]


def test_solver_error_message_names_the_signal():
    err = swiftest.SolverError(-signal.SIGSEGV, "")
    assert "SIGSEGV" in str(err)
    assert swiftest.SolverError(2, "last line").log_tail == "last line"


def test_missing_executable(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    monkeypatch.setattr(swiftest._solver, "_resolve_binary_path", lambda name: tmp_path / "no_such_solver")
    with pytest.raises(FileNotFoundError, match="in_process=True"):
        swiftest._solver.executable()


@pytest.mark.skipif(os.name == "nt", reason="POSIX signals")
def test_interrupt_stops_the_solver(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # R1: Ctrl-C reaches the solver, which stops; the interrupt is raised again
    import subprocess
    import sys

    script = tmp_path / "fake_solver.py"
    script.write_text("import time\nprint('started', flush=True)\ntime.sleep(60)\n")
    procs = []
    real_popen = subprocess.Popen

    def popen(args, **kwargs):
        proc = real_popen([sys.executable, str(script)], **kwargs)
        procs.append(proc)
        return proc

    def stream(proc, tail, echo, collector=None):
        assert proc.stdout is not None
        proc.stdout.readline()
        raise KeyboardInterrupt

    monkeypatch.setattr(swiftest._solver.subprocess, "Popen", popen)
    monkeypatch.setattr(swiftest._solver, "_stream", stream)
    monkeypatch.setattr(swiftest._solver, "executable", lambda: Path(sys.executable))
    with pytest.raises(KeyboardInterrupt):
        swiftest._solver.run("whm", tmp_path / "param.in", tmp_path, "quiet")
    assert procs[0].poll() is not None


def test_warning_collector_keeps_indented_lines():
    from swiftest._solver import _WarningCollector

    collector = _WarningCollector()
    for line in [
        "Time = 1.0",
        " Warning: the first one",
        "Warning: a second one, with",
        "   GR: T -> F",
        "   and an indented line",
        "Time = 2.0",
        "   not part of any warning",
        "SWIFTEST Warning:",
        "   from SyMBA",
    ]:
        collector.feed(line)
    assert collector.messages() == [
        "Warning: the first one",
        "Warning: a second one, with GR: T -> F and an indented line",
        "SWIFTEST Warning: from SyMBA",
    ]


def test_restart_with_changed_parameters_warns(tmp_path: Path):
    """A restart says which parameters differ from the run it continues; one that changes none says nothing."""
    sim = _small_sim(tmp_path)
    sim.run()
    tstop = float(sim.param["TSTOP"])
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter("always")
        sim.run(tstop=2 * tstop, restart_from=-1)
    assert not [w for w in record if issubclass(w.category, swiftest.SolverWarning)]

    sim.set_parameter(general_relativity=not sim.param["GR"])
    with pytest.warns(swiftest.SolverWarning, match=r"other parameters.*GR: [TF] -> [TF]") as record:
        sim.run(tstop=3 * tstop, restart_from=-1)
    assert len([w for w in record if issubclass(w.category, swiftest.SolverWarning)]) == 1
