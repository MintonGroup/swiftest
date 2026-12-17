"""
Tests for running the solver: errors raise instead of being swallowed or silently worked around, non-ASCII paths, the
CLI wrapper's exit codes, and the domain of laplace_coefficient.
"""

from __future__ import annotations

import os
import signal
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
    sim = swiftest.Simulation(simdir=tmp_path / "run", integrator="ringmoons-symba", verbose=False)
    with pytest.raises(ValueError, match="minimum_fragment_gmass"):
        sim.run(verbose=False)
    assert sim.integrator == "ringmoons-symba"


def test_run_in_non_ascii_directory(tmp_path: Path):
    # R7: the parameter-file path was encoded as ASCII
    sim = _small_sim(tmp_path / "café ☄")
    sim.run(verbose=False)
    assert len(sim.frames) == 3


def test_accel_total_from_another_directory(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    # R6: accel_total needed the caller to change into the simulation directory first
    sim = _small_sim(tmp_path / "ünïcode")
    sim.write_param()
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
