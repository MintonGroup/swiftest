"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Choosing when the buffered output frames are written to disk: dump_cadence, as the user sets it, or, unset, the
wall-clock interval dump_interval. That the frames written do not depend on it is tested in
test_dump_cadence_invariance.py.
"""

from pathlib import Path

import numpy as np
import pytest

import swiftest


def test_defaults(tmp_path: Path) -> None:
    """New simulations leave dump_cadence unset, so the solver writes on the wall-clock interval."""
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, verbose=False)
    assert "DUMP_CADENCE" not in sim.param
    assert sim.param["DUMP_INTERVAL"] == 60.0
    sim.write_param()
    text = (tmp_path / "param.yaml").read_text()
    assert "dump_cadence" not in text
    assert "dump_interval: 60.0" in text


@pytest.mark.parametrize("dump_cadence", [0, 1, 5])
def test_dump_cadence_round_trips(tmp_path: Path, dump_cadence: int) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, dump_cadence=dump_cadence, verbose=False)
    sim.write_param()
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert back.param["DUMP_CADENCE"] == dump_cadence


def test_dump_interval_round_trips(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, dump_interval=2.5, verbose=False)
    sim.write_param()
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert back.param["DUMP_INTERVAL"] == 2.5
    assert "DUMP_CADENCE" not in back.param


def _system(simdir: Path, tstop: float) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=simdir, integrator="whm", tstop=tstop, dt=0.01, istep_out=10, dump_interval=1e-3,
                              seed=1, verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars", "Jupiter"])
    rng = np.random.default_rng(3)
    sim.add_body(name=[f"tp{i}" for i in range(20)], a=rng.uniform(0.5, 3.0, 20), e=rng.uniform(0, 0.2, 20),
                 inc=rng.uniform(0, 10, 20), capom=rng.uniform(0, 360, 20), omega=rng.uniform(0, 360, 20),
                 capm=rng.uniform(0, 360, 20))  # fmt: skip
    return sim


def test_restart_after_timed_writes(tmp_path: Path) -> None:
    """A run stopped after frames written on the wall-clock interval and restarted matches one that ran through."""
    full = _system(tmp_path / "full", 20.0)
    full.run()
    part = _system(tmp_path / "part", 10.0)
    part.run()
    restarted = swiftest.Simulation(simdir=tmp_path / "part", read_data=True, verbose=False)
    restarted.run(tstop=20.0, restart=True)
    np.testing.assert_array_equal(restarted.to_xarray("data").rh.values, full.to_xarray("data").rh.values)
