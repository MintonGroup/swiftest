"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Reading the output of a run that is still going. The solver appends record batches to its streams as it writes its
frames, so a reader can find a stream that ends in a batch the solver is still writing, or a frame whose bodies are
not yet in the state streams. These tests cut the output of a finished run back to such states.
"""

import shutil
import warnings
from pathlib import Path

import numpy as np
import pytest

import swiftest

NFRAMES = 11


@pytest.fixture(scope="module")
def finished_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A short run with planets and test particles, each frame written as it is taken (one batch per frame)."""
    simdir = tmp_path_factory.mktemp("live") / "sim"
    sim = swiftest.Simulation(simdir=simdir, integrator="whm", tstop=1.0, dt=0.01, tstep_out=0.1, dump_cadence=1,
                              verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars"])
    sim.add_body(name=["Tp1", "Tp2"], a=[1.2, 1.4], e=[0.1, 0.05], inc=[1.0, 2.0], capom=[0, 10], omega=[0, 20],
                 capm=[0, 30])  # fmt: skip
    sim.run()
    return Path(sim.simdir)


def _copy(src: Path, dst: Path) -> Path:
    shutil.copytree(src, dst)
    return dst / "data.swiftest"


def _read(simdir: Path):
    return swiftest.Simulation(simdir=simdir, read_data=True, verbose=False).to_xarray("data")


def test_finished_run_reads_without_warnings(finished_run: Path) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ds = _read(finished_run)
    assert ds.time.size == NFRAMES


@pytest.mark.parametrize("stream", ["frames.arrows", "pl_states.arrows", "tp_states.arrows"])
def test_incomplete_last_batch_is_left_out(finished_run: Path, tmp_path: Path, stream: str) -> None:
    """
    A stream that ends partway through its last batch is read up to that batch. The last frame then lacks its frame
    row or its bodies, so it is left out, and the frames before it are as the finished run has them.
    """
    full = _read(finished_run)
    ddir = _copy(finished_run, tmp_path / "sim")
    path = ddir / stream
    size = path.stat().st_size
    with path.open("r+b") as fh:
        fh.truncate(size - 40)
    with pytest.warns(UserWarning, match="incomplete record batch"):
        ds = _read(tmp_path / "sim")
    assert ds.time.size == NFRAMES - 1
    np.testing.assert_array_equal(ds.time.values, full.time.values[:-1])
    np.testing.assert_array_equal(ds.rh.values, full.rh.isel(time=slice(0, -1)).values)


def test_frames_ahead_of_bodies_are_left_out(finished_run: Path, tmp_path: Path) -> None:
    """A frame row whose bodies are not yet written, at a whole batch boundary, is left out with a warning."""
    import pyarrow as pa
    import pyarrow.ipc as pa_ipc

    full = _read(finished_run)
    ddir = _copy(finished_run, tmp_path / "sim")
    path = ddir / "tp_states.arrows"
    with pa.OSFile(str(path), "rb") as fh:
        reader = pa_ipc.open_stream(fh)
        batches = list(reader)
        schema = reader.schema
    with pa.OSFile(str(path), "wb") as fh, pa_ipc.new_stream(fh, schema) as writer:
        for batch in batches[:-3]:
            writer.write_batch(batch)
    with pytest.warns(UserWarning, match="3 of 11 frames are left out"):
        ds = _read(tmp_path / "sim")
    np.testing.assert_array_equal(ds.time.values, full.time.values[:-3])
