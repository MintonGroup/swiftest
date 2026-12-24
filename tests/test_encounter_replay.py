# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
"""Tests for Simulation.replay_encounter: a run saved with closest approaches only is replayed in detail from its output."""

from __future__ import annotations

import warnings
from pathlib import Path

import awkward as ak
import numpy as np
import pytest

import swiftest

GM_SUN = 2.959122082855911e-4


def _encounter_run(simdir: Path) -> swiftest.Simulation:
    """
    Sun, Jupiter and Saturn, with two test particles that hit Jupiter and two that pass inside its Hill sphere, and two
    small planets that pass close to each other. It saves only the closest approaches.
    """
    sim = swiftest.Simulation(simdir=str(simdir), integrator="symba", MU="Msun", DU="AU", TU="d", verbose=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rj = np.array([5.2, 0.0, 0.0])
    vj = np.array([0.0, np.sqrt(GM_SUN * (1.0 + 9.5479e-4) / 5.2), 0.0])
    sim.add_body(name="Jupiter", mass=9.5479e-4, radius=0.000478, rh=rj, vh=vj)
    rs = np.array([0.0, 9.5, 0.0])
    sim.add_body(name="Saturn", mass=2.8588e-4, radius=0.000403, rh=rs, vh=[-np.sqrt(GM_SUN * (1.0 + 2.8588e-4) / 9.5), 0.0, 0.0])
    # Two small planets at 1 AU, one of them retrograde, that pass 0.002 AU apart half way through the run
    v1 = np.sqrt(GM_SUN / 1.0)
    sim.add_body(name="Small1", mass=3e-7, radius=2e-5, rh=[1.0, -0.01, 0.0], vh=[0.0, v1, 0.0])
    sim.add_body(name="Small2", mass=3e-7, radius=2e-5, rh=[1.002, 0.01, 0.0], vh=[0.0, -v1, 0.0])
    sim.add_body(
        name=["imp_early", "imp_late", "enc_early", "enc_late"],
        rh=[rj + [-0.0030, 0.0, 0.0], rj + [-0.0085, 0.0, 0.0], rj + [-0.04, 0.03, 0.0], rj + [-0.12, 0.035, 0.0]],
        vh=[vj + [0.015, 0.0, 0.0], vj + [0.015, 0.0, 0.0], vj + [0.20, 0.0, 0.0], vj + [0.20, 0.0, 0.0]],
    )
    sim.set_parameter(t0=0.0, tstop=1.0, dt=0.01, istep_out=10, encounter_save="CLOSEST", rmin=0.005, rmax=40.0)
    sim.run()
    return swiftest.Simulation(simdir=str(simdir), read_data=True, verbose=False)


def _ids(sim: swiftest.Simulation) -> dict[str, int]:
    """The id of each body, by name."""
    return {str(n): int(i) for n, i in zip(ak.to_list(sim.bodies.name), ak.to_list(sim.bodies.id), strict=True)}


@pytest.fixture(scope="module")
def run(tmp_path_factory: pytest.TempPathFactory) -> swiftest.Simulation:
    return _encounter_run(tmp_path_factory.mktemp("replay") / "run")


def _replay_quietly(sim: swiftest.Simulation, *args, **kwargs) -> swiftest.Simulation:
    """Replay, failing on the warning that the replay went another way than the run."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        replay = sim.replay_encounter(*args, **kwargs)
    messages = [str(w.message) for w in caught]
    assert not [m for m in messages if "does not end on" in m or "other parameters" in m], messages
    return replay


def test_the_run_saves_only_closest_approaches(run: swiftest.Simulation) -> None:
    log = run.encounter_log
    assert len(log.closest) >= 4
    assert len(log.trajectory) == 0
    # Both kinds of encounter are there: test particles with Jupiter, and the two small planets
    pairs = {tuple(sorted((int(a), int(b)))) for a, b in zip(np.asarray(log.closest.id1), np.asarray(log.closest.id2), strict=True)}
    ids = _ids(run)
    assert tuple(sorted((ids["Small1"], ids["Small2"]))) in pairs


@pytest.mark.parametrize("which", ["tp", "pl"])
def test_a_replay_ends_on_the_original_frame_with_the_detail(run: swiftest.Simulation, tmp_path: Path, which: str) -> None:
    closest = run.encounter_log.closest
    ids = _ids(run)
    small = {ids["Small1"], ids["Small2"]}
    rows = [i for i in range(len(closest)) if ({int(closest.id1[i]), int(closest.id2[i])} == small) == (which == "pl")]
    row = rows[0]
    t_enc = float(closest.time[row])
    replay = _replay_quietly(run, row, simdir=tmp_path / "replay")

    store = run._arrow_store
    times = np.array([store.frame_time(i) for i in range(store.nframes)])
    frame = int(np.nonzero(times <= t_enc)[0][-1])
    rtimes = np.array([replay._arrow_store.frame_time(i) for i in range(replay._arrow_store.nframes)])
    # The frames up to the start, then one every step to the original's next frame
    np.testing.assert_array_equal(rtimes[: frame + 1], times[: frame + 1])
    np.testing.assert_allclose(rtimes[frame:], np.linspace(times[frame], times[frame + 1], 11), rtol=0, atol=1e-12)
    for name in ("rh", "vh"):
        a = run._output_frame(frame + 1)[name]
        b = replay._output_frame(-1)[name]
        np.testing.assert_array_equal(b.sel(name=a.coords["name"].values).values, a.values)

    # The replay saves the same closest approaches in that interval, and the trajectory through them
    rc = replay.encounter_log.closest
    inside = (np.asarray(closest.time) > times[frame]) & (np.asarray(closest.time) <= times[frame + 1])
    np.testing.assert_array_equal(np.sort(np.asarray(rc.time)), np.sort(np.asarray(closest.time)[inside]))
    traj = replay.encounter_log.trajectory
    assert len(traj) > 0
    pair = {int(closest.id1[row]), int(closest.id2[row])}
    seen = set(np.asarray(ak.flatten(traj.pl.id, axis=None)).tolist()) | set(np.asarray(ak.flatten(traj.tp.id, axis=None)).tolist())
    assert pair <= seen


def test_a_replay_by_time_from_the_first_frame(run: swiftest.Simulation, tmp_path: Path) -> None:
    replay = _replay_quietly(run, time=0.05, simdir=tmp_path / "first")
    assert replay._arrow_store.nframes == 11
    for name in ("rh", "vh"):
        a = run._output_frame(1)[name]
        np.testing.assert_array_equal(replay._output_frame(-1)[name].sel(name=a.coords["name"].values).values, a.values)


def test_a_replay_warns_when_the_run_went_another_way(tmp_path: Path) -> None:
    sim = _encounter_run(tmp_path / "run")
    # A parameter that changes the run, changed after it
    sim.set_parameter(general_relativity=not sim.param["GR"], verbose=False)
    sim.save()
    with pytest.warns(UserWarning, match="does not end on the original's frame"):
        sim.replay_encounter(0, simdir=tmp_path / "replay")


def test_replay_arguments(run: swiftest.Simulation, tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="either encounter"):
        run.replay_encounter()
    with pytest.raises(ValueError, match="either encounter"):
        run.replay_encounter(0, time=0.1)
    with pytest.raises(IndexError, match="out of range"):
        run.replay_encounter(len(run.encounter_log.closest))
    with pytest.raises(ValueError, match="outside the run"):
        run.replay_encounter(time=2.0)
    with pytest.raises(ValueError, match="its own directory"):
        run.replay_encounter(0, simdir=run.simdir)
    with pytest.raises(ValueError, match="TRAJECTORY or BOTH"):
        run.replay_encounter(0, encounter_save="CLOSEST")
    (tmp_path / "taken").mkdir()
    with pytest.raises(FileExistsError, match="overwrite=True"):
        run.replay_encounter(0, simdir=tmp_path / "taken")
    # The original keeps its own output
    assert len(run.encounter_log.trajectory) == 0
