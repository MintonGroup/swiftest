"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Writing the output frames to file is file output only. The frames a run takes (set by istep_out or tstep_out) are kept
in memory and written as they are taken (dump_cadence 1), every n frames (dump_cadence n), only at the end (0), or, with
dump_cadence unset, on a wall-clock interval (dump_interval). Every integrator, with the features that carry state from
one step to the next (encounters, collisions, external perturbers, Ringmoons), must write the same files, bit for bit,
whichever is chosen.
"""

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.ipc as pa_ipc
import pytest
from test_external_perturbers import _make_simulation
from test_ringmoons import DT as RING_DT
from test_ringmoons import MFRAG, _add_moon, _mars_ring_sim

import swiftest

AU = 1.495978707e11
MSUN = 1.98847e30

# The ways of writing the frames compared with writing each as it is taken. These runs take a few milliseconds a frame,
# so a dump_interval of 3 ms writes them in batches of a few frames that depend on the wall clock, different on every run
CADENCES = {
    "every 3": {"dump_cadence": 3},
    "at the end": {"dump_cadence": 0},
    "unset, wall-clock 3 ms": {"dump_interval": 3e-3},
    "unset, default": {},
}


def _planets(simdir: Path, integrator: str) -> swiftest.Simulation:
    """
    The Sun, the four inner planets and test particles on planet-crossing orbits, so that RMVS and SyMBA meet
    encounters and some test particles are discarded.
    """
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, tstop=2.0, dt=0.005, tstep_out=0.05,
                              compute_conservation_values=True, rmin=0.05, seed=2026, verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Mercury", "Venus", "Earth", "Mars"])
    rng = np.random.default_rng(7)
    n = 12
    sim.add_body(name=[f"tp{i:02d}" for i in range(n)], a=rng.uniform(0.4, 1.8, n), e=rng.uniform(0.1, 0.7, n),
                 inc=rng.uniform(0, 10, n), capom=rng.uniform(0, 360, n), omega=rng.uniform(0, 360, n),
                 capm=rng.uniform(0, 360, n))  # fmt: skip
    return sim


def _head_on(simdir: Path, integrator: str, model: str) -> swiftest.Simulation:
    """Two bodies on opposite circular orbits that collide a few frames into the run."""
    m = 1e-7
    r = 1e-4
    v = 2 * np.pi
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, MU="Msun", DU="AU", TU="y", tstop=0.004, dt=1e-4,
                              tstep_out=2e-4, collision_model=model, seed=12345, rotation=True,
                              compute_conservation_values=True, verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun"])
    sim.add_body(name="A", rh=[1.0, 0.0, 0.0], vh=[0.0, v, 0.0], mass=m, radius=r, Ip=[0.4] * 3, rot=[0.0, 0.0, 0.0])
    sim.add_body(name="B", rh=[1.0 + 0.5 * r, 0.01, 0.0], vh=[0.0, -v, 0.0], mass=m, radius=r, Ip=[0.4] * 3,
                 rot=[0.0, 0.0, 0.0])  # fmt: skip
    return sim


def _nested(simdir: Path, integrator: str, child: str) -> swiftest.Simulation:
    """
    Oblate, spinning Mars with Phobos, Deimos and a test particle, perturbed by the Sun and Jupiter. The perturbers'
    steps, 7 of Mars's, do not divide the output interval, so their simulation takes frames of its state between its
    own output times as Mars's takes its frames.
    """
    return _make_simulation(simdir, integrator=integrator, tstop=6.0, child_integrator=child, oblate=True,
                            step_multiplier=7, seed=2026)  # fmt: skip


def _ringmoons(simdir: Path) -> swiftest.Simulation:
    sim = _mars_ring_sim(simdir, tstop=40 * RING_DT, tstep_out=2 * RING_DT)
    _add_moon(sim, "Moon", 5.0, 1e-6)
    _add_moon(sim, "Pebble", 5.02, 1e-10)
    _add_moon(sim, "Far", 9.0, 1e-10)
    gm = sim.init_cond["Gmass"].values.ravel()[0]
    sim.set_parameter(minimum_fragment_gmass=MFRAG * gm, gmtiny=1e-12 * gm, seed=1, verbose=False)
    return sim


CASES: dict[str, Callable[[Path], swiftest.Simulation]] = {
    **{f"{i}": (lambda d, i=i: _planets(d, i)) for i in ("whm", "helio", "rmvs", "symba", "ias15", "tu4")},
    "symba merge": lambda d: _head_on(d, "symba", "merge"),
    "symba fraggle": lambda d: _head_on(d, "symba", "fraggle"),
    "ias15 merge": lambda d: _head_on(d, "ias15", "merge"),
    "whm nested in whm": lambda d: _nested(d, "whm", "whm"),
    "ias15 nested in ias15": lambda d: _nested(d, "ias15", "ias15"),
    "tu4 nested in whm": lambda d: _nested(d, "tu4", "whm"),
    "ringmoons": _ringmoons,
}


def _run(case: str, simdir: Path, **dump) -> swiftest.Simulation:
    sim = CASES[case](simdir)
    # The random number generator's state is in every frame, so it must start the same on every run
    assert sim.param.get("SEED") is not None
    sim.param.pop("DUMP_CADENCE", None)
    if dump:
        sim.set_parameter(**dump, verbose=False)
    sim.run()
    return sim


def _streams(simdir: Path) -> dict[str, pa.Table]:
    """Every Arrow stream the run wrote, its own and its external perturbers', by path."""
    tables = {}
    for path in sorted(Path(simdir).rglob("*.arrows")):
        if any(part.startswith("init_cond") for part in path.parts):
            continue
        with pa.OSFile(str(path), "rb") as src:
            tables[str(path.relative_to(simdir))] = pa_ipc.open_stream(src).read_all().combine_chunks()
    return tables


def _assert_same_files(simdir: Path, reference: Path) -> None:
    got, want = _streams(simdir), _streams(reference)
    assert set(got) == set(want)
    for name, table in want.items():
        assert got[name].schema == table.schema, name
        for column in table.column_names:
            assert got[name][column].equals(table[column]), f"{name}: column {column} differs"


@pytest.mark.parametrize("cadence", list(CADENCES))
@pytest.mark.parametrize("case", list(CASES))
def test_files_do_not_depend_on_dump_cadence(tmp_path: Path, case: str, cadence: str) -> None:
    _run(case, tmp_path / "each", dump_cadence=1)
    _run(case, tmp_path / "other", **CADENCES[cadence])
    _assert_same_files(tmp_path / "other", tmp_path / "each")
