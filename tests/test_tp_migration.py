"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

A test particle given a migration timescale tau_a feels the drag -v / (2 tau_a), so its semimajor axis shrinks as
exp(-t / tau_a), its eccentricity is unchanged on average (apart from the small eccentricity of the drift itself), and its inclination does not change.
"""

from pathlib import Path

import numpy as np
import pyarrow as pa
import pytest

import swiftest

TAU = 50.0  # y
TSTOP = 10.0  # y
ORBITS = {
    "circular": {"a": 1.0, "e": 0.0, "inc": 10.0},
    "eccentric": {"a": 1.5, "e": 0.2, "inc": 5.0},
    "outward": {"a": 1.2, "e": 0.05, "inc": 2.0},
    "still": {"a": 2.0, "e": 0.1, "inc": 3.0},
}
TAUS = {"circular": TAU, "eccentric": TAU, "outward": -2 * TAU, "still": 0.0}


def _sim(simdir: Path, integrator: str, tstop: float = TSTOP) -> swiftest.Simulation:
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=tstop,
        dt=0.002,
        tstep_out=tstop / 2,
        dump_cadence=1,
        general_relativity=False,
        clean=True,
        verbose=False,
    )
    sim.add_solar_system_body("Sun")
    for name, orbit in ORBITS.items():
        sim.add_body(name=name, capom=30.0, omega=60.0, capm=90.0, tau_a=TAUS[name], **orbit)
    return sim


def _final(sim: swiftest.Simulation, name: str, var: str) -> float:
    return float(sim.to_xarray()[var].sel(name=name).isel(time=-1))


@pytest.mark.parametrize("integrator", ["whm", "helio", "rmvs", "symba", "tu4", "ias15"])
def test_semimajor_axis_decays_exponentially(tmp_path: Path, integrator: str) -> None:
    sim = _sim(tmp_path, integrator)
    sim.run()
    for name, orbit in ORBITS.items():
        tau = TAUS[name]
        expected = orbit["a"] * (np.exp(-TSTOP / tau) if tau != 0.0 else 1.0)
        # The drag makes the osculating a and e swing over each orbit by about 1 / (n tau), and a drifting orbit has an
        # osculating eccentricity of about that size from its radial drift velocity a / tau. The drift itself is 4 to
        # 20 per cent.
        n = 2 * np.pi * orbit["a"] ** -1.5
        swing = 1.0 / (n * abs(tau)) if tau != 0.0 else 0.0
        assert _final(sim, name, "a") == pytest.approx(expected, rel=1e-4 + swing), name
        assert _final(sim, name, "inc") == pytest.approx(orbit["inc"], abs=1e-6), name
        assert _final(sim, name, "e") == pytest.approx(orbit["e"], abs=1e-4 + 2 * swing), name


def test_tau_a_round_trips_through_a_restart(tmp_path: Path) -> None:
    """tau_a is written to the test particle stream, read back, and carries on after a restart."""
    full = _sim(tmp_path / "full", "whm")
    full.run()
    half = _sim(tmp_path / "half", "whm", tstop=TSTOP / 2)
    half.run()
    names = pa.ipc.open_stream(pa.memory_map(str(tmp_path / "half" / "data.swiftest" / "tp_states.arrows"))).schema.names
    assert "tau_a" in names
    tau = half.to_xarray()["tau_a"].isel(time=-1)
    for name in ORBITS:
        assert float(tau.sel(name=name)) == pytest.approx(TAUS[name])
    restarted = swiftest.Simulation(simdir=tmp_path / "half", read_data=True, verbose=False)
    restarted.run(restart=True, tstop=TSTOP)
    for name in ORBITS:
        assert _final(restarted, name, "a") == pytest.approx(_final(full, name, "a"), rel=1e-10), name


def test_point_particles_keep_their_layout(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, DU="AU", TU="y", MU="Msun", tstop=0.1, dt=0.01, clean=True, verbose=False)
    sim.add_solar_system_body("Sun")
    sim.add_body(name="Point", a=1.0)
    sim.run()
    names = pa.ipc.open_stream(pa.memory_map(str(tmp_path / "data.swiftest" / "tp_states.arrows"))).schema.names
    assert "tau_a" not in names


def test_tau_a_is_for_test_particles(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, DU="AU", TU="y", MU="Msun", clean=True, verbose=False)
    sim.add_solar_system_body("Sun")
    with pytest.raises(ValueError, match="test particles"):
        sim.add_body(name="Moon", a=1.0, mass=1e-8, radius=1e-5, tau_a=10.0)
    with pytest.raises(ValueError, match="finite"):
        sim.add_body(name="Fast", a=1.0, tau_a=np.inf)
