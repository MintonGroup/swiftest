"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

The Python interface of the SyMBA-LIPAD integrator: Simulation(integrator="lipad"), set_lipad, and the planetesimal size
of each body in add_body and in the output.
"""

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("pyarrow")

import swiftest  # noqa: E402
from swiftest.lipad import LIPAD_SETTINGS  # noqa: E402

GMTINY = 1e-9 * 4 * np.pi**2  # G * 1e-9 solar masses, in AU^3 / y^2


def _sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    sim = swiftest.Simulation(
        simdir=simdir, integrator="lipad", tstop=0.5, dt=0.01, istep_out=10, gmtiny=GMTINY, verbose=False, **kwargs
    )
    sim.clean()
    sim.add_solar_system_body("Sun")
    sim.add_body(name="E1", a=1.0, mass=3e-6, radius=4e-5)
    return sim


def test_set_lipad_writes_keys(tmp_path):
    """set_lipad, the lipad_ prefix of the constructor, and mass_embryo all land in the parameter file, typed. A file name
    keeps its case.
    """
    sim = _sim(tmp_path / "sim", lipad_nstat_ratio="4")
    sim.set_lipad(gas_density0=1e-9, fragmentation=False, dust="discard", mass_embryo=1e-7, gen_file="Gen.in")
    assert sim.param["LIPAD_NSTAT_RATIO"] == 4
    assert sim.param["LIPAD_GMEMBRYO"] == pytest.approx(sim.GU * 1e-7)
    assert sim.param["LIPAD_DUST"] == "DISCARD"
    sim.save()
    text = (sim.simdir / "param.in").read_text().split("\n")
    lines = {ln.split()[0]: ln.split()[1] for ln in text if ln.split()}
    assert lines["LIPAD_FRAGMENTATION"] == "NO"
    assert lines["LIPAD_GAS_DENSITY0"] == "1e-09"
    assert lines["LIPAD_GEN_FILE"] == "Gen.in"

    # Read back as an existing run: the integrator and every LIPAD value come back with their types
    again = swiftest.Simulation(simdir=sim.simdir, read_param=True, verbose=False)
    assert again.get_lipad() == sim.get_lipad()


def test_set_lipad_rejects_bad_values(tmp_path):
    sim = _sim(tmp_path / "sim")
    with pytest.raises(ValueError, match="LIPAD_DUST"):
        sim.set_lipad(dust="keep")
    with pytest.raises(ValueError, match="mass_embryo or gmembryo"):
        sim.set_lipad(mass_embryo=1e-7, gmembryo=1e-6)


def test_every_setting_has_a_key():
    """The table of settings covers each key the Fortran reader accepts, and nothing else."""
    src = Path(__file__).parents[1] / "src" / "lipad" / "lipad_util.f90"
    fortran_keys = set()
    for line in src.read_text().splitlines():
        line = line.strip()
        if line.startswith('case("LIPAD_'):
            fortran_keys.add(line.split('"')[1])
    assert {key for key, _, _ in LIPAD_SETTINGS.values()} == fortran_keys


def test_planetesimal_sizes_round_trip(tmp_path):
    """radius_ps given to add_body reaches the integrator, and mass_ps and radius_ps come back in the output."""
    sim = _sim(tmp_path / "sim")
    sim.set_lipad(nstat_ratio=3, mass_embryo=1e-7)
    sim.add_body(
        name=["T1", "T2"],
        a=[1.2, 1.4],
        e=[0.01, 0.02],
        mass=[2e-10, 2e-10],
        radius=[1e-7, 1e-7],
        radius_ps=[1e-10, np.nan],
    )
    sim.run()

    out = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False)
    assert out.integrator == "lipad"
    data = out.to_xarray("data")
    rps = data["radius_ps"].sel(name="T1").values
    assert np.allclose(rps, 1e-10, rtol=1e-14)
    # A tracer given no size stands for one planetesimal, so its planetesimal mass is the tracer's mass
    assert np.allclose(data["mass_ps"].sel(name="T2").values, 2e-10, rtol=1e-12)
    # An embryo is its own planetesimal
    assert np.allclose(data["mass_ps"].sel(name="E1").values, 3e-6, rtol=1e-12)
    # T1's planetesimal mass follows from its radius at the default density, 3000 kg/m^3
    density = 3000.0 * out.DU2M**3 / out.MU2KG
    assert data["mass_ps"].sel(name="T1").values[0] == pytest.approx(4 / 3 * np.pi * 1e-30 * density, rel=1e-12)
