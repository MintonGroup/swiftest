"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The initial conditions are the one editable state of a simulation (SV3, P2, PR4): the body methods edit
``sim.init_cond``, saving is explicit, a run's output is read with ``sim.frames`` or ``sim.to_xarray()``, and continuing
from an output frame is explicit (``init_cond_from_frame``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import swiftest


def _sim(simdir: Path, integrator: str = "whm", **kwargs) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=simdir, integrator=integrator, tstop=0.5, dt=0.01, istep_out=10, verbose=False, **kwargs)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, verbose=False)
    sim.add_body(name="P", a=1.0, e=0.1, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5, verbose=False)
    return sim


def test_edits_go_to_init_cond_and_nothing_is_written(tmp_path: Path) -> None:
    sim = _sim(tmp_path / "run")
    assert list(sim.init_cond.name.values) == ["Sun", "P"]
    sim.modify_body(name="P", a=1.2)
    assert sim.init_cond["a"].sel(name="P").item() == pytest.approx(1.2)
    assert not (tmp_path / "run").exists()

    sim.save()
    assert (tmp_path / "run" / "init_cond.swiftest").is_dir()
    assert (tmp_path / "run" / "param.yaml").is_file()
    # Saving writes only the input variables, and leaves the dataset being edited alone
    assert "a" in sim.init_cond


def test_a_run_leaves_init_cond_alone(tmp_path: Path) -> None:
    sim = _sim(tmp_path / "run")
    rh0 = sim.init_cond["rh"].sel(name="P").values.copy()
    sim.run()
    np.testing.assert_array_equal(sim.init_cond["rh"].sel(name="P").values, rh0)
    out = sim.to_xarray()
    assert out.sizes["time"] == 6
    assert not np.allclose(out["rh"].sel(name="P").isel(time=-1).values, rh0.ravel())
    last = sim.to_xarray(frames=slice(-1, None))
    assert last.sizes["time"] == 1
    np.testing.assert_allclose(last["rh"].values, out.isel(time=[-1])["rh"].values)

    # An edit after a run changes the starting state of the next run, not the output
    sim.modify_body(name="P", mass=6e-6)
    assert sim.init_cond["mass"].sel(name="P").item() == pytest.approx(6e-6)
    assert sim.to_xarray()["mass"].sel(name="P").isel(time=-1).item() == pytest.approx(3e-6)


def test_init_cond_from_frame(tmp_path: Path) -> None:
    sim = _sim(tmp_path / "run")
    with pytest.raises(ValueError, match="no output"):
        sim.init_cond_from_frame()
    sim.run()
    with pytest.raises(IndexError, match="out of range"):
        sim.init_cond_from_frame(6)
    out = sim.to_xarray()
    with pytest.warns(UserWarning, match="set a later tstop"):
        sim.init_cond_from_frame(-1)
    assert sim.param["TSTART"] == pytest.approx(0.5)
    np.testing.assert_allclose(sim.init_cond["rh"].values, out.isel(time=[-1])["rh"].values)

    # Continuing from the last frame, the run picks up where the first one stopped
    sim.run(tstop=1.0)
    assert sim.to_xarray()["time"].values[0] == pytest.approx(0.5)
    assert sim.to_xarray()["time"].values[-1] == pytest.approx(1.0)


def test_init_cond_from_frame_keeps_the_densities(tmp_path: Path) -> None:
    """The densities a run saves go into initial conditions made from its frame, and the next run starts with them."""
    sim = _sim(tmp_path / "run", integrator="symba")
    sim.run()
    density = sim.to_xarray()["density"].isel(time=-1)
    assert np.all(density.values > 0)
    with pytest.warns(UserWarning, match="set a later tstop"):
        sim.init_cond_from_frame(-1)
    np.testing.assert_array_equal(sim.init_cond["density"].values.ravel(), density.values)
    sim.run(tstop=1.0)
    np.testing.assert_array_equal(sim.to_xarray()["density"].isel(time=0).values, density.values)


def test_init_cond_recovered_from_output(tmp_path: Path) -> None:
    sim = _sim(tmp_path / "run")
    sim.run()
    ic = sim.simdir / sim.param["NC_IN"]
    for f in ic.iterdir():
        f.unlink()
    ic.rmdir()
    with pytest.warns(UserWarning, match="first output frame"):
        again = swiftest.Simulation(simdir=tmp_path / "run", read_data=True, verbose=False)
    np.testing.assert_allclose(again.init_cond["rh"].values, sim.init_cond["rh"].values, rtol=1e-14)
    again.close()


# The deprecated forms


def test_data_is_deprecated(tmp_path: Path) -> None:
    sim = _sim(tmp_path / "run")
    with pytest.warns(DeprecationWarning, match=r"Simulation\.data"):
        before = sim.data
    assert before is sim.init_cond
    with pytest.warns(DeprecationWarning, match=r"Setting Simulation\.data"):
        sim.data = sim.init_cond.isel(name=[0])
    assert list(sim.init_cond.name.values) == ["Sun"]

    sim = _sim(tmp_path / "run2")
    sim.run()
    with pytest.warns(DeprecationWarning, match=r"Simulation\.data"):
        after = sim.data
    assert after.sizes["time"] == 6


def test_autosave_is_deprecated(tmp_path: Path) -> None:
    with pytest.warns(DeprecationWarning, match="autosave"):
        sim = _sim(tmp_path / "run", autosave=True)
    assert (tmp_path / "run" / "init_cond.swiftest").is_dir()
    sim.modify_body(name="P", mass=6e-6)
    reread = swiftest.Simulation(simdir=tmp_path / "run", read_param=True, read_init_cond=True, verbose=False)
    assert reread.init_cond["mass"].sel(name="P").item() == pytest.approx(6e-6)


def test_framenum_arguments_are_deprecated(tmp_path: Path) -> None:
    sim = _sim(tmp_path / "run")
    with pytest.warns(DeprecationWarning, match="framenum"):
        sim.modify_body(name="P", mass=6e-6, framenum=0)
    assert sim.init_cond["mass"].sel(name="P").item() == pytest.approx(6e-6)
    sim.run()

    # Frame 0 is the initial conditions: an edit made after the run is kept
    sim.modify_body(name="P", radius=5e-5)
    with pytest.warns(DeprecationWarning, match="init_cond_from_frame"):
        sim.save(framenum=0)
    assert sim.init_cond["radius"].sel(name="P").item() == pytest.approx(5e-5)
    # Another frame becomes the initial conditions, as init_cond_from_frame does
    with pytest.warns(DeprecationWarning, match="init_cond_from_frame"), pytest.warns(UserWarning, match="tstop"):
        sim.save(framenum=-1)
    assert sim.param["TSTART"] == pytest.approx(0.5)
