"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The extension registry (swiftest.extensions.Extension), with a dummy extension: registration and its guards, its
parameters in its own block of param.yaml and their types when read back, its per-body columns in the initial
conditions, and its output streams.
"""

from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.ipc as pa_ipc
import pytest
import xarray as xr
import yaml

import swiftest
from swiftest import extensions
from swiftest.extensions import Extension

NAME = "dummy"
TYPES = {"DUMMY_GMREF": float, "DUMMY_NBIN": int}


class DummyExtension(Extension):
    integrators = ("symba", "ias15")
    pl_state_columns = ("dummy_col",)
    output_streams = ("dummy_state.arrows", "dummy_state.arrows")

    def set_parameter(self, **kwargs: Any) -> dict[str, Any]:
        kwargs.pop("verbose", None)
        out = {}
        for arg, val in kwargs.items():
            key = f"DUMMY_{arg.upper()}"
            if key not in TYPES:
                raise TypeError(f"Unknown dummy parameter {arg}")
            self.sim.param[key] = TYPES[key](val)
            out[key] = self.sim.param[key]
        return out

    def get_parameter(self, *names: str, **kwargs: Any) -> dict[str, Any]:
        keys = [f"DUMMY_{n.upper()}" for n in names] if names else list(TYPES)
        return {k: self.sim.param[k] for k in keys if k in self.sim.param}

    def load_parameters(self) -> None:
        for key, kind in TYPES.items():
            if key in self.sim.param:
                self.sim.param[key] = kind(float(self.sim.param[key])) if kind is int else kind(self.sim.param[key])


@pytest.fixture
def dummy():
    Extension.register(NAME)(DummyExtension)
    try:
        yield DummyExtension
    finally:
        Extension.unregister(NAME)


def _sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    return swiftest.Simulation(simdir=simdir, verbose=False, **kwargs)


def _add_bodies(sim: swiftest.Simulation) -> None:
    sim.add_solar_system_body("Sun")
    sim.add_body(name=["P1", "P2"], a=[1.0, 1.8], e=[0.05, 0.1], inc=[1.0, 3.0], capom=[10.0, 50.0], omega=[20.0, 70.0],
                 capm=[30.0, 110.0], mass=[3e-6, 5e-5], radius=[4e-5, 1e-4])  # fmt: skip
    sim.add_body(name=["T1"], a=[1.35], e=[0.07], inc=[2.0], capom=[0.0], omega=[30.0], capm=[45.0])


def test_registered(dummy):
    assert NAME in Extension.available()
    assert dummy.name == NAME


def test_no_extension_shadows_a_simulation_attribute():
    """An extension is reached as sim.<name>, so no registered name may be an attribute of Simulation. This also catches
    a Simulation attribute added later under the name of an existing extension.
    """
    taken = {n for n in dir(swiftest.Simulation) if not n.startswith("_")}
    assert not taken & set(Extension.available())


def test_register_guards(dummy):
    with pytest.raises(ValueError, match="already an attribute of Simulation"):
        Extension.register("run")(DummyExtension)
    with pytest.raises(ValueError, match="Python identifier"):
        Extension.register("not-a-name")(DummyExtension)

    class Other(Extension):
        pass

    with pytest.raises(ValueError, match="already registered by DummyExtension"):
        Extension.register(NAME)(Other)
    # Registering the same class again (a module imported twice) is harmless
    Extension.register(NAME)(DummyExtension)
    with pytest.raises(KeyError, match="Unknown extension"):
        Extension.maker("nonesuch", None)


def test_param_round_trip(dummy, tmp_path):
    """The switch and the extension's keys go in a block named for it, and come back typed."""
    sim = _sim(tmp_path, integrator="symba", extensions={NAME: {"gmref": 2.5e-9, "nbin": 12}})
    sim.write_param(verbose=False)
    written = yaml.safe_load((tmp_path / "param.yaml").read_text())
    assert written["extensions"] == {NAME: {"gmref": 2.5e-9, "nbin": 12}}

    sim2 = _sim(tmp_path, read_param=True)
    assert list(sim2.extensions) == [NAME]
    assert sim2.dummy.get_parameter("gmref") == {"DUMMY_GMREF": pytest.approx(2.5e-9)}
    assert sim2.param["DUMMY_NBIN"] == 12
    assert isinstance(sim2.param["DUMMY_NBIN"], int)


def test_integrators(dummy, tmp_path):
    _sim(tmp_path / "a", integrator="ias15", extensions=[NAME])
    with pytest.raises(ValueError, match="dummy extension needs"):
        _sim(tmp_path / "b", integrator="helio", extensions=[NAME])


def test_pl_state_columns(dummy, tmp_path):
    sim = _sim(tmp_path, integrator="symba", extensions=[NAME])
    _add_bodies(sim)
    col = xr.full_like(sim.init_cond["Gmass"], np.nan)
    col.loc[{"name": "P1"}] = 1.5e-12
    sim.init_cond["dummy_col"] = col
    sim.save(verbose=False)

    with pa.memory_map(str(tmp_path / "init_cond.swiftest" / "pl_states.arrows")) as src:
        tbl = pa_ipc.open_stream(src).read_all()
    assert tbl.schema.names[-1] == "dummy_col"
    by_id = dict(zip(tbl["id"].to_pylist(), tbl["dummy_col"].to_pylist(), strict=True))
    p1 = int(sim.init_cond["id"].sel(name="P1"))
    p2 = int(sim.init_cond["id"].sel(name="P2"))
    assert by_id[p1] == pytest.approx(1.5e-12)
    assert by_id[p2] == 0.0  # missing values are written as 0.0

    sim2 = _sim(tmp_path, read_init_cond=True)
    ds = sim2.init_cond
    assert float(ds["dummy_col"].sel(name="P1").squeeze()) == pytest.approx(1.5e-12)
    assert np.isnan(float(ds["dummy_col"].sel(name="T1").squeeze()))


def test_output_streams_are_listed_once(dummy):
    assert extensions.output_streams().count("dummy_state.arrows") == 1
