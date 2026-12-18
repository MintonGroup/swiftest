"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Tests of swiftest.extensions: an integrator registered from outside the package, here a dummy built on SyMBA. The dummy
has no Fortran side, so no test runs it.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.ipc as pa_ipc
import pytest
import xarray as xr

import swiftest
from swiftest import extensions

NAME = "dummy-symba"
FORTRAN_NAME = "Dummy_SyMBA"
PARAM_KEYS = {"DUMMY_GMREF": "dummy_gmref", "DUMMY_NBIN": "dummy_nbin"}
TYPES = {"gmref": float, "nbin": int}
KEY_OF = {arg.removeprefix("dummy_"): key for key, arg in PARAM_KEYS.items()}

setter_calls: list[dict] = []


def _set_dummy(sim, verbose=True, mass_ref=None, **kwargs):
    setter_calls.append({"mass_ref": mass_ref, **kwargs} if mass_ref is not None else dict(kwargs))
    if mass_ref is not None:
        kwargs["gmref"] = sim.GU * float(mass_ref)
    out = {}
    for arg, val in kwargs.items():
        if val is None:
            continue
        key = KEY_OF[arg]
        sim.param[key] = TYPES[arg](float(val)) if TYPES[arg] is int else TYPES[arg](val)
        out[key] = sim.param[key]
    return out


def _get_dummy(sim, arg_list, verbose=True):
    args = list(TYPES) if arg_list is None else arg_list
    return {KEY_OF[a]: sim.param[KEY_OF[a]] for a in args if a in KEY_OF and KEY_OF[a] in sim.param}


def _register():
    return extensions.register_integrator(
        NAME,
        FORTRAN_NAME,
        family="symba",
        param_prefix="DUMMY",
        param_keys=PARAM_KEYS,
        setter=_set_dummy,
        getter=_get_dummy,
        extra_kwargs=("dummy_mass_ref",),
        pl_state_columns=("mass_ps",),
        output_streams=("dummy_state.arrows", "dummy_state.arrows"),
    )


@pytest.fixture
def dummy():
    setter_calls.clear()
    ext = _register()
    try:
        yield ext
    finally:
        extensions.unregister_integrator(NAME)


def _quiet_sim(simdir: Path, **kwargs) -> swiftest.Simulation:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return swiftest.Simulation(simdir=simdir, verbose=False, **kwargs)


def _add_bodies(sim: swiftest.Simulation) -> None:
    sim.add_solar_system_body("Sun")
    sim.add_body(name=["P1", "P2"], a=[1.0, 1.8], e=[0.05, 0.1], inc=[1.0, 3.0], capom=[10.0, 50.0], omega=[20.0, 70.0],
                 capm=[30.0, 110.0], mass=[3e-6, 5e-5], radius=[4e-5, 1e-4])  # fmt: skip
    sim.add_body(name=["T1"], a=[1.35], e=[0.07], inc=[2.0], capom=[0.0], omega=[30.0], capm=[45.0])


def test_name_accepted(dummy, tmp_path):
    assert NAME in extensions.integrator_names()
    assert extensions.python_integrator_name("DUMMY_SYMBA") == NAME
    assert extensions.fortran_integrator_name(NAME) == FORTRAN_NAME.lower()
    assert extensions.fortran_integrator_name("helio") == "democratic heliocentric"
    sim = _quiet_sim(tmp_path, integrator=NAME)
    assert sim.integrator == NAME
    # The Fortran name of a registered integrator is accepted too
    sim.integrator = FORTRAN_NAME
    assert sim.integrator == NAME
    with pytest.raises(ValueError):
        sim.integrator = "not-an-integrator"


def test_kwargs_routing(dummy, tmp_path):
    sim = _quiet_sim(tmp_path, integrator=NAME, tstop=1.0, dt=0.01, dummy_gmref=2.0, dummy_nbin=7)
    assert sim.param["DUMMY_GMREF"] == 2.0
    assert sim.param["DUMMY_NBIN"] == 7
    assert {"gmref": 2.0, "nbin": 7} in setter_calls

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        changed = sim.set_parameter(dummy_mass_ref=1e-6)
    assert changed["DUMMY_GMREF"] == pytest.approx(sim.GU * 1e-6)
    assert setter_calls[-1] == {"mass_ref": 1e-6}

    with pytest.warns(FutureWarning, match="unexpected keyword argument"):
        sim.set_parameter(dummy_bogus=1)

    assert sim.get_parameter(arg_list=["dummy_nbin"], verbose=False) == {"DUMMY_NBIN": 7}
    params = sim.get_parameter(verbose=False)
    assert params["DUMMY_NBIN"] == 7
    assert params["DUMMY_GMREF"] == pytest.approx(sim.GU * 1e-6)


def test_param_round_trip(dummy, tmp_path):
    sim = _quiet_sim(tmp_path, integrator=NAME, dummy_gmref=2.5e-9, dummy_nbin=12)
    sim.write_param(verbose=False)
    text = (tmp_path / "param.yaml").read_text()
    assert "dummy_gmref" in text
    assert "dummy_nbin" in text

    setter_calls.clear()
    sim2 = _quiet_sim(tmp_path, integrator=NAME, read_param=True)
    assert sim2.param["DUMMY_GMREF"] == pytest.approx(2.5e-9)
    assert sim2.param["DUMMY_NBIN"] == 12
    assert isinstance(sim2.param["DUMMY_NBIN"], int)
    # Values come from the file as strings; the setter converts them
    assert any(isinstance(c.get("nbin"), str) for c in setter_calls)


def test_symba_family(dummy, tmp_path):
    assert NAME in extensions.symba_family()
    assert NAME not in swiftest.SYMBA_FAMILY
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sim = swiftest.Simulation(simdir=tmp_path, integrator=NAME, gmtiny=1e-10)  # verbose, so it would warn
    assert sim.param["GMTINY"] == 1e-10
    sim.set_parameter(compute_conservation_values=False, verbose=False)
    assert sim.param["ENERGY"] is True
    assert sim._in_symba_family and sim._acts_as_symba
    sim.set_parameter(rotation=False, verbose=False)
    assert sim.param["ROTATION"] is True

    # Bodies below GMTINY are semi-interacting, as in SyMBA
    sim.set_parameter(gmtiny=4e-6 * sim.GU, verbose=False)
    _add_bodies(sim)
    assert int(sim.init_cond["nplm"].values[0]) == 1

    # A built-in integrator outside the family still warns
    with pytest.warns(UserWarning, match="only used by SyMBA"):
        swiftest.Simulation(simdir=tmp_path / "helio", integrator="helio", gmtiny=1e-10)


def test_pl_state_columns(dummy, tmp_path):
    sim = _quiet_sim(tmp_path, integrator=NAME)
    _add_bodies(sim)
    mass_ps = xr.full_like(sim.init_cond["Gmass"], np.nan)
    mass_ps.loc[{"name": "P1"}] = 1.5e-12
    sim.init_cond["mass_ps"] = mass_ps
    sim.save(verbose=False)

    with pa.memory_map(str(tmp_path / "init_cond.swiftest" / "pl_states.arrows")) as src:
        tbl = pa_ipc.open_stream(src).read_all()
    assert tbl.schema.names[-1] == "mass_ps"
    by_id = dict(zip(tbl["id"].to_pylist(), tbl["mass_ps"].to_pylist(), strict=True))
    p1 = int(sim.init_cond["id"].sel(name="P1"))
    p2 = int(sim.init_cond["id"].sel(name="P2"))
    assert by_id[p1] == pytest.approx(1.5e-12)
    assert by_id[p2] == 0.0  # missing values are written as 0.0

    sim2 = _quiet_sim(tmp_path, integrator=NAME, read_init_cond=True)
    ds = sim2.init_cond
    assert "mass_ps" in ds
    assert float(ds["mass_ps"].sel(name="P1").squeeze()) == pytest.approx(1.5e-12)
    assert float(ds["mass_ps"].sel(name="P2").squeeze()) == 0.0
    assert np.isnan(float(ds["mass_ps"].sel(name="T1").squeeze()))


def test_pl_state_columns_absent(dummy, tmp_path):
    sim = _quiet_sim(tmp_path, integrator=NAME)
    _add_bodies(sim)
    sim.save(verbose=False)
    with pa.memory_map(str(tmp_path / "init_cond.swiftest" / "pl_states.arrows")) as src:
        tbl = pa_ipc.open_stream(src).read_all()
    assert "mass_ps" not in tbl.schema.names
    sim2 = _quiet_sim(tmp_path, integrator=NAME, read_init_cond=True)
    assert "mass_ps" not in sim2.init_cond


def test_unregister(tmp_path):
    _register()
    extensions.unregister_integrator(NAME)
    assert NAME not in extensions.integrator_names()
    assert extensions.python_integrator_name(FORTRAN_NAME) is None
    with pytest.raises(ValueError):
        swiftest.Simulation(simdir=tmp_path, integrator=NAME, verbose=False)
    with pytest.warns(FutureWarning, match="unexpected keyword argument"):
        swiftest.Simulation(simdir=tmp_path, dummy_gmref=1.0, verbose=False)


def test_register_validation():
    with pytest.raises(ValueError, match="built-in"):
        extensions.register_integrator("symba", "other")
    with pytest.raises(ValueError, match="lower case"):
        extensions.register_integrator("Dummy_SyMBA", "other")
    with pytest.raises(ValueError, match="already in use"):
        extensions.register_integrator(NAME, "ringmoons_symba")
    with pytest.raises(ValueError, match="must start with"):
        extensions.register_integrator(NAME, "other", param_prefix="DUMMY", param_keys={"DUMMY_X": "x"})
    with pytest.raises(ValueError, match="need a param_prefix"):
        extensions.register_integrator(NAME, "other", param_keys={"DUMMY_X": "dummy_x"})
    with pytest.raises(ValueError, match="family"):
        extensions.register_integrator(NAME, "other", family="helio")
    with pytest.raises(ValueError, match="ending in .arrows"):
        extensions.register_integrator(NAME, "other", output_streams=("dummy_state.nc",))
    with pytest.raises(ValueError, match="ending in .arrows"):
        extensions.register_integrator(NAME, "other", output_streams=("sub/dummy_state.arrows",))
    assert NAME not in extensions.integrator_names()


def test_output_streams_are_listed_once(dummy):
    assert dummy.output_streams == ("dummy_state.arrows",)
    assert "dummy_state.arrows" in extensions.output_streams()
