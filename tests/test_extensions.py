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


# ---------------------------------------------------------------------------------------------------------------------
# Units: an extension's settings and body columns go into the one set of unit tables (swiftest.units)
# ---------------------------------------------------------------------------------------------------------------------

UNITFUL = "unitful"


class UnitfulExtension(Extension):
    """
    An extension whose settings are declared in Python (not in parameters.yaml), with units, and handled by the base
    class's set_parameter, get_parameter and load_parameters.
    """

    integrators = ("symba",)
    parameters = (
        extensions.setting("rmax", "float", "Outer edge of the domain", units="DU"),
        extensions.setting("density", "float", "Bulk density of the members", units="MU / DU**3"),
        extensions.setting("gmref", "float", "Reference G*mass", units="DU**3 / TU**2"),
        extensions.setting("nbins", "int", "Number of bins"),
        extensions.setting("enabled", "bool", "A switch"),
        extensions.setting("mode", "choice", "A choice", choices=("FAST", "SLOW")),
    )
    pl_state_columns = {"unitful_radius": "DU", "unitful_count": None}


@pytest.fixture
def unitful():
    Extension.register(UNITFUL)(UnitfulExtension)
    try:
        yield UnitfulExtension
    finally:
        Extension.unregister(UNITFUL)


def test_extension_settings_take_quantities(unitful, tmp_path):
    import astropy.units as u

    sim = _sim(tmp_path, integrator="symba", extensions=[UNITFUL])  # AU, MSun, y
    out = sim.unitful.set_parameter(rmax=1.5e8 * u.km, density=2 * u.g / u.cm**3, gmref=1e-9 * u.Msun, nbins="12",
                                    enabled="T", mode="slow")  # fmt: skip
    assert out["UNITFUL_RMAX"] == pytest.approx(1.5e11 / swiftest.AU2M, rel=1e-12)
    assert out["UNITFUL_DENSITY"] == pytest.approx(2000.0 * swiftest.AU2M**3 / swiftest.MSun, rel=1e-12)
    # A mass stands for its G*mass
    assert out["UNITFUL_GMREF"] == pytest.approx(1e-9 * sim.GU, rel=1e-12)
    assert (out["UNITFUL_NBINS"], out["UNITFUL_ENABLED"], out["UNITFUL_MODE"]) == (12, True, "SLOW")
    assert sim.unitful.get_parameter("nbins", "mode") == {"UNITFUL_NBINS": 12, "UNITFUL_MODE": "SLOW"}
    with pytest.raises(ValueError, match="rmax is given in s"):
        sim.unitful.set_parameter(rmax=3 * u.s)
    with pytest.raises(ValueError, match="mode must be one of"):
        sim.unitful.set_parameter(mode="medium")
    with pytest.raises(TypeError, match="Unknown unitful setting"):
        sim.unitful.set_parameter(rmin=1.0)


def test_extension_settings_follow_the_unit_system(unitful, tmp_path):
    import astropy.units as u

    sim = _sim(tmp_path, integrator="symba", extensions=[UNITFUL, "ringmoons"])
    sim.unitful.set_parameter(rmax=2.0, density=1e6)
    sim.ringmoons.set_parameter(r_outer=3.0, particle_radius=1e-9)
    sim.set_unit_system(MU="kg", DU="km", TU="d")
    assert sim.param["UNITFUL_RMAX"] == pytest.approx(2.0 * swiftest.AU2M / 1000.0, rel=1e-12)
    assert sim.param["UNITFUL_DENSITY"] == pytest.approx(1e6 * swiftest.MSun / (swiftest.AU2M / 1000.0) ** 3, rel=1e-12)
    assert sim.param["RINGMOONS_R_OUTER"] == pytest.approx(3.0 * swiftest.AU2M / 1000.0, rel=1e-12)
    assert sim.param["RINGMOONS_PARTICLE_RADIUS"] == pytest.approx(1e-9 * swiftest.AU2M / 1000.0, rel=1e-12)
    assert (1.0 * u.km).value == 1.0


def test_extension_settings_are_typed_when_read(unitful, tmp_path):
    sim = _sim(tmp_path, integrator="symba", extensions=[UNITFUL])
    sim.unitful.set_parameter(rmax=2.0, nbins=7, enabled=False, mode="FAST")
    _add_bodies(sim)
    sim.save(verbose=False)
    sim2 = _sim(tmp_path, read_param=True)
    assert sim2.unitful.get_parameter() == {"UNITFUL_RMAX": 2.0, "UNITFUL_NBINS": 7, "UNITFUL_ENABLED": False, "UNITFUL_MODE": "FAST"}


def test_extension_columns_carry_units(unitful, tmp_path):
    sim = _sim(tmp_path, integrator="symba", extensions=[UNITFUL])
    _add_bodies(sim)
    ds = sim.init_cond.copy()
    ds["unitful_radius"] = xr.full_like(ds["radius"], 1.0)
    ds["unitful_count"] = xr.full_like(ds["radius"], 5.0)
    old = swiftest.units.UnitSystem(sim.MU2KG, sim.DU2M, sim.TU2S)
    new = swiftest.units.UnitSystem(sim.MU2KG, 1000.0, sim.TU2S)
    km = swiftest.units.convert_dataset(ds, old, new)
    np.testing.assert_allclose(km["unitful_radius"].values, swiftest.AU2M / 1000.0)
    np.testing.assert_array_equal(km["unitful_count"].values, 5.0)
    swiftest.units.annotate(ds, old, ("MSun", "AU", "y"))
    assert ds["unitful_radius"].attrs["units"] == "AU"
    assert swiftest.units.BODY_ARGUMENT_UNITS["unitful_radius"] == "DU"


def test_mass_for_a_gmass(tmp_path):
    import astropy.units as u

    sim = _sim(tmp_path, integrator="symba")
    sim.set_parameter(gmtiny=1e-9 * u.Msun, minimum_fragment_gmass=3e-10 * u.Msun)
    assert sim.param["GMTINY"] == pytest.approx(1e-9 * sim.GU, rel=1e-12)
    assert sim.param["MIN_GMFRAG"] == pytest.approx(3e-10 * sim.GU, rel=1e-12)


def test_unit_registration_guards():
    from swiftest import units

    with pytest.raises(ValueError, match="already in"):
        units.register_units(data={"radius": "MU"}, owner="A test")
    with pytest.raises(ValueError, match="not an expression"):
        units.register_units(parameters={"X_Y": "furlongs"}, owner="A test")
    with pytest.raises(ValueError, match="both with units and without"):
        units.register_units(dimensionless=["radius"], owner="A test")

    class Repeats(Extension):
        parameters = (extensions.setting("count", "int", "A count"), extensions.setting("count", "int", "The same count"))

    with pytest.raises(ValueError, match="declares a setting twice"):
        Extension.register("repeats")(Repeats)

    class Switch(Extension):
        parameters = (extensions.setting("on", "bool", "A switch"),)

    with pytest.raises(ValueError, match="read as a boolean"):
        Extension.register("switch")(Switch)

    # A setting in parameters.yaml is not declared again in Python
    class Twice(Extension):
        parameters = (extensions.setting("nbins", "int", "Number of radial bins"),)

    held = Extension._registry.pop("ringmoons")
    try:
        with pytest.raises(ValueError, match="already has"):
            Extension.register("ringmoons")(Twice)
    finally:
        Extension._registry["ringmoons"] = held
