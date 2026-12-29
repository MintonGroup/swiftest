"""
Copyright 2025 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

# Tests for the unit system: parsing (astropy), parameter conversion, the guard against changing units once bodies
# exist, and rescale_units.

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import astropy.constants as const
import astropy.units as u
import numpy as np
import pytest

import swiftest
from swiftest import constants, units


def _sim(tmp_path: Path, **kwargs) -> swiftest.Simulation:
    return swiftest.Simulation(simdir=tmp_path / "run", verbose=False, **kwargs)


def _add_two_bodies(sim: swiftest.Simulation) -> None:
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, verbose=False)
    sim.add_body(name="P", a=1.0, e=0.1, inc=5.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5, verbose=False)


# ---------------------------------------------------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("kind", "value", "name", "factor"),
    [
        ("mass", "MSun", "MSun", constants.MSun),
        ("mass", "msun", "MSun", constants.MSun),
        ("mass", "Mjup", "Mjup", (1 * u.Mjup).to_value(u.kg)),
        ("mass", "gm", "g", 1e-3),
        ("distance", "AU", "AU", constants.AU2M),
        ("distance", "REarth", "REarth", 6378100.0),
        ("distance", 1000 * u.km, "1000.0 km", 1e6),
        ("time", "years", "y", constants.YR2S),
        ("time", "JD", "d", 86400.0),
        ("time", u.Myr, "Myr", 1e6 * constants.YR2S),
    ],
)
def test_parse_unit(kind, value, name, factor):
    got_name, got_factor = units.parse_unit(kind, value)
    assert got_name == name
    assert got_factor == pytest.approx(float(factor), rel=1e-15)


def test_parse_unit_errors():
    with pytest.raises(ValueError, match=r"not a recognized time unit\. Did you mean 'd'"):
        units.parse_unit("time", "dya")
    with pytest.raises(ValueError, match="not a mass unit"):
        units.parse_unit("mass", "km")


def test_unknown_unit_raises_even_when_quiet(tmp_path: Path):
    # U4: an unknown unit used to fall back to MSun/AU silently unless verbose
    sim = _sim(tmp_path)
    for kw in ({"MU": "bogus"}, {"DU": "bogus"}, {"TU": "bogus"}):
        with pytest.raises(ValueError, match="not a recognized"):
            sim.set_unit_system(**kw)
    assert sim.MU_name == "MSun" and sim.DU_name == "AU" and sim.TU_name == "y"


def test_name_and_factor_together(tmp_path: Path):
    # U5
    sim = _sim(tmp_path)
    with pytest.raises(ValueError, match="either MU or MU2KG"):
        sim.set_unit_system(MU="kg", MU2KG=1.0)
    sim.set_unit_system(MU2KG=2.0)
    assert sim.MU_name == "MU"
    sim.set_unit_system(DU2M=3.0, DU_name="three meters")
    assert sim.DU_name == "three meters"
    assert sim.VU_name == "three meters/y"
    with pytest.raises(ValueError, match="positive"):
        sim.set_unit_system(TU2S=-1.0)


# ---------------------------------------------------------------------------------------------------------------------
# Parameter conversion (U1, U2)
# ---------------------------------------------------------------------------------------------------------------------


def test_recompute_false_keeps_every_number(tmp_path: Path):
    # U1: recompute_unit_values=False used to be honoured only for the mass unit
    sim = _sim(tmp_path, rmax=100.0, tstop=10.0, dt=0.01)
    sim.set_unit_system(DU="km", TU="d", recompute_unit_values=False)
    assert sim.param["CHK_RMAX"] == pytest.approx(100.0)
    assert sim.param["TSTOP"] == pytest.approx(10.0)


def test_parameters_follow_their_dimensions(tmp_path: Path):
    # U2: G-masses do not depend on the mass unit, and TSTART and NFRAG_REF_GMASS are converted too
    sim = _sim(tmp_path, gmtiny=1e-10, tstart=1.0, tstop=10.0, dt=0.01, fragment_reference_gmass=1e-9)
    sim.set_unit_system(MU="kg")
    assert sim.param["GMTINY"] == pytest.approx(1e-10, rel=1e-14)
    sim.set_unit_system(TU="d")
    days_per_year = constants.YR2S / constants.JD2S
    assert sim.param["GMTINY"] == pytest.approx(1e-10 / days_per_year**2, rel=1e-14)
    assert sim.param["NFRAG_REF_GMASS"] == pytest.approx(1e-9 / days_per_year**2, rel=1e-14)
    assert sim.param["TSTART"] == pytest.approx(days_per_year, rel=1e-14)
    assert sim.param["TSTOP"] == pytest.approx(10 * days_per_year, rel=1e-14)


def test_parameter_round_trip_is_identity(tmp_path: Path):
    sim = _sim(
        tmp_path,
        tstart=1.0,
        tstop=10.0,
        dt=0.01,
        rmin=0.01,
        rmax=100.0,
        gmtiny=1e-10,
        fragment_min_gmass=1e-11,
        fragment_reference_gmass=1e-9,
    )
    scalars = [k for k in units.PARAM_UNITS if k != "CHK_QMIN_RANGE" and sim.param.get(k) is not None]
    before = {k: float(sim.param[k]) for k in scalars}
    assert {"TSTART", "TSTOP", "DT", "CHK_RMIN", "CHK_RMAX", "GMTINY", "MIN_GMFRAG", "NFRAG_REF_GMASS"} <= set(before)
    qmin_range = [float(v) for v in sim.param["CHK_QMIN_RANGE"].split()]
    sim.set_unit_system(MU="kg", DU="km", TU="d")
    sim.set_unit_system(MU="MSun", DU="AU", TU="y")
    for key, value in before.items():
        assert float(sim.param[key]) == pytest.approx(value, rel=1e-13), key
    np.testing.assert_allclose([float(v) for v in sim.param["CHK_QMIN_RANGE"].split()], qmin_range, rtol=1e-13)


# ---------------------------------------------------------------------------------------------------------------------
# The guard and rescale_units (U3)
# ---------------------------------------------------------------------------------------------------------------------


def test_units_fixed_once_bodies_exist(tmp_path: Path):
    sim = _sim(tmp_path, tstop=1.0, dt=0.01)
    _add_two_bodies(sim)
    gm = sim.init_cond.Gmass.values.copy()
    with pytest.raises(ValueError, match="rescale_units"):
        sim.set_unit_system(TU="d")
    np.testing.assert_array_equal(sim.init_cond.Gmass.values, gm)
    assert sim.TU_name == "y"
    sim.set_unit_system(TU="y", TU_name="year")  # no change of size: allowed
    assert sim.TU_name == "year"


def test_rescale_units(tmp_path: Path):
    sim = _sim(tmp_path, tstop=1.0, dt=0.01)
    _add_two_bodies(sim)
    ref = sim.init_cond.copy(deep=True)
    with pytest.warns(UserWarning, match="rewrote every stored value"):
        sim.rescale_units(DU="km", TU="d")
    km_per_au = constants.AU2M / 1000.0
    d_per_y = constants.YR2S / constants.JD2S
    np.testing.assert_allclose(sim.init_cond.rh.values, ref.rh.values * km_per_au, rtol=1e-14)
    np.testing.assert_allclose(sim.init_cond.vh.values, ref.vh.values * km_per_au / d_per_y, rtol=1e-14)
    np.testing.assert_allclose(sim.init_cond.Gmass.values, ref.Gmass.values * km_per_au**3 / d_per_y**2, rtol=1e-14)
    np.testing.assert_allclose(sim.init_cond.mass.values, ref.mass.values, rtol=1e-14)
    np.testing.assert_allclose(sim.init_cond.e.values, ref.e.values, rtol=0, atol=0)
    assert sim.param["TSTOP"] == pytest.approx(d_per_y, rel=1e-14)
    assert (sim.DU_name, sim.TU_name) == ("km", "d")
    gu_expected = float(constants.GC * constants.JD2S**2 * constants.MSun / 1e9)
    assert float(sim.GU) == pytest.approx(gu_expected, rel=1e-12)

    # Saved, the initial conditions are in the new units
    sim.save()
    reread = swiftest.Simulation(simdir=tmp_path / "run", read_init_cond=True, verbose=False)
    np.testing.assert_allclose(
        reread.init_cond.rh.sel(name="P").values.ravel(), sim.init_cond.rh.sel(name="P").values.ravel(), rtol=1e-14
    )
    assert reread.TU_name == "d"
    reread.close()

    with pytest.warns(UserWarning):
        sim.rescale_units(DU="AU", TU="y")
    np.testing.assert_allclose(sim.init_cond.vh.values, ref.vh.values, rtol=1e-13)
    np.testing.assert_allclose(sim.init_cond.Gmass.values, ref.Gmass.values, rtol=1e-13)


def test_rescale_refuses_after_a_run(tmp_path: Path):
    sim = _sim(tmp_path, tstop=0.05, dt=0.01, istep_out=1)
    _add_two_bodies(sim)
    sim.run(verbose=False)
    with pytest.raises(ValueError, match="output from a run"):
        sim.rescale_units(TU="d")


def test_catalogue_bodies_in_any_units(tmp_path: Path):
    # A5: catalogue and Horizons values (SI) are converted through units.DATA_UNITS
    a = swiftest.Simulation(simdir=tmp_path / "a", rotation=True, verbose=False)
    a.add_solar_system_body(["Sun", "Earth"], verbose=False)
    b = swiftest.Simulation(simdir=tmp_path / "b", rotation=True, MU="kg", DU="km", TU="d", verbose=False)
    b.add_solar_system_body(["Sun", "Earth"], verbose=False)
    old = units.UnitSystem(a.MU2KG, a.DU2M, a.TU2S)
    new = units.UnitSystem(b.MU2KG, b.DU2M, b.TU2S)
    for var in ("Gmass", "mass", "radius", "rh", "vh", "rot", "j2rp2"):
        expected = a.init_cond[var].sel(name="Earth").values * old.factor_to(units.DATA_UNITS[var], new)
        np.testing.assert_allclose(b.init_cond[var].sel(name="Earth").values, expected, rtol=1e-12, err_msg=var)
    np.testing.assert_allclose(b.init_cond.Ip.sel(name="Earth").values, a.init_cond.Ip.sel(name="Earth").values, rtol=1e-15)


def test_convert_dataset_refuses_unknown_variables(tmp_path: Path):
    sim = _sim(tmp_path)
    _add_two_bodies(sim)
    ds = sim.init_cond.copy()
    ds["mystery"] = ds.mass * 2
    old = units.UnitSystem(sim.MU2KG, sim.DU2M, sim.TU2S)
    new = units.UnitSystem(sim.MU2KG, 1000.0, sim.TU2S)
    with pytest.raises(ValueError, match="mystery"):
        units.convert_dataset(ds, old, new)


class TestSwiftestUnits(unittest.TestCase):
    def setUp(self):
        # Initialize a target and surface for testing
        self.tmpdir = tempfile.TemporaryDirectory()
        self.simdir = self.tmpdir.name

    def tearDown(self):
        # Clean up temporary directory
        self.tmpdir.cleanup()

    def test_unit_conversions(self):
        """
        Test setting standard and custom units and checks that the conversions are correct
        """
        sim = swiftest.Simulation(simdir=self.simdir)
        MSun = const.M_sun.value
        sim.set_parameter(MU="Msun")
        self.assertAlmostEqual(sim.MU_name, "MSun")
        self.assertAlmostEqual(sim.MU2KG / MSun, np.longdouble(1.0))
        self.assertAlmostEqual(sim.KG2MU * MSun, np.longdouble(1.0))
        self.assertAlmostEqual(sim.MU2KG, sim.param["MU2KG"])

        sim.set_parameter(MU2KG=1e-3)
        self.assertEqual(sim.MU_name, "g")  # a factor that matches a standard unit takes its name
        self.assertAlmostEqual(sim.MU2KG, np.longdouble(1e-3))
        self.assertAlmostEqual(sim.KG2MU, np.longdouble(1000.0))
        self.assertAlmostEqual(sim.MU2KG, sim.param["MU2KG"])

        sim.set_parameter(DU="cm")
        self.assertAlmostEqual(sim.DU_name, "cm")
        self.assertAlmostEqual(sim.DU2M, np.longdouble(1e-2))
        self.assertAlmostEqual(sim.M2DU, np.longdouble(100.0))

        sim.set_parameter(DU="km")
        self.assertAlmostEqual(sim.DU_name, "km")
        self.assertAlmostEqual(sim.DU2M, np.longdouble(1e3))


if __name__ == "__main__":
    unittest.main()


def test_quantity_inputs_are_converted(tmp_path: Path):
    """Astropy Quantities given to set_parameter, add_body and modify_body are converted to the simulation's units."""
    u = pytest.importorskip("astropy.units")
    sim = swiftest.Simulation(simdir=tmp_path, tstop=2 * u.yr, dt=1 * u.day, verbose=False)
    assert sim.param["TSTOP"] == pytest.approx(2.0)
    assert sim.param["DT"] == pytest.approx(swiftest.JD2S / swiftest.YR2S)
    # Set together with new units, a Quantity is converted to those
    sim.set_parameter(DU="km", rmin=1 * u.au, verbose=False)
    assert sim.param["CHK_RMIN"] == pytest.approx(swiftest.AU2M / 1000.0)
    sim.set_parameter(DU="AU", rmin=0.005, mtiny=1 * u.Mearth, verbose=False)
    assert sim.param["GMTINY"] == pytest.approx(sim.GU * swiftest.MEarth / swiftest.MSun)

    sim.add_body(name="Sun", rh=[0, 0, 0], vh=[0, 0, 0], mass=1 * u.Msun, radius=696000 * u.km)
    sim.add_body(name="P", a=1 * u.au, inc=0.1 * u.rad, mass=1 * u.Mearth, radius=6371 * u.km, rot=[0, 0, 360] * u.deg / u.day)
    p = sim.init_cond.sel(name="P").isel(time=0)
    assert float(p.a) == pytest.approx(1.0)
    assert float(p.inc) == pytest.approx(np.rad2deg(0.1))
    assert float(p.radius) == pytest.approx(6371e3 / swiftest.AU2M)
    assert float(p.rot[2]) == pytest.approx(360 * swiftest.YR2S / swiftest.JD2S)
    sim.modify_body(name="P", radius=2 * 6371 * u.km)
    assert float(sim.init_cond.sel(name="P").isel(time=0).radius) == pytest.approx(2 * 6371e3 / swiftest.AU2M)

    with pytest.raises(ValueError, match="radius is given in s"):
        sim.modify_body(name="P", radius=1 * u.s)
    with pytest.raises(ValueError, match="tstop is given in AU"):
        sim.set_parameter(tstop=1 * u.au)


def test_massive_body_radius_from_density(tmp_path: Path):
    """A massive body given a mass and a density, but no radius, gets the radius they imply."""
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    sim.add_solar_system_body("Sun", verbose=False)
    mass = np.array([1e21, 8e21]) * u.kg
    sim.add_body(name=["A", "B"], a=[2.0, 3.0], mass=mass, density=np.full(2, 3000.0) * u.kg / u.m**3)
    radius = sim.init_cond.radius.sel(name=["A", "B"]).isel(time=0).values * sim.DU2M
    np.testing.assert_allclose(radius, np.cbrt(3 * mass.value / (4 * np.pi * 3000.0)), rtol=1e-12)
    np.testing.assert_allclose(radius[1] / radius[0], 2.0, rtol=1e-12)


def test_to_units_returns_a_converted_copy(tmp_path: Path):
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    sim.add_body(name="Sun", rh=[0, 0, 0], vh=[0, 0, 0], mass=1.0, radius=0.005)
    sim.add_body(name="P", a=1.0, mass=3e-6, radius=4e-5)
    ic = sim.init_cond
    assert ic.attrs["DU_name"] == "AU"
    assert ic["rh"].attrs["units"] == "AU"
    assert ic["vh"].attrs["units"] == "AU / y"
    rh = ic["rh"].values.copy()

    km = ic.swiftest.to_units(DU="km", TU="s")
    np.testing.assert_allclose(km["rh"].values, rh * swiftest.AU2M / 1000.0, equal_nan=True)
    assert km["vh"].attrs["units"] == "km / s"
    assert km.attrs["TU2S"] == 1.0
    np.testing.assert_array_equal(sim.init_cond["rh"].values, rh)  # the simulation's data is not changed
    back = km.swiftest.to_units(DU="AU", TU="y")
    np.testing.assert_allclose(back["rh"].values, rh, rtol=1e-15, equal_nan=True)

    import xarray as xr

    with pytest.raises(ValueError, match="does not record its units"):
        xr.Dataset({"rh": ic["rh"]}).swiftest.to_units(DU="km")


def test_custom_unit_name_is_kept(tmp_path: Path):
    """
    A unit name of the user's own, which no factor implies, is saved with the run, read back, written by the solver
    with the output, and passed on to the external perturber simulation, as a standard name is (issue #286).
    """
    gm_mars = 42828373620699.086
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator="whm",
        MU2KG=gm_mars / constants.GC,
        MU_name="MMars",
        DU="km",
        TU="y",
        tstop=0.01,
        dt=1e-3,
        verbose=False,
    )
    sim.add_body(name="Mars", mass=1.0, radius=3389.5, rh=[0, 0, 0], vh=[0, 0, 0])
    sim.add_body(name="Deimos", a=23460.0, e=0.0, inc=1.0, mass=2.2e-9, radius=6.2)
    child = sim.add_external_perturbers(integrator="whm", host_rh=[2.28e8, 0, 0], host_vh=[0, 7.6e8, 0], verbose=False)
    child.add_body(name="Sun", mass=3.0987e6, radius=6.957e5, rh=[0, 0, 0], vh=[0, 0, 0])
    sim.run(verbose=False)
    assert sim.get_parameter(arg_list=["MU_name"], verbose=False) == {"MU_NAME": "MMars"}

    resolved = swiftest.io.read_swiftest_param(tmp_path / "data.swiftest" / "param.resolved.in", {}, verbose=False)
    assert (resolved["MU_NAME"], resolved["DU_NAME"], resolved["TU_NAME"]) == ("MMars", "km", "y")

    reopened = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert (reopened.MU_name, reopened.DU_name, reopened.TU_name) == ("MMars", "km", "y")
    assert reopened.MU2KG == sim.MU2KG
    assert reopened.external_perturbers.MU_name == "MMars"


def test_unnamed_unit_keeps_its_placeholder(tmp_path: Path):
    """A unit given only by a factor no standard unit has is named by its placeholder, which is not saved."""
    sim = swiftest.Simulation(simdir=tmp_path, MU2KG=1.234e20, DU="km", TU="d", verbose=False)
    assert sim.MU_name == "MU"
    assert "MU_NAME" not in sim.param
    assert sim.param["DU_NAME"] == "km"
