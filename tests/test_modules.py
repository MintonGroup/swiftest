"""
Tests for the helper modules: dataset methods return new objects, the tool and catalogue helpers don't change what they
are given, the spherical harmonics helpers honour their arguments, and the Arrow writer and reader keep what the
simulation holds.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import physical_properties, shgrav, tool
from swiftest.arrow_data import SwiftestArrowStore


@pytest.fixture
def sim(tmp_path: Path) -> swiftest.Simulation:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=0.1, dt=0.01, istep_out=5, rotation=True, verbose=False)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, rotphase=45.0)
    sim.add_body(name="P", a=1.0, e=0.05, inc=3.0, capom=10.0, omega=20.0, capm=30.0, mass=3e-6, radius=4e-5)
    sim.add_body(name="T1", a=1.5, e=0.02, inc=2.0, capom=10.0, omega=20.0, capm=30.0)
    return sim


# data.py


def test_rotate_returns_a_new_dataset(sim: swiftest.Simulation) -> None:
    data = sim.init_cond
    vh = data["vh"].values.copy()
    rotated = data.swiftest.rotate(pole=[0.0, 1.0, 1.0])
    np.testing.assert_array_equal(sim.init_cond["vh"].values, vh)
    assert not np.allclose(rotated["vh"].values, vh, equal_nan=True)


def test_rotate_applies_a_stack_in_sequence(sim: swiftest.Simulation) -> None:
    # DA3: a stack of rotation vectors is applied one after another, the first one first
    from scipy.spatial.transform import Rotation

    data = sim.init_cond
    stack = np.array([[0.0, 0.0, np.pi / 2], [np.pi / 2, 0.0, 0.0]])
    rotated = data.swiftest.rotate(rotvec=stack)
    rh = data["rh"].sel(name="P").values.reshape(-1, 3)
    expected = Rotation.from_rotvec(stack[1]).apply(Rotation.from_rotvec(stack[0]).apply(rh))
    np.testing.assert_allclose(rotated["rh"].sel(name="P").values.reshape(-1, 3), expected, rtol=1e-12, atol=1e-15)
    # A single rotation vector is unchanged
    one = data.swiftest.rotate(rotvec=stack[0])
    np.testing.assert_allclose(
        one["rh"].sel(name="P").values.reshape(-1, 3), Rotation.from_rotvec(stack[0]).apply(rh), rtol=1e-12, atol=1e-15
    )


def test_xv2el_without_time_dimension(sim: swiftest.Simulation) -> None:
    frame = sim.init_cond.isel(time=0).drop_vars(["a", "e", "inc", "capom", "omega", "capm"], errors="ignore")
    elements = frame.swiftest.xv2el()
    assert float(elements["a"].sel(name="P")) == pytest.approx(1.0)


def test_magnitude(sim: swiftest.Simulation) -> None:
    mag = sim.init_cond["rh"].swiftest.magnitude()
    assert mag.name == "rh_mag"
    np.testing.assert_allclose(mag.isel(time=0).values, np.linalg.norm(sim.init_cond["rh"].isel(time=0).values, axis=-1))


def test_accessor_on_a_plain_dataset(sim: swiftest.Simulation) -> None:
    import xarray as xr

    plain = xr.Dataset(sim.init_cond.data_vars, coords=sim.init_cond.coords)
    assert type(plain) is xr.Dataset
    elements = plain.swiftest.xv2el()
    assert type(elements) is xr.Dataset
    assert float(elements["a"].sel(name="P").isel(time=0)) == pytest.approx(1.0)
    assert type(plain["vh"].swiftest.magnitude()) is xr.DataArray


def test_old_dataset_methods_warn_and_still_chain(sim: swiftest.Simulation) -> None:
    """The methods of the deprecated SwiftestDataset forward to the accessor, and their results keep the old methods."""
    with pytest.warns(DeprecationWarning, match=r"ds\.swiftest\.h2b\(\)"):
        barycentric = sim.init_cond.h2b()
    assert isinstance(barycentric, swiftest.SwiftestDataset)
    with pytest.warns(DeprecationWarning, match=r"ds\.swiftest\.b2h\(\)"):
        back = barycentric.b2h()
    np.testing.assert_allclose(back["rh"].values, sim.init_cond["rh"].values, atol=1e-14, equal_nan=True)
    with pytest.warns(DeprecationWarning, match=r"da\.swiftest\.magnitude\(\)"):
        sim.init_cond["rh"].magnitude()


# tool.py


def test_wrap_angle_scalar_and_array() -> None:
    assert tool.wrap_angle(370.0) == pytest.approx(10.0)
    assert tool.wrap_angle(-1e-20) == 0.0
    angles = np.array([-30.0, 0.0, 360.0, 725.0])
    np.testing.assert_allclose(tool.wrap_angle(angles), [330.0, 0.0, 0.0, 5.0])
    np.testing.assert_array_equal(angles, [-30.0, 0.0, 360.0, 725.0])


# physical_properties.py


def test_catalogue_is_read_only() -> None:
    catalogue = physical_properties._catalog()
    with pytest.raises(TypeError):
        catalogue["earth"] = None  # type: ignore[index]
    assert physical_properties.get_physical_properties("Earth") is not None


# shgrav.py


def test_shgrav_without_pyshtools(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(sys.modules, "pyshtools", None)
    with pytest.raises(ModuleNotFoundError, match=r"pip install swiftest\[pyshtools\]"):
        shgrav.clm_from_ellipsoid(6.4e23, 3900.0, 3.4e6)


def test_shgrav_honours_lmax() -> None:
    pytest.importorskip("pyshtools")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert shgrav.clm_from_ellipsoid(6.4e23, 3900.0, 3.4e6, 3.39e6, 3.37e6, lmax=4).shape == (2, 5, 5)
    with pytest.warns(UserWarning, match="lmax=8"):
        assert shgrav.clm_from_ellipsoid(6.4e23, 3900.0, 3.4e6, 3.39e6, 3.37e6, lmax=8).shape == (2, 9, 9)


def test_clm_from_relief() -> None:
    pysh = pytest.importorskip("pyshtools")
    grid = pysh.SHGrid.from_ellipsoid(lmax=6, a=3.4e6, b=3.39e6, c=3.37e6).to_array()
    assert shgrav.clm_from_relief(6.4e23, 3900.0, grid, lmax=4).shape == (2, 5, 5)


# arrow_data.py


def test_arrow_init_cond_keeps_cb_rotphase_and_gu(sim: swiftest.Simulation) -> None:
    import json

    import pyarrow.ipc as ipc

    sim.save()
    ic = sim.simdir / sim.param["NC_IN"]
    with ipc.open_stream(ic / "frames.arrows") as reader:
        frames = reader.read_all()
    assert frames["cb_rotphase"].to_pylist() == [pytest.approx(45.0)]
    meta = json.loads((ic / "metadata.json").read_text())
    assert meta["GU"] == pytest.approx(sim.GU)


def test_arrow_writer_needs_one_central_body(sim: swiftest.Simulation, tmp_path: Path) -> None:
    from swiftest.arrow_data import write_arrow_init_cond

    frame = sim.init_cond.drop_vars("particle_type")
    frame["id"] = frame["id"] + 1  # no body with id 0
    with pytest.raises(ValueError, match="exactly one central body"):
        write_arrow_init_cond(frame, sim.param, tmp_path / "ic.swiftest", verbose=False)


def test_arrow_writer_fallback_treats_zero_gmass_as_test_particle(sim: swiftest.Simulation, tmp_path: Path) -> None:
    from swiftest.arrow_data import write_arrow_init_cond

    out = write_arrow_init_cond(sim.init_cond.drop_vars("particle_type"), sim.param, tmp_path / "ic.swiftest", verbose=False)
    import pyarrow.ipc as ipc

    with ipc.open_stream(out / "frames.arrows") as reader:
        frames = reader.read_all()
    assert frames["npl"].to_pylist() == [1] and frames["ntp"].to_pylist() == [1]


def test_trajectory_unknown_id_raises(sim: swiftest.Simulation) -> None:
    sim.run(verbose=False)
    assert len(sim.trajectory("P")) > 0
    with pytest.raises(KeyError, match="99"):
        sim.trajectory(99)
    with SwiftestArrowStore(sim.simdir / sim.param["BIN_OUT"]) as store:
        assert store.resolve_body_id(1) == 1


# init_cond.py


def test_horizons_vectors_reuses_the_last_answer() -> None:
    from types import SimpleNamespace

    from swiftest import init_cond

    def no_request():
        raise AssertionError("a second request was made")

    table = {"x": [1.0]}
    jpl = SimpleNamespace(query_type="vectors", table=table, vectors=no_request)
    assert init_cond._horizons_vectors(jpl) is table


# _log.py


def test_progress_messages_use_logging(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], caplog: pytest.LogCaptureFixture
) -> None:
    import logging

    with caplog.at_level(logging.INFO, logger="swiftest"):
        sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
        sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005)
    assert "Adding bodies: Sun" in caplog.text
    assert "Adding bodies" not in capsys.readouterr().out  # verbose=False prints nothing

    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5, verbose=True)
    assert "Adding bodies: P" in capsys.readouterr().out  # verbose prints, as before
