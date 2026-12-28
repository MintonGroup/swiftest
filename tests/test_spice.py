"""
Solar System bodies from SPICE kernels (``add_solar_system_body(..., source="spice")``) and ephemeris epochs with a time of
day.

Most tests stand in a small fake for spiceypy, so they need neither spiceypy nor a network. One test reads the DE421
lunar orientation from NAIF's generic kernels and is skipped without spiceypy.
"""

from __future__ import annotations

import types

import numpy as np
import pytest
from astropy.time import Time
from scipy.spatial.transform import Rotation

import swiftest
from swiftest import spice
from swiftest.orientation import rotation_from_attitude
from swiftest.physical_properties import epoch_jd_tdb
from swiftest.simulation import _parse_ephemeris_date

AU_KM = 149597870.7


class FakeSpice(types.SimpleNamespace):
    """
    A stand-in for spiceypy: circular heliocentric orbits in the ecliptic, and one body frame spinning about the
    ecliptic z axis.
    """

    SPIN = 2 * np.pi / 86400.0  # rad/s, one turn a day

    class NotFoundError(Exception):
        pass

    class SpiceyError(Exception):
        short = "SPICE(SPKINSUFFDATA)"

    def __init__(self):
        exceptions = types.SimpleNamespace(NotFoundError=self.NotFoundError, SpiceyError=self.SpiceyError)
        super().__init__(utils=types.SimpleNamespace(exceptions=exceptions), loaded=[], calls=[])
        self.radius = {"10": 0.0, "399": 1.0, "301": 1.00257, "4": 1.52, "3": 1.0}  # au

    def furnsh(self, path):
        self.loaded.append(path)

    def unload(self, path):
        self.loaded.remove(path)

    def bods2c(self, name):
        codes = {"SUN": 10, "EARTH": 399, "MOON": 301, "MARS BARYCENTER": 4}
        if name.upper() not in codes:
            raise self.NotFoundError(name)
        return codes[name.upper()]

    def _helio(self, body, et):
        code = str(self.bods2c(body)) if not body.lstrip("-").isdigit() else body
        if code not in self.radius:
            raise self.SpiceyError(f"no data for {body}")
        a = self.radius[code] * AU_KM
        if a == 0.0:
            return np.zeros(6)
        n = np.sqrt(1.32712440018e11 / a**3)
        theta = n * et
        return np.array([a * np.cos(theta), a * np.sin(theta), 0.0, -a * n * np.sin(theta), a * n * np.cos(theta), 0.0])

    def spkezr(self, target, et, frame, abcorr, observer):
        assert (frame, abcorr) == ("ECLIPJ2000", "NONE")
        assert self.loaded, "kernels must be loaded"
        self.calls.append(("spkezr", target, et))
        return self._helio(target, et) - self._helio(observer, et), 0.0

    def sxform(self, frame, to, et):
        assert to == "ECLIPJ2000"
        if frame != "TEST_FIXED":
            raise self.SpiceyError(f"unknown frame {frame}")
        angle = self.SPIN * et
        rotation = Rotation.from_euler("z", angle).as_matrix()
        derivative = self.SPIN * np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]) @ rotation
        out = np.zeros((6, 6))
        out[:3, :3] = out[3:, 3:] = rotation
        out[3:, :3] = derivative
        return out


@pytest.fixture
def fake_spice(monkeypatch, tmp_path):
    """The fake spiceypy, with two local files standing in for kernels."""
    fake = FakeSpice()
    monkeypatch.setattr(spice, "_spiceypy", lambda: fake)
    kernels = []
    for name in ("test.bsp", "test.tf"):
        path = tmp_path / name
        path.write_text("fake kernel")
        kernels.append(str(path))
    fake.kernels = kernels
    return fake


# -- epochs ------------------------------------------------------------------------------------------------------------


def test_epochs_take_a_time_of_day():
    assert _parse_ephemeris_date("2025-01-01") == "2025-01-01"
    assert _parse_ephemeris_date("2025-01-01 06:30") == "2025-01-01T06:30:00.000000"
    assert _parse_ephemeris_date("2025-01-01T00:00:00") == "2025-01-01"  # midnight TDB is the plain date
    # A Time in another scale is converted to TDB: 00:00 UTC is 69.18 s later in TDB in 2025
    assert _parse_ephemeris_date(Time("2025-01-01", scale="utc")).startswith("2025-01-01T00:01:09.18")
    assert _parse_ephemeris_date(Time("2025-01-01", scale="tdb")) == "2025-01-01"
    for bad in ("2025-13-01", "junk", "2025-01-01T25:00"):
        with pytest.raises(ValueError, match="not a valid ephemeris date"):
            _parse_ephemeris_date(bad)
    with pytest.raises(ValueError, match="single epoch"):
        _parse_ephemeris_date(Time(["2025-01-01", "2025-01-02"]))
    with pytest.raises(TypeError):
        _parse_ephemeris_date(2025)


def test_epoch_julian_dates():
    assert epoch_jd_tdb("2000-01-01") == 2451544.5
    assert epoch_jd_tdb("2000-01-01T12:00:00.000000") == 2451545.0
    sim = swiftest.Simulation(read_param=False, verbose=False)
    sim.ephemeris_date = Time("2025-01-01 12:00", scale="tdb")
    assert sim.ephemeris_date == "2025-01-01T12:00:00.000000"


# -- kernels -----------------------------------------------------------------------------------------------------------


def test_kernel_paths(tmp_path, monkeypatch):
    local = tmp_path / "mine.bsp"
    local.write_text("x")
    assert spice.kernel_path(local) == local
    with pytest.raises(FileNotFoundError, match="does not exist"):
        spice.kernel_path(str(tmp_path / "missing.bsp"))
    with pytest.raises(FileNotFoundError, match="unknown kind of kernel"):
        spice.kernel_path("notakernel.xyz")

    # A bare name is looked for in the NAIF folders for its kind, in order, skipping those where it is missing
    import urllib.error

    tried = []

    def download(url, cache, show_progress):
        tried.append(url)
        if "a_old_versions" not in url:
            raise urllib.error.HTTPError(url, 404, "Not Found", None, None)
        return str(local)

    monkeypatch.setattr("astropy.utils.data.download_file", download)
    assert spice.kernel_path("de421.bsp") == local
    assert tried == [
        f"{spice.NAIF_GENERIC_KERNELS}spk/planets/de421.bsp",
        f"{spice.NAIF_GENERIC_KERNELS}spk/planets/a_old_versions/de421.bsp",
    ]


def test_kernels_are_loaded_once_and_unloaded(fake_spice):
    with spice.loaded(fake_spice.kernels):
        assert len(fake_spice.loaded) == 2
        spice.body_state("EARTH", 2451545.0, fake_spice.kernels)
        assert len(fake_spice.loaded) == 2  # not loaded again inside the block
    assert fake_spice.loaded == []
    with pytest.raises(ValueError, match="needs kernels"), spice.loaded([]):
        pass


def test_spiceypy_is_optional(monkeypatch):
    import builtins

    real_import = builtins.__import__

    def no_spiceypy(name, *args, **kwargs):
        if name == "spiceypy":
            raise ImportError(name)
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", no_spiceypy)
    with pytest.raises(ImportError, match=r"swiftest\[spice\]"):
        spice._spiceypy()

    # Asking for a SPICE source without spiceypy says so before any kernel is looked up or downloaded.
    monkeypatch.setattr(spice, "kernel_path", lambda kernel: pytest.fail("looked up a kernel without spiceypy"))
    sim = swiftest.Simulation(read_param=False, verbose=False)
    with pytest.raises(ImportError, match="needs spiceypy"):
        sim.add_solar_system_body("Earth", source="spice", kernels=["de440s.bsp"])
    with pytest.raises(ImportError, match="needs spiceypy"):
        swiftest.init_cond.get_solar_system_body("Earth", source="spice", kernels=["de440s.bsp"])


# -- states and orientations -------------------------------------------------------------------------------------------


def test_states_and_orientation(fake_spice):
    jd = 2451545.25  # six hours after J2000: the body frame has turned a quarter turn
    r, v = spice.body_state("EARTH", jd, fake_spice.kernels)
    expected = fake_spice._helio("EARTH", 0.25 * 86400.0)
    np.testing.assert_allclose(r, expected[:3] * 1e3)
    np.testing.assert_allclose(v, expected[3:] * 1e3)
    assert spice.body_state("PHOBOS", jd, fake_spice.kernels) is None  # unknown to SPICE
    with pytest.raises(ValueError, match="no ephemeris of 499"):
        spice.body_state(499, jd, fake_spice.kernels)

    attitude, spin = spice.body_orientation("TEST_FIXED", jd, fake_spice.kernels)
    np.testing.assert_allclose(rotation_from_attitude(attitude).as_matrix(), Rotation.from_euler("z", 90, degrees=True).as_matrix(), atol=1e-12)
    np.testing.assert_allclose(spin, [0.0, 0.0, 360.0 / 86400.0], atol=1e-15)
    with pytest.raises(ValueError, match="cannot orient the frame NOPE"):
        spice.body_orientation("NOPE", jd, fake_spice.kernels)


def test_add_solar_system_body_from_spice(fake_spice):
    sim = swiftest.Simulation(read_param=False, DU="km", TU="d", MU="kg", rotation=True, verbose=False)
    epoch = Time("2000-01-01 18:00", scale="tdb")
    sim.add_solar_system_body(
        ["Sun", "Earth", "Mars"], date=epoch, source="spice", kernels=fake_spice.kernels, body_frame={"Earth": "TEST_FIXED"}
    )
    ds = sim.init_cond.isel(time=0)
    et = 0.25 * 86400.0
    np.testing.assert_allclose(ds.sel(name="Earth").rh.values, fake_spice._helio("EARTH", et)[:3], rtol=1e-12)
    np.testing.assert_allclose(ds.sel(name="Earth").vh.values, fake_spice._helio("EARTH", et)[3:] * 86400.0, rtol=1e-12)
    # Mars is its system barycenter (include_moons=True), NAIF 4
    np.testing.assert_allclose(ds.sel(name="Mars").rh.values, fake_spice._helio("4", et)[:3], rtol=1e-12)
    np.testing.assert_allclose(ds.sel(name="Earth").rot.values, [0.0, 0.0, 360.0], atol=1e-9)  # deg/day
    assert np.all(np.isfinite(ds.sel(name="Earth").attitude.values))
    assert np.all(np.isnan(ds.sel(name="Mars").attitude.values))  # no body frame
    assert fake_spice.loaded == []

    # A planetocentric system subtracts the central body's SPICE state
    moon = swiftest.Simulation(read_param=False, DU="km", TU="d", MU="kg", verbose=False)
    moon.add_solar_system_body(["Earth", "Moon"], date=epoch, include_moons=False, source="spice", kernels=fake_spice.kernels)
    expected = fake_spice._helio("MOON", et) - fake_spice._helio("EARTH", et)
    np.testing.assert_allclose(moon.init_cond.isel(time=0).sel(name="Moon").rh.values, expected[:3], rtol=1e-9)


def test_spice_argument_checks(fake_spice):
    sim = swiftest.Simulation(read_param=False, rotation=True, verbose=False)
    with pytest.raises(ValueError, match="for source='spice'"):
        sim.add_solar_system_body("Earth", kernels=fake_spice.kernels)
    with pytest.raises(ValueError, match="for source='spice'"):
        sim.add_solar_system_body("Earth", body_frame="TEST_FIXED")
    with pytest.raises(ValueError, match="needs kernels"):
        sim.add_solar_system_body("Earth", source="spice")
    with pytest.raises(ValueError, match="mapping from body names"):
        sim.add_solar_system_body(["Sun", "Earth"], source="spice", kernels=fake_spice.kernels, body_frame="TEST_FIXED")
    with pytest.raises(ValueError, match="align_to_central_body_rotation"):
        sim.add_solar_system_body(
            "Earth", source="spice", kernels=fake_spice.kernels, body_frame="TEST_FIXED", align_to_central_body_rotation=True
        )
    with pytest.raises(TypeError, match="refplane"):
        swiftest.init_cond.get_solar_system_body("Earth", source="spice", kernels=fake_spice.kernels, refplane="earth")
    with pytest.raises(ValueError, match="source must be"):
        swiftest.init_cond.get_solar_system_body("Earth", source="naif")


# -- a real kernel ---------------------------------------------------------------------------------------------------


def test_de421_lunar_orientation():
    """The DE421 lunar principal axes at 2025 January 1, 00:00 UTC, as SPICE gives them (example 3.5)."""
    pytest.importorskip("spiceypy")
    kernels = ["moon_pa_de421_1900-2050.bpc", "moon_080317.tf"]
    try:
        attitude, spin = spice.body_orientation("MOON_PA", Time("2025-01-01", scale="utc").tdb.jd, kernels)
    except OSError as err:  # no network to fetch the kernels
        pytest.skip(f"Cannot fetch the NAIF kernels: {err}")
    axes = np.array(
        [
            [-0.473517394081664, -0.880783676490047, -0.00118014015509845],
            [0.880438383613875, -0.473368468791925, 0.0273960838985252],
            [-0.0246886646357515, 0.0119334815650796, 0.999623960225164],
        ]
    )
    np.testing.assert_allclose(rotation_from_attitude(attitude).as_matrix(), axes, atol=1e-9)
    np.testing.assert_allclose(spin * 86400.0, [-0.007247983765952193, 0.35703227423908956, 13.17182908712966], rtol=1e-8)
