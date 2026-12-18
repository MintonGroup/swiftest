# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
"""Tests for Solar System Sun rotation alignment (#96), true anomaly input (#57), ID modification (#32), and h2b/b2h bindings (#100)."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

import swiftest
from swiftest import init_cond


# ---------------------------------------------------------------------------
# Issue #96: Sun central body + align_to_central_body_rotation=True
# ---------------------------------------------------------------------------
def test_sun_mass_rotation_does_not_query_horizons() -> None:
    """Sun physical properties and spin vector must resolve locally without querying JPL Horizons."""
    with patch.object(init_cond, "horizons_query", side_effect=AssertionError("horizons_query must not be called for Sun")):
        for sun_id in ("Sun", "sun", "0", 0, "10", ["Sun"]):
            props = swiftest.get_solar_system_body_mass_rotation(sun_id, verbose=False)
            assert np.isclose(props["Gmass"], swiftest.GMSun)
            assert np.isclose(props["radius"], swiftest.RSun)
            assert np.all(np.isfinite(props["rot"]))
            assert np.linalg.norm(props["rot"]) > 0.0


def test_add_solar_system_body_second_call_sun_aligned(tmp_path: Path) -> None:
    """Adding Solar System bodies across multiple calls with Sun as CB and rotation alignment matches a single call."""
    real_get_body = init_cond.get_solar_system_body
    fake_planets = {
        "Earth": {
            "name": "Earth",
            "ephemeris_id": "399",
            "rh": np.array([1.0 * swiftest.AU2M, 0.2 * swiftest.AU2M, 0.05 * swiftest.AU2M]),
            "vh": np.array([-5000.0, 29000.0, 1000.0]),
            "Gmass": 3.986004418e14,
            "mass": 3.986004418e14 / swiftest.GC,
            "radius": 6.371e6,
            "rhill": 1.5e9,
            "Ip": np.array([0.0, 0.0, 0.3307]),
            "rot": np.array([0.0, 0.0, 360.0 / 86164.1]),
            "j2rp2": 1083e-6 * 6.371e6**2,
            "j4rp4": -2e-6 * 6.371e6**4,
        },
        "Mars": {
            "name": "Mars",
            "ephemeris_id": "499",
            "rh": np.array([-1.2 * swiftest.AU2M, 0.9 * swiftest.AU2M, -0.04 * swiftest.AU2M]),
            "vh": np.array([-14000.0, -19000.0, 800.0]),
            "Gmass": 4.282837e13,
            "mass": 4.282837e13 / swiftest.GC,
            "radius": 3.3895e6,
            "rhill": 1.08e9,
            "Ip": np.array([0.0, 0.0, 0.3644]),
            "rot": np.array([0.0, 0.0, 360.0 / 88642.7]),
            "j2rp2": 1960e-6 * 3.3895e6**2,
            "j4rp4": -19e-6 * 3.3895e6**4,
        },
    }

    def mocked_get_body(name, *args, **kwargs):
        if name == "Sun":
            return real_get_body(name, *args, **kwargs)
        # Return fresh copies so in-place unit scaling never mutates the fixture
        return {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in fake_planets[name].items()}

    with (
        patch.object(init_cond, "get_solar_system_body", side_effect=mocked_get_body),
        patch.object(init_cond, "horizons_query", side_effect=AssertionError("horizons_query must not be called")),
    ):
        sim1 = swiftest.Simulation(simdir=str(tmp_path / "one_call"), rotation=True)
        sim1.add_solar_system_body(["Sun", "Earth", "Mars"], align_to_central_body_rotation=True, verbose=False)

        sim2 = swiftest.Simulation(simdir=str(tmp_path / "two_calls"), rotation=True)
        sim2.add_solar_system_body(["Sun", "Earth"], align_to_central_body_rotation=True, verbose=False)
        sim2.add_solar_system_body("Mars", align_to_central_body_rotation=True, verbose=False)

    for body in ("Sun", "Earth", "Mars"):
        np.testing.assert_allclose(
            sim2.init_cond["rh"].sel(name=body).values,
            sim1.init_cond["rh"].sel(name=body).values,
            atol=1e-13,
            rtol=1e-13,
        )
        np.testing.assert_allclose(
            sim2.init_cond["vh"].sel(name=body).values,
            sim1.init_cond["vh"].sel(name=body).values,
            atol=1e-13,
            rtol=1e-13,
        )
        np.testing.assert_allclose(
            sim2.init_cond["rot"].sel(name=body).values,
            sim1.init_cond["rot"].sel(name=body).values,
            atol=1e-13,
            rtol=1e-13,
        )


# ---------------------------------------------------------------------------
# Issue #57: True anomaly `f` input in add_body and modify_body
# ---------------------------------------------------------------------------
def test_add_and_modify_body_true_anomaly(tmp_path: Path) -> None:
    """Verify true anomaly ``f`` works for elliptic, circular, parabolic, and hyperbolic orbits."""
    sim = swiftest.Simulation(simdir=str(tmp_path / "true_anom"), rotation=False, general_relativity=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])

    # Elliptic, circular, parabolic, and hyperbolic test cases
    cases = [
        ("ellip_0", 1.5, 0.3, 5.0, 40.0, 75.0, 0.0),
        ("ellip_45", 2.0, 0.4, 12.0, 120.0, 210.0, 45.0),
        ("ellip_180", 2.5, 0.25, 3.0, 15.0, 300.0, 180.0),
        ("ellip_270", 3.0, 0.6, 8.0, 250.0, 110.0, 270.0),
        ("circ_123", 1.2, 0.0, 4.0, 30.0, 0.0, 123.4),
        ("para_45", 1.0, 1.0, 10.0, 80.0, 140.0, 45.0),
        ("para_300", 1.0, 1.0, 10.0, 80.0, 140.0, 300.0),
        ("hyp_30", 1.5, 1.5, 15.0, 50.0, 90.0, 30.0),
        ("hyp_320", 1.5, 1.5, 15.0, 50.0, 90.0, 320.0),
    ]
    sim.add_body(
        name=[c[0] for c in cases],
        a=[c[1] for c in cases],
        e=[c[2] for c in cases],
        inc=[c[3] for c in cases],
        capom=[c[4] for c in cases],
        omega=[c[5] for c in cases],
        f=[c[6] for c in cases],
    )

    ds_el = sim.init_cond.swiftest.xv2el()
    for bname, a_in, e_in, inc_in, capom_in, omega_in, f_in in cases:
        ds_b = ds_el.sel(name=bname).isel(time=0)
        f_out = float(ds_b["f"].values) % 360.0
        # At exact periapsis/apoapsis (0/180 deg), acos(1 - eps) in xv2el has O(sqrt(eps)) ~ 3e-6 deg floor
        f_tol = 1e-5 if (f_in % 180.0 == 0.0) else 1e-10
        assert np.isclose(f_out, f_in % 360.0, atol=f_tol), f"{bname}: got f={f_out}, expected {f_in}"
        assert np.isclose(float(ds_b["a"].values), a_in, rtol=1e-11)
        assert np.isclose(float(ds_b["e"].values), e_in, atol=1e-11)
        assert np.isclose(float(ds_b["inc"].values), inc_in, atol=1e-10)
        assert np.isclose(float(ds_b["capom"].values), capom_in, atol=1e-10)
        if e_in > 0.0:
            assert np.isclose(float(ds_b["omega"].values), omega_in, atol=f_tol)

    # Modify true anomaly on an existing body (reusing its existing eccentricity)
    sim.modify_body(name="ellip_45", f=215.5)
    f_mod = float(sim.init_cond.swiftest.xv2el()["f"].sel(name="ellip_45").isel(time=0).values) % 360.0
    assert np.isclose(f_mod, 215.5, atol=1e-10)

    # Validation errors
    with pytest.raises(ValueError, match="mean anomaly"):
        sim.add_body(name="bad_both", a=1.0, e=0.1, capm=10.0, f=10.0)
    with pytest.raises(ValueError, match="cartesian"):
        sim.add_body(name="bad_xv", rh=[1.0, 0.0, 0.0], vh=[0.0, 6.28, 0.0], f=10.0)
    with pytest.raises(ValueError, match="parabolic"):
        sim.add_body(name="bad_para", a=1.0, e=1.0, f=180.0)
    with pytest.raises(ValueError, match="asymptote"):
        sim.add_body(name="bad_hyp", a=1.0, e=1.5, f=150.0)


# ---------------------------------------------------------------------------
# Issue #32: Modify body ID via modify_body
# ---------------------------------------------------------------------------
def test_modify_body_id_and_run(tmp_path: Path) -> None:
    """Verify modify_body can reassign IDs (via new_id or name+id), swap IDs, validate constraints, and persist through a run."""
    sim = swiftest.Simulation(simdir=str(tmp_path / "mod_id"), rotation=False, general_relativity=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Jupiter", a=5.2, e=0.048, mass=9.5479e-4, radius=0.000478)
    sim.add_body(name=["tp_1", "tp_2"], a=[2.0, 2.5], e=[0.05, 0.1])

    # Reassign via new_id
    sim.modify_body(name="tp_1", new_id=101)
    assert int(sim.init_cond["id"].sel(name="tp_1").values) == 101

    # Reassign via (name, id) shorthand
    sim.modify_body(name="tp_2", id=102)
    assert int(sim.init_cond["id"].sel(name="tp_2").values) == 102

    # Select by id and reassign via new_id
    sim.modify_body(id=101, new_id=201)
    assert int(sim.init_cond["id"].sel(name="tp_1").values) == 201

    # Swap IDs between two bodies in a single call
    sim.modify_body(name=["tp_1", "tp_2"], new_id=[102, 201])
    assert int(sim.init_cond["id"].sel(name="tp_1").values) == 102
    assert int(sim.init_cond["id"].sel(name="tp_2").values) == 201

    # Validation checks
    with pytest.raises(ValueError, match="already in use"):
        sim.modify_body(name="tp_1", new_id=201)
    with pytest.raises(ValueError, match="Duplicate"):
        sim.modify_body(name=["tp_1", "tp_2"], new_id=[300, 300])
    with pytest.raises(ValueError, match="non-negative"):
        sim.modify_body(name="tp_1", new_id=-5)
    with pytest.raises(ValueError, match="central body"):
        sim.modify_body(name="Sun", new_id=50)
    with pytest.raises(ValueError, match="id=0"):
        sim.modify_body(name="tp_1", new_id=0)

    # Confirm custom IDs survive a real Fortran WHM run and Arrow readback
    sim.run(integrator="whm", tstop=0.1, dt=0.01, istep_out=5, dump_cadence=1)
    tp_ids = sorted(int(x) for x in sim.frames.tp.id[-1].to_list())
    assert tp_ids == [102, 201]
    body_map = dict(zip(sim.bodies.name.to_list(), sim.bodies.id.to_list(), strict=True))
    assert body_map["tp_1"] == 102
    assert body_map["tp_2"] == 201


# ---------------------------------------------------------------------------
# Issue #100: Barycentric <-> heliocentric conversion bindings
# ---------------------------------------------------------------------------
def test_core_h2b_and_b2h_bindings_and_dataset(tmp_path: Path) -> None:
    """Verify swiftest.core.h2b/b2h and ds.swiftest.h2b/b2h match Fortran barycentric conservation and round-trip."""
    sim = swiftest.Simulation(simdir=str(tmp_path / "coords"), rotation=False, general_relativity=False)
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Jupiter", a=5.2, e=0.048, inc=1.3, capom=100.0, omega=273.0, capm=20.0, mass=9.5479e-4, radius=0.000478)
    sim.add_body(name="Saturn", a=9.5, e=0.056, inc=2.5, capom=113.0, omega=339.0, capm=140.0, mass=2.8588e-4, radius=0.000403)
    sim.add_body(name="tp_0", a=2.5, e=0.1, inc=3.0, capom=45.0, omega=60.0, capm=90.0)

    # 1. All bodies together (CB at index 0)
    ds0 = sim.init_cond.isel(time=0)
    gmass = ds0["Gmass"].values
    rh = ds0["rh"].values
    vh = ds0["vh"].values

    rb, vb = swiftest.core.h2b(gmass, rh, vh)
    gmass_clean = np.nan_to_num(gmass, nan=0.0)
    # Center of mass position and total momentum must vanish in barycentric frame
    np.testing.assert_allclose(np.sum(gmass_clean[:, None] * rb, axis=0), np.zeros(3), atol=1e-14)
    np.testing.assert_allclose(np.sum(gmass_clean[:, None] * vb, axis=0), np.zeros(3), atol=1e-14)

    rh_rt, vh_rt = swiftest.core.b2h(rb, vb)
    np.testing.assert_allclose(rh_rt, rh, atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(vh_rt, vh, atol=1e-14, rtol=1e-14)

    # 2. Separate central body mode (mirrors Arrow frame.cb + frame.pl/tp layout)
    gm_cb = float(gmass[0])
    rb_orb, vb_orb, rbcb, vbcb = swiftest.core.h2b(gmass[1:], rh[1:], vh[1:], GMcb=gm_cb, return_cb=True)
    np.testing.assert_allclose(rbcb, rb[0], atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(vbcb, vb[0], atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(rb_orb, rb[1:], atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(vb_orb, vb[1:], atol=1e-14, rtol=1e-14)

    rh_orb_rt, vh_orb_rt = swiftest.core.b2h(rb_orb, vb_orb, rbcb=rbcb, vbcb=vbcb)
    np.testing.assert_allclose(rh_orb_rt, rh[1:], atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(vh_orb_rt, vh[1:], atol=1e-14, rtol=1e-14)

    # 3. Parity against Fortran integrator's own computed cb.rb / cb.vb in Arrow frames
    sim.run(integrator="helio", tstop=0.1, dt=0.01, istep_out=10, dump_cadence=1, compute_conservation_values=True)
    f_end = sim.frames[-1]
    pl_gm = np.asarray(f_end.pl.Gmass)
    pl_rh = np.column_stack([np.asarray(f_end.pl.rh.x), np.asarray(f_end.pl.rh.y), np.asarray(f_end.pl.rh.z)])
    pl_vh = np.column_stack([np.asarray(f_end.pl.vh.x), np.asarray(f_end.pl.vh.y), np.asarray(f_end.pl.vh.z)])
    _, _, rbcb_end, vbcb_end = swiftest.core.h2b(pl_gm, pl_rh, pl_vh, GMcb=float(f_end.cb.Gmass), return_cb=True)
    np.testing.assert_allclose(rbcb_end, [float(f_end.cb.rb.x), float(f_end.cb.rb.y), float(f_end.cb.rb.z)], atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(vbcb_end, [float(f_end.cb.vb.x), float(f_end.cb.vb.y), float(f_end.cb.vb.z)], atol=1e-14, rtol=1e-14)

    # 4. ds.swiftest.h2b() / .b2h() round-trip
    ds_b = sim.init_cond.swiftest.h2b()
    np.testing.assert_allclose(ds_b["rb"].isel(time=0).values, rb, atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(ds_b["vb"].isel(time=0).values, vb, atol=1e-14, rtol=1e-14)
    ds_h = ds_b.swiftest.b2h()
    np.testing.assert_allclose(ds_h["rh"].isel(time=0).values, rh, atol=1e-14, rtol=1e-14)
    np.testing.assert_allclose(ds_h["vh"].isel(time=0).values, vh, atol=1e-14, rtol=1e-14)

    # 5. Empty array and shape validation edge cases
    er, ev, ecb_r, ecb_v = swiftest.core.h2b([], np.empty((0, 3)), np.empty((0, 3)), return_cb=True)
    assert er.shape == (0, 3) and ev.shape == (0, 3)
    np.testing.assert_array_equal(ecb_r, np.zeros(3))
    np.testing.assert_array_equal(ecb_v, np.zeros(3))
    er2, ev2 = swiftest.core.b2h(np.empty((0, 3)), np.empty((0, 3)))
    assert er2.shape == (0, 3) and ev2.shape == (0, 3)

    with pytest.raises(ValueError, match="same number"):
        swiftest.core.h2b([1.0], np.zeros((2, 3)), np.zeros((2, 3)))
    with pytest.raises(ValueError, match="shape"):
        swiftest.core.b2h(np.zeros((2, 3)), np.zeros((2, 3)), rbcb=[0.0, 0.0])
