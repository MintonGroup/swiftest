# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
"""Tests for disabling SyMBA pl-pl encounters (CHK_PLPL=False), bit-identical massive bodies, and optional rotation/energy."""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import swiftest

GM_SUN = 2.959122082855911e-4


def _make_symba_sim(
    simdir: Path,
    *,
    plpl_encounter_check: bool,
    general_relativity: bool = False,
    rotation: bool = False,
    compute_conservation_values: bool = False,
    with_tps: bool = True,
    with_colliding_tp: bool = False,
    rmin: float = 0.005,
) -> swiftest.Simulation:
    sim = swiftest.Simulation(
        simdir=str(simdir),
        integrator="symba",
        MU="Msun",
        DU="AU",
        TU="d",
        general_relativity=general_relativity,
        rotation=rotation,
        compute_conservation_values=compute_conservation_values,
        plpl_encounter_check=plpl_encounter_check,
        verbose=False,
    )
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    rj = np.array([5.2, 0.0, 0.0])
    vj = np.array([0.0, np.sqrt(GM_SUN * (1.0 + 9.5479e-4) / 5.2), 0.0])
    rs = np.array([0.0, 9.5, 0.0])
    vs = np.array([-np.sqrt(GM_SUN * (1.0 + 2.8588e-4) / 9.5), 0.0, 0.0])
    sim.add_body(name="Jupiter", mass=9.5479e-4, radius=0.000478, rh=rj, vh=vj)
    sim.add_body(name="Saturn", mass=2.8588e-4, radius=0.000403, rh=rs, vh=vs)
    if with_tps:
        # Deep pl-tp encounters (inside inner shells, reaching irec >= 2) plus optional impactors
        offsets = np.linspace(0.003, 0.04, 8)
        names = [f"tp_{i}" for i in range(len(offsets))]
        rhs = [rj + [0.0, o, 0.0] for o in offsets]
        vhs = [vj + [-0.0005, -0.0005, 0.0] for _ in offsets]
        if with_colliding_tp:
            names += ["imp_0", "imp_1"]
            rhs += [rj - [0.002, 0.0, 0.0], rj - [0.003, 0.0, 0.0]]
            vhs += [vj + [0.002, 0.0, 0.0], vj + [0.002, 0.0, 0.0]]
        sim.add_body(name=names, rh=rhs, vh=vhs)
    sim.set_parameter(t0=0.0, tstop=2.0, dt=0.05, istep_out=4, dump_cadence=1, rmin=rmin, rmax=40.0)
    return sim


@pytest.mark.parametrize("general_relativity", [False, True])
@pytest.mark.parametrize("plpl_encounter_check", [False, True])
def test_symba_pltp_encounters_preserve_bit_identical_planets(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, general_relativity: bool, plpl_encounter_check: bool
) -> None:
    """Planets undergoing pl-tp-only encounters produce bit-identical trajectories to planets-only normal-path runs."""
    # Coarrays disable the small-system fast path, so normal-path bit-identity guarantees image parity.
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "0")
    rot = plpl_encounter_check
    eng = plpl_encounter_check
    s_only = _make_symba_sim(
        tmp_path / "pl_only",
        plpl_encounter_check=plpl_encounter_check,
        general_relativity=general_relativity,
        rotation=rot,
        compute_conservation_values=eng,
        with_tps=False,
    )
    s_only.set_parameter(encounter_save="BOTH")
    s_only.run()

    s_tps = _make_symba_sim(
        tmp_path / "with_tps",
        plpl_encounter_check=plpl_encounter_check,
        general_relativity=general_relativity,
        rotation=rot,
        compute_conservation_values=eng,
        with_tps=True,
        with_colliding_tp=True,
    )
    s_tps.set_parameter(encounter_save="BOTH")
    s_tps.run()

    # Ensure deep recursion actually occurred in the pl-tp run
    traj = s_tps.encounter_log.trajectory
    assert len(traj) > 0 and np.max(np.asarray(traj.irec)) >= 2

    for name in ("Jupiter", "Saturn"):
        t_only = s_only.trajectory(name)
        t_tps = s_tps.trajectory(name)
        for comp in ("x", "y", "z"):
            np.testing.assert_array_equal(np.asarray(getattr(t_tps.rh, comp)), np.asarray(getattr(t_only.rh, comp)))
            np.testing.assert_array_equal(np.asarray(getattr(t_tps.vh, comp)), np.asarray(getattr(t_only.vh, comp)))


def test_symba_plpl_disabled_optional_rotation_and_energy_no_warnings(tmp_path: Path) -> None:
    """Disabling CHK_PLPL allows rotation=False and compute_conservation_values=False without warnings and merges cleanly."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sim = _make_symba_sim(
            tmp_path / "no_rot_no_eng",
            plpl_encounter_check=False,
            rotation=False,
            compute_conservation_values=False,
            with_tps=True,
            with_colliding_tp=True,
        )
        sim.run()

    msgs = [str(w.message) for w in caught]
    assert not any("always tracks rotation" in m or "conservation values are computed by default" in m for m in msgs)
    assert sim.param["CHK_PLPL"] is False
    assert sim.param["ROTATION"] is False
    assert sim.param["ENERGY"] is False
    assert sim.param["COLLISION_MODEL"] == "MERGE"
    assert len(sim.collision_tree) >= 1


def test_symba_plpl_disabled_planet_cb_discard_without_rot_or_energy(tmp_path: Path) -> None:
    """A massive body crossing rmin with CHK_PLPL=False, ROTATION=False, ENERGY=False is discarded cleanly."""
    sim = swiftest.Simulation(
        simdir=str(tmp_path / "pl_cb_discard"),
        integrator="symba",
        MU="Msun",
        DU="AU",
        TU="d",
        general_relativity=False,
        rotation=False,
        compute_conservation_values=False,
        plpl_encounter_check=False,
        verbose=False,
    )
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Infaller", mass=1e-6, radius=0.0001, rh=[0.02, 0.0, 0.0], vh=[-0.02, 0.0, 0.0])
    sim.add_body(name="Jupiter", mass=9.5479e-4, radius=0.000478, a=5.2, e=0.01, inc=0.0)
    sim.run(tstop=2.0, dt=0.05, istep_out=4, dump_cadence=1, rmin=0.015, rmax=40.0)
    assert len(sim.collision_tree) == 1
    assert np.isfinite(float(sim.bodies.discard_time[sim.bodies.name.to_list().index("Infaller")]))


def test_symba_coarray_and_ringmoons_validation(tmp_path: Path) -> None:
    """Validate parameter interactions between integrator='symba', coarray, plpl_encounter_check, and ringmoons."""
    sim_caf = swiftest.Simulation(
        simdir=str(tmp_path / "caf_auto"), integrator="symba", coarray=True, rotation=False, verbose=False
    )
    assert sim_caf.param["COARRAY"] is True
    assert sim_caf.param["CHK_PLPL"] is False
    assert sim_caf.param["ROTATION"] is False

    with pytest.raises(ValueError, match="plpl_encounter_check=False"):
        swiftest.Simulation(simdir=str(tmp_path / "caf_bad"), integrator="symba", coarray=True, plpl_encounter_check=True)

    with pytest.raises(ValueError, match="plpl_encounter_check=True"):
        swiftest.Simulation(
            simdir=str(tmp_path / "rm_bad"), integrator="symba", extensions=["ringmoons"], plpl_encounter_check=False
        )


def test_symba_fast_path_respects_plpl_disabled(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """With plpl_encounter_check=False, rotation=False, and energy=False, fast path runs and matches normal path."""
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1")
    s_fast = _make_symba_sim(
        tmp_path / "fast",
        plpl_encounter_check=False,
        rotation=False,
        compute_conservation_values=False,
        with_tps=False,
    )
    s_fast.run()

    log_text = (tmp_path / "fast" / "swiftest.log").read_text()
    m = re.search(r"Small-system fast path:\s+(\d+) of (\d+) steps", log_text)
    assert m is not None and int(m.group(1)) > 0

    monkeypatch.setenv("SWIFTEST_FAST_PATH", "0")
    s_norm = _make_symba_sim(
        tmp_path / "normal",
        plpl_encounter_check=False,
        rotation=False,
        compute_conservation_values=False,
        with_tps=False,
    )
    s_norm.run()

    for name in ("Jupiter", "Saturn"):
        t_fast = s_fast.trajectory(name)
        t_norm = s_norm.trajectory(name)
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(
                np.asarray(getattr(t_fast.rh, comp)), np.asarray(getattr(t_norm.rh, comp)), rtol=1e-12, atol=1e-12
            )
            np.testing.assert_allclose(
                np.asarray(getattr(t_fast.vh, comp)), np.asarray(getattr(t_norm.vh, comp)), rtol=1e-12, atol=1e-12
            )


def test_symba_fast_path_pltp_encounters_with_plpl_disabled(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Fast path with CHK_PLPL=False still initializes renc so pl-tp encounters/collisions hand back to normal path cleanly."""
    monkeypatch.setenv("SWIFTEST_FAST_PATH", "1")
    s_fast = _make_symba_sim(
        tmp_path / "fast",
        plpl_encounter_check=False,
        rotation=False,
        compute_conservation_values=False,
        with_tps=True,
        with_colliding_tp=True,
    )
    s_fast.run()

    monkeypatch.setenv("SWIFTEST_FAST_PATH", "0")
    s_norm = _make_symba_sim(
        tmp_path / "normal",
        plpl_encounter_check=False,
        rotation=False,
        compute_conservation_values=False,
        with_tps=True,
        with_colliding_tp=True,
    )
    s_norm.run()

    assert len(s_fast.collision_tree) == len(s_norm.collision_tree) >= 1
    ds_fast = s_fast.to_xarray("data", compute_elements=False).isel(time=-1)
    ds_norm = s_norm.to_xarray("data", compute_elements=False).isel(time=-1)
    n_fast = int(np.sum(~np.isnan(ds_fast.rh.sel(space="x").values)))
    n_norm = int(np.sum(~np.isnan(ds_norm.rh.sel(space="x").values)))
    assert n_fast == n_norm

    for name in ("Jupiter", "Saturn", "tp_0", "tp_7"):
        t_fast = s_fast.trajectory(name)
        t_norm = s_norm.trajectory(name)
        for comp in ("x", "y", "z"):
            np.testing.assert_allclose(
                np.asarray(getattr(t_fast.rh, comp)), np.asarray(getattr(t_norm.rh, comp)), rtol=1e-11, atol=1e-11
            )
            np.testing.assert_allclose(
                np.asarray(getattr(t_fast.vh, comp)), np.asarray(getattr(t_norm.vh, comp)), rtol=1e-11, atol=1e-11
            )
