"""
Tests for the Simulation setters: invalid values raise ValueError instead of being dropped with a warning, forced
changes warn whether or not the simulation is verbose, and nothing is stored until every argument is valid.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import pytest

import swiftest


@pytest.fixture
def sim(tmp_path: Path) -> swiftest.Simulation:
    return swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, istep_out=10, verbose=False)


# ---------------------------------------------------------------------------------------------------------------------
# set_simulation_time
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"istep_out": 2, "tstep_out": 0.02}, "not both"),
        ({"tstart": 2.0, "tstop": 1.0}, "tstop"),
        ({"dt": 0.0}, "dt must be a positive"),
        ({"dt": -0.1}, "dt must be a positive"),
        ({"istep_out": 0}, "istep_out"),
        ({"istep_out": 2.5}, "istep_out"),
        ({"tstep_out": -1.0}, "tstep_out"),
        ({"tstep_out": 0.001}, "shorter than the step size"),
        ({"nstep_out": 0, "istep_out": 2}, "nstep_out"),
        ({"dump_cadence": -1}, "dump_cadence"),
        ({"dump_cadence": 1.5}, "dump_cadence"),
    ],
)
def test_set_simulation_time_rejects(sim: swiftest.Simulation, kwargs: dict, match: str) -> None:
    before = dict(sim.param)
    with pytest.raises(ValueError, match=match):
        sim.set_simulation_time(**kwargs)
    assert sim.param == before, "a rejected call must not change any parameter"


def test_nstep_out_needs_an_output_interval(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, verbose=False)
    sim.param.pop("ISTEP_OUT", None)
    with pytest.raises(ValueError, match="nstep_out requires"):
        sim.set_simulation_time(nstep_out=3)


def test_tstep_out_rounds_to_nearest_step(sim: swiftest.Simulation) -> None:
    # 0.3 / 0.1 is 2.9999999999999996 in floating point: floor would give 2
    sim.set_simulation_time(dt=0.1, tstep_out=0.3)
    assert sim.param["ISTEP_OUT"] == 3


def test_tstep_out_not_whole_steps_warns(sim: swiftest.Simulation) -> None:
    with pytest.warns(UserWarning, match="not a whole number of steps"):
        sim.set_simulation_time(dt=0.1, tstep_out=0.25)
    assert sim.param["ISTEP_OUT"] in (2, 3)


def test_tstep_out_longer_than_run_is_clamped(sim: swiftest.Simulation) -> None:
    with pytest.warns(UserWarning, match="longer than the run"):
        sim.set_simulation_time(tstart=0.0, tstop=1.0, dt=0.01, tstep_out=5.0)
    assert sim.param["ISTEP_OUT"] == 100


def test_tstep_out_on_new_simulation(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, tstep_out=0.1, verbose=False)
    assert sim.param["ISTEP_OUT"] == 10


def test_unrelated_call_keeps_time_parameters(sim: swiftest.Simulation) -> None:
    sim.set_simulation_time(nstep_out=7, istep_out=10)
    sim.set_simulation_time(dump_cadence=2)
    assert sim.param["TSTOP"] == 1.0
    assert sim.param["DT"] == 0.01
    assert sim.param["ISTEP_OUT"] == 10
    assert sim.param["NSTEP_OUT"] == 7
    assert sim.param["DUMP_CADENCE"] == 2


# ---------------------------------------------------------------------------------------------------------------------
# set_feature
# ---------------------------------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"collision_model": "smash"}, "collision_model must be one of"),
        ({"collision_model": 1}, "collision_model must be one of"),
        ({"interaction_loops": "diagonal"}, "interaction_loops must be one of"),
        ({"encounter_check_loops": "brute"}, "encounter_check_loops must be one of"),
        ({"encounter_save": "all"}, "encounter_save must be one of"),
        ({"tide_model": "constant_k"}, "tide_model must be one of"),
        ({"yarkovsky_model": "other"}, "yarkovsky_model must be one of"),
        ({"minimum_fragment_mass": 1e-10, "minimum_fragment_gmass": 1e-10}, "not both"),
        ({"minimum_fragment_gmass": -1.0}, "not negative"),
    ],
)
def test_set_feature_rejects(sim: swiftest.Simulation, kwargs: dict, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sim.set_feature(**kwargs)


def test_choices_are_case_insensitive(sim: swiftest.Simulation) -> None:
    sim.set_feature(collision_model="bounce", interaction_loops="flat", encounter_save="closest")
    assert sim.param["COLLISION_MODEL"] == "BOUNCE"
    assert sim.param["INTERACTION_LOOPS"] == "FLAT"
    assert sim.param["ENCOUNTER_SAVE"] == "CLOSEST"


def test_radiation_is_not_available(sim: swiftest.Simulation) -> None:
    with pytest.raises(NotImplementedError, match="218"):
        sim.set_parameter(radiation=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sim.set_parameter(radiation=False)


@pytest.mark.parametrize("integrator", ["helio", "whm", "rmvs"])
def test_collisionless_integrators_merge(tmp_path: Path, integrator: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, verbose=False)
    assert sim.param["COLLISION_MODEL"] == "MERGE"
    with pytest.warns(UserWarning, match="merges every collision"):
        sim.set_feature(collision_model="fraggle")
    assert sim.param["COLLISION_MODEL"] == "MERGE"


@pytest.mark.parametrize(("integrator", "model"), [("symba", "BOUNCE"), ("ias15", "FRAGGLE"), ("ias15", "BOUNCE")])
def test_colliding_integrators_keep_model(tmp_path: Path, integrator: str, model: str) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, collision_model=model.lower(), verbose=False)
    assert sim.param["COLLISION_MODEL"] == model


def test_minimum_fragment_mass_converts(sim: swiftest.Simulation) -> None:
    sim.set_feature(minimum_fragment_mass=1e-9)
    assert sim.param["MIN_GMFRAG"] == pytest.approx(1e-9 * sim.GU)


def test_forced_changes_warn_when_quiet(sim: swiftest.Simulation) -> None:
    assert not sim.verbose
    with pytest.warns(UserWarning, match="rotation=False is ignored"):
        sim.set_feature(rotation=False)
    with pytest.warns(UserWarning, match="computed by default for SyMBA"):
        sim.set_feature(compute_conservation_values=False)
