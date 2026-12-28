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
        ({"dt": 0.0}, "dt must be a nonzero"),
        ({"dt": -0.1}, "a forward run a positive one"),
        ({"istep_out": 0}, "istep_out"),
        ({"istep_out": 2.5}, "istep_out"),
        ({"tstep_out": 0.0}, "tstep_out"),
        ({"tstep_out": 0.001}, "shorter than the step size"),
        ({"nstep_out": 0, "istep_out": 2}, "nstep_out"),
        ({"dump_cadence": -1}, "dump_cadence"),
        ({"dump_cadence": 1.5}, "dump_cadence"),
        ({"dump_interval": -1.0}, "dump_interval"),
        ({"dump_interval": float("nan")}, "dump_interval"),
    ],
)
def test_set_simulation_time_rejects(sim: swiftest.Simulation, kwargs: dict, match: str) -> None:
    before = dict(sim.param)
    with pytest.raises(ValueError, match=match):
        sim.set_parameter(**kwargs)
    assert sim.param == before, "a rejected call must not change any parameter"


def test_nstep_out_needs_an_output_interval(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, verbose=False)
    sim.param.pop("ISTEP_OUT", None)
    with pytest.raises(ValueError, match="nstep_out requires"):
        sim.set_parameter(nstep_out=3)


def test_tstep_out_rounds_to_nearest_step(sim: swiftest.Simulation) -> None:
    # 0.3 / 0.1 is 2.9999999999999996 in floating point: floor would give 2
    sim.set_parameter(dt=0.1, tstep_out=0.3)
    assert sim.param["ISTEP_OUT"] == 3


def test_tstep_out_not_whole_steps_warns(sim: swiftest.Simulation) -> None:
    with pytest.warns(UserWarning, match="not a whole number of steps"):
        sim.set_parameter(dt=0.1, tstep_out=0.25)
    assert sim.param["ISTEP_OUT"] in (2, 3)


def test_tstep_out_longer_than_run_is_clamped(sim: swiftest.Simulation) -> None:
    with pytest.warns(UserWarning, match="longer than the run"):
        sim.set_parameter(tstart=0.0, tstop=1.0, dt=0.01, tstep_out=5.0)
    assert sim.param["ISTEP_OUT"] == 100


def test_tstep_out_on_new_simulation(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=1.0, dt=0.01, tstep_out=0.1, verbose=False)
    assert sim.param["ISTEP_OUT"] == 10


def test_pending_tstep_out_applies_when_dt_is_set(tmp_path: Path) -> None:
    """A tstep_out given before the step size takes effect when dt is set later, and save() writes it (issue #278)."""
    sim = swiftest.Simulation(simdir=tmp_path, read_param=False, integrator="whm", tstop=10.0, tstep_out=1.0, TU="y",
                              verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Jupiter"])
    sim.set_parameter(dt=0.01)
    assert sim.param["ISTEP_OUT"] == 100
    sim.save()
    saved = swiftest.io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert saved["ISTEP_OUT"] == 100


def test_istep_out_replaces_pending_tstep_out(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, read_param=False, tstop=10.0, tstep_out=1.0, verbose=False)
    sim.set_parameter(istep_out=7)
    sim.set_parameter(dt=0.01)
    assert sim.param["ISTEP_OUT"] == 7


def test_save_warns_of_pending_tstep_out(tmp_path: Path) -> None:
    """With no step size set, save() cannot apply tstep_out, and says so rather than writing a frame every step."""
    sim = swiftest.Simulation(simdir=tmp_path, read_param=False, integrator="whm", tstop=10.0, tstep_out=1.0, TU="y",
                              verbose=False)  # fmt: skip
    sim.add_solar_system_body(["Sun", "Jupiter"])
    with pytest.warns(UserWarning, match="tstep_out = 1.0 is not in the saved parameter file"):
        sim.save()


def test_unrelated_call_keeps_time_parameters(sim: swiftest.Simulation) -> None:
    sim.set_parameter(nstep_out=7, istep_out=10)
    sim.set_parameter(dump_cadence=2)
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
        ({"collision_model": "smash"}, "is not a valid collision_model"),
        ({"collision_model": 1}, "is not a valid collision_model"),
        ({"interaction_loops": "diagonal"}, "is not a valid interaction_loops"),
        ({"encounter_check_loops": "brute"}, "is not a valid encounter_check_loops"),
        ({"encounter_save": "all"}, "is not a valid encounter_save"),
        ({"tide_model": "constant_k"}, "is not a valid tide_model"),
        ({"yarkovsky_model": "other"}, "is not a valid yarkovsky_model"),
        ({"minimum_fragment_mass": 1e-10, "minimum_fragment_gmass": 1e-10}, "not both"),
        ({"minimum_fragment_gmass": float("nan")}, "must be finite"),
    ],
)
def test_set_feature_rejects(sim: swiftest.Simulation, kwargs: dict, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sim.set_parameter(**kwargs)


def test_negative_minimum_fragment_mass_means_gmtiny(sim: swiftest.Simulation) -> None:
    sim.set_parameter(minimum_fragment_gmass=1e-10)
    sim.set_parameter(minimum_fragment_gmass=-5.0)
    assert sim.param["MIN_GMFRAG"] == -1.0


def test_choices_are_case_insensitive(sim: swiftest.Simulation) -> None:
    sim.set_parameter(collision_model="bounce", interaction_loops="flat", encounter_save="closest")
    assert sim.param["COLLISION_MODEL"] == "BOUNCE"
    assert sim.param["INTERACTION_LOOPS"] == "FLAT"
    assert sim.param["ENCOUNTER_SAVE"] == "CLOSEST"


def test_radiation_settings(sim: swiftest.Simulation) -> None:
    sim.set_parameter(radiation=True, radiation_shadow_min_radius=1e-5)
    assert sim.param["RADIATION"] is True
    assert sim.param["RADIATION_SHADOW_MIN_RADIUS"] == 1e-5
    with pytest.raises(ValueError, match="radiation_shadow_min_radius"):
        sim.set_parameter(radiation_shadow_min_radius=-1.0)


@pytest.mark.parametrize("integrator", ["helio", "whm", "rmvs"])
def test_collisionless_integrators_merge(tmp_path: Path, integrator: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, verbose=False)
    assert sim.param["COLLISION_MODEL"] == "MERGE"
    with pytest.warns(UserWarning, match="merges every collision"):
        sim.set_parameter(collision_model="fraggle")
    assert sim.param["COLLISION_MODEL"] == "MERGE"


@pytest.mark.parametrize(("integrator", "model"), [("symba", "BOUNCE"), ("ias15", "FRAGGLE"), ("ias15", "BOUNCE")])
def test_colliding_integrators_keep_model(tmp_path: Path, integrator: str, model: str) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, collision_model=model.lower(), verbose=False)
    assert sim.param["COLLISION_MODEL"] == model


def test_minimum_fragment_mass_converts(sim: swiftest.Simulation) -> None:
    sim.set_parameter(minimum_fragment_mass=1e-9)
    assert sim.param["MIN_GMFRAG"] == pytest.approx(1e-9 * sim.GU)


def test_forced_changes_warn_when_quiet(sim: swiftest.Simulation) -> None:
    assert not sim.verbose
    with pytest.warns(UserWarning, match="rotation=False is ignored"):
        sim.set_parameter(rotation=False)
    with pytest.warns(UserWarning, match="computed by default for SyMBA"):
        sim.set_parameter(compute_conservation_values=False)


# ---------------------------------------------------------------------------------------------------------------------
# getters
# ---------------------------------------------------------------------------------------------------------------------


def test_getters_accept_a_single_name(sim: swiftest.Simulation) -> None:
    assert sim.get_simulation_time(arg_list="tstop") == {"TSTOP": 1.0}
    sim.get_integrator(arg_list="integrator")
    assert sim.get_parameter(arg_list="dt") == {"DT": 0.01}
    assert sim.get_unit_system(arg_list="MU") == {"MU2KG": sim.MU2KG}


def test_getters_reject_unknown_names(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="bogus"):
        sim.get_simulation_time(arg_list=["tstop", "bogus"])
    with pytest.raises(ValueError, match="bogus"):
        sim.get_parameter(arg_list=["dt", "bogus"])
    with pytest.raises(ValueError, match="bogus"):
        sim.get_ephemeris_date(arg_list="bogus")


def test_get_distance_range_leaves_callers_list_alone(sim: swiftest.Simulation) -> None:
    names = ["rmin"]
    sim.get_distance_range(names)
    sim.get_distance_range(names)
    assert names == ["rmin"]


def test_qmin_range_name(sim: swiftest.Simulation) -> None:
    assert "CHK_QMIN_RANGE" in sim.get_distance_range("qmin_range")
    with pytest.warns(DeprecationWarning, match="qmin_range"):
        assert "CHK_QMIN_RANGE" in sim.get_distance_range("qminR")


def test_get_unit_system_reports_factors(sim: swiftest.Simulation) -> None:
    assert sim.get_unit_system() == {"MU2KG": sim.MU2KG, "DU2M": sim.DU2M, "TU2S": sim.TU2S}


def test_get_ephemeris_date_returns_the_date(sim: swiftest.Simulation) -> None:
    assert sim.get_ephemeris_date() == sim.ephemeris_date


def test_internal_quiet_calls_keep_verbose(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, tstop=0.02, istep_out=1, verbose=True)
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005, verbose=False)
    sim.add_body(name="P", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5, verbose=False)
    sim.param.pop("DT", None)
    sim.run(verbose=False)  # chooses dt itself, quietly
    assert sim.verbose is True


def test_set_parameter_verbose_still_persists_with_warning(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, verbose=True)
    with pytest.warns(FutureWarning, match="sim.verbose"):
        sim.set_parameter(dt=0.01, verbose=False)
    assert sim.verbose is False


# ---------------------------------------------------------------------------------------------------------------------
# distance range
# ---------------------------------------------------------------------------------------------------------------------


def test_rmin_must_be_below_rmax(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="rmin"):
        sim.set_parameter(rmin=10.0, rmax=1.0)
    sim.set_parameter(rmin=1e6)  # no rmax by default
    sim.set_parameter(rmin=0.01, rmax=100.0)
    with pytest.raises(ValueError, match="rmin"):
        sim.set_parameter(rmin=1e6)
    sim.set_parameter(rmin=-1.0)  # the solver reads a negative rmin as the central body radius
    assert sim.param["CHK_RMIN"] == -1.0


def test_qmin_coord_is_validated(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="qmin_coord"):
        sim.set_parameter(qmin_coord="planetocentric")
    sim.set_parameter(qmin_coord="bary")
    assert sim.param["CHK_QMIN_COORD"] == "BARY"


# ---------------------------------------------------------------------------------------------------------------------
# file settings
# ---------------------------------------------------------------------------------------------------------------------


def test_custom_output_name_survives_other_settings(sim: swiftest.Simulation) -> None:
    sim.set_parameter(output_file_name="mine.swiftest")
    sim.set_parameter(restart=True)
    sim.set_parameter(output_format="XVEL")
    assert sim.param["BIN_OUT"] == "mine.swiftest"
    assert sim.param["OUT_STAT"] == "APPEND"


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"output_file_type": "ARROWS"}, "ARROWS"),
        ({"output_file_type": "REAL8"}, "REAL8"),
        ({"output_format": "BOGUS"}, "BOGUS"),
    ],
)
def test_set_output_files_rejects(sim: swiftest.Simulation, kwargs: dict, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sim.set_output_files(**kwargs)


def test_output_format_el(sim: swiftest.Simulation) -> None:
    sim.set_parameter(output_format="el")
    assert sim.param["OUT_FORM"] == "EL"


def test_set_output_files_simdir_is_deprecated(sim: swiftest.Simulation, tmp_path: Path) -> None:
    with pytest.warns(DeprecationWarning, match="set_output_files"):
        sim.set_output_files(simdir=tmp_path / "other")
    assert sim.simdir == tmp_path / "other"


@pytest.mark.parametrize(
    ("setter", "kwargs", "key", "value"),
    [
        ("set_simulation_time", {"tstop": 3.0}, "TSTOP", 3.0),
        ("set_integrator", {"ias15_epsilon": 1e-8}, "IAS15_EPSILON", 1e-8),
        ("set_feature", {"general_relativity": False}, "GR", False),
        ("set_init_cond_files", {"init_cond_format": "EL"}, "IN_FORM", "EL"),
        ("set_output_files", {"output_format": "XVEL"}, "OUT_FORM", "XVEL"),
        ("set_distance_range", {"rmax": 500.0}, "CHK_RMAX", 500.0),
    ],
)
def test_grouped_setters_are_deprecated(sim: swiftest.Simulation, setter: str, kwargs: dict, key: str, value) -> None:
    # G10: the grouped setters pass their own arguments to set_parameter, and ignore the others as before
    with pytest.warns(DeprecationWarning, match=f"{setter}.*set_parameter"):
        getattr(sim, setter)(**kwargs, not_mine=1)
    assert sim.param[key] == value


def test_set_parameter_sets_only_what_it_is_given(sim: swiftest.Simulation) -> None:
    before = dict(sim.param)
    sim.set_parameter(tstop=7.0)
    changed = {k for k in sim.param if sim.param[k] is not before.get(k) and sim.param[k] != before.get(k)}
    assert changed == {"TSTOP"}


def test_parameter_rules_follow_the_integrator(sim: swiftest.Simulation) -> None:
    sim.set_parameter(integrator="whm", rotation=False, collision_model="FRAGGLE")
    assert sim.param["COLLISION_MODEL"] == "MERGE" and sim.param["ROTATION"] is False
    sim.set_parameter(integrator="symba")
    assert sim.param["ROTATION"] is True and sim.param["ENERGY"] is True
    sim.add_extension("ringmoons")
    assert sim.param["TIDES"] is True


def test_distance_keys_of_their_own(sim: swiftest.Simulation) -> None:
    sim.set_parameter(rmax=200.0)
    assert sim.param["CHK_EJECT"] == 200.0
    sim.set_parameter(eject=300.0, qmin=0.1, qmin_range=[0.2, 50.0])
    assert sim.param["CHK_EJECT"] == 300.0 and sim.param["CHK_QMIN"] == 0.1
    assert [float(v) for v in sim.param["CHK_QMIN_RANGE"].split()] == [0.2, 50.0]
    with pytest.raises(ValueError, match="two semimajor axes"):
        sim.set_parameter(qmin_range=[1.0])


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"init_cond_file_type": "ARROWS"}, "ARROWS"),
        ({"init_cond_format": "KEPLER"}, "KEPLER"),
        ({"init_cond_file_type": "ASCII", "init_cond_file_name": "pl.in"}, "dictionary"),
        ({"init_cond_file_type": "ASCII", "init_cond_file_name": {"PL": "pl.in"}}, "dictionary"),
        ({"init_cond_file_name": {"CB": "cb.in", "PL": "pl.in", "TP": "tp.in"}}, "single name"),
    ],
)
def test_set_init_cond_files_rejects(sim: swiftest.Simulation, kwargs: dict, match: str) -> None:
    before = dict(sim.param)
    with pytest.raises(ValueError, match=match):
        sim.set_parameter(**kwargs)
    assert sim.param == before


def test_custom_init_cond_name_survives_format_change(sim: swiftest.Simulation) -> None:
    sim.set_parameter(init_cond_file_name="start.swiftest")
    sim.set_parameter(init_cond_format="EL")
    assert sim.param["NC_IN"] == "start.swiftest"


# ---------------------------------------------------------------------------------------------------------------------
# integrator, code name, and ephemeris date
# ---------------------------------------------------------------------------------------------------------------------


def test_misspelled_integrator_suggests(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="Did you mean 'symba'"):
        sim.integrator = "simba"


def test_codename_error_is_one_message(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError) as info:
        sim.codename = "Swifty"
    assert len(info.value.args) == 1


@pytest.mark.parametrize("value", ["2020-13-45", "MCBL", "2020-01-01T25:00:00", "2020-01-01 noon"])
def test_bad_ephemeris_date_raises(sim: swiftest.Simulation, value: str) -> None:
    with pytest.raises(ValueError, match="ephemeris"):
        sim.ephemeris_date = value


def test_ephemeris_date_keywords(sim: swiftest.Simulation) -> None:
    sim.ephemeris_date = "mbcl"
    assert sim.ephemeris_date == swiftest.constants.MINTON_BCL
    sim.ephemeris_date = "2020-01-01"
    assert sim.ephemeris_date == "2020-01-01"


def test_add_solar_system_body_needs_a_body(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="name or an ephemeris_id"):
        sim.add_solar_system_body()


def test_add_solar_system_body_bad_date(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="ephemeris date"):
        sim.add_solar_system_body("Mars", date="yesterday")


# ---------------------------------------------------------------------------------------------------------------------
# remaining warnings that depended on verbose
# ---------------------------------------------------------------------------------------------------------------------


def test_mtiny_and_gmtiny_together_raise(sim: swiftest.Simulation) -> None:
    with pytest.raises(ValueError, match="mtiny or gmtiny"):
        sim.set_parameter(mtiny=1e-9, gmtiny=1e-9)


def test_unused_integrator_options_warn_when_quiet(tmp_path: Path) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, integrator="helio", verbose=False)
    with pytest.warns(UserWarning, match="only used by SyMBA"):
        sim.set_parameter(gmtiny=1e-9)
    with pytest.warns(UserWarning, match="only used by IAS15"):
        sim.set_parameter(ias15_epsilon=1e-9)


@pytest.mark.parametrize("extensions", [None, ["ringmoons"]])
def test_gmtiny_is_quiet_for_symba_family(tmp_path: Path, extensions: list[str] | None) -> None:
    sim = swiftest.Simulation(simdir=tmp_path, integrator="symba", extensions=extensions, verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        sim.set_parameter(gmtiny=1e-9)


def test_add_body_duplicate_names_raise(sim: swiftest.Simulation) -> None:
    sim.add_body(name="Sun", rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0], mass=1.0, radius=0.005)
    sim.add_body(name="A", a=1.0, e=0.0, inc=0.0, capom=0.0, omega=0.0, capm=0.0, mass=3e-6, radius=4e-5)
    with pytest.raises(ValueError, match="already in use: A"):
        sim.add_body(
            name=["A", "B"],
            a=[1.0, 2.0],
            e=[0.0, 0.0],
            inc=[0.0, 0.0],
            capom=[0.0, 0.0],
            omega=[0.0, 0.0],
            capm=[0.0, 0.0],
            mass=[3e-6, 3e-6],
            radius=[4e-5, 4e-5],
        )


def test_unknown_parameter_suggests_and_warns(tmp_path: Path) -> None:
    with pytest.warns(FutureWarning, match="did you mean 'tstop'"):
        sim = swiftest.Simulation(simdir=tmp_path, tsop=10.0, verbose=False)
    assert sim.param.get("TSTOP") != 10.0


def test_coarray_argument_of_simulation_is_used(tmp_path: Path) -> None:
    """Simulation(coarray=True) used to be dropped: named in the signature, it never reached set_parameter."""
    sim = swiftest.Simulation(simdir=tmp_path, integrator="whm", coarray=True, verbose=False)
    assert sim.param["COARRAY"] is True
    sim.write_param()
    # Left out, the parameter file's setting is kept
    assert swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False).param["COARRAY"] is True
    assert swiftest.Simulation(simdir=tmp_path / "new", integrator="whm", verbose=False).param["COARRAY"] is False
