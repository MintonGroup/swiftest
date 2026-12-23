"""T+U compositions, their input contract, and the standalone YAML driver."""

import subprocess

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import swiftest
from swiftest._solver import environment
from swiftest.cli import _resolve_binary_path

SCHEMES = ("FOREST_RUTH", "PEFRL", "CHIN4")


def system(path, scheme, n=128):
    sim = swiftest.Simulation(
        simdir=path,
        integrator="tu",
        composition=scheme,
        general_relativity=False,
        rotation=False,
        close_encounter_check=False,
        rmin=0.0,
        qmin=0.0,
        dt=1 / n,
        tstop=1.0,
        istep_out=n // 2,
        verbose=False,
    )
    # Unequal masses and a passive particle exercise the reflex term in the force gradient.
    sim.add_body(name="A", Gmass=1.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="B", Gmass=0.4, rh=[1.0, 0.0, 0.0], vh=[0.0, 1.0, 0.2])
    sim.add_body(name="C", Gmass=0.3, rh=[-1.0, 0.0, 0.0], vh=[0.0, -1.0, 0.0])
    sim.add_body(name="P", rh=[0.0, 1.5, 0.0], vh=[-0.9, 0.0, 0.1])
    return sim


def endpoint(sim):
    ds = sim.to_xarray("data").sel(name=["B", "C", "P"]).isel(time=-1)
    return np.r_[ds.rh.values.ravel(), ds.vh.values.ravel()]


@pytest.mark.parametrize("scheme", SCHEMES)
def test_convergence(tmp_path, scheme):
    """An inertial reference includes all four bodies, even the accelerating origin."""

    def rhs(t, y):
        x = y[:12].reshape(4, 3)
        dr = x[None, :, :] - x[:, None, :]
        dist = np.linalg.norm(dr, axis=-1)
        np.fill_diagonal(dist, np.inf)
        accel = ((np.array([1.0, 0.4, 0.3, 0.0]) / dist**3)[:, :, None] * dr).sum(axis=1)
        return np.r_[y[12:], accel.ravel()]

    initial = [
        0.0,
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        -1.0,
        0.0,
        0.0,
        0.0,
        1.5,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
        0.2,
        0.0,
        -1.0,
        0.0,
        -0.9,
        0.0,
        0.1,
    ]
    ref = solve_ivp(rhs, (0, 1), initial, method="DOP853", rtol=3e-14, atol=1e-15)
    assert ref.success
    state = ref.y[:, -1].reshape(2, 4, 3)
    expected = (state[:, 1:] - state[:, :1]).ravel()
    errors = []
    for n in (32, 64, 128):
        sim = system(tmp_path / str(n), scheme, n)
        sim.run()
        errors.append(np.max(abs(endpoint(sim) - expected)))
    np.testing.assert_allclose(np.array(errors[:-1]) / errors[1:], 16, rtol=0.12)


def cli(path, *args):
    binary = _resolve_binary_path("swiftest")
    return subprocess.run([binary, *args, "quiet"], cwd=path, env=environment(binary), capture_output=True, text=True, timeout=30)


@pytest.mark.parametrize("scheme", SCHEMES)
def test_yaml_driver_and_restart(tmp_path, scheme):
    full = system(tmp_path / "full", scheme)
    full.run()
    part = system(tmp_path / "part", scheme.lower())
    part.set_parameter(tstop=0.5)
    part.save()
    file = part.simdir / "param.yaml"
    params = swiftest.io.read_yaml_param(file, {}, verbose=False)
    assert (params["INTEGRATOR"], params["COMPOSITION"]) == ("TU", scheme)
    read = swiftest.Simulation(simdir=part.simdir, read_param=True, verbose=False)
    assert read.get_integrator()["COMPOSITION"] == scheme
    result = cli(part.simdir, "param.yaml")
    assert result.returncode == 0, result.stdout + result.stderr
    swiftest.io.write_yaml_param(dict(params, TSTOP=1.0, RESTART=True), file)
    result = cli(part.simdir, "tu", "param.yaml")
    assert result.returncode == 0, result.stdout + result.stderr
    resumed = swiftest.Simulation(simdir=part.simdir, read_data=True, verbose=False)
    np.testing.assert_array_equal(endpoint(resumed), endpoint(full))


def test_legacy_and_switch(tmp_path):
    sim = system(tmp_path, "PEFRL")
    sim.set_parameter(integrator="whm")
    assert "COMPOSITION" not in sim.param
    sim.set_parameter(integrator="tu4")
    assert sim.param["COMPOSITION"] == "FOREST_RUTH"
    sim.save()
    file = tmp_path / "param.yaml"
    params = swiftest.io.read_yaml_param(file, {}, verbose=False)
    del params["COMPOSITION"], params["INTEGRATOR"]
    swiftest.io.write_yaml_param(params, file)
    assert cli(tmp_path, "tu4", "param.yaml").returncode == 0
    old = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert old.param["COMPOSITION"] == "FOREST_RUTH"


@pytest.mark.parametrize("changes", [{"COMPOSITION": "INVALID"}, {"GR": True}, {"INTEGRATOR": "WHM"}])
def test_reject_unsupported_yaml(tmp_path, changes):
    system(tmp_path, "CHIN4").save()
    file = tmp_path / "param.yaml"
    params = swiftest.io.read_yaml_param(file, {}, verbose=False)
    swiftest.io.write_yaml_param({**params, **changes}, file)
    with pytest.raises(ValueError):
        swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert cli(tmp_path, "param.yaml").returncode != 0


def test_reject_unsupported_python(tmp_path):
    sim = system(tmp_path, "CHIN4")
    with pytest.raises(ValueError, match="composition"):
        sim.set_parameter(composition="TYPO")
    with pytest.raises(ValueError, match="GR"):
        sim.set_parameter(general_relativity=True)
    sim.set_parameter(general_relativity=False)
    sim.modify_body(name="P", tau_a=50.0)
    with pytest.raises(ValueError, match="tau_a"):
        sim.save()


def test_output_records_composition(tmp_path):
    sim = system(tmp_path, "CHIN4")
    sim.run()
    (tmp_path / "param.yaml").rename(tmp_path / "saved.yaml")
    assert swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False).composition == "CHIN4"


def test_yaml_only_and_explicit_invocations(tmp_path):
    sim = system(tmp_path, "PEFRL")
    sim.save()
    binary = _resolve_binary_path("swiftest")
    result = subprocess.run(
        [binary, "param.yaml"], cwd=tmp_path, env=environment(binary), capture_output=True, text=True, timeout=30
    )
    assert result.returncode == 0, result.stdout + result.stderr
    direct = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert direct.composition == "PEFRL"
    assert np.isfinite(endpoint(direct)).all()


@pytest.mark.parametrize("scheme", SCHEMES)
def test_reverse_steps(tmp_path, scheme):
    sim = system(tmp_path, scheme)
    sim.run(dt=-1 / 128, tstop=-1.0)
    initial = sim.to_xarray("data").sel(name=["B", "C", "P"]).isel(time=0)
    expected = np.r_[initial.rh.values.ravel(), initial.vh.values.ravel()]
    with pytest.warns(UserWarning, match="not after the new tstart"):
        sim.init_cond_from_frame(-1, verbose=False)
    sim.run(dt=1 / 128, tstop=0.0)
    np.testing.assert_allclose(endpoint(sim), expected, rtol=0, atol=2e-13)


def test_figure_eight_gallery(tmp_path, monkeypatch):
    """The rounded figure eight converges to the independent trajectory for every composition."""
    import runpy
    from pathlib import Path

    plt = pytest.importorskip("matplotlib.pyplot")
    monkeypatch.setattr(plt, "show", lambda: None)
    gallery = Path(__file__).resolve().parents[1] / "examples" / "01-basic_simulations" / "1.5-figure_eight.py"
    result = runpy.run_path(str(gallery))
    plt.close(result["fig"])
    for scheme in SCHEMES:
        errors = result["errors"][scheme]
        assert errors[-1] < 5e-8
        assert np.log2(errors[-2] / errors[-1]) == pytest.approx(4, abs=0.02)
