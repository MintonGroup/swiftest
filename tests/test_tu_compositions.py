"""T+U compositions, their input contract, and the standalone YAML driver."""

import subprocess

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import swiftest
from swiftest._solver import environment
from swiftest.cli import _resolve_binary_path

SCHEMES = ("PEFRL", "FOREST_RUTH")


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
    sim = system(tmp_path, "FOREST_RUTH")
    sim.set_parameter(integrator="whm")
    assert "COMPOSITION" not in sim.param
    sim.set_parameter(integrator="tu4")
    assert sim.param["COMPOSITION"] == "PEFRL"
    sim.save()
    file = tmp_path / "param.yaml"
    params = swiftest.io.read_yaml_param(file, {}, verbose=False)
    del params["COMPOSITION"], params["INTEGRATOR"]
    swiftest.io.write_yaml_param(params, file)
    assert cli(tmp_path, "tu4", "param.yaml").returncode == 0
    old = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    assert old.param["COMPOSITION"] == "PEFRL"


@pytest.mark.parametrize("changes", [{"COMPOSITION": "INVALID"}, {"COMPOSITION": "CHIN4"}, {"INTEGRATOR": "WHM"}])
def test_reject_unsupported_yaml(tmp_path, changes):
    system(tmp_path, "PEFRL").save()
    file = tmp_path / "param.yaml"
    params = swiftest.io.read_yaml_param(file, {}, verbose=False)
    swiftest.io.write_yaml_param({**params, **changes}, file)
    with pytest.raises(ValueError):
        swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert cli(tmp_path, "param.yaml").returncode != 0


def test_reject_unsupported_python(tmp_path):
    sim = system(tmp_path, "PEFRL")
    for bad in ("TYPO", "CHIN4"):
        with pytest.raises(ValueError, match="composition"):
            sim.set_parameter(composition=bad)
    sim.set_parameter(general_relativity=True)
    sim.modify_body(name="P", tau_a=50.0)
    sim.save()


@pytest.mark.parametrize("scheme", SCHEMES)
def test_output_records_composition(tmp_path, scheme):
    sim = system(tmp_path / scheme, scheme)
    sim.run()
    (tmp_path / scheme / "param.yaml").rename(tmp_path / scheme / "saved.yaml")
    assert swiftest.Simulation(simdir=tmp_path / scheme, read_data=True, verbose=False).composition == scheme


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
    if not gallery.is_file():
        pytest.skip(f"gallery script not available at {gallery}")
    result = runpy.run_path(str(gallery))
    plt.close(result["fig"])
    for scheme in SCHEMES:
        errors = result["errors"][scheme]
        assert errors[-1] < 5e-8
        assert np.log2(errors[-2] / errors[-1]) == pytest.approx(4, abs=0.02)


@pytest.mark.parametrize("scheme", SCHEMES)
def test_gr_precession_fourth_order(tmp_path, scheme):
    """GR differential perihelion advance converges at fourth order and matches the relativistic rate."""
    a, e = 0.387, 0.206
    mu = float(swiftest.constants.GMSun) * 86400.0**2 / float(swiftest.constants.AU2M) ** 3
    period = 2.0 * np.pi * np.sqrt(a**3 / mu)
    c_au_d = 299792458.0 * 86400.0 / float(swiftest.constants.AU2M)
    expected = 6.0 * np.pi * mu / (a * (1.0 - e**2) * c_au_d**2)

    def diff_precession(nstep):
        angles = []
        for gr in (False, True):
            sim = swiftest.Simulation(
                simdir=tmp_path / f"{scheme}_{nstep}_{gr}",
                integrator="tu4",
                composition=scheme,
                MU="Msun",
                DU="AU",
                TU="d",
                tstop=50.0 * period,
                dt=period / nstep,
                tstep_out=50.0 * period,
                general_relativity=gr,
                verbose=False,
            )
            sim.add_body(name="Sun", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
            sim.add_body(
                name="Mercury",
                mass=1.0e-15,
                radius=1.0e-7,
                rh=[a * (1.0 - e), 0.0, 0.0],
                vh=[0.0, np.sqrt(mu * (1.0 + 1.0e-15) * (1.0 + e) / (a * (1.0 - e))), 0.0],
            )
            sim.run()
            ds = sim.to_xarray("data").sel(name="Mercury").isel(time=-1)
            r, v = ds.rh.values, ds.vh.values
            ecc = np.cross(v, np.cross(r, v)) / (mu * (1.0 + 1.0e-15)) - r / np.linalg.norm(r)
            angles.append(np.arctan2(ecc[1], ecc[0]))
        return (angles[1] - angles[0]) / 50.0 / expected - 1.0

    asymptotic = diff_precession(320)
    assert abs(asymptotic) < (5e-6 if scheme == "PEFRL" else 2e-5)
    errs = [abs(diff_precession(n) - asymptotic) for n in (40, 80, 160)]
    assert errs[0] / errs[1] > 14.0
    assert errs[1] / errs[2] > 14.0


def _tilted_mars_sim(simdir, integrator, scheme, dt, tstop, *, gr=True, child_dt=None, ext_pert=True):
    au = swiftest.constants.AU2M
    msun = swiftest.constants.MSun
    gm_sun = swiftest.constants.GMSun * 86400.0**2 / au**3
    mars_m = 6.4171e23 / msun
    r_mars = 3389.5e3 / au
    obliq = np.deg2rad(25.19)
    mars_spin = np.array([0.3 * np.sin(obliq), 0.95 * np.sin(obliq), np.cos(obliq)])
    mars_spin = mars_spin / np.linalg.norm(mars_spin) * 360.0 / 1.025957
    kwargs = {"composition": scheme} if integrator == "tu4" else {}
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        MU="Msun",
        DU="AU",
        TU="d",
        tstop=tstop,
        dt=dt,
        tstep_out=tstop,
        rotation=True,
        general_relativity=gr,
        compute_conservation_values=True,
        verbose=False,
        **kwargs,
    )
    sim.add_body(
        name="Mars",
        mass=mars_m,
        radius=r_mars,
        rh=[0.0, 0.0, 0.0],
        vh=[0.0, 0.0, 0.0],
        rot=mars_spin,
        Ip=[0.366] * 3,
        j2rp2=1.9555e-3 * r_mars**2,
    )
    sim.add_body(
        name="Phobos",
        mass=1.0659e16 / msun,
        radius=11.1e3 / au,
        a=9376e3 / au,
        e=0.0151,
        inc=1.08,
        capom=10,
        omega=20,
        capm=30,
    )
    sim.add_body(
        name="Tp",
        a=15000e3 / au,
        e=0.02,
        inc=25.0,
        capom=70,
        omega=80,
        capm=90,
    )
    if ext_pert:
        mu = np.array([gm_sun * (1.0 + mars_m)])
        host_rh, host_vh = swiftest.core.el2xv(
            mu, np.array([1.5237]), np.array([0.0934]), np.array([1.85]), np.array([49.6]), np.array([286.5]), np.array([19.4])
        )
        mult = None if child_dt is None else round(child_dt / abs(dt))
        child = sim.add_external_perturbers(
            host_rh=np.ravel(host_rh)[:3],
            host_vh=np.ravel(host_vh)[:3],
            step_multiplier=mult,
            verbose=False,
        )
        child.add_body(name="Sun", mass=1.0, radius=6.957e8 / au, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        child.add_body(name="Jupiter", mass=9.5479e-4, radius=7e7 / au, a=5.2, e=0.048, inc=1.3, capom=100, omega=273, capm=20)
    return sim


@pytest.mark.parametrize("scheme", SCHEMES)
def test_cb_spin_and_perturbers_fourth_order(tmp_path, scheme):
    """With tilted J2, spinning CB, external perturbers, and GR, orbits and CB spin converge at 4th order."""
    ref_sim = _tilted_mars_sim(tmp_path / "ref", "whm", scheme, 0.00025, 4.0, gr=True, child_dt=4.0)
    ref_sim.run()
    ref = ref_sim.to_xarray("data").isel(time=-1)

    orb_errs = {name: [] for name in ("Phobos", "Tp")}
    spin_errs = []
    for dt in (0.004, 0.002):
        sim = _tilted_mars_sim(tmp_path / f"{scheme}_{dt}", "tu4", scheme, dt, 4.0, gr=True, child_dt=4.0)
        sim.run()
        ds = sim.to_xarray("data").isel(time=-1)
        for name in ("Phobos", "Tp"):
            r = ds.rh.sel(name=name).values
            r_ref = ref.rh.sel(name=name).values
            orb_errs[name].append(np.linalg.norm(r - r_ref) / np.linalg.norm(r_ref))
        spin_errs.append(np.linalg.norm(ds.rot.sel(name="Mars").values - ref.rot.sel(name="Mars").values))

    for name, (e0, e1) in orb_errs.items():
        assert e0 / e1 > 14.0, f"{scheme} {name}: {orb_errs[name]}"
    assert spin_errs[0] / spin_errs[1] > 14.0, f"{scheme} spin: {spin_errs}"

    cons_sim = _tilted_mars_sim(tmp_path / f"{scheme}_angmom", "tu4", scheme, 0.002, 4.0, gr=False, child_dt=4.0)
    cons_sim.run()
    ds = cons_sim.to_xarray("data")
    l_tot = (ds.L_orbit + ds.L_rot - ds.L_external_perturbers).values
    assert np.max(np.linalg.norm(l_tot - l_tot[0], axis=1)) / np.linalg.norm(l_tot[0]) < 1e-12


@pytest.mark.parametrize("scheme", SCHEMES)
def test_tilted_spin_perturbers_backward_reversible(tmp_path, scheme):
    """Backward then forward stepping returns orbits and tilted CB spin to the initial state."""
    sim = _tilted_mars_sim(tmp_path / scheme, "tu4", scheme, -0.004, -2.0, gr=True, ext_pert=False)
    init = sim.init_cond.isel(time=0)
    sim.run()
    with pytest.warns(UserWarning, match="not after the new tstart"):
        sim.init_cond_from_frame(-1, verbose=False)
    sim.run(dt=0.004, tstop=0.0)
    end = swiftest.Simulation(simdir=sim.simdir, read_data=True, verbose=False).to_xarray("data").isel(time=-1)
    assert float(end.time) == pytest.approx(0.0, abs=1e-12)
    for name in ("Phobos", "Tp"):
        for k in ("rh", "vh"):
            a, b = init[k].sel(name=name).values, end[k].sel(name=name).values
            assert np.linalg.norm(a - b) / np.linalg.norm(a) < 1e-11
    a, b = init.rot.sel(name="Mars").values, end.rot.sel(name="Mars").values
    assert np.linalg.norm(a - b) / np.linalg.norm(a) < 1e-11


@pytest.mark.parametrize("scheme", SCHEMES)
def test_non_gravitational_forces_and_ledger(tmp_path, scheme):
    """Radiation/PR drag, Yarkovsky, migration, damping, and tides work across TU compositions."""
    density_si = 1000.0
    radius_si = 1e-3
    rad_sim = swiftest.Simulation(
        simdir=tmp_path / f"rad_{scheme}",
        integrator="tu4",
        composition=scheme,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=50.0,
        dt=0.005,
        istep_out=2000,
        dump_cadence=0,
        poynting_robertson=True,
        compute_conservation_values=True,
        rotation=True,
        general_relativity=False,
        verbose=False,
    )
    rad_sim.add_solar_system_body("Sun")
    mass = 4.0 / 3.0 * np.pi * density_si * radius_si**3
    rad_sim.add_body(
        name="grain",
        a=1.0,
        e=0.1,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        radius=radius_si / rad_sim.DU2M,
        mass=mass / rad_sim.MU2KG,
        rot=[0.0, 0.0, 0.0],
        Ip=[0.4, 0.4, 0.4],
        albedo=0.3,
    )
    rad_sim.run()
    cons = rad_sim.conservation
    rad_led = rad_sim.ledger[rad_sim.ledger.name == "radiation"]
    e_orb = np.asarray(cons["KE_orbit"]) + np.asarray(cons["PE"])
    de = e_orb - e_orb[0]
    assert np.max(np.abs(de - np.asarray(rad_led.E))) / abs(e_orb[0]) < (2e-9 if scheme == "PEFRL" else 5e-8)

    def run_yarkovsky(tag, *, as_tp):
        ysim = swiftest.Simulation(
            simdir=tmp_path / f"yark_{scheme}_{tag}",
            integrator="tu4",
            composition=scheme,
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=1.0,
            dt=0.002,
            istep_out=500,
            dump_cadence=0,
            yarkovsky=True,
            general_relativity=False,
            verbose=False,
        )
        ysim.add_solar_system_body("Sun")
        r_ast = 100.0
        rho_ast = 1300.0
        m_ast = 4.0 / 3.0 * np.pi * rho_ast * r_ast**3
        spin = np.array([0.0, 0.0, 1.0]) * 360.0 / (6.0 * 3600.0) * ysim.TU2S
        body_kw = (
            {"name": "Ast", "density": rho_ast * ysim.DU2M**3 / ysim.MU2KG}
            if as_tp
            else {"name": "Ast", "mass": m_ast / ysim.MU2KG, "Ip": [0.4, 0.4, 0.4]}
        )
        ysim.add_body(
            radius=r_ast / ysim.DU2M,
            rot=spin,
            albedo=0.07,
            emissivity=0.9,
            gamma=40.0 * (ysim.TU2S**2.5) / ysim.MU2KG,
            rot_k=0.25,
            a=2.5,
            e=0.1,
            inc=0.0,
            capom=0.0,
            omega=0.0,
            capm=0.0,
            **body_kw,
        )
        ysim.run()
        return ysim.to_xarray("data").isel(time=-1).rh.sel(name="Ast").values

    assert np.allclose(run_yarkovsky("tp", as_tp=True), run_yarkovsky("pl", as_tp=False), rtol=1e-12, atol=1e-15)

    mig_sim = swiftest.Simulation(
        simdir=tmp_path / f"mig_{scheme}",
        integrator="tu4",
        composition=scheme,
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=2.0,
        dt=0.005,
        istep_out=400,
        dump_cadence=0,
        tp_damping_tau_e=5.0,
        tp_damping_tau_i=5.0,
        general_relativity=False,
        verbose=False,
    )
    mig_sim.add_solar_system_body("Sun")
    mig_sim.add_body(name="tp", a=1.0, e=0.1, inc=5.0, capom=10.0, omega=20.0, capm=30.0, tau_a=20.0)
    mig_sim.run()
    ds_mig = mig_sim.to_xarray("data").sel(name="tp").isel(time=-1)
    assert float(ds_mig.a) < 1.0 and float(ds_mig.e) < 0.1

    tide_sim = swiftest.Simulation(
        simdir=tmp_path / f"tide_{scheme}",
        integrator="tu4",
        composition=scheme,
        DU="AU",
        TU="y",
        MU="Msun",
        tides=True,
        tide_model="CONSTANT_TIME_LAG",
        rotation=True,
        compute_conservation_values=True,
        general_relativity=False,
        verbose=False,
    )
    m_p, r_p = 1.0e-3, 5.0e-4
    m_s, r_s, a0, e0 = 1.0e-7, 1.2e-4, 3.0e-3, 0.15
    n0 = np.sqrt(4.0 * np.pi**2 * (m_p + m_s) / a0**3)
    p0 = 2.0 * np.pi / n0
    tide_sim.add_body(name="Primary", mass=m_p, radius=r_p, Ip=[0.25, 0.25, 0.25], rot=[0.0, 0.0, 360.0 * 800.0], rh=[0, 0, 0], vh=[0, 0, 0])
    tide_sim.add_body(
        name="Sat",
        mass=m_s,
        radius=r_s,
        a=a0,
        e=e0,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        Ip=[0.35, 0.35, 0.35],
        rot=[0.0, 0.0, np.rad2deg(1.6 * n0)],
        k2=0.3,
        tidal_time_lag=1.0 / (2.0 * n0 * 40.0),
    )
    tide_sim.run(tstop=1.0, dt=p0 / 30.0, istep_out=200, dump_cadence=0)
    tide_cons = tide_sim.conservation
    assert np.max(np.abs(np.asarray(tide_cons["dE_numerical"]))) / abs(float(tide_cons["TE"][0])) < 1e-5
