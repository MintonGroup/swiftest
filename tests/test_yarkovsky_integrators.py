"""
The Yarkovsky force must be the same whichever integrator applies it. It depends on the body's position relative to the
Sun, so an integrator that works in Jacobi coordinates (WHM, and RMVS, which extends it) must still give the force the
heliocentric position.
"""

import numpy as np
import pytest
from test_energy_ledger import _add_veritas

import swiftest


def _yarkovsky_displacement(simdir, integrator, model):
    """
    The asteroid's heliocentric position after one year with the Yarkovsky force, minus its position without it. The
    integrators' own errors are almost the same in both runs, so the difference is the displacement the force caused.
    A companion of 0.01 solar masses at 1 AU puts the asteroid's Jacobi position about 0.01 AU from its heliocentric one,
    and moves the Sun by about 0.06 AU/y relative to the barycenter.
    """
    rh = []
    for yarkovsky in (False, True):
        sim = swiftest.Simulation(
            simdir=simdir / f"{integrator}_{yarkovsky}",
            integrator=integrator,
            DU="AU",
            TU="y",
            MU="Msun",
            tstop=1.0,
            dt=1e-3,
            istep_out=1000,
            dump_cadence=0,
            yarkovsky=yarkovsky,
            yarkovsky_model=model,
            general_relativity=False,
            verbose=False,
        )
        sim.add_solar_system_body(name=["Sun"], align_to_central_body_rotation=True)
        sim.add_body(
            name="Companion",
            mass=0.01,
            radius=1e-3,  # Far above the Yarkovsky radius threshold, so only the asteroid feels the force
            a=1.0,
            e=0.0,
            inc=30.0,  # Out of the asteroid's plane, so the Sun's reflex velocity tilts a barycentric orbit normal
            capom=0.0,
            omega=0.0,
            capm=0.0,
            rot=[0.0, 0.0, 100.0],
            Ip=[0.4, 0.4, 0.4],
            albedo=0.3,
            emissivity=0.9,
            gamma=1.0,
            rot_k=0.25,
        )
        # At high inertia the linear response decays. Keep the differential signal above roundoff.
        _add_veritas(sim, gamma_si=40.0 if model == "VOKROUHLICKY" else 4000.0)
        sim.run()
        frame = sim.frames["pl"]
        i = int(np.argmin(np.asarray(frame["mass"][-1])))
        r = frame["rh"][-1]
        rh.append(np.array([float(r.x[i]), float(r.y[i]), float(r.z[i])]))
    return rh[1] - rh[0]


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "symba", "tu4", "ias15"])
@pytest.mark.parametrize("model", ["VOKROUHLICKY", "VERAS"])
def test_yarkovsky_displacement_matches_helio(tmp_path, integrator, model):
    """
    Every integrator moves the asteroid by the same amount. The force needs the heliocentric position and velocity: WHM
    used to pass Jacobi coordinates, and helio and SyMBA barycentric velocities.
    """
    reference = _yarkovsky_displacement(tmp_path, "helio", model)
    displacement = _yarkovsky_displacement(tmp_path, integrator, model)
    assert np.linalg.norm(reference) > 1e-9
    assert np.linalg.norm(displacement - reference) / np.linalg.norm(reference) < 2e-4


def test_yarkovsky_selection(tmp_path):
    sim = swiftest.Simulation(simdir=tmp_path, verbose=False)
    assert sim.param["YARKOVSKY_MODEL"] == "VOKROUHLICKY"
    assert sim.param["YARKOVSKY_RHO_CP"] == 1.02e6
    sim.set_feature(yarkovsky_model="veras")
    assert sim.param["YARKOVSKY_MODEL"] == "VERAS"
    assert not sim.param["YARKOVSKY"]
    with pytest.raises(ValueError, match="yarkovsky_model"):
        sim.set_feature(yarkovsky_model="unknown")
    for value in (0, -1, np.inf, np.nan):
        with pytest.warns(FutureWarning, match="deprecated"), pytest.raises(ValueError, match="yarkovsky_rho_cp"):
            sim.set_feature(yarkovsky_rho_cp=value)
    assert sim.param["YARKOVSKY_NLAYER"] == 32
    sim.set_parameter(yarkovsky_nlayer=64)
    assert sim.param["YARKOVSKY_NLAYER"] == 64
    for value in (1, 0, 2.5):
        with pytest.raises(ValueError, match="yarkovsky_nlayer"):
            sim.set_parameter(yarkovsky_nlayer=value)


@pytest.mark.parametrize(
    "model,tilt,expected,rtol,nlayer",
    [
        (None, 0, 0.026165796, 0.002, None),
        # The polar seasonal drift is set by Im g = -0.0045 of a response that is almost all in phase (Re g = 0.996). The
        # default 32-layer thermal state resolves the phase of the seasonal wave to 1.3e-5 rad, which is 0.27% of Im g;
        # 64 layers bring that to 0.08%.
        ("vokrouhlicky", 90, -0.000329207, 0.004, None),
        ("vokrouhlicky", 90, -0.000329207, 0.0012, 64),
        (None, 180, -0.026165796, 0.002, None),
        ("veras", 0, 0.020087418, 0.002, None),
    ],
)
def test_circular_yarkovsky_drift(tmp_path, model, tilt, expected, rtol, nlayer):
    """Orbit-averaged drift in au/Myr from the independent Brož and matrix references in SpinBenchmarks."""
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator="rmvs",
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=500,  # Average over > 125 orbits to resolve the weak polar seasonal drift.
        dt=0.01,
        istep_out=5,
        dump_cadence=0,
        yarkovsky=True,
        yarkovsky_model=model,
        yarkovsky_nlayer=nlayer,
        general_relativity=False,
        verbose=False,
    )
    sim.add_solar_system_body(name=["Sun"])
    pole = np.radians(tilt)
    sim.add_body(
        name="Asteroid",
        radius=5.0 / sim.DU2M,
        mass=4 * np.pi * 2500 * 5**3 / (3 * sim.MU2KG),
        a=2.5,
        e=0.0,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        rot=np.array([np.sin(pole), 0, np.cos(pole)]) * 360 * sim.TU2S / 21600,
        albedo=0.1,
        emissivity=0.9,
        gamma=np.sqrt(1020) * sim.TU2S**2.5 / sim.MU2KG,
        rot_k=0.25 if model == "veras" else None,
    )
    sim.run()
    data = sim.to_xarray("data").sel(name="Asteroid")
    drift = np.polyfit(data.time, data.a, 1)[0] * 1e6
    np.testing.assert_allclose(drift, expected, rtol=rtol)
