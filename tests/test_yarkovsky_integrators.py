"""
The Yarkovsky force must be the same whichever integrator applies it. It depends on the body's position relative to the
Sun, so an integrator that works in Jacobi coordinates (WHM, and RMVS, which extends it) must still give the force the
heliocentric position.
"""

import numpy as np
import pytest
from test_energy_ledger import _add_veritas

import swiftest


def _yarkovsky_displacement(simdir, integrator):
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
        _add_veritas(sim)
        sim.run()
        frame = sim.frames["pl"]
        i = int(np.argmin(np.asarray(frame["mass"][-1])))
        r = frame["rh"][-1]
        rh.append(np.array([float(r.x[i]), float(r.y[i]), float(r.z[i])]))
    return rh[1] - rh[0]


@pytest.mark.parametrize("integrator", ["whm", "rmvs", "symba"])
def test_yarkovsky_displacement_matches_helio(tmp_path, integrator):
    """
    Every integrator moves the asteroid by the same amount. The force needs the heliocentric position and velocity: WHM
    used to pass Jacobi coordinates, and helio and SyMBA barycentric velocities.
    """
    reference = _yarkovsky_displacement(tmp_path, "helio")
    displacement = _yarkovsky_displacement(tmp_path, integrator)
    assert np.linalg.norm(reference) > 1e-9
    assert np.linalg.norm(displacement - reference) / np.linalg.norm(reference) < 2e-4
