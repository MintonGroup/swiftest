"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Regression tests for swiftest_gr_vel2pseudovel <-> swiftest_gr_pseudovel2vel conversion in WHM and Helio:
- component cancellation (vx + vy + vz == 0), which previously tripped the sum(F) convergence check on step 0;
- exact Jacobian and 1/det scaling in a strong-field / high-speed regime where (v/c)^2 and GM/(r c^2) are sizable;
- zero-velocity massive body / test particle edge case;
- rotational invariance of general-relativistic perihelion precession across starting longitudes.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import swiftest
from swiftest import constants

MU_SUN_AU_D = float(constants.GMSun) * 86400.0**2 / float(constants.AU2M) ** 3
C_AU_D = 299792458.0 * 86400.0 / float(constants.AU2M)


@pytest.mark.parametrize("integrator", ["whm", "helio"])
@pytest.mark.parametrize(
    "r_vec,v_dir",
    [
        # Sum of velocity components vanishes: sum(vh) == 0 previously caused early exit with pv == vh.
        ([0.4, 0.4, 0.0], [1.0, -1.0, 0.0]),
        ([0.15, 0.25, 0.05], [1.0, -0.5, -0.5]),
        ([0.3, -0.2, 0.1], [0.4, 0.7, -0.2]),
    ],
)
def test_gr_pseudovel_roundtrip_strong_and_canceling_velocities(tmp_path: Path, integrator: str, r_vec, v_dir) -> None:
    """
    Frame 0 converts input vh -> pv (via swiftest_gr_vel2pseudovel) and writes back vh_out (via
    swiftest_gr_pseudovel2vel). Verify round-trip accuracy in both moderate and strong 1PN regimes, including when
    sum(vh) == 0, for both massive bodies and test particles.
    """
    # Scale radius down into a strong-field regime (~0.5% 1PN shift) so Jacobian / determinant errors stand out cleanly.
    r0 = np.array(r_vec, dtype=float) * 5e-5  # ~2.5e-5 au -> 3*mu/(r*c^2) ~ 4e-3
    rmag = float(np.linalg.norm(r0))
    v_dir_arr = np.array(v_dir, dtype=float)
    v_unit = v_dir_arr / np.linalg.norm(v_dir_arr)
    v_circ = np.sqrt(MU_SUN_AU_D / rmag)
    vh_in = 0.8 * v_circ * v_unit
    dt = 2.0 * np.pi * np.sqrt(rmag**3 / MU_SUN_AU_D) / 50.0

    sim = swiftest.Simulation(
        simdir=tmp_path / f"{integrator}",
        integrator=integrator,
        DU="AU",
        TU="d",
        MU="Msun",
        tstop=dt,
        dt=dt,
        istep_out=1,
        dump_cadence=0,
        general_relativity=True,
        clean=True,
        verbose=False,
    )
    sim.add_body(name="Star", mass=1.0, radius=1e-7, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    sim.add_body(name="Planet", mass=1e-12, radius=1e-9, rh=r0, vh=vh_in)
    sim.add_body(name="Particle", rh=-r0, vh=-vh_in)
    sim.add_body(name="AtRest", rh=[0.0, 0.0, rmag], vh=[0.0, 0.0, 0.0])
    sim.run()

    pl0 = sim.frames["pl"][0]
    tp0 = sim.frames["tp"][0]
    pl_vh = np.array([float(pl0["vh"].x[0]), float(pl0["vh"].y[0]), float(pl0["vh"].z[0])])
    assert np.linalg.norm(pl_vh - vh_in) / np.linalg.norm(vh_in) < 1e-13

    for name_idx, expected in ((0, -vh_in), (1, np.zeros(3))):
        tp_vh = np.array([float(tp0["vh"].x[name_idx]), float(tp0["vh"].y[name_idx]), float(tp0["vh"].z[name_idx])])
        if np.linalg.norm(expected) == 0.0:
            assert np.linalg.norm(tp_vh) == 0.0
        else:
            assert np.linalg.norm(tp_vh - expected) / np.linalg.norm(expected) < 1e-13

    # Verify stored pseudovelocity pvh (when exposed) satisfies the inverse Saha & Tremaine (1994) Eq. 32 relation
    if "pvh" in pl0.fields:
        pl_pvh = np.array([float(pl0["pvh"].x[0]), float(pl0["pvh"].y[0]), float(pl0["pvh"].z[0])])
        inv_c2 = 1.0 / C_AU_D**2
        mu = MU_SUN_AU_D * (1.0 + 1e-12)
        g = 1.0 - inv_c2 * (0.5 * np.dot(pl_pvh, pl_pvh) + 3.0 * mu / rmag)
        assert np.linalg.norm(pl_pvh * g - vh_in) / np.linalg.norm(vh_in) < 1e-13
        assert np.linalg.norm(pl_pvh - vh_in) / np.linalg.norm(vh_in) > 1e-3


def test_gr_precession_rotationally_invariant(tmp_path: Path) -> None:
    """
    A Mercury-like orbit initialized at longitude 0 (vh = [0, v0, 0]) and rotated by 45 deg (where vx + vy == 0) must
    exhibit the same relativistic apsidal advance.
    """
    a, e = 0.387, 0.206
    period = 2.0 * np.pi * np.sqrt(a**3 / MU_SUN_AU_D)
    r0 = a * (1.0 - e)
    v0 = np.sqrt(MU_SUN_AU_D * (1.0 + 1e-15) * (1.0 + e) / r0)
    expected = 6.0 * np.pi * MU_SUN_AU_D / (a * (1.0 - e**2) * C_AU_D**2)
    norb = 20

    advances = []
    for angle_deg in (0.0, 45.0):
        ang = np.deg2rad(angle_deg)
        c_ang, s_ang = np.cos(ang), np.sin(ang)
        rh = [r0 * c_ang, r0 * s_ang, 0.0]
        vh = [-v0 * s_ang, v0 * c_ang, 0.0]
        final_ecc = []
        for gr in (False, True):
            sim = swiftest.Simulation(
                simdir=tmp_path / f"ang_{int(angle_deg)}_{gr}",
                integrator="whm",
                DU="AU",
                TU="d",
                MU="Msun",
                tstop=norb * period,
                dt=period / 100.0,
                tstep_out=norb * period,
                dump_cadence=0,
                general_relativity=gr,
                clean=True,
                verbose=False,
            )
            sim.add_body(name="star", mass=1.0, radius=0.005, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
            sim.add_body(name="planet", mass=1e-15, radius=1e-7, rh=rh, vh=vh)
            sim.run()
            data = sim.to_xarray("data").sel(name="planet")
            rf, vf = data.rh.values[-1], data.vh.values[-1]
            ecc = np.cross(vf, np.cross(rf, vf)) / (MU_SUN_AU_D * (1.0 + 1e-15)) - rf / np.linalg.norm(rf)
            final_ecc.append(np.arctan2(ecc[1], ecc[0]))
        dvarpi = (final_ecc[1] - final_ecc[0]) / norb
        advances.append(dvarpi)

    assert abs(advances[0] / expected - 1.0) < 1e-4
    assert abs(advances[1] - advances[0]) / expected < 1e-7
