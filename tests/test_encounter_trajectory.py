"""
Copyright 2026 - The Minton Group at Purdue University.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

from __future__ import annotations

import awkward as ak
import numpy as np
import pytest

import swiftest

AU = swiftest.constants.AU2M
MARS_M = 6.4171e23 / swiftest.constants.MSun


def _run(simdir, encounter_save):
    """A moon passes 0.3 Hill radii from a test particle while a third moon perturbs both from outside the encounter."""
    a_moon = 23463e3 / AU
    r_hill = a_moon * (1e-4 / 3) ** (1 / 3)
    sim = swiftest.Simulation(simdir=simdir, integrator="symba", MU="Msun", DU="AU", TU="d", tstop=1.2, dt=0.004,
                              tstep_out=0.4, encounter_save=encounter_save, verbose=False)  # fmt: skip
    sim.add_body(name="Mars", mass=MARS_M, radius=3389.5e3 / AU, rh=[0, 0, 0], vh=[0, 0, 0])
    sim.add_body(name="Big", mass=1e-4 * MARS_M, radius=50e3 / AU, a=a_moon, e=0.0, inc=0.0, capom=0, omega=0, capm=15.0)
    sim.add_body(name="Far", mass=1e-4 * MARS_M, radius=50e3 / AU, a=3 * a_moon, e=0.0, inc=0.0, capom=0, omega=0,
                 capm=200.0)  # fmt: skip
    sim.add_body(name="Tp", a=a_moon - 2.15 * r_hill, e=0.0, inc=0.0, capom=0, omega=0, capm=0.0)
    sim.run()
    return sim


def test_trajectory_snapshots_do_not_change_the_dynamics(tmp_path):
    """Saving encounter trajectories must leave the integration bit-for-bit unchanged.

    The snapshot used to overwrite the masks that the integrator uses: at the start of a step with an encounter it left
    only the bodies outside encounters unmasked, so the bodies in the encounter missed their top-level kicks.
    """
    ref = _run(tmp_path / "none", "NONE")
    traj = _run(tmp_path / "trajectory", "TRAJECTORY")
    assert len(traj.encounter_log.trajectory) > 0, "the test needs an encounter"
    f_ref, f_traj = ref.frames[-1], traj.frames[-1]
    for btype in ("pl", "tp"):
        for vec in ("rh", "vh"):
            v_ref = getattr(getattr(f_ref, btype), vec)
            v_traj = getattr(getattr(f_traj, btype), vec)
            for c in "xyz":
                np.testing.assert_array_equal(
                    ak.to_numpy(getattr(v_traj, c)), ak.to_numpy(getattr(v_ref, c)), err_msg=f"{btype}.{vec}.{c}"
                )


if __name__ == "__main__":
    pytest.main([__file__])
