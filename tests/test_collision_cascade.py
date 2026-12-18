"""
A collisional cascade, in which bodies made by a collision collide again in the same step, books its energy in
E_collisions once, so that the energy closes.
"""

from __future__ import annotations

import numpy as np

import swiftest


def test_merge_cascade_energy_closes(tmp_path):
    """
    A and B collide head-on and merge. The merged body is larger than either and overlaps C, which neither A nor B
    reached, so a second pass of the same step merges it with C. The energy change of both passes, and only that, goes
    into E_collisions.
    """
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator="symba",
        tstop=0.02,
        dt=0.001,
        tstep_out=0.01,
        collision_model="merge",
        MU="Msun",
        DU="AU",
        TU="y",
        verbose=False,
    )
    sim.clean()
    sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0, 0, 0], vh=[0, 0, 0])
    m, radius = 3e-6, 2e-4
    v = 2 * np.pi
    sim.add_body(
        name=["A", "B", "C"],
        mass=[m, m, m],
        radius=[radius, radius, radius],
        # C is 4.3e-4 AU from where A and B meet: beyond their reach (4e-4) but inside the merged body's (4.5e-4)
        rh=[[1.0, -3e-4, 0.0], [1.0, 3e-4, 0.0], [1.0 + 4.3e-4, 0.0, 0.0]],
        vh=[[0.0, v + 0.5, 0.0], [0.0, v - 0.5, 0.0], [0.0, v, 0.0]],
        rot=[[0, 0, 0]] * 3,
        Ip=[[0.4] * 3] * 3,
    )
    sim.run()

    # Both merges happen in the same step: the second pass of a cascade
    log = (tmp_path / "collisions.log").read_text()
    times = [line.split("t =")[1].strip() for line in log.splitlines() if "Collision between massive bodies" in line]
    assert len(times) == 2
    assert times[0] == times[1]
    final = sim.to_xarray().isel(time=-1)
    assert int(np.isfinite(final.mass.values).sum()) == 2  # The Sun and one merged body

    c = sim.conservation
    te = np.asarray(c.TE)
    budget = (te - np.asarray(c.E_collisions) - te[0]) / abs(te[0])
    # What is left is the integration error of the close approach (3e-7); booking the cascade from the energy before
    # its first pass left 1e-2
    np.testing.assert_allclose(budget, 0, atol=1e-5)
