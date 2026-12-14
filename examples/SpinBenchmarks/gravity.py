"""Check C20/J2 equivalence and isolate a rotating degree-three term."""

import tempfile
from pathlib import Path

import numpy as np
import swiftest


def simulate(field, dt, tracer, *, orbiting_spin=False):
    with tempfile.TemporaryDirectory() as d:
        sim = swiftest.Simulation(
            simdir=Path(d),
            integrator="rmvs",
            DU="AU",
            TU="y",
            MU="Msun",
            rotation=True,
            spin_precession=orbiting_spin,
            general_relativity=False,
            tstop=0.2,
            dt=dt,
            istep_out=round(0.002 / dt),
            dump_cadence=0,
            compute_conservation_values=True,
            verbose=False,
        )
        c = np.zeros((2, 4, 4))
        c[0, 0, 0] = 1
        c[0, 2, 0] = -0.01 / np.sqrt(5)
        if field == "c31":
            c[0, 3, 1] = 0.001
        params = {"j2rp2": 0.01 * 0.01**2} if field == "j2" else {"c_lm": c}
        sim.add_body(
            name="CB",
            mass=1.0,
            radius=0.01,
            rh=[0.0, 0.0, 0.0],
            vh=[0.0, 0.0, 0.0],
            rot=np.array([0.5, 0.0, np.sqrt(0.75)]) * 18000.0,
            Ip=[0.3] * 3,
            **params,
        )
        sim.add_body(
            name="Moon",
            mass=1e-5,
            radius=1e-5,
            a=0.05,
            e=0.04,
            inc=7.0,
            capom=21.0,
            omega=36.0,
            capm=0.0,
            rot=[500, 0, 1500] if orbiting_spin else [0.0] * 3,
            Ip=[0.399, 0.399, 0.4] if orbiting_spin else [0.4] * 3,
        )
        if tracer:
            sim.add_body(name="TP", a=0.08, e=0.03, inc=11.0, capom=7.0, omega=21.0, capm=0.0)
        sim.run()
        ds = sim.to_xarray("data")
        s = ds.rot.isel(name=int(orbiting_spin)).values.copy()
        n = np.cross(ds.rh.isel(name=1).values, ds.vh.isel(name=1).values)
        for x in (s, n):
            x /= np.linalg.norm(x, axis=1)[:, None]
        tilt = np.arctan2(np.linalg.norm(np.cross(s, n), axis=1), (s * n).sum(axis=1))
        cons = sim.conservation
        L = sum(np.column_stack([np.asarray(cons[key][j]) for j in "xyz"]) for key in ("L_orbit", "L_rot", "L_escape"))
        if orbiting_spin:
            # The secular spin model prescribes the orbit and records the spin-only angular impulse.
            ledger = sim.ledger
            impulse = ledger[ledger.name == "spin_precession"].L
            L -= np.column_stack([np.asarray(impulse[j]) for j in "xyz"])
        err = np.linalg.norm(L - L[0], axis=1).max() / np.linalg.norm(L[0])
        assert len(tilt) == 101 and np.isfinite(tilt).all()
        return s, n, np.degrees(tilt) * 3600, err


def separation(a, b):
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), (a * b).sum(axis=1))).max() * 3600


if __name__ == "__main__":
    shifts = []
    for dt in (2e-4, 1e-4, 5e-5, 2.5e-5):
        j, b, h = [simulate(k, dt, False) for k in ("j2", "c20", "c31")]
        print(
            "dt, max J2/C20 tilt diff, C31 final & max tilt shift, max central and orbit pole shifts [arcsec], max rel L err"
        )
        print(
            dt,
            abs(j[2] - b[2]).max(),
            (h[2] - b[2])[-1],
            abs(h[2] - b[2]).max(),
            separation(h[0], b[0]),
            separation(h[1], b[1]),
            h[3],
        )
        shifts.append((h[2] - b[2])[-1])
        assert abs(j[2] - b[2]).max() < 1e-5 and h[3] < 1e-11
    # Second order convergence of the final angular shift from adding C31.
    differences = np.diff(shifts)
    np.testing.assert_allclose(differences[:-1] / differences[1:], 4, rtol=0.03)
    assert 0.76 < shifts[-1] < 0.78
    t = simulate("c31", dt, True)
    print("max central pole shift with point tracer [arcsec]", separation(h[0], t[0]))
    assert separation(h[0], t[0]) < 1e-6

    # The orbiting body's spin responds to the evolving osculating plane. The field itself
    # is evaluated by the existing SHTOOLS force and central-body reaction torque.
    j, b, h = [simulate(k, dt, False, orbiting_spin=True) for k in ("j2", "c20", "c31")]
    print("Orbiting spin J2/C20 maximum tilt difference [arcsec]", abs(j[2] - b[2]).max())
    print("Orbiting spin C31 maximum tilt shift [arcsec]", abs(h[2] - b[2]).max())
    print("Orbiting spin C31 maximum pole separation [arcsec]", separation(h[0], b[0]))
    print("Orbiting spin maximum corrected relative L error", h[3])
    # The spin integrates small numerical differences in the osculating states.
    assert abs(j[2] - b[2]).max() < 1e-4
    assert abs(h[2] - b[2]).max() > 0.01
    assert separation(h[0], b[0]) > 0.01
    assert h[3] < 1e-11
