"""Drive Broz's reference Fortran and an independent vector step from the same RMVS states."""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import swiftest
from scipy.interpolate import CubicHermiteSpline

YEAR = 365.25
W0 = 2 * np.pi / 21600


class Reference:
    """Locate the external table and compiled drivers without modifying the external checkout."""

    def __init__(self, src, build):
        self.case = src / "test_10m_3_ye_yorp_coll"
        self.build = build
        # The reference file gives M_omega/C and M_epsilon/C in SI. Match the reader’s zero cutoff.
        table = np.loadtxt(src / "fg_functions_K1e-3/160.y")
        angles = np.radians(table[:, 0])
        rates = table[:, 1:3].copy()
        rates[abs(rates[:, 1]) < 1e-21, 1] = 0
        self.curve = CubicHermiteSpline(angles, rates, np.gradient(rates, angles, axis=0))
        self.rates = rates


def norm(x):
    return np.linalg.norm(x, axis=-1)


def angle(a, b):
    return np.arctan2(norm(np.cross(a, b)), (a * b).sum(axis=-1))


def spin_step(reference, state, s, w, mu, radius, rho, years):
    """Match one forward Euler step for shape 160, away from poles, stall and tilt limiting."""
    r, v = state[:3], state[3:]
    n = np.cross(r, v)
    n /= norm(n)
    a = 1 / (2 / norm(r) - v.dot(v) / mu)
    factor = 0.33 * (2.5 / a) ** 2 * (1000 / radius) ** 2 * (2500 / rho) * years * YEAR * 86400
    f, g = reference.curve(angle(n, s))
    assert w > 1e-8
    de = factor * g / w
    assert abs(de) < np.deg2rad(10)
    u = s.dot(n) * s - n
    assert norm(u) > 1e-10
    s = np.cos(de) * s + np.sin(de) * u / norm(u)
    s /= norm(s)
    w += factor * f
    return s, w


def forward(reference, xv, mu, radius, rho, years, tilt):
    # Input states use AU and days. Spin is in rad/s, density in kg/m^3 and radius in m.
    s0 = np.array([np.sin(tilt), 0.0, np.cos(tilt)])
    header = [len(xv), years * YEAR, mu, radius, rho, W0, *s0]
    data = "\n".join(" ".join(map(str, row)) for row in [header, *xv]) + "\n"
    proc = subprocess.run(
        [reference.build / "replay"],
        cwd=reference.case,
        input=data,
        capture_output=True,
        check=True,
        text=True,
    )
    ref = np.array([list(map(float, row.split()[1:])) for row in proc.stdout.splitlines() if row.startswith("SPIN")])
    assert ref.shape == (len(xv), 4), proc.stdout
    pred = []
    s, w = s0.copy(), W0
    for state in xv:
        s, w = spin_step(reference, state, s, w, mu, radius, rho, years)
        pred.append([w, *s])
    pred = np.array(pred)
    dw = abs(pred[:, 0] - ref[:, 0]).max()
    ds = angle(pred[:, 1:], ref[:, 1:]).max()
    print(f"{len(xv)} steps of {years} yr, R={radius} m, max |omega error|={dw:.6g} rad/s, max pole error={ds:.6g} rad")
    assert dw < 1e-16 and ds < 1e-12
    return ref


def trajectory():
    with tempfile.TemporaryDirectory() as d:
        sim = swiftest.Simulation(
            simdir=Path(d),
            integrator="rmvs",
            DU="AU",
            TU="d",
            MU="Msun",
            rotation=False,
            general_relativity=False,
            tstop=1000 * YEAR,
            dt=YEAR / 100,
            istep_out=100,
            dump_cadence=0,
            verbose=False,
        )
        sim.add_body(name="Sun", mass=1.0, radius=0.00465, rh=[0.0] * 3, vh=[0.0] * 3)
        sim.add_body(
            name="Perturber",
            mass=0.001,
            radius=0.00045,
            a=5.2,
            e=0.02,
            inc=12.0,
            capom=7.0,
            omega=0.0,
            capm=0.0,
        )
        sim.add_body(name="Tracer", a=2.43, e=0.05, inc=5.0, capom=30.0, omega=41.0, capm=0.0)
        mu = float(sim.init_cond.Gmass.isel(name=0).item())
        sim.run()
        ds = sim.to_xarray("data").sel(name="Tracer")
        xv = np.hstack([ds.rh.values, ds.vh.values])
        assert xv.shape == (1001, 6) and np.isfinite(xv).all()
        return xv, mu


if __name__ == "__main__":
    reference = Reference(Path(sys.argv[1]), Path(sys.argv[2]))
    mu = 0.01720209895**2
    test = np.array([[2.5, 0.0, 0.0, 0.0, np.sqrt(mu / 2.5), 0.0]])
    tilt = np.pi / 3
    result = forward(reference, test, mu, 1000, 2500, 10, tilt)[0]
    delta = [result[0] - W0, angle(result[1:], np.array([0, 0, 1])) - tilt]
    target = 0.33 * 10 * YEAR * 86400 * reference.rates[2] / np.array([1, W0])
    print("Fortran change in rad/s and rad", *delta, "expected", *target)
    np.testing.assert_allclose(delta, target, rtol=1e-8, atol=0)
    xv, mu = trajectory()
    normals = np.cross(xv[:, :3], xv[:, 3:])
    print("net orbital pole motion (deg)", np.degrees(angle(normals[-1], normals[0])))
    for initial in (60, 120):
        for years in (10, 5, 2, 1):
            r = forward(reference, xv[years::years], mu, 100, 2500, years, np.radians(initial))
            print(
                "initial tilt parameter, final rate and tilt (rad/s, deg)",
                initial,
                r[-1, 0],
                np.degrees(angle(normals[-1], r[-1, 1:])),
            )
