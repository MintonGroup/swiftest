"""Compare the native accelerations on a common Kepler orbit and isolate the secular work."""

import argparse
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from benchmark import build
from compare import Reference
from coupled import integrate

AU = 149597870700.0
DAY = 86400.0
MU = 0.00029591220819207774  # au^3/day^2 for Swiftest's Sun
YEAR = 365.25
SIGMA = 5.670374419e-8
L = 3.828e26
C = 299792458.0
RHO = 2500.0
EPS = 0.9
ABS = 0.9  # 1 - Bond albedo
A = 2.5
MEAN_MOTION = np.sqrt(MU / A**3)
K_ROT = 0.25


def norm(x):
    return np.linalg.norm(x, axis=-1)


def rotate(v, axis, theta):
    """Vector rotation, positive by the right-hand rule."""
    return (
        v * np.cos(theta)[:, None] + np.cross(axis, v) * np.sin(theta)[:, None] + np.outer((v @ axis) * (1 - np.cos(theta)), axis)
    )


def evaluate(exe, tilt=60.0, ecc=0.03, inc=1.0, peri=21.0, radius=5.0, conductivity=0.001, hours=6.0, n=1024):
    # Longitude of ascending node = 0. Tilt here is relative to the reference z axis.
    i, arg, pole = np.radians([inc, peri, tilt])
    normal = np.array([0.0, -np.sin(i), np.cos(i)])
    spin = np.array([np.sin(pole), 0.0, np.cos(pole)])
    p = np.array([np.cos(arg), np.sin(arg) * np.cos(i), np.sin(arg) * np.sin(i)])
    q = np.cross(normal, p)
    omega = 2 * np.pi / (hours * 3600)
    gamma = np.sqrt(conductivity * 1500 * 680)
    mean = 2 * np.pi * np.arange(n) / n
    E = mean.copy()
    for _ in range(7):
        E -= (E - ecc * np.sin(E) - mean) / (1 - ecc * np.cos(E))
    b = np.sqrt(1 - ecc * ecc)
    r = A * (np.outer(np.cos(E) - ecc, p) + b * np.outer(np.sin(E), q))
    v = A * MEAN_MOTION * (-np.outer(np.sin(E), p) + b * np.outer(np.cos(E), q)) / (1 - ecc * np.cos(E))[:, None]
    dist = norm(r)
    radial = r / dist[:, None]
    # Reference common block order is a, e, i, argument of periapse, node, mean anomaly.
    header = [n, MU, radius, conductivity, omega, *spin, A, ecc, i, arg, 0.0, RHO, 1 - ABS, EPS]
    data = " ".join(map(str, header)) + "\n" + "\n".join(" ".join(map(str, row)) for row in np.column_stack((mean, r, v))) + "\n"
    response = subprocess.run([exe], input=data, text=True, check=True, capture_output=True)
    sw, bd, bs, linear = np.fromstring(response.stdout, sep=" ").reshape(n, 4, 3).transpose(1, 0, 2)
    # Independent form of Swiftest's two rotations with solar flux and thermal parameters in SI.
    flux = L / (4 * np.pi * (dist * AU) ** 2)
    tstar = (ABS * flux / (EPS * SIGMA)) ** 0.25
    scale = 3 * ABS * flux / (4 * RHO * radius * C) * DAY**2 / AU
    if ecc <= 0.03:
        # The reference sets the diurnal vector to zero at exact solar pole alignment.
        # Our projection has a continuous limit there. Keep all samples for the work integral.
        regular = np.abs(radial @ spin) < 1 - 1e-14
        np.testing.assert_allclose(linear[regular], (bd + bs)[regular], atol=2e-6 * norm(bd + bs).max(), rtol=0)
        if not regular.all():
            np.testing.assert_allclose(
                linear[~regular],
                bs[~regular]
                + (4 / 9)
                * scale[~regular, None]
                * radial[~regular]
                / (1 + conductivity / (np.sqrt(2) * radius * EPS * SIGMA * tstar[~regular, None] ** 3)),
                atol=1e-19,
            )
    theta = gamma * np.sqrt(omega) / (EPS * SIGMA * tstar**3)
    seasonal_theta = theta * np.sqrt(MEAN_MOTION / (DAY * omega))
    phi = np.arctan(theta / (theta + 2))
    zeta = np.arctan(seasonal_theta / (seasonal_theta + 2))
    diag = K_ROT * scale[:, None]
    diurnal = diag * rotate(radial, spin, phi)
    combined = diag * rotate(rotate(radial, normal, -zeta), spin, phi)
    np.testing.assert_allclose(sw, combined, rtol=1e-11, atol=1e-26)
    # REBOUNDx includes the first-order light aberration in the incident direction.
    vc = v * AU / (DAY * C)
    incident = radial * (1 - np.sum(radial * vc, axis=1))[:, None] - vc
    with_vc = diag * rotate(rotate(incident, normal, -zeta), spin, phi)
    # Limiting diurnal response of a large sphere in linear thermal theory.
    large = (4 / 9) * scale[:, None] * np.cross(spin, radial) * (0.5 * theta / (1 + theta + 0.5 * theta**2))[:, None]

    def work(f):
        return (2 * A**2 / MU) * (v * f).sum(axis=1).mean() * YEAR * 1e6

    return np.array([work(f) for f in (diurnal, sw - diurnal, sw, bd, bs, bd + bs, large, with_vc - sw, linear)])


def sweep(exe):
    print(
        "case      Veras_diurnal Veras_residual Veras_total Broz_diurnal Broz_seasonal Broz_total large_diurnal vc_change Vok_total"
    )

    def show(name, **kwargs):
        x = evaluate(exe, **kwargs)
        # Brož uses a truncated eccentricity series and mixed precision.
        np.testing.assert_allclose(x[8], x[5], rtol=5e-6, atol=1e-10)
        print(f"{name:12s}", " ".join(f"{a: .9f}" for a in x))
        return x

    baseline = show("baseline")
    np.testing.assert_allclose(baseline, evaluate(exe, n=2048), atol=1e-9, rtol=0)
    assert abs(baseline[3] / baseline[6] - 1) < 0.001
    print(
        "Fraction of the net difference from the diurnal comparison",
        (baseline[3] - baseline[0]) / (baseline[5] - baseline[2]),
    )
    show("ecc0", ecc=0.0)
    for tilt in (0, 30, 60, 90, 120, 150, 180):
        sample = show(f"pole{tilt}", tilt=tilt, ecc=0.0, inc=0.0, peri=0.0)
        if tilt in (0, 180):
            assert abs(sample[4]) < 1e-12
        if tilt == 90:
            assert abs(sample[0]) + abs(sample[3]) < 1e-12
    for k in (0.0001, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.1, 1.0):
        show(f"K={k}", conductivity=k)
    for h in (2.0, 12.0, 24.0):
        show(f"period={h}", hours=h)
    for radius in (0.5, 50.0, 500.0):
        show(f"R={radius}", radius=radius)


def sampling(reference, expected):
    """Fit the same gravity-subtracted trajectory at different sampling intervals."""
    for phase in (0.0, 19.0):
        values = []
        for mode, model in ((0, "VERAS"), (1, "VERAS"), (1, "VOKROUHLICKY")):
            mu, x = integrate(reference, mode, 1000, 200, span=1000, capm=phase, sample_years=0.05, model=model)
            np.testing.assert_allclose(mu, MU, rtol=1e-12, atol=0)
            assert x.shape == (2, 20001, 10)
            values.append(1 / (2 / norm(x[:, :, :3]) - norm(x[:, :, 3:6]) ** 2 / mu))
        delta = np.vstack([values[1] - values[0], values[2][0] - values[0][0]]) * 1e6
        for span, cadence in ((100, 10), (100, 0.05), (1000, 10), (1000, 0.05)):
            index = np.arange(0, span * 20 + 1, round(20 * cadence))
            slopes = np.polyfit(index / 20, delta[:, index].T, 1)[0]
            print(
                f"M0={phase:g} deg, {span} yr every {cadence:g} yr, Veras {slopes[0]:.9f}, "
                f"Broz {slopes[1]:.9f}, Vokrouhlicky {slopes[2]:.9f}"
            )
        np.testing.assert_allclose(slopes, expected, rtol=1e-4, atol=0)


def compile_forces(broz, sw, work):
    """Build a comparison driver using the local Swiftest library and a temporary reference copy."""
    build(broz, work, True)
    exe = work / "forces"
    subprocess.run(
        [
            "gfortran",
            "-O2",
            "-std=legacy",
            "-I.",
            f"-I{sw / 'mod'}",
            Path(__file__).resolve().with_name("forces.f"),
            "yarko/yarko_omega.f",
            "yarko/yarko_seasonal.f",
            "yarko/getacc_yarko.f",
            f"-L{sw / 'bin'}",
            f"-Wl,-rpath,{sw / 'bin'}",
            "-lswiftest",
            "-o",
            exe,
        ],
        cwd=work,
        check=True,
    )
    return exe


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("broz", type=Path, help="Brož source checkout")
    parser.add_argument("build", type=Path, help="Swiftest CMake build with mod/swiftest.mod and bin/libswiftest")
    args = parser.parse_args()
    sw = args.build.resolve()
    with TemporaryDirectory() as d:
        work = Path(d)
        exe = compile_forces(args.broz.resolve(), sw, work)
        sweep(exe)
        sampling(Reference(args.broz.resolve(), work), evaluate(exe)[[2, 5, 8]])
