"""Compare Swiftest's native spin evolution with the Brož YORP routine."""

import argparse
import tempfile
from pathlib import Path

import numpy as np
from benchmark import build
from compare import W0, Reference, angle, forward, norm

import swiftest

RADIUS = 100.0
DENSITY = 2500.0
TILT = np.radians(60.0)
YEARS = 1000


def native(reference, directory, dt, sample_years):
    """Evaluate the same table using the Swiftest orbital integrator."""
    directory.mkdir()
    # Brož's rates are angular accelerations at 2.5 au from the Sun for a 1 km, 2500 kg/m^3 body, scaled to other orbits
    # by (2.5 au / a)^2 alone; Swiftest's tables are torque coefficients. The asteroid's orbit is Keplerian with e = 0.03
    coefficients = swiftest.tool.yorp_torque_coefficients(reference.rates, radius=1e3, density=2500.0, polar_moment=0.4,
                                                         distance=2.5 * swiftest.AU2M, luminosity=swiftest.L_SUN,
                                                         eccentricity=0.03)  # fmt: skip
    table = np.column_stack((np.degrees(reference.curve.x), coefficients))
    table_file = directory / "yorp.in"
    with table_file.open("w") as out:
        out.write(f'1\n"Asteroid" 0.33 {len(table)}\n')
        np.savetxt(out, table, fmt="%.17g")

    sim = swiftest.Simulation(
        simdir=directory,
        integrator="rmvs",
        DU="AU",
        TU="y",
        MU="Msun",
        tstop=YEARS,
        dt=dt,
        istep_out=round(sample_years / dt),
        dump_cadence=0,
        yorp=True,
        yorp_file=table_file.name,
        general_relativity=False,
        verbose=False,
    )
    sim.add_solar_system_body(name=["Sun"])
    sim.add_body(
        name="Asteroid",
        radius=RADIUS / sim.DU2M,
        mass=(4 * np.pi / 3) * DENSITY * RADIUS**3 / sim.MU2KG,
        a=2.5,
        e=0.03,
        inc=0.0,
        capom=0.0,
        omega=0.0,
        capm=0.0,
        Ip=[0.4] * 3,
        rot=np.degrees(W0 * sim.TU2S) * np.array([np.sin(TILT), 0, np.cos(TILT)]),
    )
    sim.run()
    ds = sim.to_xarray("data").sel(name="Asteroid")
    spin = np.deg2rad(ds.rot.values) / float(sim.TU2S)
    states = np.column_stack([ds.rh.values, ds.vh.values / 365.25])
    mu = float(sim.init_cond.Gmass.isel(name=0).item()) / 365.25**2
    return ds.time.values, spin, states, mu


def compare(reference, directory, cadence):
    t, spin, states, mu = native(reference, directory, 0.05, cadence)
    ref = forward(reference, states[:-1], mu, RADIUS, DENSITY, cadence, TILT)
    magnitude = norm(spin[1:])
    directions = spin[1:] / magnitude[:, None]
    normal = np.cross(states[1:, :3], states[1:, 3:])
    normal /= norm(normal)[:, None]
    error = angle(directions, ref[:, 1:])
    omega_error = abs(magnitude - ref[:, 0])
    print(f"Brož cadence {cadence:g} yr, max pole error {error.max():.6g} rad, max speed error {omega_error.max():.6g} rad/s")
    return np.column_stack([t[1:], angle(normal, directions), angle(normal, ref[:, 1:]), magnitude, ref[:, 0], error])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("broz", type=Path, help="Brož reference source checkout")
    parser.add_argument("--csv", type=Path, help="Output the comparison at 1 yr cadence")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        build(args.broz.resolve(), work, True)
        reference = Reference(args.broz.resolve(), work)
        fine = compare(reference, work / "fine", 1.0)
        coarse = compare(reference, work / "coarse", 10.0)
        np.testing.assert_allclose(fine[9::10, 1], coarse[:, 1], atol=1e-12, rtol=0)
        assert fine[:, -1].max() < 2e-8
        assert coarse[:, -1].max() > 8 * fine[:, -1].max()
        if args.csv:
            np.savetxt(
                args.csv,
                fine,
                delimiter=",",
                header="time_yr,swiftest_obliquity_rad,broz_obliquity_rad,swiftest_rad_s,broz_rad_s,pole_error_rad",
                comments="",
            )
