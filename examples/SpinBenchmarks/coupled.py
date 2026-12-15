"""Compare two different recoil laws. Swiftest uses a low-mass analogue and external spin steps."""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import swiftest

from compare import W0, YEAR, Reference, angle, norm, spin_step

R = 5.0
RHO = 2500.0
GAMMA = np.sqrt(0.001 * 1500 * 680)
S0 = np.array([np.sqrt(0.75), 0, 0.5])
# Nearly passive outer companion, included so both RMVS runs have a massive perturber.
MP = 1e-8


def integrate(reference, mode, years, steps, span=100, *, capm=0.0, sample_years=None, model="VERAS"):
    """Reinitialize Swiftest at each spin boundary. Pass the same starting states to Brož."""
    # For the fixed-spin diagnostic, sample a single continuous Swiftest run more frequently.
    if sample_years is None:
        sample_years = years
    if mode == 2 and sample_years != years:
        raise ValueError("Spin updates require one reference step per segment")
    output_steps = round(sample_years * steps)
    assert output_steps > 0 and years * steps % output_steps == 0
    state = None
    s = S0.copy()
    w = W0
    out = []
    with tempfile.TemporaryDirectory() as d:
        for i in range(span // years):
            sim = swiftest.Simulation(
                simdir=Path(d) / str(i),
                integrator="rmvs",
                DU="AU",
                TU="d",
                MU="Msun",
                rotation=True,
                general_relativity=False,
                yarkovsky=mode > 0,
                yarkovsky_model=model,
                tstop=years * YEAR,
                dt=YEAR / steps,
                istep_out=output_steps,
                dump_cadence=0,
                verbose=False,
            )
            common = dict(
                gamma=GAMMA * sim.TU2S**2.5 / sim.MU2KG,
                albedo=0.1,
                emissivity=0.9,
                rot_k=0.25,
                Ip=[0.4] * 3,
            )
            sim.add_body(
                name="Sun",
                mass=1.0,
                radius=0.00465,
                rh=[0.0] * 3,
                vh=[0.0] * 3,
                rot=[0.0, 0.0, 14.0],
                **common,
            )
            p, t = (
                (
                    dict(a=5.2, e=0.02, inc=12.0, capom=7.0, omega=0.0, capm=0.0),
                    dict(a=2.5, e=0.03, inc=1.0, capom=0.0, omega=21.0, capm=capm),
                )
                if state is None
                else [dict(rh=x[:3], vh=x[3:]) for x in state]
            )
            sim.add_body(
                name="Planet",
                mass=MP,
                radius=0.00045,
                rot=[0.0, 0.0, 360.0],
                **p,
                **common,
            )
            sim.add_body(
                name="Asteroid",
                mass=4 * np.pi * RHO * R**3 / (3 * sim.MU2KG),
                radius=R / sim.DU2M,
                rot=s * np.degrees(w) * 86400,
                **t,
                **common,
            )
            if i == 0:
                mu = float(sim.init_cond.Gmass.isel(name=0).item())
                mg = float(sim.init_cond.Gmass.isel(name=1).item())
            sim.run()
            ds = sim.to_xarray("data").transpose("time", "name", "space", ...)
            both = np.concatenate([ds.rh.values[:, 1:], ds.vh.values[:, 1:]], axis=2)
            if i == 0:
                initial = both[0]
                out.append([*initial[1], w, *s])
            state = both[-1]
            if mode == 2:
                s, w = spin_step(reference, state[1], s, w, mu, R, RHO, years)
            out.extend([*row, w, *s] for row in both[1:, 1])
    header = [mode, span * steps // output_steps, output_steps, sample_years * YEAR, mu, mg, W0, *S0]
    inp = "\n".join(" ".join(map(str, row)) for row in [header, *initial]) + "\n"
    proc = subprocess.run(
        [reference.build / "orbit"],
        input=inp,
        capture_output=True,
        text=True,
        check=True,
        cwd=reference.case,
    )
    ref = np.array([list(map(float, row.split()[1:])) for row in proc.stdout.splitlines() if row.startswith("DATA")])
    out = np.array(out)
    assert out.shape == ref.shape and np.isfinite([out, ref]).all() and "NaN" not in proc.stdout, proc.stdout[-300:]
    return mu, np.stack([out, ref])


def run(reference, years, steps):
    for mode in range(3):
        mu, x = integrate(reference, mode, years, steps)
        a = 1 / (2 / norm(x[:, :, :3]) - norm(x[:, :, 3:6]) ** 2 / mu)
        if mode == 0:
            base = a
            assert norm(x[0, :, :3] - x[1, :, :3]).max() < 1e-7
            print(
                "max gravity-only position difference (au)",
                norm(x[0, :, :3] - x[1, :, :3]).max(),
                flush=True,
            )
        # Use identical 10-year sampling for all regressions, even with more frequent updates.
        shift = (a - base)[:, :: 10 // years] * 1e6
        slope = np.polyfit(np.arange(shift.shape[1]) * 10, shift.T, 1)[0]
        print(
            "mode, spin interval (yr), orbital steps/yr, drift vs gravity (au/Myr) Swiftest then Broz, final spin rate",
            mode,
            years,
            steps,
            slope,
            x[:, -1, 6],
            flush=True,
        )
        if mode > 0:
            assert np.all(slope > 0)
        if mode == 2:
            pole_error = angle(x[0, -1, 7:], x[1, -1, 7:])
            print("final pole separation [rad]", pole_error, flush=True)
            assert pole_error < 1.0e-5


if __name__ == "__main__":
    ref = Reference(Path(sys.argv[1]), Path(sys.argv[2]))
    run(ref, 10, 100)
    run(ref, 10, 200)
    run(ref, 5, 200)
