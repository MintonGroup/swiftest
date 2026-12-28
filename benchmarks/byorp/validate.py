"""Run the two planar binary experiments in Ćuk & Nesvorný (2010), Section 4.4.

Use the same Fortran compiler that built Swiftest. See README.md for scaling and limitations.
"""

import argparse
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import swiftest
from swiftest.rheology import rubble_pile_modes


def compile_driver(build, exe):
    """Link the validation driver against the existing CMake build."""
    build = build.resolve()
    lib = build / "bin"
    if not (build / "mod" / "swiftest.mod").is_file():
        raise FileNotFoundError(f"Expected Swiftest Fortran modules in {build / 'mod'}")
    subprocess.run(
        [
            os.environ.get("FC", "gfortran"),
            "-O3",
            f"-I{build / 'mod'}",
            str(Path(__file__).with_name("driver.f90")),
            f"-L{lib}",
            "-lswiftest",
            f"-Wl,-rpath,{lib}",
            "-o",
            str(exe),
        ],
        check=True,
    )


def experiment(exe, args, label):
    """Rp and total GM are unity. Start at pericenter with the long axis parallel to the radius."""
    radius, a, e = 0.336, 4.5, args.eccentricity
    ratio = radius**3
    damped = label != "fig10"
    damping = args.damping if label == "fig11" else 0.0
    # Physical radius is needed only for the preset. Its frequency band uses normalized time.
    response = rubble_pile_modes(500 * radius, 5.0, 100.0)._asdict() if label == "rubble" else {}
    tstop = (0.43 if damped else 0.225) / args.recoil
    with tempfile.TemporaryDirectory() as folder:
        sim = swiftest.Simulation(
            simdir=folder,
            integrator="whm",
            dt=args.dt,
            tstop=tstop,
            istep_out=max(1, round(tstop / args.dt / 12000)),
            rotation=True,
            general_relativity=False,
            compute_conservation_values=False,
            verbose=False,
        )
        sim.add_body(name="Primary", Gmass=1 / (1 + ratio), radius=1.0, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
        sim.add_body(
            name="Secondary",
            Gmass=ratio / (1 + ratio),
            radius=radius,
            rh=[a * (1 - e), 0.0, 0.0],
            vh=[0.0, np.sqrt((1 + e) / a / (1 - e)), 0.0],
            Ip=0.4 * np.array([0.73, 1.0, 1.0]),
            rot=[0.0, 0.0, np.degrees(args.spin * a**-1.5)],
            attitude=[1.0, 0.0, 0.0, 0.0] if damped else [0.0, 0.0, 0.0, 1.0],
            byorp_accel=-args.recoil if damped else args.recoil,
            **response,
        )
        sim.save()
        subprocess.run([str(exe), str(damping)], cwd=folder, check=True)
        data = np.loadtxt(Path(folder) / "orbit.txt")
    if not np.all(np.isfinite(data)):
        raise ValueError("Nonfinite state in BYORP experiment")
    return data


def plot(cases, path):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, len(cases), figsize=(5 * len(cases), 7), sharex="col", layout="constrained")
    fig.suptitle("Inward BYORP migration of a triaxial secondary", fontsize=15)
    for col, (name, data) in enumerate(cases.items()):
        time = data[:, 0] / 1e6
        color = ["#185484", "#a94427", "#187563"][col]
        axes[0, col].set_title(name)
        for row, label in enumerate([r"Semimajor axis ($R_p$)", "Eccentricity", "Libration (deg)"]):
            ax = axes[row, col]
            ax.scatter(time, data[:, row + 1], s=0.5, alpha=0.65, color=color, linewidths=0, rasterized=True)
            ax.set_ylabel(label)
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_xlim(0, time[-1])
            ax.grid(alpha=0.17)
        axes[-1, col].set_xlabel(r"Time ($10^6\sqrt{R_p^3/G M_{\rm total}}$)")
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="CMake build directory with mod/ and bin/")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument("--dt", type=float, default=0.1)
    parser.add_argument("--spin", type=float, default=1.27, help="Initial spin divided by mean motion")
    parser.add_argument("--eccentricity", type=float, default=0.06)
    parser.add_argument("--recoil", type=float, default=2e-7, help="Magnitude of normalized BYORP acceleration")
    parser.add_argument("--damping", type=float, default=1e-6, help="Spin damping rate at a = 3 Rp")
    parser.add_argument("--rubble", action="store_true", help="Include the physical rubble-pile comparison")
    args = parser.parse_args()
    if not all(np.isfinite(x) and x > 0 for x in (args.dt, args.recoil, args.damping, args.spin)) or not 0 <= args.eccentricity < 1:
        parser.error("Use positive finite rates, timestep and spin, and 0 <= eccentricity < 1.")
    args.output.mkdir(parents=True, exist_ok=True)
    cases = {}
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work) / "byorp"
        compile_driver(args.build, exe)
        labels = {"fig10": "Undamped", "fig11": "With libration damping"}
        if args.rubble:
            labels["rubble"] = "Rubble-pile tides"
        for label, title in labels.items():
            data = experiment(exe, args, label)
            cases[title] = data
            t, a, e, psi, r, _ = data.T
            print(
                f"{title}   min(a)={a.min():.5f}   final(a)={a[-1]:.5f}   min(e)={e.min():.5f}   "
                f"final separation={r[-1]:.5f}   final t={t[-1]:.2f}   final mean cos(psi)={np.cos(np.radians(psi[-500:])).mean():.3f}"
            )
            np.savetxt(
                args.output / f"{label}.csv",
                data,
                delimiter=",",
                header=f"{args}\ntime,a,e,psi_deg,separation,spin_rad_per_time",
            )
    plot(cases, args.output / "byorp.png")


if __name__ == "__main__":
    main()
