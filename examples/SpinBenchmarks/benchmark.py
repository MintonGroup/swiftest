"""Build the external Fortran reference in a temporary directory and run the comparisons."""

import argparse
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent


def build(src, work, match_flux):
    # Copy source files only. Resolve the two include paths that are symlinks upstream.
    for subdir in ("libswift", "pr", "yarko", "filter", "rmvs3", "mvs", "misc"):
        for file in (src / subdir).rglob("*"):
            if file.suffix in {".f", ".inc"} and file.is_file():
                target = work / file.relative_to(src)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(file, target)
    shutil.copyfile(src / "swift.inc", work / "swift.inc")
    shutil.copyfile(src / "swift.inc", work / "libswift/swift.inc")
    (work / "rmvs").mkdir()
    shutil.copyfile(work / "libswift/rmvs/rmvs.inc", work / "rmvs/rmvs.inc")
    if match_flux:
        flux = 3.828e26 / (4 * math.pi * 149597870700.0**2)
        constants = work / "yarko/const.inc"
        old = constants.read_text()
        assert old.count("S0=1371.d0") == 1
        constants.write_text(old.replace("S0=1371.d0", f"S0={flux:.14f}d0"))
        print(
            f"Reference S0 adjusted to {flux:.6f} W/m² in the temporary build only",
            flush=True,
        )
    fc = [
        "gfortran",
        "-std=legacy",
        "-O2",
        "-fallow-argument-mismatch",
        "-I.",
        "-Iyarko",
        "-Ilibswift/io",
    ]

    def files(*patterns):
        return [str(p.relative_to(work)) for pattern in patterns for p in sorted(work.glob(pattern))]

    def run(*args):
        subprocess.run(args, cwd=work, check=True)

    run(
        *fc,
        "-c",
        *files(
            "libswift/mvs/*/*.f",
            "libswift/io/io_open.f",
            *(f"libswift/{part}/*.f" for part in ("orbel", "rmvs", "rmvs2", "rmvs3", "coord", "util", "obl")),
        ),
    )
    run("ar", "rcs", "library.a", *files("*.o"))
    common = [
        "yarko/io_init_yorp.f",
        "yarko/yorp_evolve.f",
        *(
            f"misc/{name}.f"
            for name in (
                "length",
                "intep",
                "dot_product3",
                "normalize",
                "rotate_around_axis",
                "vector_product",
            )
        ),
    ]
    run(*fc, HERE / "replay.f", *common, "library.a", "-o", "replay")
    run(
        *fc,
        HERE / "orbit.f",
        *common,
        *files("mvs/*/*.f", "rmvs3/*.f"),
        "pr/getacc_prdrag.f",
        "yarko/io_init_yarko.f",
        "yarko/yarko_omega.f",
        "yarko/yarko_seasonal.f",
        "yarko/getacc_yarko.f",
        "library.a",
        "-o",
        "orbit",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="External checkout of Brož's swift_rmvs3_fp_ye_yorp")
    parser.add_argument(
        "--match-flux",
        action="store_true",
        help="Use Swiftest's flux at 1 au in the reference build",
    )
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    with TemporaryDirectory() as tmp:
        build(args.source.resolve(), Path(tmp), args.match_flux)
        for script in ("compare.py", "coupled.py"):
            subprocess.run([sys.executable, HERE / script, args.source.resolve(), tmp], check=True)
