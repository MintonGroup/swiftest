"""
Generate the old-release output fixtures used by ``tests/test_old_release_upgrade.py``.

Each fixture is one short SyMBA run made with a released version of Swiftest, installed from PyPI into a throwaway
virtual environment. Run from the repository root with ``uv`` on the path:

    python tests/fixtures/old_releases/generate_fixtures.py

``--run DIR`` is the inner step, which builds and runs the simulation in DIR with whatever ``swiftest`` it imports.
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

# version -> (Python to install it under, output format it writes, dependency pins of the release's era)
RELEASES = {
    "2024.12.1": ("3.12", "NetCDF", ["xarray<2024.12", "numpy<2.2"]),
    "2026.12.0": ("3.13", "NetCDF", []),
    "2026.12.2": ("3.13", "Arrow format 2", []),
}
HERE = Path(__file__).resolve().parent
# Output files worth keeping; everything else a run writes (logs, dumps of the initial conditions) is dropped
KEEP = {"param.in", "param.restart.in", "data.nc", "init_cond.nc", "collisions.nc", "data.swiftest", "init_cond.swiftest"}
TSTOP = 0.02


def run(simdir: Path) -> None:
    """Build and run the fixture simulation in ``simdir``: a Fraggle disruption and an escape, with GR and rotation."""
    import numpy as np

    import swiftest

    density = 3000.0 * swiftest.AU2M**3 / swiftest.MSun
    gu = swiftest.GMSun * swiftest.YR2S**2 / swiftest.AU2M**3
    gmass = [1e-7, 1e-9, 1e-9, 1e-8]
    radius = [((gm / gu) / (4.0 / 3.0 * np.pi * density)) ** (1.0 / 3.0) for gm in gmass]
    sim = swiftest.Simulation(
        simdir=str(simdir),
        integrator="symba",
        t0=0.0,
        tstop=TSTOP,
        dt=5.0e-4,
        istep_out=4,
        dump_cadence=1,
        rmax=10.0,
        collision_model="fraggle",
        minimum_fragment_gmass=1e-11,
        gmtiny=5e-10,
        general_relativity=True,
        rotation=True,
        compute_conservation_values=True,
    )
    sim.clean()
    sim.add_solar_system_body("Sun")
    sim.add_body(
        name=["Target", "Projectile", "Escaper", "Planet"],
        rh=[[1.0, -5.0e-5, 0.0], [1.0, 5.0e-5, 0.0], [9.95, 0.0, 0.0], [0.0, 2.0, 0.0]],
        vh=[[0.0, 6.280005, 0.0], [0.0, 3.90, 0.0], [10.0, 0.0, 0.0], [-4.44, 0.0, 0.0]],
        Gmass=gmass,
        radius=radius,
        rot=[[0.0, 0.0, 1.0e5], [0.0, 0.0, -5.0e5], [0.0, 0.0, 0.0], [0.0, 0.0, 1.0e3]],
        Ip=[[0.4, 0.4, 0.4]] * 4,
    )
    sim.run()


def generate(version: str, python: str, pins: list[str]) -> None:
    """Install ``swiftest==version`` in a new environment, run the fixture with it, and keep its output."""
    dest = HERE / version
    with tempfile.TemporaryDirectory() as tmp:
        venv = Path(tmp) / "venv"
        subprocess.run(["uv", "venv", "-q", "--python", python, str(venv)], check=True)
        py = venv / "bin" / "python"
        subprocess.run(["uv", "pip", "install", "-q", "--python", str(py), f"swiftest=={version}", *pins], check=True)
        simdir = Path(tmp) / "sim"
        subprocess.run([str(py), __file__, "--run", str(simdir)], check=True, cwd=tmp)
        if dest.exists():
            shutil.rmtree(dest)
        dest.mkdir()
        for path in simdir.iterdir():
            if path.name not in KEEP:
                continue
            if path.is_dir():
                shutil.copytree(path, dest / path.name)
            elif path.suffix == ".nc":
                # NetCDF files are mostly preallocated, empty chunks (data.nc of 2024.12.1 is 235 MB for 11 frames),
                # so they are kept gzipped; the bytes inside are exactly what the release wrote
                with path.open("rb") as src, gzip.GzipFile(dest / (path.name + ".gz"), "wb", compresslevel=9, mtime=0) as out:
                    shutil.copyfileobj(src, out)
            else:
                shutil.copy2(path, dest / path.name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", type=Path, help="Run the fixture simulation in this directory and exit.")
    parser.add_argument("versions", nargs="*", default=list(RELEASES), help="Releases to generate (default: all).")
    args = parser.parse_args()
    if args.run is not None:
        run(args.run)
        return
    for version in args.versions:
        print(f"Generating the swiftest {version} fixture ({RELEASES[version][1]})", flush=True)
        python, _, pins = RELEASES[version]
        generate(version, python, pins)


if __name__ == "__main__":
    sys.exit(main())
