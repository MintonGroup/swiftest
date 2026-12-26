"""Track Swiftest's performance across releases.

Each version gets its own virtual environment: published releases are installed from their PyPI wheels, ``current`` is
built from the working tree, and ``git:<ref>`` is built from a git ref. ``python:<path>`` uses the Swiftest that an
existing interpreter imports (an editable development install, say) without building anything. Every benchmark task
runs in a fresh subprocess (so peak RSS and import time are exact), from a scratch directory (so the repository's own
``swiftest`` package is never imported by accident). Tasks are interleaved across versions within each repeat, so slow
drifts in machine state (thermal throttling, background load) affect all versions alike.

The initial conditions are generated here, from fixed elements and a seeded random number generator, and given to
``add_body``, so every version integrates the same system and no task needs the network (JPL Horizons) or the body
catalogue of a particular release. Only the integration is timed in the simulation tasks; ``setup`` times building
and saving the initial conditions, and ``read_output`` times reading the output of ``whm_tp`` back.

Usage
-----
    python benchmarks/bench_releases.py                                   # last two PyPI releases + current, all tasks
    python benchmarks/bench_releases.py --versions 2026.12.0 current --tasks whm_tp symba_disk --repeat 3
    python benchmarks/bench_releases.py --versions git:main current      # a git ref against the working tree
    python benchmarks/bench_releases.py --versions 2026.12.6 python:.venv/bin/python
    python benchmarks/bench_releases.py --profile                         # also dump a cProfile .prof per version and task
    python benchmarks/bench_releases.py --plot benchmarks/results/<file>.json

Results are written to ``benchmarks/results/bench_<date>.json`` with a comparison figure alongside.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
DEFAULT_WORK_DIR = Path.home() / ".cache" / "swiftest-bench"
RESULTS_DIR = HERE / "results"
PYTHON_VERSION = "3.13"  # every release from 2025.8.0 on has a wheel for it (3.12 reaches back to 2023.10)
RESULT_TAG = "RESULT_JSON:"

# name -> (label, description). Tasks run in this order; read_output reads the output of whm_tp.
TASKS: dict[str, tuple[str, str]] = {
    "import": ("Import", "import swiftest and resolve Simulation"),
    "setup": ("Setup (10k bodies)", "Sun, 4 giant planets and 10,000 test particles: add_body and save"),
    "whm_tp": ("WHM (2k tp, 10 kyr)", "Sun, 4 giant planets and 2,000 test particles in the outer belt, WHM"),
    "rmvs_tp": ("RMVS (2k tp, 2 kyr)", "Sun, 4 giant planets and 2,000 planet-crossing test particles, RMVS"),
    "symba_disk": ("SyMBA (200 pl, 2 kyr)", "Sun, Jupiter, Saturn and 200 interacting embryos, SyMBA with merging"),
    "read_output": ("Read output (whm_tp)", "open the whm_tp run and load every frame into memory"),
}
DEPENDS_ON = {"read_output": "whm_tp"}

# Approximate J2000 heliocentric elements (a in AU, angles in degrees), masses in solar masses and radii in AU
GIANTS = {
    "Jupiter": (5.2026, 0.0485, 1.303, 100.46, 273.87, 20.02, 9.5479e-4, 4.6733e-4),
    "Saturn": (9.5549, 0.0555, 2.485, 113.67, 339.39, 317.02, 2.8589e-4, 3.8926e-4),
    "Uranus": (19.2184, 0.0463, 0.773, 74.01, 96.99, 142.24, 4.3662e-5, 1.6953e-4),
    "Neptune": (30.1104, 0.0090, 1.770, 131.78, 273.19, 256.23, 5.1514e-5, 1.6459e-4),
}
SUN_RADIUS_AU = 0.00465047


# ----------------------------------------------------------------------------------------------------------------------
# Worker side: runs inside the environment of the version being measured
# ----------------------------------------------------------------------------------------------------------------------


def _dir_size_breakdown(path: Path) -> dict[str, int]:
    """Bytes under ``path``: total, initial conditions and parameters, frame output, and other output."""
    out = dict.fromkeys(("total", "input", "frames", "other"), 0)
    if not path.exists():
        return out
    for root, _dirs, files in os.walk(path):
        for f in files:
            fp = Path(root) / f
            try:
                size = fp.stat().st_size
            except OSError:
                continue
            out["total"] += size
            name = f.lower()
            if name.startswith(("init_cond", "param")) or name.endswith((".in", ".yaml")):
                out["input"] += size
            elif name.startswith(("data", "frame", "bin")) or "data.swiftest" in fp.parts:
                out["frames"] += size
            else:
                out["other"] += size
    return out


def _new_simulation(swiftest, sim_path: Path, integrator: str, **kw):
    """A fresh simulation in AU, years and solar masses, with the Sun as the central body."""
    if sim_path.exists():
        shutil.rmtree(sim_path)
    sim = swiftest.Simulation(
        simdir=str(sim_path), integrator=integrator, MU="Msun", DU="AU", TU="y", verbose=False, **kw
    )
    sim.add_body(name="Sun", mass=1.0, radius=SUN_RADIUS_AU, rh=[0.0, 0.0, 0.0], vh=[0.0, 0.0, 0.0])
    return sim


def _add_giants(sim, names=tuple(GIANTS)) -> None:
    rows = [GIANTS[n] for n in names]
    cols = list(zip(*rows, strict=True))
    sim.add_body(
        name=list(names), a=cols[0], e=cols[1], inc=cols[2], capom=cols[3], omega=cols[4], capm=cols[5],
        mass=cols[6], radius=cols[7],
    )  # fmt: skip


def _add_test_particles(sim, n: int, a_range: tuple[float, float], e_max: float, seed: int) -> None:
    import numpy as np

    rng = np.random.default_rng(seed)
    sim.add_body(
        name=[f"tp{i:05d}" for i in range(n)],
        a=rng.uniform(*a_range, n),
        e=rng.uniform(0.0, e_max, n),
        inc=rng.uniform(0.0, 10.0, n),
        capom=rng.uniform(0.0, 360.0, n),
        omega=rng.uniform(0.0, 360.0, n),
        capm=rng.uniform(0.0, 360.0, n),
    )


def _frame_count(sim) -> int | None:
    """The number of output frames, read whichever way the version stores them."""
    for attr in ("frames", "data"):
        try:
            obj = getattr(sim, attr)
        except Exception:
            continue
        if obj is None:
            continue
        if hasattr(obj, "sizes") and "time" in obj.sizes:
            return int(obj.sizes["time"])
        try:
            return len(obj)
        except Exception:
            continue
    return None


def _task(swiftest, task: str, sim_path: Path) -> tuple[float, dict]:
    """Run one task; return the wall time of the part being measured and extra metrics about the work done."""
    import numpy as np

    if task == "setup":
        t0 = time.perf_counter()
        sim = _new_simulation(swiftest, sim_path, "whm")
        _add_giants(sim)
        _add_test_particles(sim, 10_000, (5.5, 40.0), 0.3, seed=11)
        sim.set_parameter(tstop=1.0, dt=0.05, tstep_out=1.0)
        sim.save()
        return time.perf_counter() - t0, {"n_body": 10_005}

    if task == "whm_tp":
        sim = _new_simulation(swiftest, sim_path, "whm")
        _add_giants(sim)
        _add_test_particles(sim, 2_000, (36.0, 48.0), 0.1, seed=12)
        sim.set_parameter(tstop=10_000.0, dt=0.25, tstep_out=100.0)
        t0 = time.perf_counter()
        sim.run()
        return time.perf_counter() - t0, {"n_step": 40_000, "n_frame": _frame_count(sim)}

    if task == "rmvs_tp":
        sim = _new_simulation(swiftest, sim_path, "rmvs")
        _add_giants(sim)
        _add_test_particles(sim, 2_000, (5.0, 30.0), 0.2, seed=13)
        sim.set_parameter(tstop=2_000.0, dt=0.1, tstep_out=50.0)
        t0 = time.perf_counter()
        sim.run()
        return time.perf_counter() - t0, {"n_step": 20_000, "n_frame": _frame_count(sim)}

    if task == "symba_disk":
        rng = np.random.default_rng(14)
        n = 200
        sim = _new_simulation(swiftest, sim_path, "symba")
        _add_giants(sim, ("Jupiter", "Saturn"))
        mass = np.full(n, 3.0e-7)  # about a tenth of an Earth mass
        density = 3000.0 * 1.495978707e11**3 / 1.988409870698051e30  # kg/m^3 in solar masses per AU^3
        sim.add_body(
            name=[f"pl{i:03d}" for i in range(n)],
            a=rng.uniform(0.5, 2.5, n),
            e=rng.rayleigh(0.02, n),
            inc=rng.rayleigh(0.5, n),
            capom=rng.uniform(0.0, 360.0, n),
            omega=rng.uniform(0.0, 360.0, n),
            capm=rng.uniform(0.0, 360.0, n),
            mass=mass,
            radius=(3.0 * mass / (4.0 * np.pi * density)) ** (1.0 / 3.0),
        )
        sim.set_parameter(tstop=2_000.0, dt=0.01, tstep_out=50.0, mtiny=0.5 * mass[0])
        t0 = time.perf_counter()
        sim.run()
        return time.perf_counter() - t0, {"n_step": 200_000, "n_frame": _frame_count(sim)}

    if task == "read_output":
        if not sim_path.exists():
            raise RuntimeError(f"read_output needs the output of whm_tp at {sim_path}")
        t0 = time.perf_counter()
        sim = swiftest.Simulation(simdir=str(sim_path), read_data=True, verbose=False)
        n_frame = None
        if hasattr(sim, "read_frames"):
            n_frame = len(sim.read_frames())  # the Arrow output, into memory
        else:
            data = sim.data
            if hasattr(data, "load"):
                data.load()  # NetCDF output read through xarray, possibly lazily
            n_frame = int(data.sizes["time"])
        return time.perf_counter() - t0, {"n_frame": n_frame}

    raise ValueError(f"Unknown task: {task}")


def run_worker(task: str, sim_dir: str, profile_path: str | None) -> None:
    import resource
    import warnings

    warnings.simplefilter("ignore")
    t0 = time.perf_counter()
    import swiftest

    t_import = time.perf_counter() - t0
    sim_path = Path(sim_dir)
    extra: dict = {}
    if task == "import":
        _ = swiftest.Simulation
        wall = time.perf_counter() - t0
    else:
        profiler = None
        if profile_path:
            import cProfile

            profiler = cProfile.Profile()
            profiler.enable()
        wall, extra = _task(swiftest, task, sim_path)
        if profiler is not None:
            profiler.disable()
            profiler.dump_stats(profile_path)

    # Older releases run the solver as a child process, newer ones in this process; count the larger of the two.
    # ru_maxrss is in bytes on macOS and in KiB on Linux.
    scale = 1024**2 if sys.platform == "darwin" else 1024
    rss = max(resource.getrusage(who).ru_maxrss for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    result = {
        "version": swiftest.__version__,
        "wall_s": wall,
        "import_s": t_import,
        "peak_rss_mib": rss / scale,
        "disk": _dir_size_breakdown(sim_path) if task not in ("import", "read_output") else None,
        "extra": extra,
    }
    print(RESULT_TAG + json.dumps(result))


# ----------------------------------------------------------------------------------------------------------------------
# Driver side: builds the environments, runs the tasks, writes and plots the results
# ----------------------------------------------------------------------------------------------------------------------


def _version_key(v: str) -> tuple:
    """Sort key for release strings such as 2026.12.0 or 2026.12.1a0 (numerically, not alphabetically)."""
    m = re.match(r"^(\d+(?:\.\d+)*)(?:(a|b|rc)(\d+))?", v)
    if not m:
        return ((),)
    nums = tuple(int(x) for x in m.group(1).split("."))
    pre = {"a": 0, "b": 1, "rc": 2, None: 3}[m.group(2)]
    return (nums, pre, int(m.group(3) or 0))


_RELEASES: dict | None = None


def _pypi_releases() -> dict:
    """Swiftest's releases on PyPI (fetched once). Falls back to curl when Python has no CA certificates."""
    global _RELEASES
    if _RELEASES is None:
        import ssl
        import urllib.request

        url = "https://pypi.org/pypi/swiftest/json"
        try:
            try:
                import certifi

                context = ssl.create_default_context(cafile=certifi.where())
            except ImportError:
                context = ssl.create_default_context()
            with urllib.request.urlopen(url, timeout=30, context=context) as r:
                _RELEASES = json.load(r)["releases"]
        except OSError:
            _RELEASES = json.loads(_sh(["curl", "-sSfL", url]).stdout)["releases"]
    return _RELEASES


def _release_cutoff(version: str) -> str:
    """
    A day after the release was published, as an ISO date.

    Releases do not pin their dependencies, and newer versions of xarray and others break older releases, so each
    release is installed with the dependencies that were available when it came out.
    """
    files = _pypi_releases().get(version) or []
    if not files:
        raise ValueError(f"swiftest {version} is not on PyPI")
    published = min(dt.datetime.fromisoformat(f["upload_time_iso_8601"].replace("Z", "+00:00")) for f in files)
    return (published + dt.timedelta(days=1)).strftime("%Y-%m-%dT%H:%M:%SZ")


def latest_pypi_releases(n: int) -> list[str]:
    releases = _pypi_releases()
    published = [v for v, files in releases.items() if files and not re.search(r"(a|b|rc|dev)\d*$", v)]
    return sorted(published, key=_version_key)[-n:]


def _sh(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{proc.stdout}\n{proc.stderr}")
    return proc


def _safe(version: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", version)


def ensure_env(version: str, work_dir: Path, rebuild: bool, python_version: str) -> Path:
    """
    The Python of the environment for a version, created if needed.

    ``current`` is rebuilt from the working tree on every run, into a build directory kept between runs, so only what
    changed is recompiled. ``python:<path>`` is used as it is.
    """
    if version.startswith("python:"):
        python = Path(version[len("python:") :]).expanduser()
        if not python.is_absolute():
            python = (Path.cwd() / python).absolute()
        if not python.exists():
            raise FileNotFoundError(f"No interpreter at {python}")
        return python
    env = work_dir / "envs" / _safe(version)
    python = env / "bin" / "python"
    marker = env / ".bench-installed"
    if version != "current" and marker.exists() and not rebuild:
        return python
    if rebuild and env.exists():
        shutil.rmtree(env)
    if not python.exists():
        _sh(["uv", "venv", "--quiet", "--python", python_version, str(env)])
    # Compile the bytecode at install time, so that the first import is not slowed down by it
    install = ["uv", "pip", "install", "--quiet", "--compile-bytecode", "--python", str(python)]
    if version == "current":
        print("  building the working tree (this takes several minutes the first time)...", flush=True)
        build_dir = work_dir / "build" / "current"
        _sh(install + ["--reinstall-package", "swiftest", "--refresh-package", "swiftest",
                       "--config-settings", f"build-dir={build_dir}", str(REPO_ROOT)])  # fmt: skip
    elif version.startswith("git:"):
        ref = version[4:]
        src = work_dir / "src" / _safe(version)
        if src.exists():
            _sh(["git", "-C", str(REPO_ROOT), "worktree", "remove", "--force", str(src)])
        _sh(["git", "-C", str(REPO_ROOT), "worktree", "add", "--detach", str(src), ref])
        print(f"  building {ref} from source...", flush=True)
        _sh(install + ["--config-settings", f"build-dir={work_dir / 'build' / _safe(version)}", str(src)])
    else:
        _sh(install + ["--exclude-newer", _release_cutoff(version), f"swiftest=={version}"])
    marker.write_text(dt.datetime.now().isoformat())
    return python


def env_info(python: Path) -> dict:
    code = (
        "import json, importlib.metadata as m, platform\n"
        "pk = ['swiftest', 'numpy', 'xarray', 'netCDF4', 'h5netcdf', 'awkward', 'pyarrow']\n"
        "out = {'python': platform.python_version()}\n"
        "for p in pk:\n"
        "    try: out[p] = m.version(p)\n"
        "    except Exception: out[p] = None\n"
        "print(json.dumps(out))"
    )
    return json.loads(_sh([str(python), "-c", code]).stdout)


def invoke(python: Path, task: str, sim_dir: Path, work_dir: Path, profile_path: Path | None, threads: int) -> dict:
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env.pop("VIRTUAL_ENV", None)
    env["MPLBACKEND"] = "Agg"
    env["MPLCONFIGDIR"] = str(work_dir / "mpl")
    env["OMP_NUM_THREADS"] = str(threads)
    cmd = [str(python), str(Path(__file__).resolve()), "--worker", task, str(sim_dir)]
    if profile_path is not None:
        profile_path.parent.mkdir(parents=True, exist_ok=True)
        cmd += ["--profile-path", str(profile_path)]
    scratch = work_dir / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(cmd, cwd=scratch, env=env, capture_output=True, text=True)
    for line in reversed(proc.stdout.splitlines()):
        if line.startswith(RESULT_TAG):
            return json.loads(line[len(RESULT_TAG) :])
    tail = "\n".join(proc.stderr.strip().splitlines()[-15:])
    return {"error": f"exit {proc.returncode}: {tail}"}


def _short(version: str, width: int = 15) -> str:
    """A version label that fits a table column: the end of a long python:<path>."""
    return version if len(version) <= width else "…" + version[-(width - 1) :]


def summarize(results: dict, versions: list[str], tasks: list[str]) -> str:
    """A text table of the fastest wall time per task and version, with ratios to the first version."""
    base = versions[0]
    head = f"{'task':<26}" + "".join(f"{_short(v):>16}" for v in versions)
    head += "".join(f"{'speedup ' + _short(v, 13):>22}" for v in versions[1:])
    lines = [head, "-" * len(head)]
    for task in tasks:
        row = f"{TASKS[task][0]:<26}"
        best = {}
        for v in versions:
            runs = [r for r in results[v].get(task, []) if "wall_s" in r]
            best[v] = min((r["wall_s"] for r in runs), default=None)
            row += f"{best[v]:>15.2f}s" if best[v] is not None else f"{'failed':>16}"
        for v in versions[1:]:
            ok = best[v] and best[base]
            row += f"{best[base] / best[v]:>21.2f}x" if ok else f"{'-':>22}"
        lines.append(row)
    return "\n".join(lines)


def _processor() -> str:
    if sys.platform == "darwin":
        return _sh(["sysctl", "-n", "machdep.cpu.brand_string"]).stdout.strip()
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument(
        "--versions", nargs="+",
        help="PyPI versions, 'current', 'git:<ref>' or 'python:<interpreter>' (default: last 2 releases + current)",
    )  # fmt: skip
    p.add_argument("--tasks", nargs="+", choices=list(TASKS), help="tasks to run (default: all)")
    p.add_argument("--repeat", type=int, default=1, help="runs of each task per version (the fastest is reported)")
    p.add_argument("--threads", type=int, default=1, help="OMP_NUM_THREADS for every run (default: 1)")
    p.add_argument("--python", default=PYTHON_VERSION, help=f"Python of the new environments (default: {PYTHON_VERSION})")
    p.add_argument("--work-dir", type=Path, default=DEFAULT_WORK_DIR, help="environments, builds and simulation output")
    p.add_argument("--rebuild", action="store_true", help="recreate the environments of the releases")
    p.add_argument("--profile", action="store_true", help="dump a cProfile .prof per version and task (adds overhead)")
    p.add_argument("--out", type=Path, help="results JSON (default: benchmarks/results/bench_<date>.json)")
    p.add_argument("--plot", type=Path, metavar="JSON", help="only plot an earlier results file")
    p.add_argument("--worker", nargs=2, metavar=("TASK", "SIM_DIR"), help=argparse.SUPPRESS)
    p.add_argument("--profile-path", help=argparse.SUPPRESS)
    args = p.parse_args()

    if args.worker:
        run_worker(args.worker[0], args.worker[1], args.profile_path)
        return
    sys.path.insert(0, str(HERE))
    if args.plot:
        from plot_bench import plot_results

        print(f"Saved {plot_results(args.plot)}")
        return

    versions = args.versions or [*latest_pypi_releases(2), "current"]
    tasks = args.tasks or list(TASKS)
    tasks += [DEPENDS_ON[t] for t in tasks if t in DEPENDS_ON and DEPENDS_ON[t] not in tasks]
    tasks = [t for t in TASKS if t in tasks]
    work_dir = args.work_dir.expanduser().resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    print(f"Versions: {', '.join(versions)}\nTasks: {', '.join(tasks)}\nWork dir: {work_dir}", flush=True)
    pythons, infos = {}, {}
    for v in versions:
        print(f"[env] {v}", flush=True)
        pythons[v] = ensure_env(v, work_dir, args.rebuild, args.python)
        infos[v] = env_info(pythons[v])
        print(f"  swiftest {infos[v]['swiftest']}, Python {infos[v]['python']}, numpy {infos[v]['numpy']}", flush=True)

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out = args.out or RESULTS_DIR / f"bench_{stamp}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    git_rev = _sh(["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"]).stdout.strip()
    dirty = bool(_sh(["git", "-C", str(REPO_ROOT), "status", "--porcelain", "--untracked-files=no"]).stdout.strip())
    meta = {
        "date": dt.datetime.now().isoformat(timespec="seconds"),
        "machine": platform.platform(),
        "processor": _processor(),
        "cpu_count": os.cpu_count(),
        "threads": args.threads,
        "current_git": f"{git_rev}{'+dirty' if dirty else ''}",
        "repeat": args.repeat,
        "versions": versions,
        "tasks": {t: {"label": TASKS[t][0], "description": TASKS[t][1]} for t in tasks},
        "environments": infos,
    }
    results: dict[str, dict[str, list]] = {v: {t: [] for t in tasks} for v in versions}

    # One untimed import per version first, to fill the file-system caches equally for every version
    for v in versions:
        invoke(pythons[v], "import", work_dir / "scratch", work_dir, None, args.threads)

    total_runs = args.repeat * len(tasks) * len(versions)
    step_width = len(str(total_runs))
    step_idx = 0
    for _rep in range(args.repeat):
        for task in tasks:
            for v in versions:
                step_idx += 1
                sim_dir = work_dir / "runs" / _safe(v) / DEPENDS_ON.get(task, task)
                prof = work_dir / "profiles" / _safe(v) / f"{task}.prof" if args.profile else None
                print(f"[{step_idx:>{step_width}}/{total_runs}] {TASKS[task][0]:<26} {_short(v):<15}", end=" ", flush=True)
                res = invoke(pythons[v], task, sim_dir, work_dir, prof, args.threads)
                results[v][task].append(res)
                if "error" in res:
                    print(f"FAILED\n{res['error']}", flush=True)
                else:
                    disk = res["disk"]["total"] / 1024**2 if res["disk"] else 0.0
                    print(
                        f"wall {res['wall_s']:8.2f} s | RSS {res['peak_rss_mib']:7.0f} MiB | disk {disk:7.1f} MiB",
                        flush=True,
                    )
                out.write_text(json.dumps({"meta": meta, "results": results}, indent=2))

    print("\n" + summarize(results, versions, tasks))
    print(f"\nSaved results to {out}")
    try:
        from plot_bench import plot_results

        print(f"Saved {plot_results(out)}")
    except Exception as e:
        print(f"(plot failed: {e})")


if __name__ == "__main__":
    main()
