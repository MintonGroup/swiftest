# Swiftest benchmarks

## Cross-release performance

`bench_releases.py` runs a fixed set of Swiftest workloads under published PyPI releases, git revisions and the current
working tree. It writes the wall time, peak memory (RSS) and output size of each task to a JSON file and draws a
three-panel comparison figure next to it, both in `benchmarks/results/`.

```bash
# Default: the last two PyPI releases and the working tree, every task
python benchmarks/bench_releases.py

# The fastest of 3 interleaved repeats per task and version
python benchmarks/bench_releases.py --repeat 3

# Chosen versions and tasks; a git ref against the working tree
python benchmarks/bench_releases.py --versions 2025.8.0 2026.12.6 current --tasks whm_tp symba_disk
python benchmarks/bench_releases.py --versions git:main current

# A development install as it is, without building anything
python benchmarks/bench_releases.py --versions 2026.12.6 python:.venv/bin/python

# With OpenMP threads (the default is 1), or a cProfile .prof per task under ~/.cache/swiftest-bench/profiles/
python benchmarks/bench_releases.py --threads 8
python benchmarks/bench_releases.py --profile

# Redraw the figure of an earlier run
python benchmarks/bench_releases.py --plot benchmarks/results/bench_<stamp>.json
```

The runner needs only the Python standard library (and matplotlib, if installed, for the figure). `uv` must be on
`PATH`: it makes the environments of the versions being compared.

### How the comparison is kept fair

- **One environment per version** (`~/.cache/swiftest-bench/envs/`). Releases are installed from their PyPI wheels, with
  the dependencies that were available a day after the release came out (`uv pip install --exclude-newer`): releases do
  not pin their dependencies, and newer versions of xarray and others break older Swiftest releases. These
  environments are reused between runs (`--rebuild` makes them again). `current` is built from the working tree at
  every run, into a build directory that is kept, so only what changed is recompiled. `git:<ref>` is built from a git
  worktree of that ref. The environments use Python 3.13, for which every release from 2025.8.0 on has a wheel; pass
  `--python 3.12` to reach back to 2023.10.
- **A fresh process for every measurement**, started in a scratch directory outside the repository, so that peak RSS
  and import time belong to that one task and the repository's own `swiftest` package is never imported. The peak RSS
  is the larger of the process's own and that of its children, since older releases run the solver as a child
  process.
- **Interleaved runs.** In each repeat, every version runs a task before any version starts the next task, so slow
  changes in the machine (thermal throttling, background load) affect all versions alike. With `--repeat` above 1 the
  fastest run of each task and version is reported.
- **The same system in every version.** The initial conditions are generated in the script from fixed elements and a
  seeded random number generator and given to `add_body`, which has kept its form since 2025.8.0. No task depends on
  JPL Horizons or on the body catalogue of a release. The simulation tasks time only `run()`.
- **The same thread count**: `OMP_NUM_THREADS` is set for every run (`--threads`, default 1).

### Tasks

| Task | Label | What is timed |
| :--- | :--- | :--- |
| `import` | Import | `import swiftest` and resolving `swiftest.Simulation` |
| `setup` | Setup (10k bodies) | Building the Sun, the four giant planets and 10,000 test particles with `add_body`, and `save()` |
| `whm_tp` | WHM (2k tp, 10 kyr) | WHM: the Sun, the giant planets and 2,000 test particles in the outer belt, 40,000 steps |
| `rmvs_tp` | RMVS (2k tp, 2 kyr) | RMVS: the same planets with 2,000 planet-crossing test particles, 20,000 steps |
| `symba_disk` | SyMBA (200 pl, 2 kyr) | SyMBA: the Sun, Jupiter, Saturn and 200 fully interacting embryos that merge on impact, 200,000 steps |
| `read_output` | Read output (whm_tp) | Opening the `whm_tp` run and reading every frame into memory |

The test particles of the two test-particle tasks are discarded at different times in different versions if the
integrators changed, so compare the frame counts in the JSON file (`extra.n_frame`) as well as the times.

### Adding a task

Add an entry to `TASKS` and a branch in `_task()` in `bench_releases.py`. Use only the arguments of `Simulation`,
`add_body`, `set_parameter` and `run` that every release you compare accepts, and return the wall time of the part to
be measured.

## Spin and Yarkovsky models

`spin/` holds the scripts that compare Swiftest's spin, YORP and Yarkovsky models with the RMVS3 code of Brož. See
`spin/README.md` and `spin/YARKOVSKY.md`.
