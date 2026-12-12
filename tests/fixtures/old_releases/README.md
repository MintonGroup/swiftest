# Old-release output fixtures

Output written by released versions of Swiftest, used by `tests/test_old_release_upgrade.py` to check that
`swiftest-migrate` brings it up to the current Arrow format and that the current code restarts it.

Each fixture is the same short SyMBA run (`run()` in `generate_fixtures.py`): a Fraggle disruption, a body that leaves
through rmax, and a planet, with GR and rotation on, from t = 0 to 0.02 in 11 frames.

| release | output |
|---|---|
| `2024.12.1` | NetCDF (`data.nc`, `init_cond.nc`, `collisions.nc`) |
| `2026.12.0` | NetCDF, the last release before Arrow |
| `2026.12.2` | Arrow format version 2 (conservation columns in `frames.arrows`, no `GMbodies`) |

NetCDF files are stored gzipped: they are mostly preallocated, empty chunks (`data.nc` of 2024.12.1 is 235 MB). The
test unpacks them to a temporary directory; the bytes inside are what the release wrote.

To make them again, or to add a release (add it to `RELEASES`), run from the repository root with `uv` on the path:

    python tests/fixtures/old_releases/generate_fixtures.py [VERSION ...]

Each release is installed from PyPI into a throwaway virtual environment. Older releases need the dependency pins
listed in `RELEASES` (2024.12.1 fails with current xarray).
