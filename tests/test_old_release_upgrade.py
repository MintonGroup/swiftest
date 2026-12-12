"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Output written by released versions of Swiftest is brought up to the current format by ``swiftest-migrate`` and then
restarted by the current code. The fixtures in ``tests/fixtures/old_releases`` were made by
``generate_fixtures.py`` there: one short SyMBA run per release, with a Fraggle disruption and a body that leaves
through rmax, GR and rotation on.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import re
import shutil
from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
pa_ipc = pytest.importorskip("pyarrow.ipc")

from swiftest.core import driver  # noqa: E402

from swiftest.migrate import GMBODIES_REBUILD_TOLERANCE  # noqa: E402
from swiftest.migrate import main as migrate_main  # noqa: E402

FIXTURES = Path(__file__).parent / "fixtures" / "old_releases"
HAS_NETCDF4 = importlib.util.find_spec("netCDF4") is not None
NFRAMES = 11  # t = 0 to 0.02 every 0.002
RESTART_TSTOP = 0.04


def _read(path: Path):
    with pa.OSFile(str(path), "rb") as src:
        return pa_ipc.open_stream(src).read_all()


def _copy_fixture(version: str, simdir: Path) -> None:
    """Copy a release's fixture to ``simdir``, unpacking its gzipped NetCDF files."""
    shutil.copytree(FIXTURES / version, simdir)
    for packed in simdir.glob("*.nc.gz"):
        with gzip.open(packed, "rb") as src, packed.with_suffix("").open("wb") as out:
            shutil.copyfileobj(src, out)
        packed.unlink()


def _set_tstop(param_file: Path, tstop: float) -> None:
    text = param_file.read_text()
    param_file.write_text(re.sub(r"(?m)^(\s*TSTOP\s+)\S+", rf"\g<1>{tstop:.16E}", text))


def _gmbodies_from_state(data_dir: Path) -> np.ndarray:
    """GMbodies of each frame, summed here from the frames and body states: cb_dGM plus the active bodies' Gmass."""
    frames = _read(data_dir / "frames.arrows")
    gmass = _read(data_dir / "pl_states.arrows")["Gmass"].to_numpy()
    offsets = frames["pl_offset"].to_numpy()
    counts = frames["npl"].to_numpy()
    return np.array(
        [dgm + gmass[off : off + n].sum() for dgm, off, n in zip(frames["cb_dGM"].to_numpy(), offsets, counts, strict=True)]
    )


@pytest.mark.parametrize(
    "version",
    [
        pytest.param("2024.12.1", marks=pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] not installed")),
        pytest.param("2026.12.0", marks=pytest.mark.skipif(not HAS_NETCDF4, reason="Optional swiftest[legacy] not installed")),
        "2026.12.2",
    ],
)
def test_old_release_output_upgrades_and_restarts(tmp_path: Path, version: str):
    """
    Output of an old release migrates to format version 3 with its frames, collisions and body registry intact and
    GMbodies rebuilt, and the current code restarts it, keeping the mass balance from the start of the run.
    """
    simdir = tmp_path / version
    _copy_fixture(version, simdir)
    data_dir = simdir / "data.swiftest"
    legacy_nc = (simdir / "data.nc").exists()

    assert migrate_main(["-q", str(simdir)] if legacy_nc else ["--upgrade", "-q", str(simdir)]) == 0
    assert migrate_main(["--upgrade", "-q", str(simdir)]) == 0  # nothing left to do, and nothing breaks

    meta = json.loads((data_dir / "metadata.json").read_text())
    assert meta["format_version"] == 3
    frames = _read(data_dir / "frames.arrows")
    cons = _read(data_dir / "conservation.arrows")
    assert frames.num_rows == NFRAMES
    np.testing.assert_allclose(frames["time"].to_numpy(), np.linspace(0.0, 0.02, NFRAMES), rtol=0.0, atol=1e-15)
    assert np.array_equal(cons["frame_id"].to_numpy(), frames["frame_id"].to_numpy())
    assert "TE" not in frames.column_names
    for name in ("TE", "E_collisions", "GMescape", "GMbodies"):
        assert np.all(np.isfinite(cons[name].to_numpy())), name
    assert _read(data_dir / "ledger.arrows").num_rows == 0

    # The disruption and the escape survive the migration
    collisions = _read(data_dir / "collisions.arrows")
    assert collisions.num_rows >= 1
    assert frames["npl"].to_numpy()[-1] > 4
    assert cons["GMescape"].to_numpy()[-1] == pytest.approx(1e-9, rel=1e-12)
    bodies = _read(data_dir / "bodies.arrows")
    ids = bodies["id"].to_numpy()
    assert len(np.unique(ids)) == len(ids)
    assert {"Target", "Projectile", "Escaper", "Planet"} <= set(bodies["name"].to_pylist())
    # A restart numbers new bodies from the largest registered id, so every id a collision record names must be there
    collision_ids = _read(data_dir / "collision_bodies.arrows")["id"].to_numpy()
    assert set(collision_ids) <= set(ids)

    # GMbodies is what the state says, and the balance it starts holds over the run
    gmbodies = cons["GMbodies"].to_numpy()
    np.testing.assert_allclose(gmbodies, _gmbodies_from_state(data_dir), rtol=1e-14, atol=0.0)
    balance = gmbodies + cons["GMescape"].to_numpy()
    assert np.abs(balance / balance[0] - 1.0).max() <= GMBODIES_REBUILD_TOLERANCE
    migrated_frames = frames
    migrated_pl = _read(data_dir / "pl_states.arrows")

    # The current code restarts the migrated run and continues it
    restart_param = simdir / "param.restart.in"
    restart_text = restart_param.read_text()
    assert re.search(r"(?m)^\s*IN_TYPE\s+ARROW", restart_text)
    _set_tstop(restart_param, RESTART_TSTOP)
    with chdir(simdir):
        driver("symba", "param.restart.in", "QUIET")

    frames = _read(data_dir / "frames.arrows")
    cons = _read(data_dir / "conservation.arrows")
    assert frames.num_rows == 2 * NFRAMES - 1
    np.testing.assert_allclose(frames["time"].to_numpy(), np.linspace(0.0, RESTART_TSTOP, 2 * NFRAMES - 1), atol=1e-15)
    # The frames before the restart frame are untouched. The restart writes the restart frame again, with the same
    # bodies and states; from NetCDF output it also fills in what NetCDF did not store (rhill) and recomputes the
    # central body's barycentric state, which from pseudovelocities (GR) differs by about v^2/c^2
    assert frames.slice(0, NFRAMES - 1).equals(migrated_frames.slice(0, NFRAMES - 1))
    pl = _read(data_dir / "pl_states.arrows")
    restart_off = migrated_frames["pl_offset"][NFRAMES - 1].as_py()
    restart_n = migrated_frames["npl"][NFRAMES - 1].as_py()
    assert pl.slice(0, restart_off).equals(migrated_pl.slice(0, restart_off))
    for name in ("id", "rh", "vh", "Gmass", "radius", "rot"):
        assert pl[name].slice(restart_off, restart_n).equals(migrated_pl[name].slice(restart_off, restart_n)), name
    assert np.array_equal(frames["frame_id"].to_numpy(), np.arange(2 * NFRAMES - 1))
    # The restart recomputes GMbodies at the restart frame; it matches the value the migration rebuilt
    new_gmbodies = cons["GMbodies"].to_numpy()
    np.testing.assert_allclose(new_gmbodies[:NFRAMES], gmbodies, rtol=1e-14, atol=0.0)
    balance = new_gmbodies + cons["GMescape"].to_numpy()
    assert np.all(np.isfinite(balance))
    assert np.abs(balance / balance[0] - 1.0).max() <= GMBODIES_REBUILD_TOLERANCE
    ids = _read(data_dir / "bodies.arrows")["id"].to_numpy()
    assert len(np.unique(ids)) == len(ids)
