"""
End-to-end tests for Milestone 2.3: Swiftest Python Scikit-HEP (Awkward Array + Vector)
API, zero-copy Arrow IPC reader, Arrow initial-condition writer, trajectory & lineage queries,
Parquet/ROOT exports, Coarray shard merging, and legacy Xarray transition layer.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import awkward as ak
import numpy as np
import pyarrow as pa
import pyarrow.ipc as pa_ipc
import pyarrow.parquet as pq
import pytest

import swiftest
from swiftest.arrow_data import SwiftestArrowStore, _pa_fixed_list_array, _write_arrow_stream


def _nan_safe(x):
    """``ak.to_list`` output with NaN replaced by a marker, so equal lists compare equal."""
    if isinstance(x, float) and np.isnan(x):
        return "nan"
    if isinstance(x, list):
        return [_nan_safe(v) for v in x]
    if isinstance(x, dict):
        return {k: _nan_safe(v) for k, v in x.items()}
    return x


def _assert_same_frames(got, want) -> None:
    assert str(ak.type(got)) == str(ak.type(want))
    assert _nan_safe(ak.to_list(got)) == _nan_safe(ak.to_list(want))


def _assert_ranged_reads_match(store: SwiftestArrowStore) -> None:
    """``read_frames`` and ``iter_frames`` return exactly the matching slices of the whole-run ``frames``."""
    full = store.frames
    n = len(full)
    assert store.nframes == n
    selections = [
        slice(None),
        slice(0, 1),
        slice(1, n - 1),
        slice(n - 2, None),
        slice(None, None, 2),
        slice(1, None, 3),
        slice(-3, -1),
        slice(1, 1),
    ]
    for sel in selections:
        _assert_same_frames(store.read_frames(sel.start, sel.stop, sel.step), full[sel])
    one_by_one = list(store.iter_frames(batch_size=3))
    assert len(one_by_one) == n
    for k, rec in enumerate(one_by_one):
        _assert_same_frames(rec, full[k])
    assert [float(rec.time) for rec in store.iter_frames(batch_size=2, start=1, stop=4)] == ak.to_list(full.time[1:4])


def _add_lamp(sim) -> None:
    """A luminous body of negligible mass where Mars sees the Sun, at 25 degrees over its equator."""
    d = 1.5237 * swiftest.constants.AU2M / sim.DU2M
    eps = np.deg2rad(25.0)
    lum = swiftest.constants.L_SUN * sim.TU2S**3 / (sim.MU2KG * sim.DU2M**2)
    sim.add_body(
        name="Lamp",
        mass=1e-20,
        radius=swiftest.constants.RSun / sim.DU2M,
        rh=[d * np.cos(eps), 0.0, d * np.sin(eps)],
        vh=[0.0, np.sqrt(sim.GU / d), 0.0],
        luminosity=lum,
        verbose=False,
    )


def test_pure_arrow_simulation_awkward_vector_and_exports(tmp_path: Path):
    """
    End-to-end pure Arrow run (IN_TYPE=ARROW, OUT_TYPE=ARROW, OUT_FORM=XV) with zero .nc files:
    verifies frames, Vector3D kinematics, lazy Cython/Fortran xv2el/el2xv, bodies registry,
    trajectory queries, Parquet export, ROOT export guard, Xarray bridge, and reopening from disk.
    """
    simdir = tmp_path / "pure_arrow"
    with swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        init_cond_file_type="ARROW",
        output_file_type="ARROW",
        output_format="XV",
        t0=0.0,
        tstop=2.0,
        dt=0.05,
        istep_out=4,
        dump_cadence=3,
        general_relativity=True,
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
    ) as sim:
        sim.clean()
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=["P1", "P2"],
            a=[1.0, 1.8],
            e=[0.05, 0.10],
            inc=[1.0, 3.0],
            capom=[10.0, 50.0],
            omega=[20.0, 70.0],
            capm=[30.0, 110.0],
            mass=[3e-6, 5e-5],
            radius=[4e-5, 1e-4],
            rot=[[0.0, 0.0, 100.0], [0.0, 0.0, -80.0]],
            Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
        )
        sim.add_body(
            name=["T1", "T2"],
            a=[1.35, 2.3],
            e=[0.07, 0.04],
            inc=[2.0, 1.5],
            capom=[0.0, 45.0],
            omega=[30.0, 60.0],
            capm=[45.0, 90.0],
        )
        sim.run()

        # Zero NetCDF files should be created anywhere in simdir!
        assert list(simdir.glob("*.nc")) == []
        assert (simdir / "init_cond.swiftest" / "frames.arrows").is_file()
        assert (simdir / "data.swiftest" / "frames.arrows").is_file()

        # 1. Canonical v2 sim.frames (Awkward + Vector3D)
        frames = sim.frames
        assert len(frames) == 11  # t = 0.0, 0.2, ..., 2.0
        np.testing.assert_allclose(ak.to_numpy(frames.time), np.linspace(0.0, 2.0, 11), rtol=1e-12, atol=1e-14)
        assert ak.all(frames.npl == 2)
        assert ak.all(frames.ntp == 2)

        # Vector3D kinematics on ragged pl & tp states
        r_pl = frames.pl.r
        v_pl = frames.pl.v
        h_pl = frames.pl.h
        assert ak.to_numpy(r_pl).shape == (11, 2)
        assert ak.to_numpy(v_pl).shape == (11, 2)
        np.testing.assert_allclose(ak.to_numpy(r_pl), ak.to_numpy(frames.pl.rh.mag), rtol=1e-14)
        np.testing.assert_allclose(
            ak.to_numpy(h_pl.mag),
            ak.to_numpy(frames.pl.rh.cross(frames.pl.vh).mag),
            rtol=1e-14,
        )

        # Lazy compiled Fortran/Cython xv2el & el2xv round-trip (2D ragged, 1D slice, and 0D scalar Record)
        pl_el = frames.pl.xv2el()
        pl_el_exact = frames.pl_elements()
        np.testing.assert_allclose(ak.to_numpy(pl_el.a), ak.to_numpy(pl_el_exact.a), rtol=1e-14)
        np.testing.assert_allclose(ak.to_numpy(pl_el.a[0]), [1.0, 1.8], rtol=1e-4)
        np.testing.assert_allclose(ak.to_numpy(pl_el.e[0]), [0.05, 0.10], rtol=1e-3)

        # el2xv round-trip back to Cartesian (rh, vh)
        pl_with_el = ak.with_field(frames.pl, pl_el.a, "a")
        for f in ("e", "inc", "capom", "omega", "capm"):
            pl_with_el = ak.with_field(pl_with_el, pl_el[f], f)
        pl_with_el = ak.with_parameter(pl_with_el, "__record__", "SwiftestBodyState")
        xv_rt = pl_with_el.el2xv(cb_Gmass=ak.to_numpy(frames.cb.Gmass))
        np.testing.assert_allclose(ak.to_numpy(xv_rt.rh.x), ak.to_numpy(frames.pl.rh.x), rtol=1e-11, atol=1e-12)
        np.testing.assert_allclose(ak.to_numpy(xv_rt.vh.y), ak.to_numpy(frames.pl.vh.y), rtol=1e-11, atol=1e-12)

        # Scalar 0D record behavior
        rec0 = frames[0].pl[0]
        el0 = rec0.xv2el()
        assert np.isclose(rec0.r, float(frames.pl.r[0, 0]), rtol=1e-14)
        assert np.isclose(float(el0.a), float(pl_el.a[0, 0]), rtol=1e-14)

        # Test particles elements
        tp_el = frames.tp_elements()
        np.testing.assert_allclose(ak.to_numpy(tp_el.a[0]), [1.35, 2.3], rtol=1e-4)

        # 2. Persistent bodies registry
        bodies = sim.bodies
        assert len(bodies) == 5
        assert str(bodies.by_id(0).name) == "Sun"
        assert int(bodies.by_name("P2").id) == 2
        assert int(bodies.by_name("T1").id) == 3

        # 3. Fast columnar trajectory queries (pl, tp, cb)
        traj_p1 = sim.trajectory("P1", compute_elements=True)
        assert len(traj_p1) == 11
        np.testing.assert_allclose(ak.to_numpy(traj_p1.rh.x), ak.to_numpy(frames.pl.rh.x[:, 0]), rtol=1e-15)
        np.testing.assert_allclose(ak.to_numpy(traj_p1.a), ak.to_numpy(pl_el.a[:, 0]), rtol=1e-14)

        traj_t2 = sim.trajectory("T2")
        assert len(traj_t2) == 11
        np.testing.assert_allclose(ak.to_numpy(traj_t2.r), ak.to_numpy(frames.tp.r[:, 1]), rtol=1e-15)

        traj_sun = sim.trajectory("Sun")
        assert len(traj_sun) == 11
        np.testing.assert_allclose(ak.to_numpy(traj_sun.Gmass), ak.to_numpy(frames.cb.Gmass), rtol=1e-15)

        # 4. Legacy Xarray bridge (sim.to_xarray() & deprecated lazy sim.data)
        with pytest.warns(DeprecationWarning, match=r"Simulation\.data"):
            ds_xr = sim.data
        assert ds_xr.sizes["time"] == 11
        assert ds_xr.sizes["name"] == 5
        np.testing.assert_allclose(
            ds_xr["rh"].sel(name="P1").values,
            np.column_stack([ak.to_numpy(traj_p1.rh.x), ak.to_numpy(traj_p1.rh.y), ak.to_numpy(traj_p1.rh.z)]),
            rtol=1e-14,
        )
        np.testing.assert_allclose(ds_xr["a"].sel(name="P1").values, ak.to_numpy(traj_p1.a), rtol=1e-13)
        np.testing.assert_allclose(ds_xr["TE"].values, ak.to_numpy(sim.conservation.TE), rtol=1e-15)

        # 5. Compressed Apache Parquet export
        pq_dir = tmp_path / "exported_parquet"
        sim.to_parquet(pq_dir, compression="zstd")
        assert (pq_dir / "metadata.json").is_file()
        assert (pq_dir / "frames.parquet").is_file()
        assert (pq_dir / "pl_states.parquet").is_file()
        assert (pq_dir / "bodies.parquet").is_file()
        pq_frames = pq.read_table(pq_dir / "frames.parquet")
        assert pq_frames.num_rows == 11
        assert pq.ParquetFile(pq_dir / "frames.parquet").metadata.row_group(0).column(0).compression == "ZSTD"

        # 6. ROOT export (works if uproot installed, clean ImportError otherwise)
        root_out = tmp_path / "out.root"
        if importlib.util.find_spec("uproot") is None:
            with pytest.raises(ImportError, match=r"swiftest\[hep\]"):
                sim.to_root(root_out)
        else:
            sim.to_root(root_out)
            assert root_out.is_file()

    # 7. Reopen existing Arrow dataset from disk (both mmap=True and Windows-mode mmap=False)
    with swiftest.Simulation(simdir=simdir, read_data=True, verbose=False) as reopened:
        assert len(reopened.frames) == 11
        assert len(reopened.bodies) == 5
        np.testing.assert_allclose(ak.to_numpy(reopened.trajectory("P1").r), ak.to_numpy(traj_p1.r), rtol=1e-15)

    with SwiftestArrowStore(simdir / "data.swiftest") as store:
        _assert_ranged_reads_match(store)
        # A range read is a full SwiftestFrame array: behaviours and element conversion work on it
        part = store.read_frames(3, 7)
        np.testing.assert_allclose(
            ak.to_numpy(ak.flatten(part.pl_elements().a)),
            ak.to_numpy(ak.flatten(store.frames[3:7].pl_elements().a)),
            rtol=1e-15,
        )
        np.testing.assert_allclose(ak.to_numpy(part.pl.rh.mag), ak.to_numpy(store.frames.pl.rh.mag[3:7]), rtol=1e-15)

    with SwiftestArrowStore(simdir / "data.swiftest", use_mmap=False) as win_store:
        assert len(win_store.frames) == 11
        _assert_ranged_reads_match(win_store)
        np.testing.assert_allclose(ak.to_numpy(win_store.trajectory("P1").r), ak.to_numpy(traj_p1.r), rtol=1e-15)


@pytest.mark.parametrize("integrator", ["symba", "rmvs", "whm", "helio"])
def test_reopened_run_takes_integrator_from_metadata(tmp_path: Path, integrator: str):
    """A run reopened without naming an integrator gets it from metadata.json, which holds Fortran's long names."""
    simdir = tmp_path / integrator
    with swiftest.Simulation(
        simdir=simdir,
        integrator=integrator,
        init_cond_file_type="ARROW",
        output_file_type="ARROW",
        tstop=0.2,
        dt=0.05,
        istep_out=2,
        verbose=False,
    ) as sim:
        sim.clean()
        sim.add_solar_system_body(["Sun", "Earth", "Mars"])
        sim.run()

    with swiftest.Simulation(simdir=simdir, read_data=True, verbose=False) as reopened:
        assert reopened.integrator == integrator


def test_pure_arrow_fraggle_collision_tree_lineage_and_encounters(tmp_path: Path):
    """
    Pure Arrow SyMBA + Fraggle hit-and-run disruption verifying:
    - sim.collision_tree (zero-copy ragged before/after Vector3D participants)
    - sim.follow_lineage() (D6 persistent survivor IDs + ancestor/descendant traversal)
    - sim.encounter_log (.closest pairwise + .trajectory ragged substeps)
    - sim.trajectory(..., include_encounters=True)
    - lazy sim.collisions and sim.encounters Xarray bridges
    """
    simdir = tmp_path / "fraggle_arrow"
    tstop = 2.0e-4
    dt = tstop / 4.0

    with swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        init_cond_file_type="ARROW",
        output_file_type="ARROW",
        output_format="XV",
        t0=0.0,
        tstop=tstop,
        dt=dt,
        istep_out=1,
        dump_cadence=1,
        collision_model="fraggle",
        nfrag_reduction=10.0,
        minimum_fragment_gmass=0.01 * 7e-10,
        gmtiny=0.50 * 7e-10,
        encounter_save="BOTH",
        rotation=True,
        compute_conservation_values=True,
        verbose=False,
    ) as sim:
        sim.clean()
        sim.add_solar_system_body("Sun")
        sim.add_body(
            name=["Target", "Projectile"],
            rh=[[1.0, -4.2e-5, 0.0], [1.0, 4.2e-5, 0.0]],
            vh=[[0.0, 6.28, 0.0], [-1.45, -6.28, 0.0]],
            Gmass=[1e-7, 7e-10],
            radius=[7e-6, 3.25e-6],
            rot=[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0e5]],
            Ip=[[0.4, 0.4, 0.4], [0.4, 0.4, 0.4]],
        )
        sim.run()

        assert list(simdir.glob("*.nc")) == []

        # 1. Collision tree (jagged before -> after)
        ctree = sim.collision_tree
        assert len(ctree) >= 1
        c0 = ctree[0]
        assert len(c0.before) == 2
        assert len(c0.after) >= 5  # Fragments are no lighter than the minimum fragment mass, which limits how many there are
        # Conservation of mass across collision 0 (within numerical tolerance)
        gm_before = float(ak.sum(c0.before.Gmass))
        gm_after = float(ak.sum(c0.after.Gmass))
        assert np.isclose(gm_before, gm_after, rtol=1e-6)
        # D6: Both Target (1) and Projectile (2) survive in after stage of hit-and-run disruption
        after0_ids = set(ak.to_list(c0.after.id))
        assert 1 in after0_ids and 2 in after0_ids

        # 2. Genealogy traversal (follow_lineage)
        lin_proj = sim.follow_lineage("Projectile")
        assert lin_proj.root_id == 2
        assert len(lin_proj.descendant_ids) >= 3
        assert len(lin_proj.collisions) >= 1
        # Pick one first-generation fragment and trace ancestors back to Projectile (id=2)
        first_gen_child = lin_proj.descendant_ids[0]
        lin_child = sim.follow_lineage(first_gen_child, direction="ancestors")
        assert 2 in lin_child.ancestor_ids

        # 3. Split encounter logs (D7)
        enc = sim.encounter_log
        assert len(enc.trajectory) >= 1
        if len(enc.closest) > 0:
            d_calc = ak.to_numpy((enc.closest.r2 - enc.closest.r1).mag)
            np.testing.assert_allclose(ak.to_numpy(enc.closest.d_min), d_calc, rtol=1e-12, atol=1e-15)

        # 4. Trajectory merged with high-cadence encounter substeps
        traj_base = sim.trajectory("Target", include_encounters=False)
        traj_full = sim.trajectory("Target", include_encounters=True)
        assert len(traj_full) > len(traj_base)
        t_full = ak.to_numpy(traj_full.time)
        assert np.all(np.diff(t_full) >= 0.0)
        assert "encounter" in set(ak.to_list(traj_full.source))

        # 5. Legacy Xarray bridges (deprecated properties)
        with pytest.warns(DeprecationWarning, match=r"Simulation\.collisions"):
            assert sim.collisions.sizes["collision_id"] == len(ctree)
        with pytest.warns(DeprecationWarning, match=r"Simulation\.encounters"):
            assert sim.encounters.sizes["time"] == len(enc.trajectory)


def test_pure_arrow_ringmoons_simulation(tmp_path: Path):
    """Pure Arrow Ringmoons simulation verifying init_cond.swiftest/ring_states.arrows -> sim.ring (2D Xarray)."""
    simdir = tmp_path / "ringmoons_arrow"
    m_cb = 6.4171e23
    r_cb = 3.3895e6

    with swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": False}},
        init_cond_file_type="ARROW",
        output_file_type="ARROW",
        output_format="XV",
        MU2KG=m_cb,
        DU2M=r_cb,
        TU="yr",
        tstop=200.0,
        dt=20.0,
        istep_out=5,
        dump_cadence=2,
        yarkovsky_schach=True,
        verbose=False,
    ) as sim:
        sim.clean()
        sim.add_body(
            name="Mars",
            mass=1.0,
            radius=1.0,
            rh=[0.0, 0.0, 0.0],
            vh=[0.0, 0.0, 0.0],
            rot=[0.0, 0.0, 360.0 * 365.25 / 1.025957],
            Ip=[0.366, 0.366, 0.366],
            k2=0.164,
            Q=99.5,
            j2rp2=1.9555e-3,
            j4rp4=-1.5e-5,
        )
        _add_lamp(sim)  # the light the ring's Yarkovsky-Schach torque is eclipsed from
        r_p = 0.25 * sim.M2DU
        rho_p = 1500.0 * sim.KG2MU / sim.M2DU**3
        thermal_inertia_scaled = 1500.0 * (sim.TU2S**2.5) / sim.MU2KG

        sim.ringmoons.set_parameter(
            nbins=64,
            r_outer=8.0,
            particle_radius=r_p,
            particle_density=rho_p,
            albedo=0.07,
            emissivity=0.9,
            rot_k=0.25,
            gamma=thermal_inertia_scaled,
        )
        sim.add_ring(
            mass_distribution={
                "type": "powerlaw",
                "sigma0": (1.05e5 * 2 / 115.7181) * sim.KG2MU / sim.M2DU**2,
                "alpha": -8.0,
                "edge": 8.0,
            }
        )
        sim.run()

        assert list(simdir.glob("*.nc")) == []
        assert sim.ring is not None
        assert sim.ring.sizes["time"] == 3  # t = 0, 100, 200
        assert sim.ring.sizes["ringbin"] == 64
        assert not np.any(np.isnan(sim.ring["sigma"].values))
        assert "Y_21" not in sim.ring and "Q" in sim.ring and "nu" in sim.ring  # Y_21 is computed at each step, not stored

    with SwiftestArrowStore(simdir / "data.swiftest") as store:
        _assert_ranged_reads_match(store)
        # The ring is an add-on stream: read as it is, with the frame_id of each row's frame
        ring = store.addon_stream("ring_states.arrows")
        assert ring is not None and ring.num_rows == 3  # one row per frame, the bins in FixedSizeList columns
        assert sorted(set(ring["frame_id"].to_pylist())) == [0, 1, 2]
        assert store.addon_stream("no_such_stream.arrows") is None
        with pytest.raises(ValueError, match="arrows"):
            store.addon_stream("../frames.arrows")

    # A reopened run must still load with Ringmoons on, and its ring
    with swiftest.Simulation(simdir=simdir, read_data=True, verbose=False) as reopened:
        assert reopened.integrator == "symba"
        assert reopened.param["RINGMOONS"]
        assert reopened.ring is not None


def test_coarray_shard_transparent_merge(tmp_path: Path):
    """Verify SwiftestArrowStore transparently merges lock-free per-image Coarray TP shards."""
    ds_dir = tmp_path / "coarray_data.swiftest"
    ds_dir.mkdir()
    ftype = pa.float64()

    # 2 frames, 1 massive body (id=1), and 3 test particles split across 2 Coarray images:
    # Image 1 owns TP id=10, 30; Image 2 owns TP id=20 (disappearing in frame 1).
    frames_tbl = pa.table(
        {
            "frame_id": pa.array([0, 1], type=pa.int64()),
            "time": pa.array([0.0, 1.0], type=ftype),
            "npl": pa.array([1, 1], type=pa.int32()),
            "ntp": pa.array([0, 0], type=pa.int32()),
            "pl_offset": pa.array([0, 1], type=pa.int64()),
            "tp_offset": pa.array([0, 0], type=pa.int64()),
            "cb_id": pa.array([0, 0], type=pa.int32()),
            "cb_Gmass": pa.array([4 * np.pi**2, 4 * np.pi**2], type=ftype),
            "cb_mass": pa.array([1.0, 1.0], type=ftype),
            "cb_radius": pa.array([0.00465, 0.00465], type=ftype),
            "cb_rb": _pa_fixed_list_array(np.zeros((2, 3)), ftype),
            "cb_vb": _pa_fixed_list_array(np.zeros((2, 3)), ftype),
            "cb_j2rp2": pa.array([0.0, 0.0], type=ftype),
            "cb_j4rp4": pa.array([0.0, 0.0], type=ftype),
        }
    )
    _write_arrow_stream(ds_dir / "frames.arrows", frames_tbl)

    pl_tbl = pa.table(
        {
            "id": pa.array([1, 1], type=pa.int32()),
            "status": pa.array([0, 0], type=pa.int32()),
            "Gmass": pa.array([1e-5, 1e-5], type=ftype),
            "mass": pa.array([1e-5, 1e-5], type=ftype),
            "rhill": pa.array([0.01, 0.01], type=ftype),
            "rh": _pa_fixed_list_array(np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]), ftype),
            "vh": _pa_fixed_list_array(np.array([[0.0, 6.28, 0.0], [-6.28, 0.0, 0.0]]), ftype),
        }
    )
    _write_arrow_stream(ds_dir / "pl_states.arrows", pl_tbl)

    # Shard 1: TP 10 and 30 in both frames
    _write_arrow_stream(
        ds_dir / "tp_frames.part_0001.arrows",
        pa.table(
            {
                "frame_id": pa.array([0, 1], type=pa.int64()),
                "time": pa.array([0.0, 1.0], type=ftype),
                "ntp": pa.array([2, 2], type=pa.int32()),
                "tp_offset": pa.array([0, 2], type=pa.int64()),
            }
        ),
    )
    _write_arrow_stream(
        ds_dir / "tp_states.part_0001.arrows",
        pa.table(
            {
                "id": pa.array([10, 30, 10, 30], type=pa.int32()),
                "status": pa.array([0, 0, 0, 0], type=pa.int32()),
                "rh": _pa_fixed_list_array(np.array([[1.5, 0.0, 0.0], [3.5, 0.0, 0.0], [1.6, 0.1, 0.0], [3.4, 0.2, 0.0]]), ftype),
                "vh": _pa_fixed_list_array(np.array([[0.0, 5.0, 0.0], [0.0, 3.0, 0.0], [0.0, 5.0, 0.0], [0.0, 3.0, 0.0]]), ftype),
            }
        ),
    )

    # Shard 2: TP 20 present only in frame 0
    _write_arrow_stream(
        ds_dir / "tp_frames.part_0002.arrows",
        pa.table(
            {
                "frame_id": pa.array([0, 1], type=pa.int64()),
                "time": pa.array([0.0, 1.0], type=ftype),
                "ntp": pa.array([1, 0], type=pa.int32()),
                "tp_offset": pa.array([0, 1], type=pa.int64()),
            }
        ),
    )
    _write_arrow_stream(
        ds_dir / "tp_states.part_0002.arrows",
        pa.table(
            {
                "id": pa.array([20], type=pa.int32()),
                "status": pa.array([0], type=pa.int32()),
                "rh": _pa_fixed_list_array(np.array([[2.5, 0.0, 0.0]]), ftype),
                "vh": _pa_fixed_list_array(np.array([[0.0, 4.0, 0.0]]), ftype),
            }
        ),
    )

    # Bodies tables split across bodies.arrows + bodies_tp shards
    def _mk_bodies(rows: list[tuple[int, str, str]]) -> pa.Table:
        return pa.table(
            {
                "id": pa.array([r[0] for r in rows], type=pa.int32()),
                "name": pa.array([r[1] for r in rows], type=pa.string()),
                "particle_type": pa.array([r[2] for r in rows], type=pa.string()),
            }
        )

    _write_arrow_stream(ds_dir / "bodies.arrows", _mk_bodies([(0, "Sun", "Central Body"), (1, "P1", "Massive Body")]))
    _write_arrow_stream(
        ds_dir / "bodies_tp.part_0001.arrows", _mk_bodies([(10, "TP10", "Test Particle"), (30, "TP30", "Test Particle")])
    )
    _write_arrow_stream(ds_dir / "bodies_tp.part_0002.arrows", _mk_bodies([(20, "TP20", "Test Particle")]))

    with SwiftestArrowStore(ds_dir) as store:
        # Merged & sorted by ascending ID in each frame
        assert ak.to_list(store.frames.tp.id) == [[10, 20, 30], [10, 30]]
        _assert_ranged_reads_match(store)
        assert ak.to_list(store.read_frames(1).tp.id) == [[10, 30]]
        assert sorted(ak.to_list(store.bodies.id)) == [0, 1, 10, 20, 30]
        # Trajectory query resolves across Coarray shards!
        traj20 = store.trajectory("TP20")
        assert len(traj20) == 1
        assert np.isclose(float(traj20.r[0]), 2.5)
        # Dense Xarray bridge also works on sharded Coarray datasets
        ds_xr = store.to_xarray(kind="data")
        assert ds_xr.sizes["name"] == 5
        assert np.isnan(ds_xr["rh"].sel(name="TP20").isel(time=1, space=0).values)
        assert np.isclose(ds_xr["rh"].sel(name="TP20").isel(time=0, space=0).values, 2.5)


def test_pure_arrow_python_restart_and_float32_and_clm(tmp_path: Path):
    """Verify pure-Python Simulation Arrow RESTART, ARROW_FLOAT (float32), and c_lm round-trip."""
    simdir = tmp_path / "arrow_restart"
    with swiftest.Simulation(
        simdir=simdir,
        integrator="whm",
        init_cond_file_type="ARROW",
        output_file_type="ARROW",
        output_format="XV",
        t0=0.0,
        tstop=1.0,
        dt=0.05,
        istep_out=4,
        dump_cadence=2,
        rotation=True,
        verbose=False,
    ) as sim:
        sim.clean()
        clm = np.zeros((2, 3, 3), dtype=np.float64)
        clm[0, 0, 0] = 1.0
        clm[0, 2, 0] = -1.08e-3
        sim.add_body(
            name="ObStar",
            rh=[0.0, 0.0, 0.0],
            vh=[0.0, 0.0, 0.0],
            mass=1.0,
            radius=0.00465,
            rot=[0.0, 0.0, 360.0],
            Ip=[0.4, 0.4, 0.4],
            c_lm=clm,
        )
        sim.add_body(
            name=["P1"],
            a=[1.0],
            e=[0.02],
            inc=[1.0],
            capom=[0.0],
            omega=[0.0],
            capm=[0.0],
            mass=[3e-6],
            radius=[4e-5],
            rot=[[0.0, 0.0, 100.0]],
            Ip=[[0.4, 0.4, 0.4]],
        )
        sim.run()
        assert list(simdir.glob("*.nc")) == []
        assert len(sim.frames) == 6  # t = 0.0..1.0
        assert sim._arrow_store is not None
        assert sim._arrow_store.c_lm is not None
        np.testing.assert_allclose(sim._arrow_store.c_lm[0, 2, 0], -1.08e-3, rtol=1e-14)

    # Restart from the last frame via the Python Simulation API
    with swiftest.Simulation(simdir=simdir, integrator="whm", read_param=True, verbose=False) as sim_r:
        sim_r.run(tstop=2.0, restart_from=-1)
        times = ak.to_numpy(sim_r.frames.time)
        assert len(times) == 11
        assert len(np.unique(times)) == 11
        np.testing.assert_allclose(times, np.linspace(0.0, 2.0, 11), rtol=1e-12, atol=1e-14)

    # ARROW_FLOAT (float32) pure Arrow run
    f32_dir = tmp_path / "arrow_f32"
    with swiftest.Simulation(
        simdir=f32_dir,
        integrator="whm",
        init_cond_file_type="ARROW_FLOAT",
        output_file_type="ARROW_FLOAT",
        output_format="XV",
        t0=0.0,
        tstop=0.5,
        dt=0.05,
        istep_out=5,
        verbose=False,
    ) as sim32:
        sim32.clean()
        sim32.add_solar_system_body("Sun")
        sim32.add_body(name=["P1"], a=[1.0], e=[0.05], inc=[1.0], capom=[0.0], omega=[0.0], capm=[0.0], mass=[3e-6], radius=[4e-5])
        sim32.run()
        assert list(f32_dir.glob("*.nc")) == []
        assert len(sim32.frames) == 3
        el32 = sim32.frames.pl.xv2el()
        np.testing.assert_allclose(ak.to_numpy(el32.a[:, 0]), 1.0, rtol=1e-3)
