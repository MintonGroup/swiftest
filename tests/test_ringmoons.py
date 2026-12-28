"""
Ringmoons with conversions on SyMBA: how seeds and SyMBA bodies turn into each other, merge, and are destroyed, and that
the ring, seeds and bodies keep the system's energy budget and angular momentum and restart exactly.

The runs are a few dozen steps around Mars. Most use a nearly massless ring, so that the moons can be checked on their
own. Seeds are made from bodies lighter than the minimum fragment mass, which turn into seeds at the end of the first
step.
"""

from __future__ import annotations

import shutil
import subprocess
import warnings
from contextlib import chdir
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow")
pa_ipc = pytest.importorskip("pyarrow.ipc")
pytest.importorskip("pyarrow.compute")

from astropy import units as u  # noqa: E402
from swiftest.core import driver  # noqa: E402

import swiftest  # noqa: E402
from swiftest import io as sw_io  # noqa: E402

MARS_UNITS = {"MU2KG": 6.4171e23, "DU2M": 3.3895e6, "TU": "yr"}
SPIN = 360.0 * 365.25 / 1.025957  # Mars's rotation rate, degrees / yr
DT = 1e-4  # About 1/20 of the orbital period at 5 Mars radii
MFRAG = 1e-8  # Minimum fragment mass, in Mars masses


def _mars_ring_sim(simdir: Path, *, tstop: float, sigma0: float = 1e-12, nbins: int = 32, tstep_out: float | None = None):
    """Mars with a ring of surface density sigma0 (kg / m^2) out to 4 Mars radii, under SyMBA with Ringmoons and conversions."""
    sim = swiftest.Simulation(
        simdir=simdir,
        integrator="symba",
        extensions={"ringmoons": {"conversions": True}},
        **MARS_UNITS,
        tstop=tstop,
        dt=DT,
        tstep_out=tstop / 4 if tstep_out is None else tstep_out,
        tide_model="CONSTANT_Q",
        verbose=False,
    )
    sim.clean()
    sim.add_body(name="Mars", mass=1.0, radius=1.0, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, SPIN], Ip=[0.366] * 3, k2=0.164, Q=99.5)
    sim.ringmoons.set_parameter(
        nbins=nbins, r_outer=4.0, particle_radius=0.25 * sim.M2DU, particle_density=1500.0 * sim.KG2MU / sim.M2DU**3
    )
    sim.add_ring(mass_distribution={"type": "powerlaw", "sigma0": sigma0 * sim.KG2MU / sim.M2DU**2, "alpha": 0.0, "edge": 4.0})
    return sim


def _add_moon(sim, name: str, a: float, mass: float, capm: float = 0.0, e: float = 0.0, inc: float = 0.0) -> None:
    """A moon, by default on a circular, equatorial orbit, as dense as Phobos."""
    radius = (3 * mass / (4 * np.pi * 1860.0 * sim.KG2MU / sim.M2DU**3)) ** (1 / 3)
    sim.add_body(name=name, a=a, e=e, inc=inc, capm=capm, mass=mass, radius=radius, rot=[0, 0, 0], Ip=[0.4] * 3)


def _run(sim) -> None:
    gm = sim.init_cond["Gmass"].values.ravel()[0]
    sim.set_parameter(minimum_fragment_gmass=MFRAG * gm, gmtiny=1e-12 * gm, seed=1, verbose=False)
    sim.run()


def _final_seeds(simdir: Path, min_mass: float = 0.0) -> pa.RecordBatch:
    """
    The seeds of the last output frame heavier than min_mass. seed_states.arrows holds the seeds of every frame, in
    batches of however many frames each write took; frames.arrows gives where each frame's seeds start (seed_offset) and
    how many there are (nseed). A nearly massless ring still spawns seeds, of about 1e-22 Mars masses, which min_mass
    leaves out.
    """
    out = simdir / "data.swiftest"
    with pa.OSFile(str(out / "frames.arrows"), "rb") as src:
        frames = pa_ipc.open_stream(src).read_all()
    with pa.OSFile(str(out / "seed_states.arrows"), "rb") as src:
        seeds = pa_ipc.open_stream(src).read_all()
    offset = frames["seed_offset"][-1].as_py()
    nseed = frames["nseed"][-1].as_py()
    batch = seeds.slice(offset, nseed).combine_chunks().to_batches()[0] if nseed > 0 else seeds.slice(0, 0)
    return batch.filter(pa.compute.greater(batch["mass"], min_mass))


def _final_bodies(sim) -> dict[str, float]:
    """The masses of the central and massive bodies in the last output frame, by name. Seeds have a mass but no position."""
    final = sim.to_xarray("data").isel(time=-1)
    body = np.isfinite(final.rh.sel(space="x").values) | (final.particle_type.values == swiftest.CB_TYPE_NAME)
    return {str(n): float(m) for n, m, b in zip(final.name.values, final.mass.values, body, strict=True) if b and np.isfinite(m)}


def _energy_budget(sim) -> np.ndarray:
    """
    The energy the run did not account for, per output frame, relative to the initial energy. It is the energy, with
    the change in Mars's binding energy as it takes in ring material, less every ledger entry, E_untracked and
    E_collisions.
    """
    c = sim.conservation
    ledger = sim.ledger
    names = set(ledger.name)
    ledger_total = sum(np.asarray(ledger[ledger.name == name].E) for name in names)
    mars = sim.to_xarray("data").sel(name="Mars")
    # The change in Mars's binding energy, -3 G M**2 / (5 R), written so that it does not cancel: the binding energy is
    # hundreds of times the system's energy, so a difference of two values of it would carry a rounding error of order
    # 1e-13 of the energy. The other terms are also taken relative to their first values before they are added.
    gm = np.asarray(mars.Gmass)
    r = np.asarray(mars.radius)
    dgm = gm - gm[0]
    dr = r - r[0]
    dbe_mars = -3 * ((2 * gm[0] * dgm + dgm**2) * r[0] - gm[0] ** 2 * dr) / (5 * sim.GU * r[0] * r)
    te = np.asarray(c.TE)
    assert len(dbe_mars) == len(te)
    budget = (
        (te - te[0])
        + dbe_mars
        - (ledger_total - ledger_total[0])
        - (np.asarray(c.E_untracked) - np.asarray(c.E_untracked)[0])
        - (np.asarray(c.E_collisions) - np.asarray(c.E_collisions)[0])
    )
    return budget / abs(te[0])


def _mass_change(sim) -> np.ndarray:
    """
    The change in the mass of everything but Mars's initial mass, relative to it: GMbodies holds the ring, seeds,
    bodies and what Mars has taken in, and GMescape what left the system.
    """
    c = sim.conservation
    gm = np.asarray(c.GMbodies) + np.asarray(c.GMescape)
    return (gm - gm[0]) / gm[0]


def _lz_change(sim) -> np.ndarray:
    c = sim.conservation
    lz = np.asarray(c.L_orbit.z) + np.asarray(c.L_rot.z)
    return (lz - lz[0]) / lz[0]


def _collision_regimes(simdir: Path) -> list[str]:
    """The regime of each collision in the run's collision log, in order."""
    log = (simdir / "collisions.log").read_text() if (simdir / "collisions.log").exists() else ""
    return [line.split("Regime:")[1].strip() for line in log.splitlines() if "Regime:" in line]


def test_seed_in_feeding_zone_hits_body_through_collision_model(tmp_path):
    """
    A seed inside a body's feeding zone is handed to the run's collision model as an impact on the body, from a circular,
    equatorial orbit: with the default MERGE model the body takes the seed's mass, and mass, z angular momentum and the
    energy budget are kept. The Pebble starts on the far side of Mars from the Moon, outside its Hill sphere, so that it
    turns into a seed before SyMBA could find it colliding with the Moon itself.
    """
    sim = _mars_ring_sim(tmp_path, tstop=40 * DT)
    _add_moon(sim, "Moon", 5.0, 1e-6)
    _add_moon(sim, "Pebble", 5.02, 1e-10, capm=180.0)  # Becomes a seed inside the Moon's feeding zone
    _add_moon(sim, "Far", 9.0, 1e-10)  # Becomes a seed far outside it
    moon_radius = float(sim.init_cond.radius.sel(name="Moon").values.ravel()[0])
    _run(sim)

    # One collision, which the collision model resolved
    assert _collision_regimes(tmp_path) == ["Merge"]
    bodies = _final_bodies(sim)
    assert set(bodies) == {"Mars", "Moon"}
    np.testing.assert_allclose(bodies["Moon"], 1e-6 + 1e-10, rtol=1e-12)
    # The Moon keeps its density
    final_radius = float(sim.to_xarray("data").isel(time=-1).radius.sel(name="Moon"))
    np.testing.assert_allclose(final_radius, moon_radius * (1 + 1e-4) ** (1 / 3), rtol=1e-12)

    seeds = _final_seeds(tmp_path, min_mass=1e-15)
    assert seeds.num_rows == 1
    np.testing.assert_allclose(seeds["mass"].to_numpy(), [1e-10], rtol=1e-12)
    assert abs(seeds["a"].to_numpy()[0] - 9.0) < 0.01

    # Making a body of the seed is a conversion, and the impact a collision; both are in the energy budget
    converted = np.asarray(sim.ledger[sim.ledger.name == "ringmoons_conversions"].E)
    assert converted[-1] != 0.0
    assert np.asarray(sim.conservation.E_collisions)[-1] != 0.0
    np.testing.assert_allclose(_energy_budget(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)


def test_bodies_turn_into_seeds_below_half_the_fragment_mass(tmp_path):
    """
    A body turns into a seed only below half the minimum fragment mass, so a body just under the mass at which seeds
    turn into bodies stays a body.
    """
    sim = _mars_ring_sim(tmp_path, tstop=20 * DT)
    _add_moon(sim, "Middling", 6.0, 0.7 * MFRAG)
    _add_moon(sim, "Light", 9.0, 0.3 * MFRAG)
    _run(sim)

    assert set(_final_bodies(sim)) == {"Mars", "Middling"}
    seeds = _final_seeds(tmp_path, min_mass=1e-15)
    np.testing.assert_allclose(seeds["mass"].to_numpy(), [0.3 * MFRAG], rtol=1e-12)
    assert np.asarray(sim.ledger[sim.ledger.name == "ringmoons_conversions"].E)[-1] != 0.0
    np.testing.assert_allclose(_energy_budget(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)


def test_body_inside_the_rigid_roche_limit_becomes_ring(tmp_path):
    """A body inside the rigid Roche limit is broken up into ring material, keeping mass, Lz and the energy budget."""
    sim = _mars_ring_sim(tmp_path, tstop=20 * DT)
    _add_moon(sim, "Doomed", 1.7, 1e-7)  # The rigid Roche limit is 1.98 Mars radii for 1500 kg / m^3 ring particles
    _run(sim)

    assert set(_final_bodies(sim)) == {"Mars"}
    assert _final_seeds(tmp_path, min_mass=1e-15).num_rows == 0
    # The mass went into the ring (and from there some onto Mars)
    np.testing.assert_allclose(_mass_change(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_energy_budget(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)


def _l_change(sim) -> np.ndarray:
    """
    The size of the change in the angular momentum vector, less the changes in the ledger, relative to its initial
    size.
    """
    c, ledger = sim.conservation, sim.ledger
    frame_index = {int(f): i for i, f in enumerate(np.asarray(c.frame_id))}
    rows = np.array([frame_index.get(int(f), -1) for f in np.asarray(ledger.frame_id)])
    lvec = np.stack([np.asarray(getattr(c.L_orbit, k)) + np.asarray(getattr(c.L_rot, k)) for k in "xyz"], axis=-1)
    booked = np.zeros_like(lvec)
    for j, k in enumerate("xyz"):
        np.add.at(booked[:, j], rows[rows >= 0], np.asarray(getattr(ledger.L, k))[rows >= 0])
    dl = (lvec - booked) - (lvec[0] - booked[0])
    return np.linalg.norm(dl, axis=-1) / np.linalg.norm(lvec[0])


def test_inclined_bodies_hand_their_tilt_to_the_ledger(tmp_path):
    """
    Seeds and ring material move in Mars's equatorial plane, so the x and y angular momentum of an inclined body that
    turns into a seed or into ring material, which they cannot hold, is booked to the conversions' ledger entry, and
    the angular momentum vector less the ledger is kept.
    """
    sim = _mars_ring_sim(tmp_path, tstop=20 * DT)
    _add_moon(sim, "Light", 9.0, 0.3 * MFRAG, inc=5.0)
    _add_moon(sim, "Doomed", 1.7, 1e-7, inc=3.0)
    _run(sim)

    assert set(_final_bodies(sim)) == {"Mars"}
    conversions = sim.ledger[sim.ledger.name == "ringmoons_conversions"]
    assert np.hypot(np.asarray(conversions.L.x)[-1], np.asarray(conversions.L.y)[-1]) > 0.0
    np.testing.assert_allclose(_energy_budget(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_l_change(sim), 0, atol=1e-14)


def _spawning_ring_sim(simdir: Path, tstop: float):
    """
    The Hesselbrock & Minton (2017) Mars ring, with a minimum fragment mass small enough that the seeds the ring spawns
    turn into SyMBA bodies.
    """
    sim = _mars_ring_sim(simdir, tstop=tstop, sigma0=1.05e5 * 2 / 115.7181, nbins=64, tstep_out=tstop / 4)
    gm = sim.init_cond["Gmass"].values.ravel()[0]
    sim.set_parameter(minimum_fragment_gmass=1e-14 * gm, gmtiny=1e-12 * gm, seed=12345, dump_cadence=1, verbose=False)
    return sim


def test_seeds_in_xarray(tmp_path):
    """
    to_xarray gives the seeds their state from the seed output: semimajor axis and mass, on circular, equatorial orbits,
    with no position.
    """
    sim = _spawning_ring_sim(tmp_path, 40 * DT)
    sim.set_parameter(minimum_fragment_gmass=1.0, verbose=False)  # no seed turns into a body
    sim.run()
    seeds = sim.frames.seed
    assert len(seeds[-1]) > 0
    for compute_elements in (True, False):
        final = sim.to_xarray("data", compute_elements=compute_elements).isel(time=-1)
        by_id = final.swap_dims(name="id")
        ids = np.asarray(seeds[-1].id)
        np.testing.assert_array_equal(by_id.a.sel(id=ids).values, np.asarray(seeds[-1].a))
        np.testing.assert_array_equal(by_id.mass.sel(id=ids).values, np.asarray(seeds[-1].mass))
        assert np.all(np.isnan(by_id.rh.sel(id=ids).values))
        if compute_elements:
            assert np.all(by_id.e.sel(id=ids).values == 0.0)


@pytest.mark.parametrize("integrator", ["symba", "ias15"])
def test_seeds_turn_into_bodies(tmp_path, integrator):
    """
    Seeds spawned by the ring turn into massive bodies, with mass, Lz and the energy budget kept, under SyMBA and
    under IAS15, the integrators that resolve collisions between massive bodies.
    """
    sim = _spawning_ring_sim(tmp_path, 40 * DT)
    if integrator == "ias15":
        sim.set_parameter(integrator="ias15", close_encounter_check=True, compute_conservation_values=True, verbose=False)
    sim.run()

    bodies = _final_bodies(sim)
    # The first seeds to turn into bodies then take in the seeds the ring spawns in their feeding zones
    new_bodies = {name: mass for name, mass in bodies.items() if name != "Mars"}
    assert new_bodies
    assert all(name.startswith("Seed") for name in new_bodies)
    first = sim.to_xarray("data").mass.sel(name=list(new_bodies)).dropna("time", how="all").isel(time=0)
    assert any(new_bodies[name] > float(first.sel(name=name)) for name in new_bodies)
    conversions = np.asarray(sim.ledger[sim.ledger.name == "ringmoons_conversions"].E)
    assert conversions[-1] != 0.0
    np.testing.assert_allclose(_mass_change(sim), 0, atol=1e-14)
    # Ring material lands on Mars, whose binding energy is about 700 times the energy, so its rounding sets the
    # tolerance
    np.testing.assert_allclose(_energy_budget(sim), 0, atol=1e-12)
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)


def _patch_param_file(param_path: Path, updates: dict[str, str]) -> None:
    """Update or append key-value pairs in a Swiftest parameter file, param.yaml or a classic one."""
    if param_path.suffix == ".yaml":
        param = sw_io.read_yaml_param(param_path, {}, verbose=False)
        param.update({k.upper(): v for k, v in updates.items()})
        sw_io.write_yaml_param(param, param_path)
        return
    lines = param_path.read_text().splitlines()
    upper = {k.upper(): str(v) for k, v in updates.items()}
    out = []
    for line in lines:
        key = line.strip().split()[0].upper() if line.strip() and not line.strip().startswith("!") else None
        out.append(f"{key:<32} {upper.pop(key)}" if key in upper else line)
    out += [f"{key:<32} {val}" for key, val in upper.items()]
    param_path.write_text("\n".join(out) + "\n")


def test_ringmoons_symba_restart(tmp_path):
    """
    A Ringmoons run with conversions restarted halfway ends where the run made in one go does, seeds, bodies made from
    seeds, ring and ledger alike, and reopens with conversions. Ringmoons keeps a body's density fixed as its mass changes,
    so the output saves the densities: worked out again from the masses and radii they would differ in the last bit on
    some platforms, and the radii they give would drift apart from there.
    """
    full_dir = tmp_path / "full"
    part_dir = tmp_path / "part"
    tstop = 40 * DT
    sim = _spawning_ring_sim(full_dir, tstop)
    sim.save()
    shutil.copytree(full_dir, part_dir)

    with chdir(full_dir):
        driver("symba", "param.yaml", "QUIET")
    _patch_param_file(part_dir / "param.yaml", {"TSTOP": repr(tstop / 2)})
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")
    _patch_param_file(part_dir / "param.yaml", {"TSTOP": repr(tstop), "RESTART": True})
    with chdir(part_dir):
        driver("symba", "param.yaml", "QUIET")

    full = swiftest.Simulation(simdir=full_dir, read_data=True, verbose=False)
    part = swiftest.Simulation(simdir=part_dir, read_data=True, verbose=False)
    # SyMBA with the Ringmoons extension and conversions
    assert full.integrator == "symba"
    assert full.param["RINGMOONS"] and full.param["RINGMOONS_CONVERSIONS"]

    full_final = full.to_xarray("data").isel(time=-1)
    part_final = part.to_xarray("data").isel(time=-1)
    assert float(full_final.time) == float(part_final.time)
    assert len(_final_bodies(full)) > 1
    assert _final_bodies(part) == _final_bodies(full)
    names = list(_final_bodies(full))
    assert np.all(full_final.density.sel(name=names).values > 0)
    for var in ("rh", "vh", "radius", "density"):
        np.testing.assert_array_equal(part_final[var].sel(name=names).values, full_final[var].sel(name=names).values)

    full_seeds, part_seeds = _final_seeds(full_dir), _final_seeds(part_dir)
    assert part_seeds.num_rows == full_seeds.num_rows
    for col in ("id", "a", "mass", "radius", "density"):
        np.testing.assert_array_equal(part_seeds[col].to_numpy(), full_seeds[col].to_numpy())

    for ledger_name in ("ringmoons", "ringmoons_conversions", "tides"):
        e_full = np.asarray(full.ledger[full.ledger.name == ledger_name].E)
        e_part = np.asarray(part.ledger[part.ledger.name == ledger_name].E)
        assert e_part[-1] == e_full[-1]


def _read_stream(path: Path) -> pa.Table:
    with pa.OSFile(str(path), "rb") as src:
        return pa_ipc.open_stream(src).read_all()


def test_restart_from_an_earlier_frame_rewinds_ring_and_seed_output(tmp_path):
    """
    A run restarted from a frame before its last cuts the ring and seed streams it writes as an add-on back to that
    frame, like the core streams, and rewrites them as the run made in one go did: the frames still point at their own
    seeds (seed_offset, nseed).

    The frame restarted from is written again, and in it the diagnostics a restart works out afresh (the ring's tau,
    nu and Q_toomre, the seeds' rhill) may differ from what the run in one go wrote there: it writes the ring after
    ring%reset has set nu to zero, before ring%update.
    """
    full_dir = tmp_path / "full"
    rewind_dir = tmp_path / "rewind"
    tstop = 40 * DT
    sim = _spawning_ring_sim(full_dir, tstop)
    sim.save()
    with chdir(full_dir):
        driver("symba", "param.yaml", "QUIET")
    shutil.copytree(full_dir, rewind_dir)

    _patch_param_file(rewind_dir / "param.yaml", {"TSTART": repr(tstop / 2), "TSTOP": repr(tstop), "RESTART": True})
    with chdir(rewind_dir):
        driver("symba", "param.yaml", "QUIET")

    full_frames = _read_stream(full_dir / "data.swiftest" / "frames.arrows")
    rewind_frames = _read_stream(rewind_dir / "data.swiftest" / "frames.arrows")
    assert rewind_frames.num_rows == full_frames.num_rows
    for col in ("frame_id", "time", "nseed", "seed_offset"):
        assert rewind_frames[col].to_pylist() == full_frames[col].to_pylist()
    assert sum(full_frames["nseed"].to_pylist()) > 0
    restart_frame = full_frames["time"].to_pylist().index(pytest.approx(tstop / 2))
    restart_diagnostics = {"ring_states.arrows": ("tau", "nu", "Q_toomre"), "seed_states.arrows": ("rhill",)}
    for name, diagnostics in restart_diagnostics.items():
        full_table = _read_stream(full_dir / "data.swiftest" / name)
        rewind_table = _read_stream(rewind_dir / "data.swiftest" / name)
        assert rewind_table.schema.equals(full_table.schema), name
        assert rewind_table.num_rows == full_table.num_rows, name
        if "frame_id" in full_table.column_names:
            frame_of_row = np.asarray(full_table["frame_id"])
        else:  # seeds: by the frames' offsets
            offsets = np.asarray(full_frames["seed_offset"])
            frame_of_row = np.searchsorted(offsets, np.arange(full_table.num_rows), side="right") - 1
        for col in full_table.column_names:
            same = np.asarray([a == b for a, b in zip(rewind_table[col].to_pylist(), full_table[col].to_pylist(), strict=True)])
            if col in diagnostics:
                same |= frame_of_row == restart_frame
            assert same.all(), f"{name}: {col} differs in frames {sorted(set(frame_of_row[~same]))}"


def _drop_stream_columns(path: Path, prefix: str = "") -> None:
    """Rewrites an Arrow stream without its density column, as output from before densities were saved."""
    with pa.OSFile(str(path), "rb") as src:
        table = pa_ipc.open_stream(src).read_all()
    table = table.drop_columns([prefix + "density"])
    with pa.OSFile(str(path), "wb") as sink, pa_ipc.new_stream(sink, table.schema) as writer:
        writer.write_table(table)


def test_restart_of_output_without_densities(tmp_path):
    """
    Output from before densities were saved restarts: the densities follow from the masses and radii, and the run
    goes on writing every stream without them, so each keeps one schema and the output reads back.
    """
    tstop = 40 * DT
    sim = _spawning_ring_sim(tmp_path, tstop)
    sim.save()
    _patch_param_file(tmp_path / "param.yaml", {"TSTOP": repr(tstop / 2)})
    with chdir(tmp_path):
        driver("symba", "param.yaml", "QUIET")
    ddir = tmp_path / "data.swiftest"
    _drop_stream_columns(ddir / "frames.arrows", prefix="cb_")
    _drop_stream_columns(ddir / "pl_states.arrows")
    _drop_stream_columns(ddir / "seed_states.arrows")

    _patch_param_file(tmp_path / "param.yaml", {"TSTOP": repr(tstop), "RESTART": True})
    with chdir(tmp_path):
        driver("symba", "param.yaml", "QUIET")

    for name in ("frames.arrows", "pl_states.arrows", "seed_states.arrows"):
        with pa.OSFile(str(ddir / name), "rb") as src:
            table = pa_ipc.open_stream(src).read_all()
        assert not any(col.endswith("density") for col in table.schema.names)
    done = swiftest.Simulation(simdir=tmp_path, read_data=True, verbose=False)
    final = done.to_xarray("data").isel(time=-1)
    assert float(final.time) == pytest.approx(tstop)
    assert "density" not in final
    assert len(_final_bodies(done)) > 1


def test_body_and_oblate_mars_keep_angular_momentum(tmp_path):
    """
    A SyMBA moon around an oblate Mars that takes in ring material every step. The J2 kick on Mars's spin and the ring
    material landing on Mars both set Mars's spin from its angular momentum. They used separate copies of the formula,
    compiled with different floating-point rules, so the J2 kick rounded the spin differently every step, and the
    system lost angular momentum steadily: 3e-13 over these 2000 steps.
    """
    sim = _mars_ring_sim(tmp_path, tstop=2000 * DT, sigma0=1e3)
    sim.modify_body(name="Mars", j2rp2=1.96e-3)
    _add_moon(sim, "Moon", a=5.0, mass=1e-6)
    _run(sim)

    mars_mass = np.asarray(sim.to_xarray("data").sel(name="Mars").mass)
    assert mars_mass[-1] > mars_mass[0]
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)


def test_ring_and_seeds_keep_angular_momentum(tmp_path):
    """
    The Hesselbrock & Minton (2017) Mars ring under Ringmoons without conversions: the ring spreads, spawns seeds, and the seeds grow and
    migrate. The ring, seeds and Mars keep the system's z angular momentum and mass to rounding error, and no ring bin
    goes negative. Seeds overdrawing the ring bins they accrete from, and torques that empty a bin, used to leak angular
    momentum of order 1e-11 per thousand years (issue 207).
    """
    sim = swiftest.Simulation(
        simdir=tmp_path,
        integrator="symba",
        extensions={"ringmoons": {"conversions": False}},
        **MARS_UNITS,
        tstop=2000.0,
        dt=100.0,
        tstep_out=100.0,
        tide_model="CONSTANT_Q",
        verbose=False,
    )
    sim.clean()
    sim.add_body(name="Mars", mass=1.0, radius=1.0, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, SPIN], Ip=[0.366] * 3, k2=0.164, Q=99.5)
    sim.ringmoons.set_parameter(
        nbins=128, r_outer=8.0, particle_radius=0.25 * sim.M2DU, particle_density=1500.0 * sim.KG2MU / sim.M2DU**3
    )
    sim.add_ring(mass_distribution={"type": "powerlaw", "sigma0": 1.05e7 * sim.KG2MU / sim.M2DU**2, "alpha": -8.0, "edge": 8.0})
    sim.ring["sigma"] = sim.ring.sigma.where(sim.ring.r < 6.4, 0.0)
    sim.run()

    assert len(sim.read_frames().seed[-1]) > 0
    assert float(sim.ring.sigma.min()) >= 0.0
    np.testing.assert_allclose(_lz_change(sim), 0, atol=1e-14)
    np.testing.assert_allclose(_mass_change(sim), 0, atol=1e-14)


def test_ringmoons_is_an_extension():
    """Ringmoons is switched on as an extension, which brings tides with it; the old integrator names are gone."""
    sim = swiftest.Simulation(integrator="symba", extensions={"ringmoons": {"conversions": False}}, verbose=False)
    assert sim.integrator == "symba"
    assert sim.param["RINGMOONS"] is True
    assert sim.param["RINGMOONS_CONVERSIONS"] is False
    assert sim.param["TIDES"] is True
    assert sim.ringmoons.get_parameter("conversions") == {"RINGMOONS_CONVERSIONS": False}
    for name in ("ringmoons", "ringmoons-symba"):
        with pytest.raises(ValueError):
            swiftest.Simulation(integrator=name, verbose=False)


def test_ring_settings_and_add_ring(tmp_path):
    """
    The grid and particles are settings of the extension, written to and read back from the parameter file; add_ring
    only fills the grid, resolves the edges that were not set, and refuses the arguments that are settings now.
    """
    sim = swiftest.Simulation(simdir=tmp_path, integrator="symba", extensions=["ringmoons"], **MARS_UNITS, verbose=False)
    sim.add_body(name="Mars", mass=1.0, radius=1.0, rh=[0, 0, 0], vh=[0, 0, 0], rot=[0, 0, SPIN], Ip=[0.366] * 3)
    with pytest.raises(ValueError, match="needs the Ringmoons setting"):
        sim.add_ring(mass_distribution={"type": "gaussian", "sigma0": 1.0, "mu": 2.0, "dev": 0.2})
    with pytest.raises(TypeError, match="set_parameter"):
        sim.add_ring(r_p=1e-7, m_p=1e-20, mass_distribution={"type": "gaussian", "sigma0": 1.0, "mu": 2.0, "dev": 0.2})
    sim.ringmoons.set_parameter(nbins=16, particle_radius=0.25 * u.m, particle_density=1.5 * u.g / u.cm**3)
    with pytest.raises(ValueError, match="set_parameter"):
        sim.add_ring(mass_distribution={"type": "gaussian", "sigma0": 1.0, "mu": 2.0, "dev": 0.2, "nbins": 8})
    sim.add_ring(mass_distribution={"type": "gaussian", "sigma0": 1.0, "mu": 2.0, "dev": 0.2})
    settings = sim.ringmoons.get_parameter()
    assert settings["RINGMOONS_NBINS"] == 16 == sim.ring.sizes["ringbin"]
    assert settings["RINGMOONS_R_INNER"] == pytest.approx(0.99)
    assert settings["RINGMOONS_R_OUTER"] > 2.0
    np.testing.assert_allclose(settings["RINGMOONS_PARTICLE_RADIUS"], 0.25 / MARS_UNITS["DU2M"])
    with pytest.warns(UserWarning, match="build it again"):
        sim.ringmoons.set_parameter(nbins=32)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sim.ringmoons.set_parameter(nbins=16)  # matches the ring again
    sim.save()

    written = sw_io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    assert written["RINGMOONS_NBINS"] == 16
    back = swiftest.Simulation(simdir=tmp_path, read_param=True, verbose=False)
    assert back.ringmoons.get_parameter("nbins", "r_inner") == {
        "RINGMOONS_NBINS": 16,
        "RINGMOONS_R_INNER": settings["RINGMOONS_R_INNER"],
    }


@pytest.mark.parametrize(("integrator", "extra"), [("whm", {}), ("ias15", {"close_encounter_check": False})])
def test_ringmoons_needs_collisions(tmp_path, integrator, extra):
    """Ringmoons needs an integrator that resolves collisions between massive bodies."""
    sim = swiftest.Simulation(simdir=tmp_path, integrator=integrator, **extra, verbose=False)
    sim.param["RINGMOONS"] = True
    with pytest.raises(ValueError, match="resolves collisions"):
        sim.run(verbose=False)


def test_old_ringmoons_files_still_open(tmp_path):
    """
    A parameter file from before the Ringmoons extension, which names the integrator ringmoons-symba and has no RINGMOONS
    keys, is refused by the solver with a message saying what to write instead. Python reads it as SyMBA with the
    Ringmoons extension and conversions, with a warning, and the file it writes then runs exactly as one made with the
    extension does.
    """
    tstop = 20 * DT
    flag_dir = tmp_path / "flag"
    old_dir = tmp_path / "old"
    sim = _mars_ring_sim(flag_dir, tstop=tstop, sigma0=1.05e5 * 2 / 115.7181, nbins=64, tstep_out=tstop / 2)
    gm = sim.init_cond["Gmass"].values.ravel()[0]
    sim.set_parameter(minimum_fragment_gmass=1e-14 * gm, gmtiny=1e-12 * gm, seed=12345, verbose=False)
    sim.save()
    shutil.copytree(flag_dir, old_dir)
    param = sw_io.read_yaml_param(old_dir / "param.yaml", {}, verbose=False)
    del param["RINGMOONS"], param["RINGMOONS_CONVERSIONS"]
    param["INTEGRATOR"] = "RINGMOONS-SYMBA"
    sw_io.write_yaml_param(param, old_dir / "param.yaml")

    proc = subprocess.run(["swiftest", "param.yaml", "quiet"], cwd=old_dir, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "RINGMOONS-SYMBA was removed. Use symba with RINGMOONS = T" in " ".join(proc.stdout.split())

    with pytest.warns(DeprecationWarning, match="integrator name 'RINGMOONS-SYMBA'"):
        old = swiftest.Simulation(simdir=old_dir, read_param=True, verbose=False)
    assert old.integrator == "symba"
    assert list(old.extensions) == ["ringmoons"]
    assert old.ringmoons.get_parameter("conversions") == {"RINGMOONS_CONVERSIONS": True}
    old.write_param()

    with chdir(flag_dir):
        driver("symba", "param.yaml", "QUIET")
    with chdir(old_dir):
        driver("symba", "param.yaml", "QUIET")

    flag = swiftest.Simulation(simdir=flag_dir, read_data=True, verbose=False)
    old = swiftest.Simulation(simdir=old_dir, read_data=True, verbose=False)
    assert len(_final_bodies(flag)) > 1  # some seeds became SyMBA bodies
    assert _final_bodies(old) == _final_bodies(flag)
    flag_final = flag.to_xarray("data").isel(time=-1)
    old_final = old.to_xarray("data").isel(time=-1)
    names = list(_final_bodies(flag))
    for var in ("rh", "vh", "mass", "radius"):
        np.testing.assert_array_equal(old_final[var].sel(name=names).values, flag_final[var].sel(name=names).values)
    flag_seeds, old_seeds = _final_seeds(flag_dir), _final_seeds(old_dir)
    assert flag_seeds.num_rows == old_seeds.num_rows > 0
    for col in ("id", "a", "mass"):
        np.testing.assert_array_equal(old_seeds[col].to_numpy(), flag_seeds[col].to_numpy())
    np.testing.assert_array_equal(np.asarray(old.ring["sigma"].isel(time=-1)), np.asarray(flag.ring["sigma"].isel(time=-1)))


@pytest.mark.parametrize(
    ("integrator", "given", "added"),
    [
        ("RINGMOONS", "", ["RINGMOONS T", "RINGMOONS_CONVERSIONS F"]),
        ("ringmoons-symba", "", ["RINGMOONS T", "RINGMOONS_CONVERSIONS T"]),
        ("RINGMOONS_SYMBA", "RINGMOONS_CONVERSIONS F\n", ["RINGMOONS T"]),
    ],
)
def test_migrate_rewrites_old_ringmoons_integrators(integrator, given, added):
    """The migration turns the removed integrator names into SYMBA with the Ringmoons keys the file does not set."""
    from swiftest.migrate import _rewrite_param_file_text

    text = f"T0 0.0\nINTEGRATOR   {integrator}  ! old name\n{given}DT 1.0"
    out = _rewrite_param_file_text(
        text, in_type="ARROW", out_type="ARROW", out_form="XVEL", ic_name="i", data_name="d", old_data_name=None, has_ring=True
    )
    lines = out.splitlines()
    assert "INTEGRATOR   SYMBA  ! old name" in lines
    assert lines[-len(added) :] == added
    assert out.endswith("\n")


def test_solver_refuses_a_ring_that_does_not_match_the_settings(tmp_path):
    """The solver checks the ring of the initial conditions against the Ringmoons settings in the parameter file."""
    sim = _mars_ring_sim(tmp_path, tstop=4 * DT, tstep_out=2 * DT)
    sim.save()
    param = sw_io.read_yaml_param(tmp_path / "param.yaml", {}, verbose=False)
    param["RINGMOONS_NBINS"] = 33
    sw_io.write_yaml_param(param, tmp_path / "param.yaml")
    proc = subprocess.run(["swiftest", "symba", "param.yaml", "quiet"], cwd=tmp_path, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "does not match RINGMOONS_NBINS: 33 is configured, but the ring has 32" in proc.stdout
