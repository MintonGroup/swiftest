.. currentmodule:: swiftest

.. _arrow-data-model:

############################################
Swiftest Arrow & Scikit-HEP Data Model Guide
############################################

Swiftest v2026.12.1 replaces dense multi-unlimited NetCDF4/HDF5 arrays with a normalized **Apache Arrow IPC Stream**
(``.arrows``) dataset directory written directly from Fortran 2008 via vendored ``nanoarrow`` + ``nanoarrow_ipc``
and exposed in Python as zero-copy **Scikit-HEP** ``Awkward Array`` + ``Vector`` objects.

This design eliminates dense NaN padding for Lagrangian simulations where bodies are frequently created and
destroyed (such as ``SyMBA + Fraggle`` collisional fragmentation runs), supports OS ``mmap`` zero-copy loading,
enables lock-free per-image Coarray output, and guarantees bitwise-exact restarts from any frame (see :ref:`restarting`).

On-Disk Layout (``data.swiftest/`` & ``init_cond.swiftest/``)
=============================================================

By default, Swiftest writes initial conditions into ``simdir/init_cond.swiftest/`` and simulation output into
``simdir/data.swiftest/`` as Arrow datasets of positions and velocities (``in_type: ARROW``, ``out_type: ARROW`` and ``out_form: XV`` in ``param.yaml``).

Each dataset directory is self-contained and consists of self-framing Arrow IPC stream files:

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - File
     - Contents
   * - ``metadata.json``
     - Schema version, unit conversion factors, and parameter snapshot.
   * - ``frames.arrows``
     - One row per output frame: ``time``, ``npl``, ``ntp``, row offsets, and central-body state (``cb_*``, including ``cb_density``). State only; the conservation diagnostics are in the two files below.
   * - ``conservation.arrows``
     - Written when ``track_energy_and_momentum`` is on (``compute_conservation_values`` in Python). One row per output frame, keyed by ``frame_id``: kinetic, potential, binding and total energy (``KE_orbit``, ``KE_rot``, ``PE``, ``BE``, ``TE``), the energy ledgers ``E_collisions`` and ``E_untracked``, the mass totals ``GMescape`` and ``GMbodies``, and the angular momentum vectors ``L_orbit``, ``L_rot`` and ``L_escape``, and ``dE_numerical`` and ``dE_modeled``, the change of ``TE`` since the start split into numerical error and the change made by modeled sources and sinks (the log's ``dE_num`` and ``dE_mod`` times ``|E0|``). These two leave out the central body's spin energy at the start, which ``TE`` and ``KE_rot`` hold and which, for a spinning planet, can be millions of times the orbital energy and swamp small changes in ``TE``. A run with external perturbers also has ``PE_external_perturbers``, the potential energy in their field: it is part of ``TE`` but not of ``PE``, which is the system's own, and the ``external_perturbers`` ledger entry books its change with the perturbers' motion.
   * - ``ledger.arrows``
     - Written when ``track_energy_and_momentum`` is on (``compute_conservation_values`` in Python). Long format, one row per output frame per non-conservative process (for example ``yarkovsky``, ``user_force`` or ``discards``): ``frame_id``, ``time``, ``name``, and the cumulative energy ``E``, angular momentum ``L`` and mass ``GM`` that process has added to the system.
   * - ``run_state.arrows``
     - One row per output frame, keyed by ``frame_id``: what a restart from that frame needs beyond the bodies' state, namely ``firstkick``, ``firstenergy``, the state of the random number generator (``rng_state``, so a restarted Fraggle run draws the same fragments), and the step ``dt`` and the origin ``tgrid`` of the grid of steps it was on (step *n* ends at ``tgrid + n dt``). A restart with the same step goes on on that grid; one with another step starts its grid at the restart time. Output written before ``dt`` and ``tgrid`` were recorded lacks them, and its grid starts at ``t0``.
   * - ``param.resolved.in``
     - The parameters the latest run segment was made with, every default filled in, as the solver read them. A record of the run, not an input.
   * - ``bodies.arrows``
     - Persistent body registry (one row per unique body ID ever present): ``id``, ``name``, ``particle_type``, collisional genealogy (``parent_id``, ``origin_collision_id``, ``discard_collision_id``, ``discard_body_id``), origin/discard kinematics, and static physical parameters (``albedo``, ``emissivity``, ``rot_k``, ``gamma``, ``k2``, ``Q``).
   * - ``pl_states.arrows``
     - Active massive-body states concatenated across frames (``id``, ``rh``, ``vh``, optional ``gr_pseudo_vh``, ``Gmass``, ``radius`` and ``density`` (with close encounters), ``rhill``, ``rot``, ``Ip``).
   * - ``tp_states.arrows``
     - Active test-particle states concatenated across frames (or lock-free Coarray shards ``tp_frames.part_000k.arrows``, ``tp_states.part_000k.arrows``, and ``bodies_tp.part_000k.arrows``).
   * - ``collisions.arrows`` & ``collision_bodies.arrows``
     - Jagged ``before`` and ``after`` collision participant states, regime, ``Qloss``, and pre/post energy and angular momentum.
   * - ``closest_encounters.arrows``
     - Flat pairwise closest-approach records (``time``, ``iloop``, ``id1``, ``id2``, ``r1``, ``v1``, ``r2``, ``v2``, ``d_min``) when ``encounter_save`` includes ``CLOSEST``.
   * - ``encounter_frames.arrows`` & ``encounter_{pl,tp}_states.arrows``
     - Ragged active-only substep encounter snapshots when ``encounter_save`` includes ``TRAJECTORY`` or ``BOTH``.
   * - ``ring_states.arrows`` & ``seed_states.arrows``
     - Ringmoons radial bin evolution (``FixedSizeList[nbins]``, one row per frame, keyed by ``frame_id``) and seed
       body states, densities included. ``frames.arrows`` has the ``nseed`` and ``seed_offset`` of each frame's seeds.

An integrator built as an add-on to SyMBA, like Ringmoons, may write streams of its own and add columns to
``frames.arrows``. A restart from an earlier frame cuts those back with the rest of the output.
:meth:`SwiftestArrowStore.addon_stream <swiftest.arrow_data.SwiftestArrowStore.addon_stream>` reads one as a
``pyarrow.Table``.

The densities are saved because they are state, not a property derived from the mass and radius: Ringmoons keeps a
body's density fixed while its mass changes, and a seed keeps its density when it becomes a massive body and back.
Output written before they were saved has no density columns; a restart of it takes each density from the mass and
radius and goes on writing without them.

Test particles given a radius (see :meth:`~swiftest.Simulation.add_body`) carry physical properties:
``tp_states.arrows`` then has ``radius``, ``density`` and ``rot`` columns, and ``bodies.arrows`` the thermal properties
(``albedo``, ``emissivity``, ``rot_k`` and ``gamma``) of every body. Without them the tp stream has neither.
Test particles given a migration timescale have a ``tau_a`` column in ``tp_states.arrows``.

Streams are uncompressed by default (``OUT_COMPRESSION = "NONE"``) so Python maps them directly with OS ``mmap``.
Optional ``ZSTD`` compression is supported in Fortran via vendored ``zstd``.

.. _restarting:

Restarting a run
================

Every output frame holds the whole state of the run, so a run restarts from any of its frames. Set ``restart`` in
the run's own ``param.yaml`` and raise ``tstop``:

.. code-block:: yaml

   time:
     tstop: 200.0
   output:
     restart: true

The solver then reads its input from ``output.bin_out`` instead of ``input.nc_in`` and appends to it. With ``tstart`` left at
``t0`` the run continues from its last frame. A ``tstart`` that is the time of an earlier frame restarts from that
frame instead: the output after it is dropped and written again, and is bit-for-bit what the uninterrupted run
wrote. A restart from the first frame is the same as running again from the start, so a ``tstart`` equal to ``t0`` always means
the last frame.

From Python, :meth:`Simulation.run` takes ``restart_from``, the index of the frame to restart from, ``-1`` for the
last one:

.. code-block:: python

   sim = swiftest.Simulation(simdir="simdata", read_param=True)
   sim.run(tstop=200.0, restart_from=-1)  # continue from the last frame
   sim.run(tstop=200.0, restart_from=5)   # go back to frame 5 and run again from there

``restart_from`` leaves the parameter file as it was, with ``tstart`` equal to ``t0``. A run with external perturbers restarts
only from its last frame.

A restart compares the parameters it runs with against ``param.resolved.in``, the record of the run segment it
continues, and warns naming each one that changed by its classic key (``GR: T -> F``), since the run from there on is no longer the one
the original parameters would have made. The times, the input source, the output cadence and the run state are left
out of the comparison, as a restart changes them as a matter of course. The warning is in ``swiftest.log``, and
:meth:`Simulation.run` raises it again as a :class:`SolverWarning`, as it does every warning the solver writes.

Older Swiftest wrote ``param.restart.in`` to restart from and a ``param.<step>.in`` file at every dump; it no longer
writes either. Those that older runs left behind are still read during the deprecation window of ``param.in``.

Primary Python API (Awkward Array + Vector)
===========================================

After running or opening a simulation, access the memory-mapped Arrow IPC data directly on :class:`Simulation`:

.. code-block:: python

   import swiftest

   sim = swiftest.Simulation(simdir="simdata")
   sim.add_solar_system_body(["Sun", "Earth", "Mars"])
   sim.run(tstop=10.0, dt=0.01, tstep_out=0.1)

   # 1. Jagged frame-by-frame trajectory data (Awkward Array)
   frames = sim.frames
   pl = frames.pl              # ragged (nframes, var * SwiftestBodyState)
   tp = frames.tp              # ragged (nframes, var * SwiftestBodyState)

   # sim.frames converts the whole run into memory. For long runs, read only the frames you need:
   last = sim.read_frames(-10)                 # the last 10 frames, same structure as sim.frames[-10:]
   for frame in sim.iter_frames(batch_size=64):  # one frame at a time, 64 frames read at once
       a = frame.pl_elements().a

   # 2. 3D Vector kinematics (powered by Scikit-HEP `vector`)
   r_mag = pl.rh.mag           # heliocentric distance |r|
   v_mag = pl.vh.mag           # speed |v|
   h_vec = pl.h                # specific angular momentum r x v

   # 3. Lazy vectorized orbital elements (computed on demand via compiled core.xv2el)
   el = pl.xv2el()
   a, e, inc = el.a, el.e, el.inc

   # 4. Persistent body registry & genealogy
   bodies = sim.bodies
   mars = sim.body("Mars")             # one body's record, by name or id

   # 5. Jagged collision tree & split encounter logs
   ctree = sim.collision_tree          # .before and .after jagged participant lists
   closest = sim.encounter_log.closest # flat pairwise closest approaches
   enc_traj = sim.encounter_log.trajectory

   # 6. Ringmoons 2D (time, ringbin) dataset
   ring = sim.ring

   # 7. Conservation diagnostics (one row per frame) and per-process ledger (long format)
   cons = sim.conservation             # cons.TE, cons.L_orbit, cons.GMescape, ...
   ledger = sim.ledger                 # ledger.name, ledger.E, ledger.L, ledger.GM
   errors = sim.conservation_errors()  # relative energy and angular momentum errors (xarray, by time)

Zero-Copy Trajectory & Collisional Lineage Queries
==================================================

Use :meth:`Simulation.trajectory` to extract the full time-ordered history of a single body without
materializing a dense ``(name, time)`` grid, optionally splicing in encounter-substep snapshots:

.. code-block:: python

   earth_traj = sim.trajectory("Earth", include_encounters=True)

Replaying an encounter
======================

Saving trajectories (``encounter_save="TRAJECTORY"`` or ``"BOTH"``) records the encountering bodies at every substep of
every recursion level, which near an impact is millions of snapshots in a few steps. A run that saves only the closest
approaches (``encounter_save="CLOSEST"``) stays small, and :meth:`Simulation.replay_encounter` gives the detail of the
encounters that need it afterwards. It copies the run to its own directory, restarts it from the last output frame before
the encounter, and runs to the original's next frame with a frame every step and the trajectories saved:

.. code-block:: python

   replay = sim.replay_encounter(3)        # row 3 of sim.encounter_log.closest
   replay.encounter_log.trajectory         # the encountering bodies through every substep
   replay.frames                           # the whole system at every step across the encounter

A restart reproduces the run exactly, so the replay ends on the original's next frame bit for bit, and a warning says so
if it does not: the solver version, a parameter, or the number of threads differs from the original run's.

For ``SyMBA + Fraggle`` fragmentation runs, Swiftest preserves survivor IDs for both the target and
Hit-and-Run Disruption runner largest remnant and tracks every fragment's ``parent_id``, ``origin_collision_id``,
and ``discard_collision_id`` in ``sim.bodies``. Use :meth:`Simulation.follow_lineage` to traverse ancestors
and descendants:

.. code-block:: python

   lineage = sim.follow_lineage("Target")
   print(lineage.descendant_ids)
   print(lineage.collisions)

Archiving & Ecosystem Exports
=============================

Export a live ``data.swiftest/`` directory to compressed Apache Parquet or CERN ROOT ``RNTuple`` files
(requires ``python -m pip install "swiftest[hep]"`` for ``uproot``):

.. code-block:: python

   # Compressed Apache Parquet directory (ZSTD by default)
   sim.to_parquet("archive.parquet", compression="zstd")

   # CERN ROOT RNTuple (requires optional `uproot>=5.7`)
   sim.to_root("archive.root")

Legacy Xarray & NetCDF4 Compatibility
=====================================

To interoperate with existing Xarray workflows, call :meth:`Simulation.to_xarray` explicitly:

.. code-block:: python

   ds_data = sim.to_xarray("data")
   ds_coll = sim.to_xarray("collisions")
   ds_enc = sim.to_xarray("encounters")

``to_xarray`` converts the whole run unless ``frames`` selects part of it, for example
``sim.to_xarray(frames=slice(-1, None))`` for the last frame. ``sim.data``, ``sim.collisions``, and ``sim.encounters``
remain available as deprecated convenience properties that delegate to :meth:`Simulation.to_xarray`; the bodies being
set up for a run are :attr:`Simulation.init_cond`. Native NetCDF4/HDF5 I/O
(``NETCDF_DOUBLE`` / ``NETCDF_FLOAT``) has been retired from Fortran and core builds.

.. _migrating-legacy-netcdf:

Migrating Legacy NetCDF4 Simulations
====================================

Swiftest provides both a Python API and a standalone ``swiftest-migrate`` CLI tool to convert existing
NetCDF4 simulation directories (``data.nc``, ``init_cond.nc``, ``collisions.nc``, ``encounters.nc``,
``ring.nc``) into Swiftest Arrow IPC datasets (``data.swiftest/``, ``init_cond.swiftest/``).
Install the optional ``legacy`` extra (``python -m pip install "swiftest[legacy]"``) when migrating old ``.nc`` files.

Migration streams frames in bounded batches (keeping memory low even on large pre-``#105`` bloated files),
reconstructs collisional genealogy from ``collisions.nc`` when present, updates ``param*.in`` files so
Fortran ``RESTART = T`` works directly on the migrated run, verifies frame counts, timestamps, and sample
kinematics against the original NetCDF4 files, and optionally removes the legacy ``.nc`` files once
verification succeeds.

From the command line:

.. code-block:: bash

   # Install optional NetCDF4 reader support for legacy migration
   python -m pip install "swiftest[legacy]"

   # Preview what would be migrated and estimate legacy disk usage (no files modified)
   swiftest-migrate path/to/simdir --dry-run

   # Migrate a single simulation in place (keeps original .nc files)
   swiftest-migrate path/to/simdir

   # Migrate and remove verified legacy .nc files to reclaim disk space
   swiftest-migrate path/to/simdir --remove-legacy

   # Recursively migrate and clean up an entire directory tree of old simulations
   swiftest-migrate path/to/runs --recursive --remove-legacy

   # Migrate into a separate copy without touching the source directory
   swiftest-migrate path/to/simdir --out-dir path/to/simdir_v2

Legacy NetCDF4 files store the eccentric anomaly of elliptic orbits and the hyperbolic anomaly of hyperbolic
orbits, both in degrees, in one ``cape`` variable. Arrow datasets keep them in separate columns: ``cape``, the
eccentric anomaly in degrees (NaN unless the orbit is elliptic), and ``capf``, the hyperbolic anomaly F, which is
dimensionless because it is not an angle (NaN unless the orbit is hyperbolic). Migration splits the legacy variable
into the two columns. Arrow datasets written by Swiftest v2026.12.1 and earlier still have the combined column;
split it in place with:

.. code-block:: bash

   # Split the combined cape column of data.swiftest/ and init_cond.swiftest/ into cape and capf
   swiftest-migrate path/to/simdir --split-anomalies

   # Or for every Arrow dataset under a directory tree
   swiftest-migrate path/to/runs --recursive --split-anomalies

Upgrading Arrow Datasets from Earlier Versions
----------------------------------------------

Arrow datasets record their layout as ``format_version`` in ``metadata.json``. Format 3 moved the energy, angular
momentum and mass diagnostics out of ``frames.arrows`` into ``conservation.arrows`` and ``ledger.arrows`` (see the
On-Disk Layout table above). Datasets written by Swiftest v2026.12.2 and earlier use
format 2, which kept those columns in ``frames.arrows``. They can still be read and restarted as they are: a restart
keeps writing the columns into ``frames.arrows``, and ``sim.conservation`` reads them from there. To convert them to
the current layout instead, run:

.. code-block:: bash

   # Preview what would change (no files modified)
   swiftest-migrate path/to/simdir --upgrade --dry-run

   # Upgrade data.swiftest/ and init_cond.swiftest/ in place
   swiftest-migrate path/to/simdir --upgrade

   # Or every Arrow dataset under a directory tree
   swiftest-migrate path/to/runs --recursive --upgrade

``--upgrade`` also splits the combined ``cape`` column as ``--split-anomalies`` does, and leaves up-to-date datasets
unchanged. Format 2 did not record ``GMbodies``, so it is NaN in the upgraded ``conservation.arrows``, and a restart
measures mass conservation from the restart time. From Python, use
:func:`swiftest.migrate.upgrade_arrow_dataset`.

From Python:

.. code-block:: python

   import swiftest

   # Detect and migrate an existing simulation directory
   info = swiftest.detect_legacy_simulation("old_sim")
   if info.is_legacy:
       report = swiftest.migrate_simulation("old_sim", remove_legacy=True)
       print(report.summary())

   # Or migrate directly on an opened Simulation instance (reloads Arrow store in place)
   sim = swiftest.Simulation(simdir="old_sim", read_data=True)
   if sim.is_legacy_format:
       sim.migrate(remove_legacy=True)
   frames = sim.frames

