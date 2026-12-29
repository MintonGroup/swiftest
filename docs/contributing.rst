.. _contributing:

***************************
Contributing to Swiftest
***************************

.. note::

    This document is a work in progress.  It is not yet complete.

Overview
========

TBD

Running the CI checks locally
=============================

Every pull request to ``main`` runs the GitHub Actions workflows in ``.github/workflows``, which take 15 to 30 minutes.
``buildscripts/ci_local.sh`` runs the same jobs on your own machine first: natively on macOS, and in Docker for Linux.
It is written for an Apple silicon Mac with `Docker <https://www.docker.com/products/docker-desktop/>`__ running and
`uv <https://docs.astral.sh/uv/>`__ installed.

.. code-block:: bash

   # Lint, a quick documentation build, then the test suite on the development build (.venv) with 1, 2 and all
   # OpenMP threads, then on an oversubscribed machine (more pytest workers than cores)
   buildscripts/ci_local.sh

   # Every job CI runs except Windows: also the macOS and Linux aarch64 wheels, LLVM Flang, Coarrays and the sdist
   buildscripts/ci_local.sh full

   # Individual jobs, and every Python version CI builds wheels for
   buildscripts/ci_local.sh wheel-linux-aarch64 flang --all-pythons

Run ``buildscripts/ci_local.sh --help`` for the job list. Each job writes its output to ``build/ci-local/logs/<job>.log``,
and the script prints a summary at the end. Which job catches what:

- ``docs`` builds the documentation without running the gallery examples (about 10 s) and fails on any Sphinx
  warning, such as a broken cross-reference or a page missing from a table of contents. Read the Docs runs the full
  build, examples included, on every pull request.
- ``pytest`` catches results that depend on the number of OpenMP threads; the wheels are tested with
  ``OMP_NUM_THREADS=1``, while a development machine usually runs with all its cores.
- ``stress`` catches tests that depend on timing or machine load. CI runners have only 2 to 4 cores and run 2 to 4 test
  workers at once.
- The wheel jobs build with ``cibuildwheel``, at the version the workflow pins and with the settings in
  ``pyproject.toml``. They install each wheel into a clean environment and run the full suite on it, as CI does. The
  Linux containers are pinned to 4 CPUs, like the CI runners. The macOS job also checks the wheels' deployment target
  and linkage. It needs the pinned gfortran in ``/usr/local/gfortran``; the job prints where to get it if it is
  missing.
- ``flang``, ``coarray`` and ``sdist`` run the same scripts as their workflows (``buildscripts/ci/``), so a change to one
  is a change to both. conda-forge has no LLVM Flang for Linux on arm64, so on an Apple silicon Mac the ``flang`` job
  runs in an emulated x86_64 container, at about half speed.
- ``min-versions`` installs a wheel on Python 3.11 with every dependency at the lower bound ``pyproject.toml`` gives it
  (``tools/min_versions.py`` reads them) and runs the tests of the Python layer (``buildscripts/ci/min_versions.sh``,
  which skips the files that test the solver's physics). Every dependency needs a lower bound (``name>=X``); when code
  needs a newer version of one, raise its bound. A new test file of solver physics, which does not depend on the
  Python libraries, goes on the script's list.

Windows wheels are x64 only and still need CI or a Windows x64 machine. To lint before every commit, enable the
pre-commit hooks once with ``uvx pre-commit install``.


Adding files: the .gitignore whitelist
======================================

The repository's ``.gitignore`` files are whitelists, not blacklists: the top-level ``.gitignore`` starts by ignoring
everything (``*``) and then lists, with ``!``, the files and folders that are tracked. ``docs/.gitignore`` does the
same for the documentation. A new file or folder that no ``!`` pattern matches is silently ignored: ``git add`` skips
it and ``git status`` doesn't show it, so it is easy to leave out of a commit without noticing. When you add a new kind
of file, or a file in a new folder, add a ``!`` pattern for it (and, for a folder, one for the folder itself, e.g.
``!changes/`` and ``!changes/*.rst``), and check with ``git status`` or ``git check-ignore -v <path>`` that it is
tracked before you commit.


Generated files stay out of the source tree
===========================================

Every file under ``src/`` is a source you can edit. A file that the build generates from a template is written into
the build directory, never next to its template, and is not committed. The template ends in ``.in``: for example,
``src/globals/build_info_module.f90.in`` holds the version number, which CMake fills in at build time. Edit the
template, not the generated copy. Keep templates to what only the build knows: ordinary constants belong in
``src/globals/globals_module.f90``.


Recording changes for the changelog
===================================

Don't edit ``docs/whats-new.rst`` in a pull request. Describe each user-visible change in its own small file in
``docs/changes/`` instead, so that pull requests never conflict over the changelog. Name the file
``+<short-name>.<type>.rst``, where ``<short-name>`` is anything unique (``+ias15-collisions``, say) and ``<type>`` is
the section it belongs in:

- ``feature``: New Features
- ``breaking``: Breaking Changes
- ``bugfix``: Bug Fixes
- ``performance``: Performance
- ``doc``: Documentation
- ``internal``: Internal Changes

Write one entry per file, as reStructuredText, without the leading ``-``; refer to issues with ``:issue:`NNN```. The
documentation shows the entries under "Unreleased" at the top of :doc:`whats-new`. At a release,
``uvx towncrier build --version X.Y.Z`` moves them into ``docs/whats-new.rst`` and deletes the fragments.


Adding a field to a body type
=============================

The per-field statements of the body types' utility methods are generated rather than written by hand. Their field
table is ``src/swiftest/swiftest_body_fields.fypp``, which lists each component of ``swiftest_body``, ``swiftest_pl``
and ``swiftest_tp`` with the operations it takes part in. At build time CMake runs
``buildscripts/fypp/generate_body_fields.py``, which runs `fypp <https://fypp.readthedocs.io>`__ (a single file,
vendored in ``buildscripts/fypp``) on the table and writes one file, ``swiftest_<type>_<op>.inc``, for each type and
operation into the build directory. The methods in ``swiftest_util.f90`` include those files and keep everything that
is not a plain per-field statement. The generated files are never committed, and are not to be edited.

So far the table covers deallocation and reordering (``dealloc`` and ``sort_rearrange``). To add a field to a body
type:

1. Declare it in the type in ``swiftest_module.f90``.
2. Add it to the type's list in the field table. A field that takes part in only some operations lists them in
   ``ops``.
3. Update the methods that still traverse the fields by hand, such as setup, append, fill and spill.

The FORD build of the Fortran API documentation needs the generated files too: ``make fortran-doc`` in ``docs`` and
the Read the Docs build both generate them first and pass their directory to FORD with ``-I``.


Writing an extension
====================

An extension is an add-on that rides on a compatible integrator, such as Ringmoons on SyMBA, so that several
can be stacked in one run. Users enable it by name, ``Simulation(integrator="symba", extensions=["mine"])`` or
``sim.add_extension("mine")``, and reach it as an attribute of the simulation, ``sim.mine.set_parameter(...)``. An
extension in a fork or a separate package should not edit ``swiftest/simulation.py``, ``swiftest/constants.py`` or
``swiftest/arrow_data.py``, since every such edit conflicts with later changes upstream. It registers a subclass of
``swiftest.extensions.Extension`` instead, when its module is imported:

.. code-block:: python

   from swiftest.extensions import Extension, setting

   @Extension.register("mine")          # switched on by MINE = T; its settings are the keys MINE_*
   class MineExtension(Extension):
       integrators = ("symba",)         # the integrators it can ride on
       parameters = (                   # its settings, as entries of the parameter schema
           setting("density", "float", "Bulk density of the members", units="MU / DU**3"),
           setting("nbins", "int", "Number of radial bins"),
       )
       pl_state_columns = {"mass_ps": "MU", "nmember": None}  # extra per-body columns of pl_states.arrows, with units
       output_streams = ("mine_state.arrows",)  # Arrow streams of its own the add-on writes (see below)

The name sets the parameter-file keys: ``MINE = T`` switches the add-on on in the solver, and its settings are the
keys ``MINE_*``. In ``param.yaml`` an extension that is on is an entry of the ``extensions`` block, with its settings
under it without the prefix, just as in ``Simulation(extensions={"mine": {"density": 3000.0}})``:

.. code-block:: yaml

   extensions:
     mine:
       density: 3000.0

The Fortran reader turns entry ``mine`` into the line ``MINE YES`` and setting ``density`` into ``MINE_DENSITY``, so
the solver sees the same keys as in a classic parameter file. Choose the name with care: it becomes an attribute of every ``Simulation`` that enables the extension, so it must be a
Python identifier that is not already the name of a method or property of ``Simulation``, and not that of another
extension. ``Extension.register`` refuses such a name, and ``tests/test_extensions.py`` checks that no registered name
shadows a ``Simulation`` attribute, so a new ``Simulation`` attribute that takes an extension's name fails the tests
too.

Units are handled in one place for the core and every extension: :mod:`swiftest.units` keeps the units of the run
parameters (``PARAM_UNITS``), of the dataset variables (``DATA_UNITS`` and ``DIMENSIONLESS_DATA``) and of the arguments
of ``add_body`` (``BODY_ARGUMENT_UNITS``), and everything converts through ``units.from_quantity``. An extension does
not convert anything itself. It declares the units of its settings in ``parameters`` and those of its body columns in
``pl_state_columns`` (None, or a tuple of names, for dimensionless ones), and ``Extension.register`` adds them to those
tables. Its settings then take astropy Quantities (``sim.mine.set_parameter(density=2 * u.g / u.cm**3)``), follow
``set_unit_system``, and are typed when a parameter file is read, and its columns take Quantities in ``add_body``, carry
their units in the output, and convert with ``to_units``, just as the core's do. A G*mass may be given as a mass
Quantity. The base class's ``set_parameter``, ``get_parameter`` and ``load_parameters`` work from ``parameters``; an
extension that needs more (checks, aliases) overrides ``set_parameter`` and converts with ``convert_settings``. The
settings of an extension that ships with Swiftest, such as Ringmoons, are entries of ``parameters.yaml`` under
``extensions`` and its name, with their units, and ``Extension.register`` takes them from there; one declared again in ``parameters``
is an error. A setting's name is a key of ``param.yaml``, so it may not be one that YAML reads as a boolean (``on``,
``yes``, ``n``).

Keep ``set_parameter`` for the configuration of the extension (its switches, its domain and its constants), and
give anything that sets up the initial state of a run (bodies, a ring) its own ``add_*`` method. See
``tests/test_extensions.py`` for a minimal extension, and ``swiftest/ringmoons.py`` for a real
one.

On the Fortran side the extension owns its switch and its keys through ``swiftest_extension_owns_param`` and builds its
system in ``swiftest_extension_construct_system`` (``src/swiftest/swiftest_extension.f90``) when the switch is on.

Output of an add-on
~~~~~~~~~~~~~~~~~~~

The Fortran side of an extension is an add-on (``swiftest_addon``, attached to the system in
``nbody_system%addons``). Its factory attaches it with ``call nbody_system%append_addon(mold)``, after any add-on the
system already has, never by allocating ``addons`` itself, so that it stacks with others: Ringmoons (``RINGMOONS``) is
appended after the extension's factory has run. Add-ons are called in order before the orbits and in reverse order after
them, and a collision goes to the first add-on whose ``generate_collision`` claims it, so an add-on claims only the
collisions that are its own. Whatever it must keep between output frames, so that a run restarts from any frame, it saves
through the output hooks of ``swiftest_addon``, the same ones Ringmoons uses for its ring and seeds
(``src/ringmoons/ringmoons_io.f90``). The defaults do nothing, so an add-on overrides only those it needs:

``frame_columns(names, nbits)``
   Columns of its own in ``frames.arrows``, one value per frame, integers of 32 or 64 bits (Ringmoons: ``nseed``
   and ``seed_offset``).
``output_streams()``
   The file names of the streams it writes in the output directory.
``initialize_output(nbody_system, param)``
   Creates them, empty, when a new run starts (not on a restart). Called on image 1 only in a Coarray run.
``dump_output(system_history, islot, nframes, frame_id0, frame_values, param)``
   Called once per output buffer as it is written, from the add-on of the live system: writes the frames held in
   ``system_history%frame(islot(i))`` (their own copies of the add-on, made with ``prepare_snapshot``), whose frame
   ids start at ``frame_id0``, and returns the values of its ``frames.arrows`` columns, one row per frame.
``prepare_restart_output(nbody_system, keep_frames, param)``
   On a restart, cuts its streams back to the first ``keep_frames`` frames, the frame restarted from included, and
   sets up what it needs to append to them. The default drops the rows with ``frame_id >= keep_frames`` of each
   stream ``output_streams`` names, so a stream with a ``frame_id`` column needs nothing more.

The add-on reads its state back in its own ``initialize``, from the dataset in ``param%nc_in`` (the output on a
restart) at the time ``nbody_system%t``.

An add-on that keeps track of kinds of body of its own also overrides ``body_counts(nbody_system, labels, counts)``,
which names each kind and counts it for the run's status report, after the system's ``pl``, ``plm`` and ``tp``
(Ringmoons: ``seeds``). The log file shows the counts as columns of a table, so the list of labels must depend only on
the add-on's configuration, as that of ``frame_columns`` does; a change of it starts a new table header.

An add-on whose massive bodies stand for swarms of small members (LIPAD's tracers) overrides
``swarm_bodies(nbody_system, lswarm, radius_member)``: it sets ``lswarm(i)`` for each such body and
``radius_member(i)`` to the radius of its members. Other add-ons ask for the merged answer of every add-on through
``nbody_system%get_swarm_bodies(lswarm, radius_member)``. Ringmoons uses it to hand a swarm to the ring by the size of
its members rather than its total mass, and keeps ring torques and seed mergers to the bodies that are not swarms.
``swiftest_arrow_store`` exports the helpers the Ringmoons streams use (``swiftest_arrow_join_path``,
``swiftest_arrow_init_empty_stream``, ``swiftest_arrow_truncate_by_frame_id``, ``swiftest_arrow_truncate_by_time``,
``swiftest_arrow_find_time_row``, ``swiftest_arrow_time_tol``). From
Python, ``SwiftestArrowStore.addon_stream("mine_state.arrows")`` reads a stream as a ``pyarrow.Table``.


.. _fortran_style_guide:

===========================
Fortran Coding Style Guide
===========================

This document establishes the official Fortran programming standards and design guidelines for the **Swiftest** gravitational :math:`N`-body simulation codebase.

The primary goals of this style guide are:

1. **Consistency**: Maintain a uniform structure, naming discipline, and appearance across all core modules (``swiftest``, ``helio``, ``symba``, ``whm``, ``base``, etc.).
2. **Automated Documentation**: Ensure 100% compatibility with the `FORD <https://github.com/Fortran-FOSS-Programmers/ford>`_ documentation generator.
3. **Compilation Efficiency**: Leverage modern Fortran 2008/2018 submodules to eliminate cascading recompilation dependencies across the project.
4. **HPC Performance**: Enforce cache-friendly data layouts, column-major contiguous memory traversal, and zero-allocation execution during inner integration time-steps.

------------------------------------------
1. Language Standard & Source Organization
------------------------------------------

1.1 Fortran Standard
--------------------

* All new source code must strictly comply with **Fortran 2008** or **Fortran 2018** standards.
* Obsolete Fortran 77/90 idioms are strictly forbidden:

  * No fixed-form layout (all source files must use the ``.f90`` extension and free-form formatting).
  * No ``common`` blocks, ``equivalence`` statements, or assigned ``goto``.
  * No arithmetic ``if`` statements.
  * No legacy ``dimension`` statements separated from type definitions.

1.2 Module and Submodule Architecture
-------------------------------------

Swiftest cleanly separates **interfaces and data structures** from **computational implementations** to minimize compile-time coupling and circular dependencies:

* **Modules (``*_module.f90``)**:

  * Define derived types, public constants, generic interfaces, and ``module procedure`` / ``module subroutine`` interface prototypes.
  * Contain **no heavy executable procedures** in their ``contains`` section, except for trivial one-line accessors or purely inlineable routines.
  * File naming convention: ``<name>_module.f90`` (e.g., ``swiftest_module.f90``, ``helio_module.f90``, ``symba_module.f90``).
  * Module declaration: ``module <name>`` (e.g., ``module swiftest``, ``module helio``, ``module symba``).

* **Submodules (``<module>_<feature>.f90`` or ``s_<name>.f90``)**:

  * Provide the concrete procedure definitions for the interfaces defined in the parent module.
  * Inherit scope, types, and imports from the parent module automatically without requiring repeated ``use`` statements.
  * Submodule naming convention: ``submodule (<parent_module>) s_<parent>_<feature>`` (e.g., ``submodule (swiftest) s_swiftest_user``, ``submodule (helio) s_helio_step``).

.. code-block:: fortran

   !=============================================================================
   ! In helio_module.f90:
   !=============================================================================
   module helio
      use iso_fortran_env, only: DP => real64
      use swiftest_module, only: swiftest_nbody_system, swiftest_parameters
      implicit none
      private

      public :: helio_tp
      public :: helio_step

      type, extends(swiftest_nbody_system) :: helio_tp
         ! Derived type components...
      contains
         procedure :: step => helio_step
      end type helio_tp

      interface
         module subroutine helio_step(self, param, t, dt)
            class(helio_tp),            intent(inout) :: self
            class(swiftest_parameters), intent(in)    :: param
            real(kind=DP),              intent(in)    :: t
            real(kind=DP),              intent(in)    :: dt
         end subroutine helio_step
      end interface
   end module helio

   !=============================================================================
   ! In helio_step.f90:
   !=============================================================================
   submodule (helio) s_helio_step
      implicit none
   contains

      module subroutine helio_step(self, param, t, dt)
         !! author: David A. Minton
         !!
         !! Performs a single Heliocentric integration step
         class(helio_tp),            intent(inout) :: self   !! Helio test particle object
         class(swiftest_parameters), intent(in)    :: param  !! Run parameters
         real(kind=DP),              intent(in)    :: t      !! Current simulation time
         real(kind=DP),              intent(in)    :: dt     !! Time stepsize

         ! Implementation logic...
      end subroutine helio_step

   end submodule s_helio_step

---------------------------------------
2. Formatting, Indentation & Whitespace
---------------------------------------

2.1 Indentation Rules
---------------------

* Indent by exactly **3 spaces** per level.
* **Never use tab characters**. Ensure your editor expands tabs to spaces.
* Indentation applies to module bodies, derived type blocks, subroutines, functions, ``if``/``else`` blocks, ``do`` loops, and ``select case``/``select type`` constructs.

.. code-block:: fortran

   module example_module
      implicit none
      private

      public :: compute_kinetic_energy

   contains

      pure real(kind=DP) function compute_kinetic_energy(mass, vh) result(ke)
         real(kind=DP),               intent(in) :: mass
         real(kind=DP), dimension(3), intent(in) :: vh

         ke = 0.5_DP * mass * (vh(1)**2 + vh(2)**2 + vh(3)**2)
      end function compute_kinetic_energy

   end module example_module

2.2 Case Conventions
--------------------

* **Keywords, intrinsics, and types:** Always use **lowercase**:

  * Statements: ``subroutine``, ``function``, ``module``, ``submodule``, ``contains``, ``implicit none``
  * Types: ``real``, ``integer``, ``logical``, ``character``, ``type``, ``class``
  * Attributes: ``intent(in)``, ``intent(out)``, ``intent(inout)``, ``allocatable``, ``pointer``
  * Control flow: ``do``, ``while``, ``if``, ``then``, ``else``, ``associate``, ``select type``
  * Intrinsics: ``sqrt``, ``dot_product``, ``matmul``, ``size``, ``allocated``

* **Constants and Precision Kinds:** Always use **UPPERCASE**:

  * Precision kinds: ``DP`` (double precision, e.g., ``real(kind=DP)``), ``INT32``, ``INT64``
  * Mathematical and physical constants: ``PI``, ``TWOPI``, ``GRAV_CONST``, ``AU``, ``MSUN``
  * Buffer sizes: ``STRMAX``, ``LINEMAX``

* **Floating-Point Literals:**

  * Always append the ``_DP`` kind specifier to floating-point constants: ``0.0_DP``, ``1.0_DP``, ``0.5_DP``, ``1.0e-8_DP``.
  * Avoid raw untyped constants (e.g., ``0.0``) or legacy exponent letters (e.g., ``1.0d0``).

2.3 Columnar Alignment of Declarations
--------------------------------------

Declarations should be aligned into tidy visual columns containing:

1. Base type and kinds
2. Dimensions and attributes
3. Intent
4. The ``::`` token
5. Variable identifier
6. Inline FORD doc comment ``!!``

.. code-block:: fortran

   ! Columnar alignment standard
   real(kind=DP),                  intent(in)    :: mu           !! Gravitational parameter G*(M + m)
   real(kind=DP), dimension(3),    intent(in)    :: rh           !! Heliocentric position vector
   real(kind=DP), dimension(3),    intent(inout) :: vh           !! Heliocentric velocity vector
   real(kind=DP),                  intent(in)    :: dt           !! Integration step size
   logical,                        intent(in)    :: lclose       !! Flag indicating encounter close-approach
   character(len=STRMAX),          intent(inout) :: status_msg   !! Diagnostic output message

2.4 Operator and Expression Spacing
-----------------------------------

* Place a single space around binary arithmetic operators (``+``, ``-``, ``*``, ``/``), relational operators (``==``, ``/=``, ``<``, ``>``, ``<=``, ``>=``), and logical operators (``.and.``, ``.or.``, ``.not.``).
* Place a single space after commas in argument lists and subscripts: ``call compute(x, y, z)``.

  * Exception: list-directed I/O keeps its idiomatic compact form, ``write(*,*)`` and ``read(*,*)``. A named unit still
    takes the space: ``write(param%display_unit, *)``.

* Do not put spaces between procedure names and opening parentheses: use ``sqrt(r2)``, never ``sqrt (r2)``.

2.5 Line Length
---------------

* No source line may be longer than **512 characters**, comments included. This is the limit the build sets for
  gfortran (``-ffree-line-length-512`` in ``cmake/Modules/SetSwiftestFlags.cmake``). The Fortran 2018 standard allows
  only 132 characters, but the other compilers Swiftest supports (Intel ifx and LLVM flang) accept longer lines without
  a flag.
* Within that limit, break a line where it helps readability, not to meet a fixed width. Use a trailing ``&`` and indent
  the continuation line so that it lines up with what it continues.

2.6 Messages to a Unit
----------------------

* Write any message that a person or a test reads (errors, warnings, log lines) with an explicit format, such as
  ``write(param%display_unit, '(A)') "..."``, not list-directed (``*``) output. With list-directed output the compiler
  chooses the record length and may break the line: LLVM flang wraps it at 80 columns, splitting words mid-message, while
  gfortran does not. A test that matches the message then passes with gfortran and fails with flang.
* List-directed output is fine for quick diagnostics nobody parses, and for internal writes to a character variable
  (``write(iomsg, *)``), whose record is as long as the variable.

----------------------------------
3. FORD Documentation Standards
----------------------------------

All public APIs, types, methods, and submodules must be documented using `FORD <https://github.com/Fortran-FOSS-Programmers/ford>`_-compliant comment blocks (``!!`` or ``!>``).

3.1 Procedure Block Headers
---------------------------

Every procedure must begin with a structured FORD header identifying authorship, high-level purpose, and mathematical or literature citations:

.. code-block:: fortran

   subroutine swiftest_gr_vel2pseudovel(param, mu, rh, vh, pv)
      !! author: David A. Minton
      !!
      !! Converts a heliocentric velocity vector into a pseudovelocity vector
      !! incorporating post-Newtonian general relativistic corrections.
      !!
      !! References:
      !!   Saha & Tremaine (1994), Astronomical Journal, 108, 1962, eq. (32).
      implicit none
      ! Arguments
      class(swiftest_parameters), intent(in)  :: param  !! Current run configuration parameters
      real(kind=DP),              intent(in)  :: mu     !! Central gravitational parameter $G(M_0 + m)$
      real(kind=DP), dimension(3),intent(in)  :: rh     !! Heliocentric position vector
      real(kind=DP), dimension(3),intent(in)  :: vh     !! Heliocentric velocity vector
      real(kind=DP), dimension(3),intent(out) :: pv     !! Resulting pseudovelocity vector

3.2 Derived Type Documentation
------------------------------

Use ``!!`` above the type definition and inline beside each constituent field:

.. code-block:: fortran

   type, abstract, public :: swiftest_nbody_system
      !! Abstract base class representing a collection of interacting bodies
      integer :: nbod = 0 !! Number of active bodies in the system
      real(kind=DP), allocatable, dimension(:)   :: mass !! Body masses $[M_\odot]$
      real(kind=DP), allocatable, dimension(:,:) :: rh   !! Heliocentric position coordinates $(3, N)$
      real(kind=DP), allocatable, dimension(:,:) :: vh   !! Heliocentric velocity coordinates $(3, N)$
   contains
      procedure(system_step_interface), deferred, pass :: step
   end type swiftest_nbody_system

3.3 Mathematical Formatting in Docstrings
-----------------------------------------

* Enclose LaTeX equations in dollar signs (``$G(M + m)$``, ``$r^{-2}$``, ``$\Delta t$``). FORD renders these using MathJax.
* Use backticks for inline code identifiers: ```param```, ```dt```.

----------------------
4. Naming Conventions
----------------------

.. list-table::
   :widths: 25 35 40
   :header-rows: 1

   * - Entity
     - Pattern
     - Example
   * - **Modules**
     - ``<name>_module.f90`` / ``module <name>``
     - ``swiftest_module.f90``, ``symba_module.f90``
   * - **Submodules**
     - ``s_<module>_<topic>``
     - ``s_swiftest_user``, ``s_symba_kick``, ``s_helio_step``
   * - **Derived Types**
     - ``snake_case``, prefixed by module
     - ``swiftest_parameters``, ``symba_tp``, ``helio_pl``
   * - **Procedures**
     - ``<module>_<action>``
     - ``swiftest_kick_tp``, ``symba_step_body``, ``base_util_spill``
   * - **Receiver Objects**
     - Always named ``self``
     - ``class(symba_tp), intent(inout) :: self``
   * - **Logical Flags**
     - Prefix with lowercase ``l``
     - ``lclose``, ``ldestructive``, ``lspill``, ``lfirst``
   * - **Counts / Dimensions**
     - Prefix with ``n``
     - ``nbod``, ``npl``, ``ntp``, ``nsteps``
   * - **Constants / Kinds**
     - UPPERCASE
     - ``DP``, ``STRMAX``, ``AU_TO_KM``, ``G_NEWTON``

----------------------------------------
5. Type Safety & Defensive Programming
----------------------------------------

5.1 Enforce ``implicit none``
-----------------------------

``implicit none`` is non-negotiable. It must be explicitly included in:

* Every ``module``
* Every ``submodule``
* Every standalone ``subroutine`` and ``function``
* Every abstract ``interface`` block

5.2 Explicit Intent and Pure Procedures
---------------------------------------

* Every dummy argument must specify an explicit intent: ``intent(in)``, ``intent(out)``, or ``intent(inout)``.
* Mark helper routines as ``pure`` or ``elemental`` whenever they perform no side effects and execute no I/O. This enables vectorization and loop optimizations.

5.3 Scope Encapsulation
-----------------------

* Every module must declare ``private`` immediately following ``implicit none``.
* Public types, routines, and parameters must be explicitly exposed using ``public :: ...``.

5.4 Polymorphism & Modern Idioms
--------------------------------

* Receiver arguments for type-bound procedures must use polymorphic class pointers: ``class(type_name), intent(inout) :: self``.
* Dynamic runtime dispatching and type casting should use structured ``select type`` blocks:

.. code-block:: fortran

   select type (sys => nbody_system)
      type is (symba_tp)
         call symba_kick_tp(sys, param, dt)
      type is (helio_tp)
         call helio_kick_tp(sys, param, dt)
      class default
         error stop "swiftest_step: Unsupported nbody_system subclass."
   end select

* Use the ``associate`` construct to avoid repetitive deep object navigations inside hot calculation loops:

.. code-block:: fortran

   associate(nbod => self%nbod, rh => self%rh, vh => self%vh)
      do i = 1, nbod
         rh(:, i) = rh(:, i) + vh(:, i) * dt
      end do
   end associate

----------------------------------------
6. HPC Performance & Memory Layout
----------------------------------------

Swiftest integrations simulate millions of orbital revolutions across tens of thousands of bodies. Computational kernels (``drift``, ``kick``, ``getacch``) must be designed for maximum CPU cache utilization and vectorization.

6.1 Structure of Arrays (SoA) vs. Array of Structures (AoS)
-----------------------------------------------------------

* **Always use Structure of Arrays (SoA) for particle collections.**
* **Anti-pattern (Array of Structures):**

.. code-block:: fortran

   ! BAD: Strided memory access degrades cache line reuse and prevents SIMD vectorization
   type :: particle
      real(kind=DP) :: mass, radius
      real(kind=DP), dimension(3) :: rh, vh
   end type particle
   type(particle), allocatable, dimension(:) :: bodies

* **Recommended Pattern (Structure of Arrays):**

.. code-block:: fortran

   ! GOOD: Swiftest standard layout
   type :: swiftest_body_system
      integer :: nbod
      real(kind=DP), allocatable, dimension(:)   :: mass   !! (nbod)
      real(kind=DP), allocatable, dimension(:)   :: radius !! (nbod)
      real(kind=DP), allocatable, dimension(:,:) :: rh     !! (3, nbod)
      real(kind=DP), allocatable, dimension(:,:) :: vh     !! (3, nbod)
   end type swiftest_body_system

6.2 Fortran Column-Major Array Ordering
---------------------------------------

Fortran arrays are stored in **column-major** order (the first dimension varies fastest in physical memory):

* For 3D spatial coordinate vectors, declare dimensions with the 3 components **first** and the body index **second**:
  ``rh(3, nbod)``.
* Always construct nested loops such that the fastest-varying index corresponds to the innermost loop:

.. code-block:: fortran

   ! CORRECT: Contiguous memory access pattern
   do j = 1, nbod
      do k = 1, 3
         vh(k, j) = vh(k, j) + acc(k, j) * dt
      end do
   end do

   ! ALSO ACCEPTABLE: Whole-vector slice notation on contiguous dimension
   do j = 1, nbod
      vh(:, j) = vh(:, j) + acc(:, j) * dt
   end do

6.3 Zero Allocation During Stepping Loops
-----------------------------------------

* **Never invoke ``allocate`` or ``deallocate`` inside per-step integration loops** (e.g., inside ``symba_step``, ``helio_step``, or ``kick``).
* Heap allocations acquire global runtime locks and introduce severe latency.
* Scratch buffers, discard arrays, and encounter pair queues must be pre-allocated during simulation initialization and only reallocated when particle capacity changes.

6.4 Memory Contiguity
---------------------

When passing multi-dimensional array slices into computational routines, preserve stride contiguity and inform the compiler using the ``contiguous`` attribute:

.. code-block:: fortran

   real(kind=DP), dimension(:,:), contiguous, intent(inout) :: rh

6.5 Vector Versions of Procedures (``declare simd``)
----------------------------------------------------

* ``!$omp declare simd`` asks the compiler for a vector version of a procedure, which a loop vectorized over calls to
  it can use. Swiftest puts the directive in the procedure's interface in ``*_module.f90``. Intel ifx makes the vector
  version from there. gfortran ignores the directive in an interface body, and LLVM Flang does not implement it yet, so
  with them a call in a vectorized loop is vectorized only when the procedure is inlined.
* Give every scalar ``intent(in)`` dummy argument of such a procedure the ``value`` attribute. Fortran passes
  arguments by reference, and gfortran 16 miscompiles the vector version of a procedure when a by-reference input is
  bound to an expression or to a variable private to the loop: the results are wrong, with no warning. gfortran 14 and
  ifx are correct, and ``intent(out)`` and ``intent(inout)`` arguments are not affected.

.. code-block:: fortran

   pure elemental module subroutine swiftest_orbel_xv2aeq(mu, rx, ry, rz, vx, vy, vz, a, e, q)
      !$omp declare simd(swiftest_orbel_xv2aeq)
      implicit none
      real(DP), value, intent(in)  :: mu, rx, ry, rz, vx, vy, vz
      real(DP),        intent(out) :: a, e, q
   end subroutine swiftest_orbel_xv2aeq

----------------------------------
7. Error Handling & Diagnostics
----------------------------------

* **Graceful Return**: Avoid raw ``stop`` statements in general library routines. Return integer status flags (e.g., ``ierr``, ``stat``) or formatted diagnostic strings.
* Reserve ``error stop`` strictly for unrecoverable contract violations or fatal internal states (e.g., corrupted pointers, violated mathematical invariants).
* Provide informative diagnostic context with variables and state values:

.. code-block:: fortran

   if (dt <= 0.0_DP) then
      write(status_msg, '(A,ES14.6)') "Invalid integration step size: dt = ", dt
      ierr = 1
      return
   end if

-----------------------------------------
8. Code Review & Verification Checklist
-----------------------------------------

Before opening a pull request into ``MintonGroup/swiftest``, verify each item:

* [ ] **Standard Compliance**: Free-form ``.f90`` adhering to Fortran 2008/2018.
* [ ] **Submodules**: Procedure interfaces reside in ``*_module.f90``; implementations reside in submodules.
* [ ] **Indentation**: Exactly 3 spaces per level; zero tab characters.
* [ ] **Strict Typing**: ``implicit none`` declared in every scope; explicit ``intent`` on every dummy argument.
* [ ] **FORD Documentation**: All public types, fields, and routines documented with ``!!`` and valid LaTeX/Markdown syntax.
* [ ] **Data Layout**: Spatial coordinate arrays dimensioned as ``(3, nbod)``, not ``(nbod, 3)``.
* [ ] **Kernel Efficiency**: Zero memory allocation/deallocation inside time-stepping loops.
* [ ] **Object-Oriented Discipline**: Type-bound procedure receiver arguments consistently named ``self``.