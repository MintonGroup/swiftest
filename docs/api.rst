.. currentmodule:: swiftest

.. _api:

#########################
Swiftest API reference
#########################

This section of the documentation provides a detailed reference for the Production classes in the Swiftest project.

Simulation
==========

The Simulation class is the main class for the Swiftest project. 

.. autoclass:: swiftest.simulation.Simulation
   :members:
   :undoc-members:
   :no-index-entry:

.. autoexception:: swiftest.SolverError
   :members: returncode, log_tail, log_file
   :no-index-entry:

.. autoexception:: swiftest.SolverWarning
   :no-index-entry:

Data Representation
===================

SwiftestArrowStore
------------------

.. autoclass:: swiftest.arrow_data.SwiftestArrowStore
    :members:
    :undoc-members:
    :no-index-entry:

SwiftestEncounterLog
--------------------

.. autoclass:: swiftest.arrow_data.SwiftestEncounterLog
    :members:
    :exclude-members: closest, trajectory
    :undoc-members:
    :no-index-entry:

SwiftestLineage
---------------

.. autoclass:: swiftest.arrow_data.SwiftestLineage
    :members:
    :exclude-members: root_id, body, ancestor_ids, descendant_ids, all_ids, bodies, collisions
    :undoc-members:
    :no-index-entry:

The ``swiftest`` xarray accessor
--------------------------------

Importing swiftest gives every ``xarray.Dataset`` and ``xarray.DataArray`` a ``swiftest`` accessor with Swiftest's
methods, such as ``sim.init_cond.swiftest.xv2el()`` or ``ds["vh"].swiftest.magnitude()``. They return new objects.

.. autoclass:: swiftest.data.SwiftestDatasetAccessor
    :members:
    :no-index-entry:

.. autoclass:: swiftest.data.SwiftestDataArrayAccessor
    :members:
    :no-index-entry:

SwiftestDataset and SwiftestDataArray (deprecated)
--------------------------------------------------

.. autoclass:: swiftest.data.SwiftestDataset
    :members: rotate, spin_elements, el2xv, xv2el, h2b, b2h
    :no-index-entry:

.. autoclass:: swiftest.data.SwiftestDataArray
    :members: magnitude, rotate
    :no-index-entry:


Initial Conditions Generation Functions
=======================================

.. autosummary::
    :toctree: generated/

    init_cond.get_solar_system_body
    init_cond.horizons_query
    init_cond.get_solar_system_body_mass_rotation
    spice.kernel_path
    spice.loaded
    spice.body_state
    spice.body_orientation
    get_physical_properties
    get_catalogue_state
    PhysicalProperties

Gravitional Harmonics Functions
===============================

.. autosummary::
    :toctree: generated/

    shgrav.clm_from_ellipsoid
    shgrav.clm_from_relief

Orientation Functions
=====================

Conversions between Swiftest's attitude quaternions, which are scalar first, and SciPy rotations, and the moments of
inertia of an ellipsoid. The ``swiftest`` xarray accessor gives an attitude its ``rotation()`` and
``principal_axes()``.

.. autosummary::
    :toctree: generated/

    orientation.attitude_from_rotation
    orientation.rotation_from_attitude
    orientation.principal_axes_from_attitude
    orientation.Ip_from_ellipsoid

Shape Models
============

.. autosummary::
    :toctree: generated/

    shape.load_shape
    shape.ShapeModel
    shape.BodyShape

Rheology Functions
==================

.. autosummary::
    :toctree: generated/

    rheology.flat_q_modes
    rheology.rubble_pile_modes
    rheology.RelaxationModes


Plotting Functions
==================

Plots of a run, in ``swiftest.visualize``. Each takes the :class:`~swiftest.Simulation` whose output it draws and an
optional Matplotlib ``ax`` to draw into, and returns the Axes, or the Animation for the animated ones. They need
Matplotlib (``pip install swiftest[plot]``). ``view3d`` opens an interactive 3D view with PyVista instead.

.. autosummary::
    :toctree: generated/

    visualize.orbits
    visualize.conservation
    visualize.element_scatter
    visualize.collision_movie
    visualize.view3d
    visualize.Scene3D
    visualize.ring
    visualize.ring_animation
    visualize.ring_mass
    visualize.sim_unit
    visualize.collisions

Input/Output Processing Functions
==================================

A collection of functions for processing simulation files.

Reading and writing simulation parameter and initial conditions files
---------------------------------------------------------------------

.. autosummary::
    :toctree: generated/

    io.process_netcdf_input
    io.read_swiftest_param
    io.read_yaml_param
    io.read_swifter_param
    io.read_swift_param
    io.write_swift_param
    io.write_labeled_param
    io.write_yaml_param
    io.select_active_from_frame
    io.swiftest_xr2infile

Tools for fixing differences between NetCDF-Fortran and xarray data structures
------------------------------------------------------------------------------
 
.. autosummary::
    :toctree: generated/

    io.swiftest2xr
    io.reorder_dims
    io.fix_types

Legacy NetCDF4 Migration Tools
------------------------------

.. autosummary::
    :toctree: generated/

    migrate.detect_legacy_simulation
    migrate.find_legacy_simulations
    migrate.migrate_simulation
    migrate.upgrade_arrow_dataset
    migrate.split_arrow_conservation
    migrate.split_arrow_anomalies
    migrate.convert_param_file
    migrate.LegacySimulationInfo
    migrate.MigrationReport


Extensions
==========

Add-ons that ride on a compatible integrator, enabled by name with :meth:`Simulation.add_extension` or the
``extensions`` argument of :class:`Simulation` (see the contributing guide for writing one).

.. autosummary::
    :toctree: generated/

    Simulation.add_extension
    Simulation.remove_extension
    Simulation.extensions
    extensions.Extension
    ringmoons.RingmoonsExtension
    extensions.output_streams


Tools
=====

Miscellaneous helper functions 

.. autosummary::
    :toctree: generated/

    tool.wrap_angle
    tool.yorp_torque_coefficients


Core
----

Compiled Fortran routines for the core of the Swiftest project.

.. autosummary::
   :toctree: generated/

   core.collision_regime
   core.driver
   core.drift_kepler
   core.el2xv
   core.xv2el

Constants
=========

The `constants` module defines several astronomical and physical constants. Below is a description of each constant:

.. list-table::
   :widths: 25 75
   :header-rows: 1

   * - Constant
     - Description
   * - ``GC``
     - The gravitational constant (G) from Astropy constants, in SI units (m^3 kg^-1 s^-2).
   * - ``AU2M``
     - Astronomical Unit in meters, representing the average distance from the Earth to the Sun.
   * - ``GMSun``
     - Standard gravitational parameter for the Sun in m^3 s^-2.
   * - ``MSun``
     - Mass of the Sun in kilograms.
   * - ``RSun``
     - Radius of the Sun in meters.
   * - ``MEarth``
     - Mass of the Earth in kilograms.
   * - ``REarth``
     - Radius of the Earth in meters.
   * - ``GMEarth``
     - Standard gravitational parameter for the Earth in m^3 s^-2.
   * - ``JD2S``
     - Number of seconds in a Julian day.
   * - ``YR2S``
     - Number of seconds in a Julian year (365.25 days).
   * - ``einsteinC``
     - Speed of light in vacuum in meters per second.
   * - ``J2Sun``
     - Solar quadrupole moment coefficient (J2), indicating the extent of the Sun's equatorial bulge.
   * - ``J4Sun``
     - Higher order coefficient (J4) for the Sun's shape, indicating asymmetry in its mass distribution.
   * - ``rotpoleSun``
     - SkyCoord object representing the rotation pole of the Sun in right ascension (ra) and declination (dec), converted to Cartesian coordinates.
   * - ``rotSun``
     - Angular velocity of the Sun's rotation in radians per second, considering an average rotational period of 25.05 days.


Fortran API Documentation
=========================

For detailed documentation of the Fortran API, see the `Fortran API <_static/fortran_docs/index.html>`_.

