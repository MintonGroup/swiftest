! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module swiftest
   !! author: David A. Minton
   !!
   !! This module serves to combine all of the Swiftest project modules under a single umbrella so that they can be accessed from
   !! individual submodule implementations with a simple "use swiftest" line.
   !!
   !! The project structure is divided into a heirarchy of modules. The lowest level of the heirarchy are the modules called in the
   !! "use" statements below. Next the "swiftest" modules (this one), and finally each individual integrator (and potential future
   !! integrators) sit at the top. This structure is a consequence of two competing constraints:
   !! 1) The desire that much of the basic functionality of the code is modular, such that new functionality can be easily added
   !!    without altering too much of the basic code.
   !! 2) Adhering to Modern Fortran's typing rules.
   !!
   !! A set of "base" types is defined in the base module. These define classes of objects, (i.e. central body, massive body, and
   !! test particles) and other major types used throughout the project. However, none of the derived data types are defined with
   !! concrete type-bound procedures attached (only abstract procedures). However, the *interfaces* of type-bound procedures are
   !! defined using the base types as arguments. Because of the typing rules of Modern Fortran's type-bound procedure overrides, any
   !! non-pass arguments(i.e. arguments not named self) must be identical in all extended types. Because some of the basic
   !! functionality in the project is split across multiple modules, we cannot define type-bound procedures in base class objects
   !! until the all interfaces are defined. In order to avoid these dependency issues and not end up with a massive base class with
   !! every possibly type-bound procedure interface in the project (thus reducing the modularity of the project), the type-bound
   !! procedures are added to the base types here.
   !!
   !! Structuring this code this way adds somewhat to the verbosity of the code. The main thing that has to happen is that for any
   !! procedures where one wishes to make use of an type-bound procedures defined for arguments at the swiftest-type level or
   !! higher, but that are passsed to base-level procedures, must have their arguments wrapped in a select type(...); class is(...)
   !! construct in order to "reveal" the procedures. This is done throughout the project at the beginning of many procedures (along
   !! with copious amounts of associate(...) statements, in order to help with code readibility)
   !!
   !! Adapted from David E. Kaufmann's Swifter routine: module_swifter.f90
   use globals
   use operators
   use lambda_function
   use base
   use encounter
   use collision
   use walltime
   use io_progress_bar
   use solver
   use laplace_coefficients
   use rigid_body
   use body_shape
   !use advisor_annotate
   !$ use omp_lib
   implicit none
   public

   integer(I4B), parameter :: FACET_LAYERS = 32
   integer(I4B), parameter :: ROT_ODE_NRATES = 9
      !! What swiftest_rotation_ode_rates gives the ledgers: the power of the tides, and the power and the torque of the
      !! external perturbers and facet radiation on the figures

   type, extends(base_storage) :: swiftest_storage
      integer(I8B) :: arrow_frame_count = 0_I8B
         !! Cumulative number of frames written to frames.arrows
      integer(I8B) :: arrow_pl_offset = 0_I8B
         !! Cumulative number of active massive-body rows written to pl_states.arrows
      integer(I8B) :: arrow_tp_offset = 0_I8B
         !! Cumulative number of active test-particle rows written to tp_states.arrows
      logical      :: larrow_restart_prepared = .false.
         !! Tracks whether trailing frames >= tstart have been truncated before the initial restart dump
      logical      :: larrow_frames_energy = .false.
         !! Whether the conservation values go in frames.arrows rather than conservation.arrows and ledger.arrows. Only
         !! output written before those files existed (format version 2) has them in frames.arrows, and a run restarted
         !! from it keeps writing them there so the stream keeps one schema
      logical      :: larrow_density = .true.
         !! Whether frames.arrows, pl_states.arrows and seed_states.arrows carry the bodies' densities. Output written before
         !! they did lacks them, and a run restarted from it keeps writing without them so each stream keeps one schema
      logical      :: larrow_cb_dLmag = .true.
         !! Whether frames.arrows carries the change in the length of the central body's spin (cb_dLmag). Output written
         !! before it did lacks it, and a run restarted from it keeps writing without it so the stream keeps one schema
      logical      :: larrow_energy_split = .true.
         !! Whether conservation.arrows carries dE_numerical and dE_modeled. Output written before it did lacks them, and a
         !! run restarted from it keeps writing without them so the stream keeps one schema
      logical      :: larrow_pe_ext = .true.
         !! Whether conservation.arrows carries PE_external_perturbers in a run with external perturbers. As for
         !! larrow_energy_split
   contains
      procedure :: dump             => swiftest_io_dump_storage
         !! Dumps storage object contents to file
      procedure :: dealloc          => swiftest_util_dealloc_storage
         !! Resets a storage object by deallocating all items and resetting the frame counter to 0
      procedure :: get_index_values => swiftest_util_get_vals_storage
         !! Gets the unique values of the indices of a storage object (i.e. body id or time value)
      procedure :: make_index_map   => swiftest_util_index_map_storage
         !! Maps body id values to storage index values so we don't have to use unlimited dimensions for id
      procedure :: take_snapshot    => swiftest_util_snapshot_system
         !! Takes a snapshot of the nbody_system for later file storage
      final     ::                     swiftest_final_storage
   end type swiftest_storage


   type :: swiftest_yorp_table
      character(STRMAX) :: name             !! Body name in the initial conditions
      real(DP) :: efficiency                !! Multiplier for the tabulated rates
      real(DP), allocatable :: tilt(:)      !! Obliquity nodes in radians
      real(DP), allocatable :: rate(:,:)    !! YORP spin/tilt or BYORP transverse/inclination coefficients
      real(DP), allocatable :: slope(:,:)   !! Derivative of rate with respect to obliquity
   end type swiftest_yorp_table

   type :: swiftest_figure
      !! The spherical harmonic field of a massive body with an attitude (#291), in its body frame. Its degree-2 terms are
      !! those of the body's inertia tensor, which gives the body's principal moments and frame
      integer(I4B)                               :: id = 0
         !! Identifier of the body
      real(DP), dimension(:,:,:), allocatable    :: c_lm
         !! Spherical harmonic coefficients as given, 4-pi normalized, (m+1, l+1, cosine/sine), with the body's radius as
         !! the reference radius
      real(DP), dimension(:,:,:), allocatable    :: c_lm_high
         !! The coefficients of degree 3 and up (the degree-2 field is that of the inertia tensor); unallocated if none
      real(DP), dimension(4)                     :: principal = 0.0_DP
         !! Quaternion of the principal frame in the body frame, zero if they are the same
      ! The response of the figure to the body's spin and the tides, by a linear viscoelastic rheology given as an elastic
      ! response and relaxation modes (swiftest_figure_deform)
      logical                                    :: lresponse = .false.
         !! The figure responds
      real(DP)                                   :: k2_fluid = 0.0_DP
         !! Fluid (secular) degree-2 Love number k_f = k_e + sum of mode_love, the response to a steady forcing
      real(DP)                                   :: k2_elastic = 0.0_DP
         !! Elastic degree-2 Love number k_e, the instantaneous response
      real(DP), dimension(:), allocatable        :: mode_love
         !! The degree-2 Love number each relaxation mode adds once it has relaxed
      real(DP), dimension(:), allocatable        :: mode_time
         !! The relaxation time of each mode (zero: it follows the equilibrium at once)
      real(DP), dimension(:), allocatable        :: mode_yield
         !! The yield of each mode that slips by friction instead of relaxing (zero for none): it holds until its share of
         !! the equilibrium departs from it by more than this, per M R^2 (Frobenius norm), then slides with it (play)
      real(DP), dimension(NDIM, NDIM)            :: frozen = 0.0_DP
         !! The inertia tensor that does not respond (the fossil figure and anything else frozen in), per M R^2, body frame
      logical                                    :: lfrozen = .false.
         !! frozen is known: given, or worked out from the figure at the start
      real(DP), dimension(:,:,:), allocatable    :: viscous
         !! The relaxing part of each mode, X_i in I = frozen + (k_e / k_f) E + sum of X_i, per M R^2, body frame
      logical                                    :: lviscous = .false.
         !! viscous is known: read, or set at the start
      real(DP), dimension(:,:,:), allocatable    :: friction_start
         !! The modes that slip by friction at the start of the sub-step, for an integrator that integrates the response
         !! with the orbits (swiftest_rotation_ode_put)
      real(DP), dimension(NDIM, NDIM)            :: equilibrium = 0.0_DP
         !! The equilibrium response E at time t_response, per M R^2, body frame: mode i relaxes to (mode_love / k_f) E
      logical                                    :: lequilibrium = .false.
         !! equilibrium is known: read on a restart, or set at the start
      real(DP)                                   :: t_response = 0.0_DP
         !! Time at which viscous and equilibrium hold
      real(DP), dimension(NDIM)                  :: spin_eq = 0.0_DP
         !! Angular velocity of the mantle at which equilibrium was taken (rad / TU, body frame): the kicks take the change
         !! of the instantaneous response from it to the spin in the middle of the kick (figure_spin_change)
      logical                                    :: lspin_eq = .false.
         !! spin_eq is known: taken with equilibrium, or read on a restart
      real(DP), dimension(NDIM)                  :: l_response = 0.0_DP
         !! Spin angular momentum of the mantle per M R^2 (inertial frame) when the modes last relaxed, before the kick
         !! that ends that step: the kicks since then turned it by about twice what the kick that ends this step will
         !! (respond_at_spin)
      logical                                    :: ll_response = .false.
         !! l_response is known: set at the start, taken by each relaxation, or read on a restart. Without it (a frame
         !! written before it was saved) the first relaxation takes no turn of the kick
      ! The frame in which the body turns freely between its kicks (figure_drift_frame): that of the lagging part,
      ! with the instantaneous part's moment about the spin axis added in every direction
      logical                                    :: ldrift = .false.
         !! The figure has an instantaneous part, and the body turns in the drift frame
      real(DP), dimension(NDIM, NDIM)            :: lag_tensor = 0.0_DP
         !! The lagging part the drift frame was found for, frozen plus the modes that do not follow at once, per M R^2
      real(DP), dimension(NDIM)                  :: lag_moments = 0.0_DP
         !! Its principal moments, per M R^2
      real(DP)                                   :: drift_mu = 0.0_DP
         !! The instantaneous part's moment about the spin axis, per M R^2, less that of its part that follows the spin
      real(DP)                                   :: drift_kspin = 0.0_DP
         !! The moment of the part that follows the spin, per M R^2 and per square of the spin (rad / TU)
      real(DP), dimension(4)                     :: drift_principal = 0.0_DP
         !! Quaternion of the principal frame of the lagging part in the body frame
      ! A spherical fluid core, which turns on its own inside the mantle, coupled to it by friction at their boundary
      ! (Ragazzo et al. 2022, CeMDA 134, 10): only the mantle rotates as a rigid body, with the moments Ip - core_inertia
      real(DP)                                   :: core_inertia = 0.0_DP
         !! Moment of inertia of the core per M R^2, zero for none
      real(DP)                                   :: core_friction = 0.0_DP
         !! Friction coefficient k_c of the core-mantle boundary per M R^2 (1 / TU): the torque on the core is
         !! k_c (w_mantle - w_core)
      real(DP), dimension(NDIM)                  :: core_rot = 0.0_DP
         !! Angular velocity of the core in the inertial frame (deg / TU)
      logical                                    :: lcore_rot = .false.
         !! core_rot is known: given, or read on a restart
   end type swiftest_figure

   type :: swiftest_facet_light
      !! Light on the facets of a body, in the order of the mesh's hierarchy, as energy fluxes. Sunlight and thermal
      !! radiation are kept apart, since the body reflects them differently. The arrays are kept from one evaluation to the
      !! next only to save their allocation, except for beam and solved, which hold results together with what they are for.
      real(DP), dimension(:), allocatable :: solar
         !! Sunlight landing from outside the body
      real(DP), dimension(:), allocatable :: thermal
         !! Thermal radiation landing from outside the body
      real(DP), dimension(:), allocatable :: all_solar
         !! Sunlight landing after every bounce
      real(DP), dimension(:), allocatable :: all_thermal
         !! Thermal radiation landing after every bounce
      real(DP), dimension(:), allocatable :: out_solar
         !! Sunlight leaving, scattered
      real(DP), dimension(:), allocatable :: out_thermal
         !! Thermal radiation leaving
      real(DP), dimension(:), allocatable :: surface
         !! Temperature of each surface
      real(DP), dimension(:), allocatable :: inflow
         !! What the heat column adds to the balance of each surface over the step (facet_columns)
      real(DP), dimension(:), allocatable :: work
         !! Work array
      real(DP), dimension(:,:), allocatable :: source
         !! Sunlight that solved is the solution for (nface, 2)
      real(DP), dimension(:,:), allocatable :: solved
         !! Sunlight landing after every bounce, under the luminous bodies alone and with the other meshes (nface, 2)
      real(DP), dimension(2) :: albedo = 0.0_DP
         !! Albedo of that solution
      logical, dimension(2) :: lsolved = .false.
         !! solved holds a solution
      real(DP), dimension(NDIM) :: force = 0.0_DP
         !! Momentum of the light landing per unit time, times c, in the body frame
      real(DP), dimension(NDIM) :: torque = 0.0_DP
         !! Its moment about the centre of mass
      type(body_shape_beam), dimension(:), allocatable :: beam
         !! The facets that each source lights: the luminous bodies, then the other meshes
   end type swiftest_facet_light

   type :: swiftest_shape
      !! The shape of a body for collision detection (COLLISION_GEOMETRY): an ellipsoid, a closed triangle mesh, or both, in
      !! the body's frame (that of its attitude) with its centre of mass at the origin. A body with one stands in for its
      !! sphere when the collision geometry asks for it (swiftest_shape_pair_hit). Each massive body's mesh can also give
      !! the gravity near it (swiftest_shape_field).
      integer(I4B) :: id = 0
         !! Identifier of the body (0: the central body)
      logical :: lellipsoid = .false.
         !! The body has an ellipsoid
      real(DP), dimension(NDIM) :: semi = 0.0_DP
         !! Semi-axes of the ellipsoid (DU)
      real(DP), dimension(4) :: ellipsoid_frame = [1.0_DP, 0.0_DP, 0.0_DP, 0.0_DP]
         !! Quaternion of the ellipsoid's axes in the body frame
      type(body_shape_ellipsoid) :: ellipsoid
         !! The ellipsoid, set up for queries
      logical :: lmesh = .false.
         !! The body has a mesh
      real(DP), dimension(:,:), allocatable :: vert
         !! Vertices of the mesh in the body frame (NDIM, nvert), DU
      integer(I4B), dimension(:,:), allocatable :: face
         !! Vertices of each face of the mesh, counted from 1, wound counter-clockwise seen from outside (3, nface)
      integer(I4B) :: heat_offset = -1
         !! Offset into facet_state, or -1 for instantaneous reradiation
      type(body_shape_mesh) :: mesh
         !! The mesh, set up for queries
      type(body_shape_exchange) :: exchange
         !! Areas, recoils and view factors of the mesh's facets, set up when the light first falls on them
      type(swiftest_facet_light) :: light
         !! The light on the mesh's facets
      integer(I4B) :: igeom = 0
         !! What stands in for the body in this run: COLLISION_GEOMETRY_ELLIPSOID or COLLISION_GEOMETRY_SHAPE, or 0 for its
         !! sphere
      real(DP) :: r_in = 0.0_DP
         !! Radius of the sphere about the centre that the shape in use holds
      real(DP) :: r_out = 0.0_DP
         !! Radius of the sphere about the centre that holds the shape in use
      logical :: lgravity = .false.
         !! The body's gravity near it is that of a uniform body of its mesh (only the central body's, for now)
      type(body_shape_field) :: field
         !! The gravity of the mesh, set up when lgravity
      real(DP) :: r_grav_in = 0.0_DP
         !! Inside this radius the field is the mesh's alone (DU)
      real(DP) :: r_grav_out = 0.0_DP
         !! Beyond this radius the field is the spherical harmonics' alone (DU)
      real(DP), dimension(5) :: c2_mesh = 0.0_DP
         !! Unnormalized degree-2 coefficients C20, C21, S21, C22, S22 of the uniform body of the mesh, about the body's
         !! radius: a figure that responds adds the field of its own less these to the mesh's
   end type swiftest_shape

   ! The following extended types or their children should be used, where possible, as the base of any types defined in additional
   ! modules, such as new integrators.
   type, extends(base_parameters) :: swiftest_parameters
      character(STRMAX) :: yorp_file = "", byorp_file = ""
      character(STRMAX) :: tide_pairs_file = ""
      integer(I4B), allocatable :: tide_ids(:,:)
         !! Directed pairs (dissipating body, tide raiser), identified by persistent ids.
      real(DP), allocatable :: tide_factor(:)
         !! Multiplier of the source Love number, either lag or inverse Q.
      character(STRMAX) :: tide_model = "CONSTANT_TIME_LAG"
      integer(I4B) :: itide_model = TIDE_MODEL_CONSTANT_TIME_LAG
         !! Integer code of tide_model, set by the parameter reader
      type(swiftest_yorp_table), allocatable :: yorp_tables(:), byorp_tables(:)
   contains
      procedure :: dump        => swiftest_io_dump_param
      procedure :: reader      => swiftest_io_param_reader
      procedure :: writer      => swiftest_io_param_writer
      procedure :: read_in     => swiftest_io_read_in_param
      procedure :: set_display => swiftest_io_set_display_param
      procedure :: set_integrator => swiftest_io_set_integrator_param
         !! Sets the integrator from its name, as swiftest_io_get_args gives it
      procedure :: integrator_label => swiftest_io_integrator_label_param
         !! Name of the integrator the run reports: the extension's, if it uses one
   end type swiftest_parameters


   !> Class definition for the kinship relationships used in bookkeeping multiple collisions bodies in a single time step.
   type, extends(base_kinship) :: swiftest_kinship
      integer(I4B)                            :: parent
         !! Index of parent particle
      integer(I4B)                            :: nchild
         !! number of children in merger list
      integer(I4B), dimension(:), allocatable :: child
         !! Index of children particles
   contains
      procedure :: dealloc  => swiftest_util_dealloc_kin
         !! Deallocates all allocatable arrays
      final :: swiftest_final_kin
         !! Finalizes the Swiftest kinship object - deallocates all allocatables
   end type swiftest_kinship


   type, extends(base_particle_info) :: swiftest_particle_info
      character(len=NAMELEN)    :: name
         !! Non-unique name
      character(len=NAMELEN)    :: particle_type
         !! String containing a description of the particle type (e.g. Central Body,  Massive Body, Test Particle)
      character(len=NAMELEN)    :: origin_type
         !! String containing a description of the origin of the particle (e.g. Initial  Conditions, Disruption, etc.)
      real(DP)                  :: origin_time  = -huge(1.0_DP)
         !! The time of the particle's formation
      integer(I4B)              :: parent_id = -1
         !! The ID of the parent body from which this fragment originated (-1 for initial conditions)
      integer(I4B)              :: collision_id = 0
         !! The ID of the collision that formed the particle
      real(DP), dimension(NDIM) :: origin_rh  = [0.0_DP, 0.0_DP, 0.0_DP]
         !! The heliocentric distance vector at the time of the particle's formation
      real(DP), dimension(NDIM) :: origin_vh  = [0.0_DP, 0.0_DP, 0.0_DP]
         !! The heliocentric velocity vector at the time of the particle's formation
      real(DP)                  :: discard_time = huge(1.0_DP)
         !! The time of the particle's discard
      character(len=NAMELEN)    :: status
         !! Particle status description: Active, Merged, Fragmented, etc.
      real(DP), dimension(NDIM) :: discard_rh = [0.0_DP, 0.0_DP, 0.0_DP]
         !! The heliocentric distance vector at the time of the particle's discard
      real(DP), dimension(NDIM) :: discard_vh = [0.0_DP, 0.0_DP, 0.0_DP]
         !! The heliocentric velocity vector at the time of the particle's discard
      integer(I4B)              :: discard_body_id = -1
         !! The id of the other body involved in the discard (-1 if no other body involved)
      integer(I4B)              :: discard_collision_id = 0
         !! The ID of the collision or discard event that removed the particle (0 if still active)
   contains
      procedure :: copy      => swiftest_util_copy_particle_info
         !! Copies one set of information object components into another,  component-by-component
      procedure :: set_value => swiftest_util_set_particle_info
         !! Sets one or more values of the particle information metadata object
   end type swiftest_particle_info


   type :: swiftest_body_registry
      !! Persistent registry of static properties, origin metadata, and discard metadata for every body ever active in the run
      integer(I4B)                                              :: n = 0
      integer(I4B)                                              :: cap = 0
      integer(I4B),                 dimension(:),   allocatable :: id
      type(swiftest_particle_info), dimension(:),   allocatable :: info
      real(DP),                     dimension(:),   allocatable :: albedo
      real(DP),                     dimension(:),   allocatable :: emissivity
      real(DP),                     dimension(:),   allocatable :: rot_k
      real(DP),                     dimension(:),   allocatable :: gamma
      real(DP),                     dimension(:),   allocatable :: heat_capacity
      real(DP),                     dimension(:),   allocatable :: k2
      real(DP),                     dimension(:),   allocatable :: Q
      real(DP),                     dimension(:),   allocatable :: tlag
      real(DP),                     dimension(:),   allocatable :: luminosity
      real(DP),                     dimension(:),   allocatable :: byorp_accel
      integer(I4B),                 dimension(:),   allocatable :: hslot
         !! Hash index of the ids: the row of each id, by open addressing (0 for an empty slot), with a power of two slots
   contains
      procedure :: dealloc => swiftest_util_dealloc_body_registry
      procedure :: upsert  => swiftest_util_upsert_body_registry
      procedure :: find    => swiftest_util_find_body_registry
   end type swiftest_body_registry


   !> An abstract class for a generic collection of Swiftest bodies
   type, abstract, extends(base_object) :: swiftest_body
         !! Superclass that defines the generic elements of a Swiftest particle
      logical                                                    :: lfirst = .true.
         !! Run the current step as a first
      integer(I4B)                                               :: nbody = 0
         !! Number of bodies
      integer(I4B),                  dimension(:),   allocatable :: id
         !! Identifier
      type(swiftest_particle_info),  dimension(:),   allocatable :: info
         !! Particle metadata information
      logical,                       dimension(:),   allocatable :: lmask
         !! Logical mask used to select a subset of bodies when performing certain operations (drift, kick, accel, etc.)
      integer(I4B),                  dimension(:),   allocatable :: status
         !! An integrator-specific status indicator
      logical,                       dimension(:),   allocatable :: ldiscard
         !! Body should be discarded
      logical,                       dimension(:),   allocatable :: lcollision
         !! flag indicating whether body has merged with another this time step
      logical,                       dimension(:),   allocatable :: lencounter
         !! flag indicating whether body is part of an encounter this time step
      real(DP),                      dimension(:),   allocatable :: mu
         !! G * (Mcb + [m])
      real(DP),                      dimension(:,:), allocatable :: rh
         !! Heliocentric position
      real(DP),                      dimension(:,:), allocatable :: vh
         !! Heliocentric velocity
      real(DP),                      dimension(:,:), allocatable :: rb
         !! Barycentric position
      real(DP),                      dimension(:,:), allocatable :: vb
         !! Barycentric velocity
      real(DP),                      dimension(:,:), allocatable :: ah
         !! Total heliocentric acceleration
      real(DP),                      dimension(:,:), allocatable :: aobl
         !! Barycentric accelerations of bodies due to central body oblatenes
      real(DP),                      dimension(:,:), allocatable :: agr
         !! Acceleration due to post-Newtonian correction
      real(DP),                      dimension(:),   allocatable :: ir3h
         !! Inverse heliocentric radius term (1/rh**3)
      integer(I4B),                  dimension(:),   allocatable :: isperi
         !! perihelion passage flag
      real(DP),                      dimension(:),   allocatable :: peri
         !! perihelion distance
      real(DP),                      dimension(:),   allocatable :: atp
         !! semimajor axis following perihelion passage
      real(DP),                      dimension(:),   allocatable :: a
         !! Semimajor axis (pericentric distance for a parabolic orbit)
      real(DP),                      dimension(:),   allocatable :: e
         !! Eccentricity
      real(DP),                      dimension(:),   allocatable :: inc
         !! Inclination
      real(DP),                      dimension(:),   allocatable :: capom
         !! Longitude of ascending node
      real(DP),                      dimension(:),   allocatable :: omega
         !! Argument of pericenter
      real(DP),                      dimension(:),   allocatable :: capm
         !! Mean anomaly
      ! Note to developers: If you add components to this class, add them to the field table in swiftest_body_fields.fypp,
      ! which generates their dealloc and rearrange statements, and update the methods that still traverse the
      ! component list by hand, such as setup_body and util_spill
   contains
      procedure(abstract_discard_body), deferred :: discard
      procedure(abstract_kick_body),    deferred :: kick
      procedure(abstract_set_mu),       deferred :: set_mu
      procedure(abstract_step_body),    deferred :: step
      procedure(abstract_accel),        deferred :: accel

      ! These are concrete because the implementation is the same for all types of particles
      procedure :: drift           => swiftest_drift_body
         !! Loop through bodies and call the Kepler drift routine on heliocentric variables
      procedure :: v2pv            => swiftest_gr_vh2pv_body
         !! Converts from velocity to psudeovelocity for GR calculations using symplectic integrators
      procedure :: read_frame_bin  => swiftest_io_read_frame_body
         !! I/O routine for writing out a single frame of time-series data for the central body
      procedure :: read_in         => swiftest_io_read_in_body
         !! Read in body initial conditions from an ascii file
      procedure :: el2xv           => swiftest_orbel_el2xv_vec
         !! Convert orbital elements to position and velocity vectors
      procedure :: xv2el           => swiftest_orbel_xv2el_vec
         !! Convert position and velocity vectors to orbital elements
      procedure :: setup           => swiftest_util_setup_body
         !! A constructor that sets the number of bodies and allocates all allocatable arrays
      procedure :: accel_user      => swiftest_user_kick_getacch_body
         !! Add user-supplied heliocentric accelerations to planets
      procedure :: append          => swiftest_util_append_body
         !! Appends elements from one structure to another
      procedure :: dealloc         => swiftest_util_dealloc_body
         !! Deallocates all allocatable arrays
      procedure :: fill            => swiftest_util_fill_body
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: get_peri        => swiftest_util_peri_body
         !! Determine nbody_system pericenter passages for test particles
      procedure :: set_ir3         => swiftest_util_set_ir3h
         !! Sets the inverse heliocentric radius term (1/rh**3)
      procedure :: sort            => swiftest_util_sort_body
         !! Sorts body arrays by a sortable componen
      procedure :: rearrange       => swiftest_util_sort_rearrange_body
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill           => swiftest_util_spill_body
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
      procedure :: save_discard => swiftest_util_save_discard_body
         !! Saves a snapshot of the this body to the collision storage object
      generic   :: read_frame      => read_frame_bin
         !! Add the generic read frame for Fortran binary files
   end type swiftest_body


   type, abstract, extends(base_object) :: swiftest_cb
   !> An abstract class for a generic central body in a Swiftest simulation
      class(swiftest_particle_info), allocatable  :: info
         !! Particle metadata information
      integer(I4B)                                :: id       = 0
         !! External identifier (unique)
      real(DP)                                    :: mass     = 0.0_DP
         !! Central body mass (units MU)
      real(DP)                                    :: Gmass    = 0.0_DP
         !! Central mass gravitational term G * mass (units GU * MU)
      real(DP)                                    :: radius   = 0.0_DP
         !! Central body radius (units DU)
      real(DP)                                    :: density  = 1.0_DP
         !! Central body mass density - calculated internally (units MU / DU**3)
      real(DP)                                    :: j2rp2    = 0.0_DP
         !! J2*R^2 term for central body
      real(DP)                                    :: j4rp4    = 0.0_DP
         !! J4*R^4 term for central body
      real(DP), dimension(:,:,:), allocatable     :: c_lm
         !! Spherical Harmonics coefficients for the central body
      real(DP), dimension(NDIM)                   :: aobl     = 0.0_DP
         !! Barycentric acceleration due to central body oblatenes
      real(DP), dimension(NDIM)                   :: aoblbeg  = 0.0_DP
         !! Barycentric acceleration due to central body oblatenes at beginning of step (at time pl%tbeg)
      real(DP), dimension(NDIM)                   :: aoblend  = 0.0_DP
         !! Barycentric acceleration due to central body oblatenes at end of step (at time pl%tend)
      real(DP), dimension(NDIM)                   :: rotkbeg  = 0.0_DP
         !! Spin (deg / TU) whose axis the massive bodies' kick at time tkbeg used: the middle of that kick (see
         !! swiftest_obl_kick_cb_spin). The test particles' kick at that time uses it too
      real(DP), dimension(NDIM)                   :: rotkend  = 0.0_DP
         !! As rotkbeg, for the kick at time tkend
      real(DP)                                    :: tkbeg    = 0.0_DP
         !! Time of the kick that rotkbeg belongs to
      real(DP)                                    :: tkend    = 0.0_DP
         !! Time of the kick that rotkend belongs to
      logical                                     :: lkbeg    = .false.
         !! rotkbeg is set
      logical                                     :: lkend    = .false.
         !! rotkend is set
      real(DP), dimension(NDIM)                   :: rb       = 0.0_DP
         !! Barycentric position (units DU)
      real(DP), dimension(NDIM)                   :: vb       = 0.0_DP
         !! Barycentric velocity (units DU / TU)
      real(DP), dimension(NDIM)                   :: agr      = 0.0_DP
         !! Acceleration due to post-Newtonian correction
      real(DP), dimension(NDIM)                   :: Ip       = 0.0_DP
         !! Unitless principal moments of inertia (I1, I2, I3) / (MR**2). Principal axis rotation assumed.
      real(DP), dimension(NDIM)                   :: rot      = 0.0_DP
         !! Body rotation vector in inertial coordinate frame (units rad / TU)
      real(DP)                                    :: rotphase = 0.0_DP
         !! Body rotation phase about the rotation pole, in degrees, measured from the node of the equator on the reference
         !! plane (see shgrav_body_frame) of the spin axis rotaxis
      real(DP), dimension(NDIM)                   :: rotaxis  = 0.0_DP
         !! Spin axis (unit vector) for which rotphase is measured: that of the last swiftest_drift_cb_rotphase_commit,
         !! or zero before the first. When the axis moves from it, the body is turned with it by the shortest rotation,
         !! and the phase at the new axis is rotphase plus swiftest_drift_cb_phase_twist.
      real(DP)                                    :: rotphase_end = 0.0_DP
         !! Rotation phase at the end of the step being taken, which the kicks at the end of the step use
      real(DP)                                    :: rotphase_t = 0.0_DP
         !! Time at which the central body has rotphase (the start of the step or substep being taken)
      real(DP)                                    :: rotphase_end_t = 0.0_DP
         !! Time at which the central body has rotphase_end (the end of the step or substep being taken)
      real(DP), dimension(4)                      :: attitude = 0.0_DP
         !! Attitude quaternion (body frame to inertial frame) at time attitude_t, or zero if the central body does not
         !! rotate as a rigid body (#291). With an attitude, its field turns with its body frame, not with its spin axis
         !! and rotation phase (see swiftest_obl_cb_field_frame)
      real(DP)                                    :: attitude_t = 0.0_DP
         !! Time at which the central body has attitude: that of the last change to its spin (see
         !! swiftest_obl_cb_drift_attitude)
      real(DP), dimension(4)                      :: principal = 0.0_DP
         !! Quaternion of the principal frame in the body frame of a central body with an attitude, zero if they are the
         !! same: the frame of its field is the body frame, and its degree-2 terms give the principal frame and moments
         !! (swiftest_figure_setup)
      logical                                     :: ldrift = .false.
         !! Its figure has an instantaneous part, and it turns freely in the drift frame of its figure
         !! (figure_drift_frame), whose moments and frame these are
      real(DP), dimension(NDIM)                   :: drift_Ip = 0.0_DP
         !! Principal moments per M R^2 of the part of its figure that lags (figure_drift_frame)
      real(DP), dimension(4)                      :: drift_principal = 0.0_DP
         !! Quaternion of their principal frame in the body frame, zero if they are the same
      real(DP)                                    :: drift_mu = 0.0_DP
         !! The moment per M R^2 added in every direction to drift_Ip that does not follow the spin
      real(DP)                                    :: drift_kspin = 0.0_DP
         !! The moment per M R^2 added in every direction to drift_Ip per square of the spin (rad / TU)
      real(DP), dimension(NDIM)                   :: rest_spin = 0.0_DP
         !! The angular velocity its figure's response was last found with, in the principal frame of its tensor, at which
         !! the part of its tensor that follows the spin was taken (cb_tisserand_spin in swiftest_obl)
      real(DP)                                    :: turn_dt = 0.0_DP
         !! The time the kick that started the step turned it by the angular velocity that its drift leaves out, for which
         !! it turns again at the end of the step, zero when no turn is left (swiftest_obl_kick_cb_spin,
         !! swiftest_figure_deform_cb)
      real(DP)                                    :: core_inertia = 0.0_DP
         !! Moment of inertia per M R^2 of the spherical fluid core of a central body with an attitude whose figure responds,
         !! zero for none: only its mantle rotates as a rigid body, with the moments Ip - core_inertia, and L0 + dL is the
         !! spin angular momentum of mantle and core together (the core of the figure of id 0, see swiftest_figure)
      real(DP)                                    :: core_friction = 0.0_DP
         !! Friction coefficient k_c of its core-mantle boundary per M R^2 (1 / TU)
      real(DP), dimension(NDIM)                   :: core_rot = 0.0_DP
         !! Angular velocity of the core in the inertial frame (deg / TU)
      logical                                     :: lcore_rot = .false.
         !! core_rot is known: given, or read on a restart
      real(DP)                                    :: k2       = 0.0_DP
         !! Tidal Love number
      real(DP)                                    :: Q        = 0.0_DP
         !! Tidal quality factor
      real(DP)                                    :: tlag     = 0.0_DP
         !! Tidal time lag in simulation time units
      real(DP)                                    :: luminosity = 0.0_DP
         !! Luminosity (units MU DU**2 / TU**3); a body with a positive luminosity is a light source for the radiation forces
      real(DP), dimension(NDIM)                   :: L0       = 0.0_DP
         !! Initial angular momentum of the central body
      real(DP), dimension(NDIM)                   :: dL       = 0.0_DP
         !! Change in angular momentum of the central body
      real(DP)                                    :: dLmag    = 0.0_DP
         !! Change in the length of the central body's spin angular momentum, |L0 + dL| = |L0| + dLmag. It is kept on its
         !! own, so that turns of the spin under torques across it do not change the length by their rounding (see
         !! swiftest_obl_keep_cb_spin_length)
      real(DP)                                    :: GM0      = 0.0_DP
         !! Initial G*mass of the central body
      real(DP)                                    :: dGM      = 0.0_DP
         !! Change in G*mass of the central body
      real(DP)                                    :: R0       = 0.0_DP
         !! Initial radius of the central body
      real(DP)                                    :: dR       = 0.0_DP
         !! Change in the radius of the central body
   contains
      procedure :: rotphase_update => swiftest_drift_cb_rotphase_update
         !! Sets the rotation phase at the end of the step about to be taken
      procedure :: rotphase_at     => swiftest_drift_cb_rotphase_at
         !! Rotation phase at a given time
      procedure :: rot_at          => swiftest_obl_cb_rot_at
         !! Spin whose axis the field takes at a given time: that of the massive bodies' kick at that time, if any
      procedure :: is_rigid        => swiftest_obl_cb_is_rigid
         !! Whether the central body rotates as a rigid body, with an attitude
      procedure :: attitude_at     => swiftest_obl_cb_attitude_at
         !! Attitude at a given time, by free rotation from attitude_t
      procedure :: drift_attitude  => swiftest_obl_cb_drift_attitude
         !! Rotates the central body freely to a given time, before its spin changes there
      procedure :: field_frame     => swiftest_obl_cb_field_frame
         !! Pole and rotation phase of the central body's field at a given time
      procedure :: phase_twist     => swiftest_drift_cb_phase_twist
         !! Change in the rotation phase as the spin axis moves from rotaxis to that of rot
      procedure :: rotphase_commit => swiftest_drift_cb_rotphase_commit
         !! Measures the rotation phase from the node of the current spin axis
      procedure :: dealloc      => swiftest_util_dealloc_cb
         !! Deallocates all allocatables and resets all values to defaults
      procedure :: read_in      => swiftest_io_read_in_cb
         !! Read in central body initial conditions from an ASCII file
   end type swiftest_cb


   type, abstract, extends(swiftest_body) :: swiftest_pl
         !! Superclass that defines the generic elements of a Swiftest particle
      real(DP),                dimension(:),   allocatable :: mass
         !! Body mass (units MU)
      real(DP),                dimension(:),   allocatable :: Gmass
         !! Mass gravitational term G * mass (units GU * MU)
      real(DP),                dimension(:),   allocatable :: rhill
         !! Hill's radius (units DU)
      real(DP),                dimension(:),   allocatable :: renc
         !! Critical radius for close encounters
      real(DP),                dimension(:),   allocatable :: radius
         !! Body radius (units DU)
      real(DP),                dimension(:),   allocatable :: density
         !! Body mass density - calculated internally (units MU / DU**3)
      real(DP),                dimension(:),   allocatable :: albedo
         !! Bond albedo for radiation acceleration calculations
      real(DP),                dimension(:),   allocatable :: emissivity
         !! Emissivity for Yarkovsky acceleration calculations
      real(DP),                dimension(:),   allocatable :: rot_k
         !! Constant based on rotation rate for yarkovsky calculations
      real(DP),                dimension(:),   allocatable :: gamma
         !! Thermal inertia for Yarkovsky calculations
      real(DP),                dimension(:),   allocatable :: heat_capacity
         !! Specific heat capacity for the Yarkovsky thermal model (units DU**2 / TU**2 per kelvin; 0 means the run's
         !! YARKOVSKY_RHO_CP sets the volumetric heat capacity)
      real(DP),                dimension(:),   allocatable :: luminosity
         !! Luminosity (units MU DU**2 / TU**3); a body with a positive luminosity is a light source for the radiation forces
      real(DP),                dimension(:),   allocatable :: byorp_accel
         !! Signed acceleration along the secondary body frame +y axis (DU / TU**2)
      real(DP),                dimension(:,:), allocatable :: rbeg
         !! Position at beginning of step
      real(DP),                dimension(:,:), allocatable :: rend
         !! Position at end of step
      real(DP),                dimension(:,:), allocatable :: vbeg
         !! Velocity at beginning of step
      real(DP)                                             :: tbeg = -huge(1.0_DP)
         !! Time of rbeg (none until it is set)
      real(DP)                                             :: tend = -huge(1.0_DP)
         !! Time of rend (none until it is set)
      real(DP),                dimension(:,:), allocatable :: Ip
         !! Unitless principal moments of inertia (I1, I2, I3) / (MR**2). Principal axis rotation assumed.
      real(DP),                dimension(:,:), allocatable :: rot
         !! Body rotation vector in inertial coordinate frame (units deg / TU)
      real(DP),                dimension(:,:), allocatable :: attitude
         !! Attitude quaternion (q0, q1, q2, q3) taking body-frame vectors to the inertial frame, (4, n). Allocated only when
         !! param%lrigid_rotation is set; zero for a body without an attitude (NaN in the output files), which keeps
         !! rotating about its third principal axis. A body with one rotates as a free rigid body (see
         !! swiftest_spin_rigid_drift). Its body frame is its principal frame unless it has a spherical harmonic field
         !! (swiftest_figure)
      real(DP),                dimension(:,:), allocatable :: thermal
         !! Thermal state for the Yarkovsky force, (YARKOVSKY_NTHERMAL, n): the layout is given by the THERMAL_* rows. Allocated
         !! only for the VOKROUHLICKY model
      real(DP),                dimension(:),   allocatable :: k2
         !! Tidal Love number
      real(DP),                dimension(:),   allocatable :: Q
         !! Tidal quality factor
      real(DP),                dimension(:),   allocatable :: tlag
         !! Tidal time lag in simulation time units
      integer(I4B),            dimension(:,:), allocatable :: k_plpl
         !! Index array used to convert flattened the body-body comparison upper triangular matrix
      integer(I8B)                                         :: nplpl
         !! Number of body-body comparisons in the flattened upper triangular matrix
      type(swiftest_kinship),  dimension(:),   allocatable :: kin
         !! Array of merger relationship structures that can account for multiple pairwise mergers in a single step
      logical,                 dimension(:),   allocatable :: lmtiny
         !! flag indicating whether this body is below the GMTINY cutoff value
      integer(I4B)                                         :: nplm = 0
         !! number of bodies above the GMTINY limit
      integer(I8B)                                         :: nplplm
         !! Number of body (all massive)-body (only those above GMTINY) comparisons in the flattened upper triangular matrix
      real(DP)                                             :: GMtiny = 0.0_DP
         !! G*mass below which a body is semi-interacting. Set from param%GMTINY when semi-interacting bodies are enabled
         !! (param%lmtiny_pl); zero otherwise, so that every pair interacts. See swiftest_util_pair_interacts
      real(DP)                                             :: GMfull = 0.0_DP
         !! G*mass at or above which a body interacts with semi-interacting bodies. Values below GMtiny mean GMtiny, which
         !! is the SyMBA rule (only pairs of semi-interacting bodies are excluded). Extended integrators raise it to exclude
         !! more pairs. See swiftest_util_pair_interacts
      integer(I4B),            dimension(:),   allocatable :: nplenc
         !! number of encounters with other planets this time step
      integer(I4B),            dimension(:),   allocatable :: ntpenc
         !! number of encounters with test particles this time step

      ! Note to developers: If you add components to this class, add them to the field table in swiftest_body_fields.fypp,
      ! which generates their dealloc and rearrange statements, and update the methods that still traverse the
      ! component list by hand, such as setup_pl and util_spill_pl
   contains
      ! Massive body-specific concrete methods
      ! These are concrete because they are the same implemenation for all integrators
      procedure :: make_impactors => swiftest_util_make_impactors_pl
         !! Make impactors out of the current kinship relationships
      procedure :: discard => swiftest_discard_pl
         !! Placeholder method for discarding massive bodies
      procedure :: accel_int => swiftest_kick_getacch_int_pl
         !! Compute direct cross (third) term heliocentric accelerations of massive bodies
      procedure :: accel_non_spherical_cb => swiftest_non_spherical_cb_acc_pl
         !! Compute the barycentric accelerations of bodies due to the oblateness of the central body
      procedure :: setup => swiftest_util_setup_pl
         !! A base constructor that sets the number of bodies and allocates and initializes all arrays
      procedure :: nextra_state => swiftest_util_nextra_state_pl
         !! Number of extra per-body state values that an extended type saves in pl_states.arrows (none for the base type)
      procedure :: extra_state_name => swiftest_util_extra_state_name_pl
         !! Column name of an extra per-body state value
      procedure :: get_extra_state => swiftest_util_get_extra_state_pl
         !! Value of an extra per-body state value of one body, for output
      procedure :: set_extra_state => swiftest_util_set_extra_state_pl
         !! Set an extra per-body state value of a range of bodies, from input
      procedure :: append => swiftest_util_append_pl
         !! Appends elements from one structure to another
      procedure :: h2b  => swiftest_util_coord_h2b_pl
         !! Convert massive bodies from heliocentric to barycentric coordinates (position and velocity)
      procedure :: b2h => swiftest_util_coord_b2h_pl
         !! Convert massive bodies from barycentric to heliocentric coordinates (position and velocity)
      procedure :: vh2vb  => swiftest_util_coord_vh2vb_pl
         !! Convert massive bodies from heliocentric to barycentric coordinates (velocity only)
      procedure :: vb2vh          => swiftest_util_coord_vb2vh_pl
         !! Convert massive bodies from barycentric to heliocentric coordinates (velocity only)
      procedure :: rh2rb          => swiftest_util_coord_rh2rb_pl
         !! Convert massive bodies from heliocentric to barycentric coordinates (position only)
      procedure :: dealloc        => swiftest_util_dealloc_pl
         !! Deallocates all allocatable arrays
      procedure :: fill           => swiftest_util_fill_pl
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: flatten        => swiftest_util_flatten_eucl_plpl
         !! Sets up the (i, j) -> k indexing used for the single-loop blocking Euclidean distance matrix
      procedure :: rearray        => swiftest_util_rearray_pl
         !! Clean up the massive body structures to remove discarded bodies and add new bodies
      procedure :: reset_kinship  => swiftest_util_reset_kinship_pl
         !! Resets the kinship status of bodies
      procedure :: set_beg_end    => swiftest_util_set_beg_end_pl
         !! Sets the beginning and ending positions and velocities of planets, and their times
      procedure :: r_at           => swiftest_util_r_at_pl
         !! Positions of the massive bodies at a given time
      procedure :: set_mu         => swiftest_util_set_mu_pl
         !! Method used to construct the vectorized form of the central body mass
      procedure :: set_rhill      => swiftest_util_set_rhill
         !! Calculates the Hill's radii for each body
      procedure :: set_renc_I4B   => swiftest_util_set_renc_I4B
         !! Sets the critical radius for encounter given an inpput integer scale factor
      procedure :: set_renc_DP    => swiftest_util_set_renc_DP
         !! Sets the critical radius for encounter given an input real scale factor
      procedure :: sort           => swiftest_util_sort_pl
         !! Sorts body arrays by a sortable component
      procedure :: rearrange      => swiftest_util_sort_rearrange_pl
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill          => swiftest_util_spill_pl
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
      generic   :: set_renc       => set_renc_I4B, set_renc_DP
   end type swiftest_pl


   type, abstract, extends(swiftest_body) :: swiftest_tp

         !! Superclass that defines the generic elements of a Swiftest test particle
      integer(I4B), dimension(:,:), allocatable :: k_pltp
         !! Index array used to convert flattened the body-body comparison upper triangular matrix
      integer(I8B)                              :: npltp
         !! Number of pl-tp comparisons in the flattened upper triangular matrix
      integer(I4B), dimension(:),   allocatable :: nplenc
         !! number of encounters with planets this time step
      ! Physical properties, for the non-gravitational forces. Allocated only when param%ltp_physical is set; a test particle
      ! with a radius of zero is a point. They never give a test particle mass or gravity, and do not change how it is
      ! treated in close encounters, collisions or discards
      real(DP),     dimension(:),   allocatable :: radius
         !! Radius
      real(DP),     dimension(:),   allocatable :: density
         !! Bulk density, which sets the physical mass 4/3 pi density radius**3 that a force acts on
      real(DP),     dimension(:),   allocatable :: albedo
         !! Bond albedo
      real(DP),     dimension(:),   allocatable :: emissivity
         !! Thermal emissivity
      real(DP),     dimension(:),   allocatable :: rot_k
         !! Yarkovsky efficiency factor (as rot_k of swiftest_pl)
      real(DP),     dimension(:),   allocatable :: gamma
         !! Thermal inertia
      real(DP),     dimension(:),   allocatable :: heat_capacity
         !! Specific heat capacity (as heat_capacity of swiftest_body)
      real(DP),     dimension(:,:), allocatable :: rot
         !! Spin vector (degrees / time unit)
      real(DP),     dimension(:,:), allocatable :: thermal
         !! Thermal state for the Yarkovsky force, as thermal of swiftest_pl
      real(DP),     dimension(:),   allocatable :: tau_a
         !! Migration timescale: the e-folding time of the semimajor axis under the drag -v / (2 tau_a), inward when
         !! positive and outward when negative; zero for none. Allocated only when param%ltp_migration is set

      ! Note to developers: If you add components to this class, add them to the field table in swiftest_body_fields.fypp,
      ! which generates their dealloc and rearrange statements, and update the methods that still traverse the
      ! component list by hand, such as swiftest_util_setup_tp and util_spill_tp
   contains
      ! Test particle-specific concrete methods
      ! These are concrete because they are the same implemenation for all integrators
      procedure :: discard   => swiftest_discard_tp
         !! Check to see if test particles should be discarded based on their positions relative to the massive bodies
      procedure :: accel_int => swiftest_kick_getacch_int_tp
         !! Compute direct cross (third) term heliocentric accelerations of test particles by massive bodies
      procedure :: accel_non_spherical_cb => swiftest_non_spherical_cb_acc_tp
         !! Compute the barycentric accelerations of bodies due to the oblateness of the central body
      procedure :: setup     => swiftest_util_setup_tp
         !! A base constructor that sets the number of bodies and
      procedure :: append    => swiftest_util_append_tp
         !! Appends elements from one structure to another
      procedure :: h2b       => swiftest_util_coord_h2b_tp
         !! Convert test particles from heliocentric to barycentric coordinates (position and velocity)
      procedure :: b2h       => swiftest_util_coord_b2h_tp
         !! Convert test particles from barycentric to heliocentric coordinates (position and velocity)
      procedure :: vb2vh     => swiftest_util_coord_vb2vh_tp
         !! Convert test particles from barycentric to heliocentric coordinates (velocity only)
      procedure :: vh2vb     => swiftest_util_coord_vh2vb_tp
         !! Convert test particles from heliocentric to barycentric coordinates (velocity only)
      procedure :: rh2rb     => swiftest_util_coord_rh2rb_tp
         !! Convert test particles from heliocentric to barycentric coordinates (position only)
      procedure :: dealloc   => swiftest_util_dealloc_tp
         !! Deallocates all allocatable arrays
      procedure :: fill      => swiftest_util_fill_tp
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: rearray   => swiftest_util_rearray_tp
         !! Clean up the test particle structures to remove discarded bodies
      procedure :: set_mu    => swiftest_util_set_mu_tp
         !! Method used to construct the vectorized form of the central body mass
      procedure :: sort      => swiftest_util_sort_tp
         !! Sorts body arrays by a sortable component
      procedure :: rearrange => swiftest_util_sort_rearrange_tp
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill     => swiftest_util_spill_tp
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
   end type swiftest_tp


   !> One entry of the nbody_system's energy, angular momentum, and mass ledger. Each entry belongs to one physical process
   !> that acts outside the conservative N-body problem, such as a non-gravitational force. The entry holds the running total
   !> of the changes that process has made to the nbody_system, recorded as (value after) - (value before), so that
   !> E_now - sum(E) equals the energy the nbody_system would have had without the process, apart from integration error.
   type :: swiftest_ledger_entry
      character(len=NAMELEN)    :: name = ""
         !! Name of the process. Output columns are E_<name>, L_<name>, and GM_<name>
      real(DP)                  :: E    = 0.0_DP
         !! Cumulative change in nbody_system energy due to this process
      real(DP), dimension(NDIM) :: L    = 0.0_DP
         !! Cumulative change in nbody_system angular momentum due to this process
      real(DP)                  :: GM   = 0.0_DP
         !! Cumulative change in nbody_system G*mass due to this process
   end type swiftest_ledger_entry


   !> The acceleration that one ledger process added to the massive bodies at its most recent evaluation. Kick operators use
   !> it to book the work done by the process (swiftest_util_book_ledger_kick_system).
   type :: swiftest_ledger_accel
      integer(I4B)                            :: id    = 0
         !! Ledger entry that this acceleration is booked to
      integer(I4B)                            :: nbody = 0
         !! Number of massive bodies when the acceleration was recorded (0 if it has not been recorded)
      real(DP), dimension(:,:), allocatable   :: ah
         !! Acceleration contributed by the process to each massive body
      logical                                 :: lrate = .false.
         !! The process is booked by the rate below, not by the work of its acceleration: a field whose potential is part
         !! of the energy, so that only its explicit change in time is a source (see swiftest_ext_pert_potential)
      real(DP)                                :: rate  = 0.0_DP
         !! The rate at which the process changes the energy of the system, at the time of the acceleration
   end type swiftest_ledger_accel


   !> The bodies of an external perturber (child) simulation, as seen from the system they perturb: their G*mass and their
   !> positions and velocities relative to the body that stands for that system in the child simulation (the host), at
   !> the start and end of the child's current step. Positions between the two ends are interpolated (cubic Hermite by
   !> default), so the perturbed system can take K = param%ext_pert_nsub steps per step of the child.
   type :: swiftest_ext_pert
      integer(I4B)                          :: npert = 0
         !! Number of perturbers: the child's central body and its massive bodies other than the host
      integer(I4B)                          :: isub = 0
         !! Steps this system has taken in the child's current step (from 0 to param%ext_pert_nsub)
      integer(I4B)                          :: nsub = 1
         !! Steps this system takes in each step of the child (param%ext_pert_nsub)
      real(DP)                              :: tbeg = 0.0_DP
         !! Time at the start of the child's current step
      real(DP)                              :: dt = 0.0_DP
         !! Length of the child's step
      logical                               :: llinear = .false.
         !! Interpolate the positions linearly rather than with a cubic Hermite spline
      integer(I4B), dimension(:), allocatable :: id
         !! Id of each perturber in the child simulation
      real(DP), dimension(:),   allocatable :: Gmass
         !! G*mass of each perturber
      real(DP), dimension(:),   allocatable :: radius
         !! Radius of each perturber
      real(DP), dimension(:),   allocatable :: luminosity
         !! Luminosity of each perturber (0 for one that does not shine)
      real(DP), dimension(:,:), allocatable :: rbeg, vbeg
         !! Position and velocity of each perturber relative to the host at the start of the child's step
      real(DP), dimension(:,:), allocatable :: rend, vend
         !! Position and velocity of each perturber relative to the host at the end of the child's step
   end type swiftest_ext_pert


   !> An add-on: physics that is not part of the orbital integration, such as a ring, and that can run alongside any
   !> integrator. The system holds a list of them and calls each one's hooks at fixed points of the run: after the system
   !> is initialized, before and after the orbital step, when the energy and momentum are computed, when a snapshot
   !> is taken, and when the output is started, written and cut back for a restart. Every hook does nothing by default,
   !> so an add-on overrides only those it needs.
   !>
   !> Output: an add-on writes its own Arrow streams in the run's output directory (output_streams, initialize_output,
   !> dump_output), and may add integer columns to frames.arrows (frame_columns), for example the count and offset of its
   !> rows in a stream that holds several rows per frame. Each stream named by output_streams has a frame_id column, by
   !> which the default prepare_restart_output cuts it back to the frames a restart keeps; an add-on whose streams index
   !> their rows otherwise overrides it. An add-on reads its state back on a restart in its own setup or initialize hook.
   type :: swiftest_addon
   contains
      procedure :: setup            => swiftest_addon_setup
         !! Prepares the add-on as soon as the system is built, before any body is read in
      procedure :: initialize       => swiftest_addon_initialize
         !! Sets up the add-on once the system has been read in
      procedure :: before_orbits    => swiftest_addon_before_orbits
         !! Acts on the system just before its orbital step
      procedure :: after_orbits     => swiftest_addon_after_orbits
         !! Acts on the system just after its orbital step
      procedure :: add_conservation => swiftest_addon_add_conservation
         !! Adds the add-on's own energy, angular momentum and mass to those of the system
      procedure :: prepare_snapshot => swiftest_addon_prepare_snapshot
         !! Brings the add-on's state on the live system up to date before a snapshot of it is taken
      procedure :: generate_collision => swiftest_addon_generate_collision
         !! Resolves a collision in place of the run's collision model, if the add-on takes it
      procedure :: body_counts      => swiftest_addon_body_counts
         !! Names the kinds of body the add-on keeps track of, and counts each, for the run's status line
      procedure :: swarm_bodies     => swiftest_addon_swarm_bodies
         !! Marks the massive bodies the add-on treats as swarms of smaller bodies, and gives the radius of their members
      procedure :: output_streams   => swiftest_addon_output_streams
         !! Names the add-on's output streams that have a frame_id column
      procedure :: frame_columns    => swiftest_addon_frame_columns
         !! Names the integer columns the add-on adds to frames.arrows, and their widths
      procedure :: initialize_output => swiftest_addon_initialize_output
         !! Starts the add-on's output streams on a new run
      procedure :: dump_output      => swiftest_addon_dump_output
         !! Writes the add-on's rows for the buffered frames, and its values of its frames.arrows columns
      procedure :: prepare_restart_output => swiftest_addon_prepare_restart_output
         !! Cuts the add-on's output streams back to the frames a restart keeps
      procedure :: dealloc          => swiftest_addon_dealloc
         !! Deallocates all allocatables
   end type swiftest_addon


   !> One entry in the system's list of add-ons
   type :: swiftest_addon_slot
      class(swiftest_addon), allocatable :: item
         !! The add-on
   end type swiftest_addon_slot


   !> The mean orbits of the annuli toward which the test particles' orbits are damped (see swiftest_damping_update_planes)
   type :: swiftest_tp_damping
      real(DP), dimension(:,:), allocatable :: normal
         !! (NDIM, nbin) Unit normal of each annulus's mean plane: the direction of the summed specific angular momenta of
         !! its test particles, or zero for an annulus with none
      real(DP), dimension(:,:), allocatable :: emean
         !! (NDIM, nbin) Mean eccentricity vector of each annulus's test particles, or zero for an annulus with none
      integer(I4B) :: nsince = 0
         !! Steps since the means were last updated
   end type swiftest_tp_damping


   !> What the status report of a system (swiftest_io_display_run_information) keeps from one frame to the next
   type :: swiftest_status_report
      character(len=NAMELEN), dimension(:), allocatable :: labels
         !! Names of the counts in the last report, which are the table's columns
      integer(I8B),           dimension(:), allocatable :: counts
         !! The counts in the last report
      integer(I4B) :: nrows = 0
         !! Table rows written since the last header
      real(DP)     :: wall_steps = 0.0_DP
         !! Wall time spent on the steps reported so far
      integer(I8B) :: nsteps = 0_I8B
         !! Number of steps reported so far
      real(DP)     :: t_shown = 0.0_DP
         !! Time of the last frame reported
      logical      :: lshown = .false.
         !! A frame has been reported
   end type swiftest_status_report


   !> An abstract class for a basic Swiftest nbody system
   type, abstract, extends(base_nbody_system) :: swiftest_nbody_system
         !! This superclass contains a minimial nbody_system of a set of test particles (tp), massive bodies (pl), and a central
         !! body (cb).
      class(swiftest_cb),         allocatable :: cb
         !! Central body data structure
      class(swiftest_pl),         allocatable :: pl
         !! Massive body data structure
      class(swiftest_tp),         allocatable :: tp
         !! Test particle data structure
      class(swiftest_tp),         allocatable :: tp_discards
         !! Discarded test particle data structure
      class(swiftest_pl),         allocatable :: pl_discards
         !! Discarded massive body particle data structure
      class(swiftest_pl),         allocatable :: pl_adds
         !! List of added bodies in mergers or collisions
      class(swiftest_tp),         allocatable :: tp_adds
         !! List of added bodies in mergers or collisions
      class(encounter_list),      allocatable :: pltp_encounter
         !! List of massive body-test particle encounters in a single step
      class(encounter_list),      allocatable :: plpl_encounter
         !! List of massive body-massive body encounters in a single step
      class(collision_list_plpl), allocatable :: plpl_collision
         !! List of massive body-massive body collisions in a single step
      class(collision_list_pltp), allocatable :: pltp_collision
         !! List of massive body-test particle collisions in a single step
      class(collision_basic),     allocatable :: collider
         !! Collision system object
      class(encounter_storage),   allocatable :: encounter_history
         !! Stores encounter history for later retrieval and saving to file
      class(collision_storage),   allocatable :: collision_history
         !! Stores encounter history for later retrieval and saving to file
      type(swiftest_addon_slot), dimension(:), allocatable :: addons
         !! The add-ons that run alongside the integrator
      type(swiftest_status_report)    :: status_report
      type(swiftest_tp_damping)       :: tp_damping
         !! Mean planes and eccentricity vectors of the annuli for the damping of the test particles (param%ltp_damping)
         !! What the status report keeps from one frame to the next
      type(swiftest_body_registry)    :: body_registry
         !! Persistent particle genealogy and static parameter registry for normalized v2 output
      integer(I4B)                    :: maxid = 0
         !! The current maximum particle id number
      real(DP)                        :: t = -1.0_DP
         !! Integration current time
      real(DP)                        :: pending_spin_dt = 0.0_DP
         !! Unapplied end-of-step spin half-kick. Always zero in a snapshot.
      real(DP)                        :: GMtot = 0.0_DP
         !! Total nbody_system mass - used for barycentric coordinate conversion
      real(DP)                        :: ke_orbit = 0.0_DP
         !! nbody_system orbital kinetic energy
      real(DP)                        :: ke_rot = 0.0_DP
         !! nbody_system rotational kinetic energy
      real(DP)                        :: pe = 0.0_DP
         !! nbody_system potential energy
      real(DP)                        :: pe_pairs = 0.0_DP
         !! The part of pe from pairs of massive bodies, without the central body and oblateness terms. A discard changes it only
         !! by the pairs that include a discarded body, since the distances between the other bodies stay the same
      real(DP)                        :: be = 0.0_DP
         !! nbody_system binding energy of all bodies
      real(DP)                        :: te = 0.0_DP
         !! nbody_system total energy
      real(DP)                        :: oblpot = 0.0_DP
         !! nbody_system potential energy due to oblateness of the central body
      real(DP)                        :: pe_ext = 0.0_DP
         !! Potential energy in the field of the external perturbers (swiftest_ext_pert_potential). It is part of te but
         !! not of pe, which is the system's own
      real(DP)                        :: dE_modeled = 0.0_DP
         !! Change of the energy since the start made by the modeled sources and sinks (collisions, untracked losses, the
         !! ledger processes and the central body's binding energy), as of the last conservation report
      real(DP)                        :: dE_numerical = 0.0_DP
         !! Change of the total energy since the start that the modeled sources and sinks do not account for: the numerical
         !! error, as of the last conservation report. Computed from te, which leaves out the central body's large spin
         !! energy at the start, so it is as precise as the energies of the bodies' motion are
      real(DP), dimension(NDIM)       :: L_orbit = 0.0_DP
         !! nbody_system orbital angular momentum vector
      real(DP), dimension(NDIM)       :: L_rot = 0.0_DP
         !! nbody_system rotational angular momentum vector
      real(DP), dimension(NDIM)       :: L_total = 0.0_DP
         !! nbody_system angular momentum vector
      real(DP)                        :: ke_orbit_orig = 0.0_DP
         !! Initial orbital kinetic energy
      real(DP)                        :: ke_rot_orig = 0.0_DP
         !! Initial rotational kinetic energy
      real(DP)                        :: pe_orig = 0.0_DP
         !! Initial potential energy
      real(DP)                        :: be_orig = 0.0_DP
         !! Initial gravitational binding energy
      real(DP)                        :: te_orig = 0.0_DP
         !! Initial total energy (sum of all sources of energy tracked)
      real(DP)                        :: be_cb   = 0.0_DP
         !! Binding energy of central body (usually orders of magnitude larger than the rest of the system, and therefore tracked
         !! seperately)
      real(DP)                        :: dbe_cb  = 0.0_DP
         !! Change in the binding energy of the central body since the start, computed from cb%dGM and cb%dR without the
         !! round-off of a difference between two large numbers
      real(DP)                        :: ke_rot_cb0 = 0.0_DP
         !! Spin energy of the central body at the start, |cb%L0|**2 / (2 I0). Like be_cb it is usually orders of magnitude
         !! larger than the energy of the rest of the system, so ke_rot and te leave it out and hold only its change since
         !! the start (from cb%dL, cb%dGM and cb%dR). The conservation output adds it back to KE_rot and TE
      real(DP)                        :: E_orbit_orig = 0.0_DP
         !! Initial orbital energy
      real(DP)                        :: GMtot_orig = 0.0_DP
         !! Initial nbody_system mass
      integer(I4B), dimension(:), allocatable :: rng_state
         !! The state of the random number generator when a snapshot was taken (snapshots only), so that a run restarted
         !! from that frame draws the same numbers
      logical                         :: lfirstkick_state = .true.
         !! param%lfirstkick when a snapshot was taken (snapshots only)
      logical                         :: lfirstenergy_state = .true.
         !! param%lfirstenergy when a snapshot was taken (snapshots only)
      real(DP)                        :: GMbodies = 0.0_DP
         !! Mass of everything in the nbody_system except the central body's initial mass: massive bodies, ring and seeds
         !! (ringmoons), and the mass the central body has gained since the start (cb%dGM). The central body is usually
         !! many orders of magnitude more massive than the rest, so a balance on the total would hide every leak of the
         !! other bodies' mass in its round-off
      real(DP)                        :: GMbodies_orig = 0.0_DP
         !! Initial value of GMbodies, plus escaped and ledger mass (the baseline for Mtot_error)
      real(DP), dimension(NDIM)       :: L_total_orig = 0.0_DP
         !! Initial total angular momentum vector
      real(DP), dimension(NDIM)       :: L_orbit_orig = 0.0_DP
         !! Initial orbital angular momentum
      real(DP), dimension(NDIM)       :: L_rot_orig = 0.0_DP
         !! Initial rotational angular momentum vector
      real(DP), dimension(NDIM)       :: L_escape = 0.0_DP
         !! Angular momentum of bodies that escaped the nbody_system (used for bookeeping)
      real(DP)                        :: GMescape = 0.0_DP
         !! Mass of bodies that escaped the nbody_system (used for bookeeping)
      real(DP)                        :: E_collisions = 0.0_DP
         !! Energy lost from nbody_system due to collisions
      real(DP)                        :: E_untracked = 0.0_DP
         !! Energy gained from nbody_system due to escaped bodies
      type(swiftest_ledger_entry), dimension(:), allocatable :: ledger
         !! Energy, angular momentum, and mass changes made by processes outside the conservative N-body problem, one entry
         !! per process. Entries are registered during initialization (register_ledger_entries), before the output
         !! schema is built and before restart values are read
      type(swiftest_ledger_accel), dimension(:), allocatable :: ledger_accel
         !! Most recent acceleration of each process booked through a kick operator
      real(DP), dimension(:,:), allocatable :: ah_saved
         !! Work array that holds the other accelerations while a ledger process computes its own
      integer(I4B) :: ledger_id_yarkovsky = 0
         !! Cached ledger index of "yarkovsky" (0 until first looked up), so the step does not search names
      real(DP), allocatable :: facet_state(:)
         !! Time step defining the depth grid, then temperatures in input face order, for each conductive mesh
      real(DP) :: facet_time = 0.0_DP
         !! Time to which those temperatures were last advanced
      real(DP), dimension(:), allocatable :: facet_key
         !! All that the last evaluation of the photon forces on the meshes depended on, while the temperatures have not
         !! changed since. The kick that ends a step and the one that starts the next are the same evaluation
      real(DP), dimension(:,:), allocatable :: facet_acc
         !! Accelerations of the bodies from that evaluation (NDIM, 0:npl)
      real(DP), dimension(:,:), allocatable :: facet_torque
         !! Torques on the bodies from that evaluation (NDIM, 0:npl)
      real(DP) :: thermal_t = -huge(1.0_DP)
         !! Time to which the thermal states of the bodies were last advanced (none until it is set)
      integer(I4B) :: ledger_id_user_force = 0
         !! Cached ledger index of "user_force"
      integer(I4B) :: ledger_id_radiation = 0
         !! Cached ledger index of "radiation"
      integer(I4B) :: ledger_id_yorp = 0
         !! Cached ledger index of "yorp"
      integer(I4B) :: ledger_id_tides = 0
         !! Cached ledger index of "tides"
      integer(I4B) :: ledger_id_spin_precession = 0
         !! Cached ledger index of "spin_precession"
      integer(I4B), dimension(:), allocatable :: yorp_table_of_id
         !! YORP table of each body id (0: none, -1: not looked up yet), filled as the spin step meets each body
      type(swiftest_figure), dimension(:), allocatable :: figures
         !! Spherical harmonic fields of the massive bodies with an attitude that have one (#291)
      integer(I4B), dimension(:), allocatable :: figure_of_id
         !! Index in figures of each body id (0: none)
      integer(I4B) :: figure_cb = 0
         !! Index in figures of the figure of the central body, the entry of id 0, if it responds (0: none)
      type(swiftest_shape), dimension(:), allocatable :: shapes
         !! Shapes of the bodies that have one, for collision detection (COLLISION_GEOMETRY)
      integer(I4B), dimension(:), allocatable :: shape_of_id
         !! Index in shapes of each body id, from 0 for the central body (0: none)
      logical :: lshape_collisions = .false.
         !! Some body's shape stands in for its sphere in collision detection
      integer(I4B) :: ishape_gravity = 0
         !! Index in shapes of the central body's shape when its mesh gives the gravity near it (0: none)
      logical :: lrotation_in_orbits = .false.
         !! The orbital step integrates the rotation of the bodies with an attitude and the response of the figures with the
         !! orbits (IAS15, see swiftest_rotation_ode_rates), so the kicks and drifts of the rotation that bracket it in
         !! swiftest_step_system are left out
      integer(I4B), dimension(:), allocatable :: rot_ode_offset
         !! Offset of the rotation of each body (0: the central body) in the vector that such an integrator integrates
         !! (swiftest_rotation_ode_layout), -1 for none
      integer(I4B) :: rot_ode_n = 0
         !! Length of that vector
      integer(I4B), dimension(:), allocatable :: rot_ode_modes
         !! Offset in that vector of each relaxation mode of the figures that respond, whose six components are a group
      type(swiftest_ext_pert), allocatable :: ext_pert
         !! Tidal field of an external perturber simulation (param%lext_pert)
      integer(I4B) :: ledger_id_ext_pert = 0
         !! Cached ledger index of "external_perturbers"
      logical :: lext_pert_spin_in_orbits = .false.
         !! The orbital step itself applies the perturbers' torque on the central body's spin (T+U and IAS15), so the spin
         !! steps that bracket it leave it out (see swiftest_ext_pert_spin_cb)

      ! Energy, momentum, and mass errors (used in error reporting)
      real(DP)                        :: ke_orbit_error    = 0.0_DP
      real(DP)                        :: ke_rot_error     = 0.0_DP
      real(DP)                        :: pe_error          = 0.0_DP
      real(DP)                        :: be_error          = 0.0_DP
      real(DP)                        :: E_orbit_error     = 0.0_DP
      real(DP)                        :: Ecoll_error       = 0.0_DP
      real(DP)                        :: E_untracked_error = 0.0_DP
      real(DP)                        :: te_error          = 0.0_DP
         !! Numerical (integration) error of the energy, relative to |E0|: the change of the total energy that no modeled
         !! process accounts for
      real(DP)                        :: E_model_error     = 0.0_DP
         !! Change of the energy made by the modeled sources and sinks (collisions, untracked losses, the ledger processes
         !! and the central body's binding energy), relative to |E0|. The total energy has changed by
         !! (te_error + E_model_error) |E0|
      real(DP)                        :: L_orbit_error     = 0.0_DP
      real(DP)                        :: L_rot_error      = 0.0_DP
      real(DP)                        :: L_escape_error    = 0.0_DP
      real(DP)                        :: L_total_error     = 0.0_DP
      real(DP)                        :: Mtot_error        = 0.0_DP
      real(DP)                        :: Mescape_error     = 0.0_DP

      logical                         :: lfirst_io   = .true.
         !! Flag to indicate that this is the first time to write to a file
      logical                         :: lfirst_peri = .true.
         !! Flag to indicate that this is the first pericenter passage
   contains
      !> Each integrator has its own orbital step. The step of the system wraps it in what every integrator shares, so
      !> that none of them has to repeat it (or can leave it out).
      procedure(abstract_step_orbits), deferred :: step_orbits
         !! Advance the orbits by one step (the integrator's own method)
      procedure, non_overridable  :: step => swiftest_step_system
         !! Advance the system by one step: spins, tides, the central body's rotation phase, the orbits and the time
      procedure :: fast_steps => swiftest_step_fast_none
         !! Take many steps of a small system at once, where the integrator has a fast path for it (none by default)

      ! Concrete classes that are common to the basic integrator (only test particles considered for discard)
      procedure :: discard                 => swiftest_discard_system
         !! Perform a discard step on the nbody_system
      procedure :: compact_output          => swiftest_io_compact_output
         !! Prints out out terminal output when display_style is set to COMPACT
      procedure :: conservation_report     => swiftest_io_conservation_report
         !! Compute energy and momentum and print out the change with time
      procedure :: display_run_information => swiftest_io_display_run_information
         !! Displays helpful information about the run
      procedure :: dump                    => swiftest_io_dump_system
         !! Dump the state of the nbody_system to a file
      procedure :: frame_taken             => swiftest_util_frame_taken_system
         !! Called as each output frame is taken: a run can restart from any frame, so an integrator that carries state
         !! between steps which a restart cannot know (IAS15) discards it here
      procedure :: get_t0_values           => swiftest_io_get_t0_values_system
         !! Reads initial (t0) conservation reference values on restart
      procedure :: read_in                 => swiftest_io_read_in_system
         !! Reads the initial conditions for an nbody system
      procedure :: obl_pot                 => swiftest_obl_pot_system
         !! Compute the contribution to the total gravitational potential due solely to the oblateness of the central body
      procedure :: dealloc                 => swiftest_util_dealloc_system
         !! Deallocates all allocatables and resets all values to defaults. Acts as a base for a finalizer
      procedure :: get_energy_and_momentum => swiftest_util_get_energy_and_momentum_system
         !! Calculates the total nbody_system energy and momentum
      procedure :: accel_total             => swiftest_kick_accel_total_system
         !! Total acceleration of every body at a given time, from the bodies' current positions and velocities
      procedure :: accel_velocity          => swiftest_kick_accel_velocity_system
         !! Adds the accelerations that depend on the bodies' velocities (general relativity and the Yarkovsky force)
      procedure :: get_idvals              => swiftest_util_get_idvalues_system
         !! Returns an array of all id values in use in the nbody_system
      procedure :: rescale                 => swiftest_util_rescale_system
         !! Rescales the nbody_system into a new set of units
      procedure :: initialize              => swiftest_util_setup_initialize_system
         !! Initialize the nbody_system from input files
      procedure :: initialize_addons       => swiftest_addon_initialize_system
         !! Sets up each add-on once the system has been initialized
      procedure :: append_addon            => swiftest_addon_append_system
         !! Adds an add-on after those the system already has
      procedure :: get_swarm_bodies        => swiftest_addon_swarm_bodies_system
         !! Gathers from every add-on the massive bodies that are swarms of smaller bodies, and their members' radius
      procedure :: init_particle_info      => swiftest_util_setup_initialize_particle_info_system
         !! Initialize the nbody_system from input files
      procedure :: set_msys                => swiftest_util_set_msys
         !! Sets the value of msys from the masses of nbody_system bodies.
      procedure :: validate_ids            => swiftest_util_valid_id_system
         !! Validate the numerical ids passed to the nbody_system and save the maximum value
      procedure :: record_cb               => swiftest_util_record_cb_system
         !! Upserts central body metadata into body_registry
      procedure :: record_pl               => swiftest_util_record_pl_system
         !! Upserts massive body metadata and static parameters into body_registry
      procedure :: record_tp               => swiftest_util_record_tp_system
         !! Upserts test particle metadata into body_registry
      procedure :: mark_state_changed      => swiftest_util_mark_state_changed_system
      procedure :: figure_index            => swiftest_figure_index
         !! Index in figures of a body's spherical harmonic field
      procedure :: figure_principal        => swiftest_figure_principal
         !! Quaternion of a body's principal frame in its body frame
         !! Tells the integrator that an operator outside its step changed the heliocentric state of the bodies
      procedure :: register_ledger_entries => swiftest_util_register_ledger_entries_system
         !! Registers the ledger entries of every process active in this run. Extended integrators override it to add or
         !! leave out their own
      procedure :: register_force_ledger_entries => swiftest_util_register_force_ledger_entries_system
         !! Registers the ledger entries of the non-gravitational forces active in this run
      procedure :: register_ledger         => swiftest_util_register_ledger_system
         !! Returns the index of the ledger entry with a given name, creating it if needed
      procedure :: get_ledger_id           => swiftest_util_get_ledger_id_system
         !! Returns the index of the ledger entry with a given name, or 0 if there is none
      procedure :: book_ledger             => swiftest_util_book_ledger_system
         !! Adds a change in energy, angular momentum, and/or mass to one ledger entry
      procedure :: get_ledger_totals       => swiftest_util_get_ledger_totals_system
         !! Sums the energy, angular momentum, and mass changes over all ledger entries
      procedure :: begin_ledger_accel      => swiftest_util_begin_ledger_accel_system
         !! Sets aside the massive body accelerations so that a ledger process can compute its own on its own
      procedure :: end_ledger_accel        => swiftest_util_end_ledger_accel_system
         !! Records the acceleration of a ledger process and restores the total acceleration
      procedure :: store_ledger_accel      => swiftest_util_store_ledger_accel_system
         !! Records the acceleration of a ledger process, for the next kick to book
      procedure :: set_ledger_rate         => swiftest_util_set_ledger_rate_system
         !! Books a recorded ledger process by a rate of change of energy instead of the work of its acceleration
      procedure :: book_ledger_kick        => swiftest_util_book_ledger_kick_system
         !! Books the work and torque of each recorded ledger acceleration over one velocity kick
      procedure :: generate_collision      => swiftest_util_generate_collision_system
         !! Resolves one consolidated collision with the collision model. Extended integrators override it to treat some
         !! collisions their own way
#ifdef COARRAY
      procedure :: coarray_collect         => swiftest_coarray_collect_system
         !! Collects all the test particles from other images into the image #1 test particle system
      procedure :: coarray_distribute      => swiftest_coarray_distribute_system
         !! Distributes test particles from image #1 out to all images.
      procedure :: coarray_balance         => swiftest_coarray_balance_system
         !! Checks whether or not the test particle coarrays need to be rebalanced.
#endif
   end type swiftest_nbody_system


   !> An external perturber (child) simulation that the driver steps alongside the system it perturbs. It is an ordinary
   !> Swiftest simulation in a directory of its own, read, stepped, logged and written from inside that directory.
   type :: swiftest_ext_pert_child
      type(swiftest_ext_pert_child), allocatable :: outer
         !! Next coarser simulation, if present
      integer(I4B) :: nouter = 0
         !! Number of levels beyond this child, for unique inherited perturber ids
      integer(I8B) :: inherited_frame = huge(0_I8B)
         !! Next frame required in the driving system by a finer level (in driving steps)
      logical :: multi_image = .false.
         !! Every image integrates the chain, but only image one writes it
      class(swiftest_nbody_system), allocatable :: nbody_system
         !! The child's nbody system
      type(swiftest_parameters)                 :: param
         !! The child's run configuration parameters
      class(swiftest_storage),      allocatable :: system_history
         !! The child's output history between dumps
      character(len=:),             allocatable :: dir
         !! Directory of the child simulation, relative to the run directory
      character(len=:),             allocatable :: home
         !! The run directory (the working directory of the parent)
      integer(I8B)                              :: iloop_frame = -1
         !! The child's step count (param%iloop) at its latest output frame
      type(walltimer)                           :: timer
         !! Wall time of the child's steps, for its status report
      logical                                   :: lstepped = .false.
         !! The child has taken a step since its last status report
      integer(I4B)                              :: echo_unit = -1
         !! Unit of the terminal of the run that drives it, where its status is shown too when that run uses the CLASSIC
         !! display style (-1 when it is not)
   end type swiftest_ext_pert_child


   abstract interface

      subroutine abstract_accel(self, nbody_system, param, t)
         import swiftest_body, swiftest_nbody_system, swiftest_parameters, DP
         implicit none
         class(swiftest_body),         intent(inout) :: self
            !! Swiftest body data structure
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations. The state of the rest of the system at t is looked up by it (see
            !! swiftest_util_r_at_pl and swiftest_drift_cb_rotphase_at)
      end subroutine abstract_accel

      subroutine abstract_discard_body(self, nbody_system, param)
         import swiftest_body, swiftest_nbody_system, swiftest_parameters
         implicit none
         class(swiftest_body),              intent(inout) :: self
            !! Swiftest body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
      end subroutine abstract_discard_body

      subroutine abstract_kick_body(self, nbody_system, param, t, dt, lbeg)
         import swiftest_body, swiftest_nbody_system, swiftest_parameters, DP
         implicit none
         class(swiftest_body),              intent(inout) :: self
            !! Swiftest generic body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system objec
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                          intent(in)    :: t
            !! Current time
         real(DP),                          intent(in)    :: dt
            !! Stepsize
         logical,                           intent(in)    :: lbeg
            !! Logical flag indicating whether this is the beginning of the half step or not.
      end subroutine abstract_kick_body

      subroutine abstract_set_mu(self, cb)
         import swiftest_body, swiftest_cb
         implicit none
         class(swiftest_body), intent(inout) :: self
            !! Swiftest body object
         class(swiftest_cb),   intent(inout) :: cb
            !! Swiftest central body object
      end subroutine abstract_set_mu

      subroutine abstract_step_body(self, nbody_system, param, t, dt)
         import DP, swiftest_body, swiftest_nbody_system, swiftest_parameters
         implicit none
         class(swiftest_body),         intent(inout) :: self
            !! Swiftest body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody_system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Simulation time
         real(DP),                     intent(in)    :: dt
            !! Current stepsize
      end subroutine abstract_step_body

      subroutine abstract_step_orbits(self, param, t, dt)
         import DP, swiftest_nbody_system, swiftest_parameters
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody_system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                          intent(in)    :: t
            !! Simulation time
         real(DP),                          intent(in)    :: dt
            !! Current stepsize
      end subroutine abstract_step_orbits
   end interface

   interface
      module subroutine swiftest_parts(nbody_system, sys, cb, pl, tp)
         implicit none
         class(base_nbody_system), target, intent(inout) :: nbody_system
            !! The system, of any type
         class(swiftest_nbody_system), pointer, optional, intent(out) :: sys
            !! The system, as its own type
         class(swiftest_cb),           pointer, optional, intent(out) :: cb
            !! The central body
         class(swiftest_pl),           pointer, optional, intent(out) :: pl
            !! The massive bodies
         class(swiftest_tp),           pointer, optional, intent(out) :: tp
            !! The test particles
      end subroutine swiftest_parts
   end interface

   interface
      module subroutine swiftest_discard_pl(self, nbody_system, param)
         implicit none
         class(swiftest_pl),           intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameter
      end subroutine swiftest_discard_pl

      module subroutine swiftest_discard_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody_system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_discard_system

      module subroutine swiftest_discard_tp(self, nbody_system, param)
         implicit none
         class(swiftest_tp),           intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_discard_tp

      module subroutine swiftest_discard_cb_impact_body(body, nbody_system, param, i)
         implicit none
         class(swiftest_body),         intent(inout) :: body
            !! Swiftest body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         integer(I4B),                 intent(in)    :: i
            !! Index of the body that hit the central body
      end subroutine swiftest_discard_cb_impact_body

      module subroutine swiftest_drift_all(mu, x, v, n, param, dt, lmask, iflag)
         implicit none
         real(DP), dimension(:),     intent(in)    :: mu
            !! Vector of gravitational constants
         real(DP), dimension(:,:),   intent(inout) :: x, v
            !! Position and velocity vectors
         integer(I4B),               intent(in)    :: n
            !! number of bodies
         class(swiftest_parameters),     intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: dt
            !! Stepsize
         logical, dimension(:),      intent(in)    :: lmask
            !! Logical mask of size self%nbody that determines which bodies to drift.
         integer(I4B), dimension(:), intent(out)   :: iflag
            !! Vector of error flags. 0 means no problem
      end subroutine swiftest_drift_all

      module subroutine swiftest_drift_body(self, nbody_system, param, dt)
         implicit none
         class(swiftest_body),              intent(inout) :: self
            !! Swiftest particle data structure
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                          intent(in)    :: dt
            !! Stepsize
      end subroutine swiftest_drift_body

      module subroutine swiftest_drift_body_kepler(self, nbody_system, param, dt, ldemocratic)
         implicit none
         class(swiftest_body),         intent(inout) :: self
            !! Swiftest body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
         logical,                      intent(in)    :: ldemocratic
            !! Drift in democratic heliocentric coordinates (rh, vb about the central body's G*mass) instead of
            !! heliocentric ones (rh, vh about each body's mu)
      end subroutine swiftest_drift_body_kepler

      module subroutine swiftest_drift_discard_errors(self, nbody_system, iflag)
         implicit none
         class(swiftest_body),         intent(inout) :: self
            !! Swiftest body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         integer(I4B), dimension(:),   intent(in)    :: iflag
            !! Kepler solver error flag of each body (nonzero = failed)
      end subroutine swiftest_drift_discard_errors

      pure elemental module subroutine swiftest_drift_one(mu, rx, ry, rz, vx, vy, vz, dt, iflag)
         !$omp declare simd(swiftest_drift_one)
         implicit none
         real(DP),     value, intent(in)    :: mu
            !! G * (Mcb + m), G = gravitational constant, Mcb = mass of central body, m = mass of body to drift
         real(DP),            intent(inout) :: rx, ry, rz, vx, vy, vz
            !! Position and velocity of body to drift
         real(DP),     value, intent(in)    :: dt
            !! Step size (any sign)
         integer(I4B),        intent(out)   :: iflag
            !! Error status (0 = OK, nonzero = ERROR)
      end subroutine swiftest_drift_one


      module subroutine swiftest_drift_kepler_vec(n, mu, rx, ry, rz, vx, vy, vz, dt, iflag)
         implicit none
         integer(I4B),               intent(in)    :: n
            !! Number of bodies
         real(DP),     dimension(:), contiguous, intent(in)    :: mu
            !! G * (Mcb + m) of each body
         real(DP),     dimension(:), contiguous, intent(inout) :: rx, ry, rz, vx, vy, vz
            !! Positions and velocities of the bodies
         real(DP),     dimension(:), contiguous, intent(in)    :: dt
            !! Step of each body (any sign)
         integer(I4B), dimension(:), contiguous, intent(out)   :: iflag
            !! Error status of each body (0 = OK, nonzero = ERROR)
      end subroutine swiftest_drift_kepler_vec

      module subroutine swiftest_drift_cb_rotphase_update(self, param, t, dt)
         implicit none
         class(swiftest_cb),           intent(inout) :: self
            !! Swiftest central body data structure
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine

      module function swiftest_drift_cb_rotphase_at(self, t) result(phase)
         implicit none
         class(swiftest_cb), intent(in) :: self
            !! Swiftest central body data structure
         real(DP),           intent(in) :: t
            !! Time
         real(DP)                       :: phase
            !! Rotation phase (degrees)
      end function swiftest_drift_cb_rotphase_at

      module function swiftest_drift_cb_phase_twist(self) result(twist)
         implicit none
         class(swiftest_cb), intent(in) :: self
            !! Swiftest central body data structure
         real(DP)                       :: twist
            !! Change in the rotation phase (degrees)
      end function swiftest_drift_cb_phase_twist

      module subroutine swiftest_drift_cb_rotphase_commit(self)
         implicit none
         class(swiftest_cb), intent(inout) :: self
            !! Swiftest central body data structure
      end subroutine swiftest_drift_cb_rotphase_commit

      pure module function swiftest_drift_equator_node(s) result(n)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: s
            !! Spin axis (unit vector)
         real(DP), dimension(NDIM)             :: n
            !! Unit vector along the node of the equator on the reference plane
      end function swiftest_drift_equator_node

      module subroutine swiftest_driver(integrator, param_file_name, display_style)
         implicit none
         character(len=:), intent(in), allocatable :: integrator
            !! Symbolic code of the requested integrator
         character(len=:), intent(in), allocatable :: param_file_name
            !! Name of the input parameters file
         character(len=:), intent(in), allocatable :: display_style
            !! {"PROGRESS", "CLASSIC", "QUIET", "COMPACT"}).
            !! Default is "PROGRESS"
      end subroutine swiftest_driver

      pure module subroutine swiftest_gr_kick_getaccb_ns_body(self, nbody_system, param)
         implicit none
         class(swiftest_body),              intent(inout) :: self
            !! Swiftest generic body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_gr_kick_getaccb_ns_body

      pure module subroutine swiftest_gr_kick_getacch(mu, x, lmask, n, inv_c2, agr)
         implicit none
         real(DP), dimension(:),     intent(in)  :: mu
            !! Gravitational constant
         real(DP), dimension(:,:),   intent(in)  :: x
            !! Position vectors
         logical,  dimension(:),     intent(in)  :: lmask
            !! Logical mask indicating which bodies to compute
         integer(I4B),               intent(in)  :: n
            !! Total number of bodies
         real(DP),                   intent(in)  :: inv_c2
            !! Inverse speed of light squared: 1 / c**2
         real(DP), dimension(NDIM, n), intent(out) :: agr
            !! Accelerations
      end subroutine swiftest_gr_kick_getacch

      pure module subroutine swiftest_gr_kick_getacch_body(self, param)
         implicit none
         class(swiftest_body),       intent(inout) :: self
            !! Swiftest body object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_gr_kick_getacch_body

      pure module subroutine swiftest_gr_p4_all(n, lmask, r, v, inv_c2, dt)
         implicit none
         integer(I4B),             intent(in)    :: n
            !! Number of bodies
         logical,  dimension(:),   intent(in)    :: lmask
            !! Logical mask of the bodies to kick
         real(DP), dimension(:,:), intent(inout) :: r
            !! Position vectors
         real(DP), dimension(:,:), intent(in)    :: v
            !! Velocity vectors
         real(DP),                 intent(in)    :: inv_c2
            !! One over speed of light squared (1/c**2)
         real(DP),                 intent(in)    :: dt
            !! Step size
      end subroutine swiftest_gr_p4_all

      pure elemental module subroutine swiftest_gr_p4_pos_kick(inv_c2, rx, ry, rz, vx, vy, vz, dt)
         implicit none
         real(DP),  intent(in)    :: inv_c2
            !! One over speed of light squared (1/c**2)
         real(DP),  intent(inout) :: rx, ry, rz
            !! Position vector
         real(DP),  intent(in)    :: vx, vy, vz
            !! Velocity vector
         real(DP),  intent(in)    :: dt
            !! Step size
      end subroutine swiftest_gr_p4_pos_kick

      pure module subroutine swiftest_gr_pseudovel2vel(param, mu, rh, pv, vh)
         implicit none
         class(swiftest_parameters), intent(in)  :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)  :: mu
            !! G * (Mcb + m), G = gravitational constant, Mcb = mass of central body, m = mass of body
         real(DP), dimension(:),     intent(in)  :: rh
            !! Swiftestcentric position vector
         real(DP), dimension(:),     intent(in)  :: pv
            !! Pseudovelocity velocity vector - see Saha & Tremain (1994), eq. (32)
         real(DP), dimension(:),     intent(out) :: vh
            !! Swiftestcentric velocity vector
      end subroutine swiftest_gr_pseudovel2vel

      pure module subroutine swiftest_gr_vel2pseudovel(param, mu, rh, vh, pv)
         implicit none
         class(swiftest_parameters), intent(in)  :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)  :: mu
            !! G * (Mcb + m), G = gravitational constant, Mcb = mass of central body, m = mass of body
         real(DP), dimension(:),     intent(in)  :: rh
            !! Swiftestcentric position vector
         real(DP), dimension(:),     intent(in)  :: vh
            !! Swiftestcentric velocity vector
         real(DP), dimension(:),     intent(out) :: pv
            !! Pseudovelocity vector - see Saha & Tremain (1994), eq. (32)
      end subroutine swiftest_gr_vel2pseudovel

      pure module subroutine swiftest_gr_vh2pv_body(self, param)
         implicit none
         class(swiftest_body),       intent(inout) :: self
            !! Swiftest particle object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_gr_vh2pv_body

      module subroutine swiftest_io_check_backward(param, unit)
         implicit none
         class(swiftest_parameters), intent(in) :: param
            !! Current run configuration parameters
         integer(I4B),               intent(in) :: unit
            !! Unit to write the error to
      end subroutine swiftest_io_check_backward

      module subroutine swiftest_io_compact_output(self, param, timer)
         implicit none
         class(swiftest_nbody_system), target, intent(in) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(in) :: param
            !! Input colleciton of user-defined parameters
         class(*),                          intent(in) :: timer
            !! Object used for computing elapsed wall time
      end subroutine swiftest_io_compact_output

      module subroutine swiftest_io_conservation_report(self, param, lterminal)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Input colleciton of user-defined parameters
         logical,                           intent(in)    :: lterminal
            !! Indicates whether to output information to the terminal screen
      end subroutine swiftest_io_conservation_report

      module subroutine swiftest_io_display_run_information(self, param, integration_timer, phase, echo_unit, echo_title)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         type(walltimer),              intent(inout) :: integration_timer
            !! Object used for computing elapsed wall time
         character(len=*), optional,   intent(in)    :: phase
            !! One of "first" or "last"
         integer(I4B),     optional,   intent(in)    :: echo_unit
            !! A unit where the report of each frame is also written, as a block
         character(len=*), optional,   intent(in)    :: echo_title
            !! Name of the simulation, at the start of each block written to echo_unit
      end subroutine swiftest_io_display_run_information

      module subroutine swiftest_io_dump_param(self, param_file_name)
         implicit none
         class(swiftest_parameters), intent(in)    :: self
            !! Output collection of parameters
         character(len=*),          intent(in)    :: param_file_name
            !! Parameter input file name (i.e. param.in)
      end subroutine swiftest_io_dump_param

      module subroutine swiftest_io_dump_system(self, param, system_history)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody_system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         class(swiftest_storage),      intent(inout) :: system_history
            !! Stores the system history between output dumps
      end subroutine swiftest_io_dump_system

      module subroutine swiftest_io_dump_storage(self, param)
         implicit none
         class(swiftest_storage), intent(inout) :: self
            !! Swiftest simulation history storage object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_io_dump_storage

      module subroutine swiftest_io_get_args(integrator, param_file_name, display_style, from_cli)
         implicit none
         character(len=:), allocatable, intent(inout) :: integrator
            !! Symbolic code of the requested integrator
         character(len=:), allocatable, intent(inout) :: param_file_name
            !! Name of the input parameters file
         character(len=:), allocatable, intent(inout) :: display_style
            !! {"PROGRESS", "CLASSIC", "QUIET", "COMPACT"}.
            !! Default is "PROGRESS"
         logical,                       intent(in)    :: from_cli
            !! If true, get command-line arguments. Otherwise, use the values of the input variables
      end subroutine swiftest_io_get_args

      module function swiftest_io_get_token(buffer, ifirst, ilast, ierr) result(token)
         implicit none
         character(len=*), intent(in)    :: buffer
            !! Input string buffer
         integer(I4B),     intent(inout) :: ifirst
            !! Index of the buffer at which to start the search for a token
         integer(I4B),     intent(out)   :: ilast
            !! Index of the buffer at the end of the returned token
         integer(I4B),     intent(out)   :: ierr
            !! Error code
         character(len=:), allocatable   :: token
            !! Returned token string
      end function swiftest_io_get_token

      module subroutine swiftest_io_log_one_message(file, message)
         implicit none
         character(len=*), intent(in) :: file
            !! Name of file to log
         character(len=*), intent(in) :: message
            !! Message to write to the log file
      end subroutine swiftest_io_log_one_message

      module subroutine swiftest_io_log_start(param, file, header)
         implicit none
         class(swiftest_parameters), intent(in) :: param
            !! Current Swiftest run configuration parameters
         character(len=*),           intent(in) :: file
            !! Name of file to log
         character(len=*),           intent(in) :: header
            !! Header to print at top of log file
      end subroutine swiftest_io_log_start

      module subroutine swiftest_io_get_t0_values_system(self, param)
         implicit none
         class(swiftest_nbody_system),      target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_io_get_t0_values_system

      module subroutine swiftest_io_remove_nul_char(string)
         implicit none
         character(len=*), intent(inout) :: string
            !! String to remove nul characters from
      end subroutine swiftest_io_remove_nul_char

      module subroutine swiftest_io_param_reader(self, unit, iotype, v_list, iostat, iomsg)
         implicit none
         class(swiftest_parameters), intent(inout) :: self
            !! Collection of parameters
         integer(I4B),               intent(in)    :: unit
            !! File unit number
         character(len=*),           intent(in)    :: iotype
            !! Dummy argument passed to the  input/output procedure contains the text from the char-literal-constant, prefixed
            !! with DT. If you do not include a char-literal-constant, the iotype argument contains only DT.
         character(len=*),           intent(in)    :: v_list(:)
            !! The first element passes the integrator code to the reader
         integer(I4B),               intent(out)   :: iostat
            !! IO status code
         character(len=*),           intent(inout) :: iomsg
            !! Message to pass if iostat /= 0
      end subroutine swiftest_io_param_reader

      module subroutine swiftest_io_log_param(param, paths, values)
         implicit none
         class(swiftest_parameters), intent(in) :: param     !! Current run configuration parameters
         character(len=*),           intent(in) :: paths(:)  !! The path of each setting of the file
         character(len=*),           intent(in) :: values(:) !! Its value as YAML
      end subroutine swiftest_io_log_param

      module subroutine swiftest_io_param_writer(self, unit, iotype, v_list, iostat, iomsg)
         implicit none
         class(swiftest_parameters), intent(in)    :: self
            !! Collection of parameters
         integer(I4B),               intent(in)    :: unit
            !! File unit number
         character(len=*),           intent(in)    :: iotype
            !! Dummy argument passed to the  input/output procedure contains the text from the char-literal-constant, prefixed
            !! with DT. If you do not include a char-literal-constant, the iotype argument contains only DT.
         integer(I4B),               intent(in)    :: v_list(:)
            !! Not used in this procedure
         integer(I4B),               intent(out)   :: iostat
            !! IO status code
         character(len=*),           intent(inout) :: iomsg
            !! Message to pass if iostat /= 0
      end subroutine swiftest_io_param_writer
   end interface

   interface io_param_writer_one
      module subroutine swiftest_io_param_writer_one_char(param_name, param_value, unit)
         implicit none
         character(len=*), intent(in)    :: param_name
            !! Name of parameter to print
         character(len=*), intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),     intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_char

      module subroutine swiftest_io_param_writer_one_DP(param_name, param_value, unit)
         implicit none
         character(len=*), intent(in)    :: param_name
            !! Name of parameter to print
         real(DP),         intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),     intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_DP

      module subroutine swiftest_io_param_writer_one_DParr(param_name, param_value, unit)
         implicit none
         character(len=*),       intent(in)    :: param_name
            !! Name of parameter to print
         real(DP), dimension(:), intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),           intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_DParr

      module subroutine swiftest_io_param_writer_one_I4B(param_name, param_value, unit)
         implicit none
         character(len=*), intent(in)    :: param_name
            !! Name of parameter to print
         integer(I4B),     intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),     intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_I4B

      module subroutine swiftest_io_param_writer_one_I4Barr(param_name, param_value, unit)
         implicit none
         character(len=*),           intent(in)    :: param_name
            !! Name of parameter to print
         integer(I4B), dimension(:), intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),               intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_I4Barr

      module subroutine swiftest_io_param_writer_one_I8B(param_name, param_value, unit)
         implicit none
         character(len=*), intent(in)    :: param_name
            !! Name of parameter to print
         integer(I8B),     intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),     intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_I8B

      module subroutine swiftest_io_param_writer_one_logical(param_name, param_value, unit)
         implicit none
         character(len=*), intent(in)    :: param_name
            !! Name of parameter to print
         logical,          intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),     intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_logical

#ifdef QUADPREC
      module subroutine swiftest_io_param_writer_one_QP(param_name, param_value, unit)
         implicit none
         character(len=*), intent(in)    :: param_name
            !! Name of parameter to print
         real(QP),         intent(in)    :: param_value
            !! Value of parameter to print
         integer(I4B),     intent(in)    :: unit
            !! Open file unit number to print parameter to
      end subroutine swiftest_io_param_writer_one_QP
#endif
   end interface io_param_writer_one

   interface

      module subroutine swiftest_io_read_in_body(self, param)
         implicit none
         class(swiftest_body),       intent(inout) :: self
            !! Swiftest base object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_io_read_in_body

      module subroutine swiftest_io_read_in_cb(self, param)
         implicit none
         class(swiftest_cb),         intent(inout) :: self
            !! Swiftest base object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_io_read_in_cb

      module subroutine swiftest_io_set_integrator_param(self, integrator)
         implicit none
         class(swiftest_parameters), intent(inout) :: self
            !! Current run configuration parameters
         character(len=*),           intent(in)    :: integrator
            !! Integrator name, as swiftest_io_get_args gives it
      end subroutine swiftest_io_set_integrator_param

      module function swiftest_io_integrator_label_param(self) result(label)
         implicit none
         class(swiftest_parameters), intent(in) :: self
            !! Current run configuration parameters
         character(len=:), allocatable          :: label
            !! The extension's integrator name if the run uses one, otherwise the built-in integrator's
      end function swiftest_io_integrator_label_param

      module subroutine swiftest_io_read_in_param(self, param_file_name)
         implicit none
         class(swiftest_parameters), intent(inout) :: self
            !! Current run configuration parameters
         character(len=*),           intent(in)    :: param_file_name
            !! Parameter input file name (i.e. param.in)
      end subroutine swiftest_io_read_in_param

      module subroutine swiftest_io_read_in_system(self, param)
         implicit none
         class(swiftest_nbody_system),      target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_io_read_in_system

      module function swiftest_io_read_frame_body(self, iu, param) result(ierr)
         implicit none
         class(swiftest_body),       intent(inout) :: self
            !! Swiftest body object
         integer(I4B),               intent(inout) :: iu
            !! Unit number for the output file to write frame to
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         integer(I4B)                              :: ierr
            !! Error code: returns 0 if the read is successful
      end function swiftest_io_read_frame_body

      module subroutine swiftest_io_set_display_param(self, display_style)
         implicit none
         class(swiftest_parameters), intent(inout) :: self
            !! Current run configuration parameters
         character(*),               intent(in)    :: display_style
            !! Style of the output display
      end subroutine swiftest_io_set_display_param

      module subroutine swiftest_io_toupper(string)
         implicit none
         character(*), intent(inout) :: string
            !! String to make upper case
      end subroutine swiftest_io_toupper

      module subroutine swiftest_kick_getacch_int_pl(self, param)
         implicit none
         class(swiftest_pl),         intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current swiftest run configuration parameters
      end subroutine swiftest_kick_getacch_int_pl

      module subroutine swiftest_kick_getacch_int_tp(self, param, GMpl, rhp, npl)
         implicit none
         class(swiftest_tp),         intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_parameters), intent(inout) :: param
            !! Current swiftest run configuration parameters
         real(DP), dimension(:),     intent(in)    :: GMpl
            !! Massive body masses
         real(DP), dimension(:,:),   intent(in)    :: rhp
            !! Massive body position vectors
         integer(I4B),               intent(in)    :: npl
            !! Number of active massive bodies
      end subroutine swiftest_kick_getacch_int_tp

      module subroutine swiftest_kick_accel_total_system(self, param, t, acb, lvelocity)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the bodies' current positions and velocities
         real(DP), dimension(NDIM),    intent(out),  optional :: acb
            !! Acceleration of the central body relative to the system's barycenter
         logical,                      intent(in),   optional :: lvelocity
            !! Include the forces that depend on the velocities (default .true.)
      end subroutine swiftest_kick_accel_total_system

      module subroutine swiftest_kick_accel_yarkovsky_pl(pl, nbody_system, param, t)
         implicit none
         class(swiftest_pl),           intent(inout) :: pl
            !! Swiftest massive body object (nbody_system%pl)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the positions
      end subroutine swiftest_kick_accel_yarkovsky_pl

      module subroutine swiftest_kick_accel_yarkovsky_tp(tp, nbody_system, param, t)
         implicit none
         class(swiftest_tp),           intent(inout) :: tp
            !! Swiftest test particle object (nbody_system%tp)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the positions
      end subroutine swiftest_kick_accel_yarkovsky_tp

      module subroutine swiftest_kick_accel_radiation_pl(pl, nbody_system, param, t, lbary, ldrag)
         implicit none
         class(swiftest_pl),           intent(inout) :: pl
            !! Swiftest massive body object (nbody_system%pl)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         logical,                      intent(in)    :: lbary
            !! The integrator carries barycentric velocities
         logical,                      intent(in)    :: ldrag
            !! Include the Poynting-Robertson drag
      end subroutine swiftest_kick_accel_radiation_pl

      module subroutine swiftest_kick_accel_extra_pl(pl, nbody_system, param, t, lbary)
         implicit none
         class(swiftest_pl),           intent(inout) :: pl
            !! Swiftest massive body object (nbody_system%pl)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         logical,                      intent(in)    :: lbary
            !! The integrator kicks barycentric velocities (passed to the external perturbers)
      end subroutine swiftest_kick_accel_extra_pl

      module subroutine swiftest_kick_accel_extra_tp(tp, nbody_system, param, t, lbary)
         implicit none
         class(swiftest_tp),           intent(inout) :: tp
            !! Swiftest test particle object (nbody_system%tp)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         logical,                      intent(in)    :: lbary
            !! The integrator kicks barycentric velocities (passed to the external perturbers)
      end subroutine swiftest_kick_accel_extra_tp

      module subroutine swiftest_kick_accel_velocity_system(self, param, t)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the bodies' current positions and velocities
      end subroutine swiftest_kick_accel_velocity_system
   end interface

   interface swiftest_kick_getacch_int_all
      module subroutine swiftest_kick_getacch_int_all_flat_rad_pl(npl, nplpl, k_plpl, r, Gmass, radius, acc)
         implicit none
         integer(I4B),                 intent(in)             :: npl
            !! Number of massive bodies
         integer(I8B),                 intent(in)             :: nplpl
            !! Number of massive body interactions to compute
         integer(I4B), dimension(:,:), intent(in)             :: k_plpl
            !! Array of interaction pair indices (flattened upper triangular matrix)
         real(DP),     dimension(:,:), intent(in)             :: r
            !! Position vector array
         real(DP),     dimension(:),   intent(in)             :: Gmass
            !! Array of massive body G*mass
         real(DP),     dimension(:),   intent(in)             :: radius
            !! Array of massive body radii
         real(DP),     dimension(:,:), intent(inout)          :: acc
            !! Acceleration vector array
      end subroutine swiftest_kick_getacch_int_all_flat_rad_pl

      module subroutine swiftest_kick_getacch_int_all_flat_norad_pl(npl, nplpl, k_plpl, r, Gmass, acc)
         implicit none
         integer(I4B),                 intent(in)             :: npl
            !! Number of massive bodies
         integer(I8B),                 intent(in)             :: nplpl
            !! Number of massive body interactions to compute
         integer(I4B), dimension(:,:), intent(in)             :: k_plpl
            !! Array of interaction pair indices (flattened upper triangular matrix)
         real(DP),     dimension(:,:), intent(in)             :: r
            !! Position vector array
         real(DP),     dimension(:),   intent(in)             :: Gmass
            !! Array of massive body G*mass
         real(DP),     dimension(:,:), intent(inout)          :: acc
            !! Acceleration vector array
      end subroutine swiftest_kick_getacch_int_all_flat_norad_pl

      module subroutine swiftest_kick_getacch_int_all_tri_rad_pl(npl, nplm, r, Gmass, radius, acc)
         implicit none
         integer(I4B),                 intent(in)             :: npl
            !! Total number of massive bodies
         integer(I4B),                 intent(in)             :: nplm
            !! Number of fully interacting massive bodies
         real(DP),     dimension(:,:), intent(in)             :: r
            !! Position vector array
         real(DP),     dimension(:),   intent(in)             :: Gmass
            !! Array of massive body G*mass
         real(DP),     dimension(:),   intent(in)             :: radius
            !! Array of massive body radii
         real(DP),     dimension(:,:), intent(inout)          :: acc
            !! Acceleration vector array
      end subroutine swiftest_kick_getacch_int_all_tri_rad_pl

      module subroutine swiftest_kick_getacch_int_all_tri_norad_pl(npl, nplm, r, Gmass, acc)
         implicit none
         integer(I4B),                 intent(in)             :: npl
            !! Total number of massive bodies
         integer(I4B),                 intent(in)             :: nplm
            !! Number of fully interacting massive bodies
         real(DP),     dimension(:,:), intent(in)             :: r
            !! Position vector array
         real(DP),     dimension(:),   intent(in)             :: Gmass
            !! Array of massive body G*mass
         real(DP),     dimension(:,:), intent(inout)          :: acc
            !! Acceleration vector array
      end subroutine swiftest_kick_getacch_int_all_tri_norad_pl

      module subroutine swiftest_kick_getacch_int_all_tp(ntp, npl, rtp, rpl, GMpl, lmask, acc)
         implicit none
         integer(I4B),                 intent(in)    :: ntp
            !! Number of test particles
         integer(I4B),                 intent(in)    :: npl
            !! Number of massive bodies
         real(DP),     dimension(:,:), intent(in)    :: rtp
            !! Test particle position vector array
         real(DP),     dimension(:,:), intent(in)    :: rpl
            !! Massive body particle position vector array
         real(DP),     dimension(:),   intent(in)    :: GMpl
            !! Array of massive body G*mass
         logical,      dimension(:),   intent(in)    :: lmask
            !! Logical mask indicating which test particles should be computed
         real(DP),     dimension(:,:), intent(inout) :: acc
            !! Acceleration vector array
      end subroutine swiftest_kick_getacch_int_all_tp
   end interface

   interface
      module subroutine swiftest_obl_acc(n, GMcb, j2rp2, j4rp4, rh, lmask, aobl, rot, GMpl, aoblcb)
         implicit none
         integer(I4B),             intent(in)            :: n
            !! Number of bodies
         real(DP),                 intent(in)            :: GMcb
            !! Central body G*Mass
         real(DP),                 intent(in)            :: j2rp2
            !! J2 * R**2 for the central body
         real(DP),                 intent(in)            :: j4rp4
            !! J4 * R**4 for the central body
         real(DP), dimension(:,:), intent(in)            :: rh
            !! Heliocentric positions of bodies
         logical,  dimension(:),   intent(in)            :: lmask
            !! Logical mask of bodies to compute aobl
         real(DP), dimension(NDIM, n), intent(out)       :: aobl
            !! Barycentric acceleration of bodies due to central body oblateness
         real(DP), dimension(NDIM), intent(in)        :: rot
            !! Central body rotation matrix
         real(DP), dimension(:),   intent(in),  optional :: GMpl
            !! Masses of input bodies if they are not test particles
         real(DP), dimension(:),   intent(out), optional :: aoblcb
            !! Barycentric acceleration of central body (only needed if input bodies are massive)
      end subroutine swiftest_obl_acc

      module subroutine swiftest_non_spherical_cb_acc_pl(self, nbody_system, t, lreflex)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations, which sets the central body's rotation phase
         logical, intent(in), optional :: lreflex
            !! Subtract the central body's reflex acceleration (default .true.). Use .true. when kicking heliocentric
            !! velocities (WHM, RMVS) and .false. when kicking barycentric velocities (helio, SyMBA), where the
            !! central body's reaction is carried implicitly by the barycentric momenta.
      end subroutine swiftest_non_spherical_cb_acc_pl

      pure module function swiftest_obl_spin_turns(nbody_system, param) result(lturns)
         implicit none
         class(swiftest_nbody_system), target, intent(in) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in) :: param
            !! Current run configuration parameters
         logical :: lturns
            !! True if the central body's spin axis can turn during a step
      end function swiftest_obl_spin_turns

      module subroutine swiftest_obl_set_cb_rot(cb)
         implicit none
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_obl_set_cb_rot

      pure module function swiftest_obl_cb_drift_rot(cb) result(w)
         implicit none
         class(swiftest_cb), intent(in) :: cb
            !! Swiftest central body object
         real(DP), dimension(NDIM)      :: w
            !! Its angular velocity in its drift, inertial frame (rad / TU)
      end function swiftest_obl_cb_drift_rot

      pure module function swiftest_obl_cb_instant_rot(cb) result(w)
         implicit none
         class(swiftest_cb), intent(in) :: cb
            !! Swiftest central body object
         real(DP), dimension(NDIM)      :: w
            !! The angular velocity that its drift leaves out, inertial frame (rad / TU)
      end function swiftest_obl_cb_instant_rot

      pure module function swiftest_obl_cb_spin_at(cb, dL) result(w)
         implicit none
         class(swiftest_cb),        intent(in) :: cb
            !! Swiftest central body object
         real(DP), dimension(NDIM), intent(in) :: dL
            !! Change of its spin angular momentum since the start, in place of dL
         real(DP), dimension(NDIM)             :: w
            !! Its angular velocity with that change, inertial frame (rad / TU)
      end function swiftest_obl_cb_spin_at

      pure module function swiftest_obl_cb_mantle_momentum(cb, dL) result(l)
         implicit none
         class(swiftest_cb),        intent(in)           :: cb
            !! Swiftest central body object
         real(DP), dimension(NDIM), intent(in), optional :: dL
            !! Change of its spin angular momentum since the start, in place of dL
         real(DP), dimension(NDIM)                       :: l
            !! Mantle spin angular momentum / (mass * radius**2), inertial frame (rad / TU)
      end function swiftest_obl_cb_mantle_momentum

      pure module subroutine swiftest_obl_cb_copy_field(self, src)
         implicit none
         class(swiftest_cb), intent(inout) :: self
            !! Central body that takes the field
         class(swiftest_cb), intent(in)    :: src
            !! Central body whose field it takes
      end subroutine swiftest_obl_cb_copy_field

      pure module function swiftest_obl_cb_takes_torque(cb, lrigid) result(ltakes)
         implicit none
         class(swiftest_cb), intent(in) :: cb
            !! Swiftest central body object
         logical,            intent(in) :: lrigid
            !! It has an attitude (cb%is_rigid)
         logical                        :: ltakes
            !! Its spin takes the torque
      end function swiftest_obl_cb_takes_torque

      module subroutine swiftest_obl_cb_turn(cb, dw, h)
         implicit none
         class(swiftest_cb),        intent(inout) :: cb
            !! Swiftest central body object
         real(DP), dimension(NDIM), intent(in)    :: dw
            !! Angular velocity of the turn, inertial frame (rad / TU)
         real(DP),                  intent(in)    :: h
            !! Its time
      end subroutine swiftest_obl_cb_turn

      module subroutine swiftest_obl_keep_cb_spin_length(cb, dLbefore)
         implicit none
         class(swiftest_cb),        intent(inout) :: cb
            !! Swiftest central body object, with cb%dL just changed
         real(DP), dimension(NDIM), intent(in)    :: dLbefore
            !! cb%dL before the change
      end subroutine swiftest_obl_keep_cb_spin_length

      module subroutine swiftest_obl_add_cb_spin(cb, inc)
         implicit none
         class(swiftest_cb),        intent(inout) :: cb
            !! Swiftest central body object
         real(DP), dimension(NDIM), intent(in)    :: inc
            !! Change of its spin angular momentum
      end subroutine swiftest_obl_add_cb_spin

      pure module function swiftest_obl_cb_spin_length_change(L0, dL) result(dLmag)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: L0
            !! Spin angular momentum at the start
         real(DP), dimension(NDIM), intent(in) :: dL
            !! Change in it since then
         real(DP)                              :: dLmag
            !! |L0 + dL| - |L0|
      end function swiftest_obl_cb_spin_length_change

      module subroutine swiftest_obl_kick_cb_spin(nbody_system, param, t, dt, islot, lreflex, ltp, lext)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the kick
         real(DP),                     intent(in)    :: dt
            !! Length of the kick, which may be negative
         integer(I4B),                 intent(in)    :: islot
            !! Keep the axis of the kick for the test particles' kick at the same time: 1 in rotkbeg, 2 in rotkend, 0 not
         logical,                      intent(in)    :: lreflex
            !! The field accelerations are relative to the central body (see swiftest_non_spherical_cb_acc_pl)
         logical,                      intent(in)    :: ltp
            !! Recompute the test particles' field accelerations too, for a kick of theirs that follows at once
         logical,                      intent(in)    :: lext
            !! The external perturbers' torque on the figure turns the spin in the same kick
      end subroutine swiftest_obl_kick_cb_spin

      pure module function swiftest_obl_cb_rot_at(self, t) result(rot)
         implicit none
         class(swiftest_cb), intent(in) :: self
            !! Swiftest central body object
         real(DP),           intent(in) :: t
            !! Time
         real(DP), dimension(NDIM) :: rot
            !! Spin (deg / TU) whose axis the field takes at t
      end function swiftest_obl_cb_rot_at

      pure module function swiftest_obl_cb_is_rigid(self) result(lrigid)
         implicit none
         class(swiftest_cb), intent(in) :: self
            !! Swiftest central body object
         logical                        :: lrigid
            !! True if the central body has an attitude
      end function swiftest_obl_cb_is_rigid

      pure module function swiftest_obl_cb_attitude_at(self, t) result(q)
         implicit none
         class(swiftest_cb), intent(in) :: self
            !! Swiftest central body object
         real(DP),           intent(in) :: t
            !! Time
         real(DP), dimension(4)         :: q
            !! Attitude quaternion at t
      end function swiftest_obl_cb_attitude_at

      module subroutine swiftest_obl_cb_drift_attitude(self, t)
         implicit none
         class(swiftest_cb), intent(inout) :: self
            !! Swiftest central body object
         real(DP),           intent(in)    :: t
            !! Time to rotate to
      end subroutine swiftest_obl_cb_drift_attitude

      pure module subroutine swiftest_obl_cb_field_frame(self, t, axis_spin, phase_spin, axis, phase)
         implicit none
         class(swiftest_cb),        intent(in)  :: self
            !! Swiftest central body object
         real(DP),                  intent(in)  :: t
            !! Time
         real(DP), dimension(NDIM), intent(in)  :: axis_spin
            !! Pole of the field of a central body without an attitude (its spin, any units)
         real(DP),                  intent(in)  :: phase_spin
            !! Rotation phase of the field of a central body without an attitude (degrees)
         real(DP), dimension(NDIM), intent(out) :: axis
            !! Pole of the field (any units)
         real(DP),                  intent(out) :: phase
            !! Rotation phase of the field about the pole, from the node of its equator (degrees)
      end subroutine swiftest_obl_cb_field_frame

      pure module subroutine swiftest_obl_cb_spin_torque(nbody_system, param, torque, lactive)
         implicit none
         class(swiftest_nbody_system), target, intent(in)  :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)  :: param
            !! Current run configuration parameters
         real(DP), dimension(NDIM),    intent(out) :: torque
            !! Torque on the central body's spin
         logical,                      intent(out) :: lactive
            !! True if the central body's spin takes the torque
      end subroutine swiftest_obl_cb_spin_torque

      module subroutine swiftest_non_spherical_cb_acc_tp(self, nbody_system, t, lreflex)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations, which sets the central body's rotation phase
         logical, intent(in), optional :: lreflex
            !! Subtract the central body's reflex acceleration (default .true.). Use .true. when kicking heliocentric
            !! velocities (WHM, RMVS) and .false. when kicking barycentric velocities (helio, SyMBA), where the
            !! central body's reaction is carried implicitly by the barycentric momenta.
      end subroutine swiftest_non_spherical_cb_acc_tp

      module subroutine swiftest_obl_pot_system(self)
         implicit none
         class(swiftest_nbody_system), target, intent(inout)  :: self
            !! Swiftest nbody system object
      end subroutine swiftest_obl_pot_system

      pure elemental module subroutine swiftest_orbel_el2xv(mu, a, ie, inc_deg, capom_deg, omega_deg, capm_deg, &
                                                                rx, ry, rz, vx, vy, vz)
         implicit none
         real(DP), intent(in)  :: mu
            !! Gravitational constant
         real(DP), intent(in)  :: a
            !! semimajor axis
         real(DP), intent(in) :: ie
            !! eccentricity input. If <0 then 0.0 is used
         real(DP), intent(in)  :: inc_deg
            !! inclination (degrees)
         real(DP), intent(in)  :: capom_deg
            !! longitude of ascending node (degrees)
         real(DP), intent(in)  :: omega_deg
            !! argument of periapsis (degrees)
         real(DP), intent(in)  :: capm_deg
            !! mean anomaly (degrees)
         real(DP), intent(out) :: rx, ry, rz
            !! Position vector
         real(DP), intent(out) :: vx, vy, vz
            !! Velocity vector
      end subroutine swiftest_orbel_el2xv

      module subroutine swiftest_orbel_el2xv_vec(self, cb)
         implicit none
         class(swiftest_body), intent(inout) :: self
            !! Swiftest body object
         class(swiftest_cb),   intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_orbel_el2xv_vec

      pure module subroutine swiftest_orbel_scget(angle, sx, cx)
         !$omp declare simd(swiftest_orbel_scget)
         implicit none
         real(DP), value, intent(in)  :: angle
            !! Angle (radians)
         real(DP),        intent(out) :: sx, cx
            !! Sine and cosine of `angle`
      end subroutine swiftest_orbel_scget

      pure elemental module subroutine swiftest_orbel_xv2aeq(mu, rx, ry, rz, vx, vy, vz, a, e, q)
         !$omp declare simd(swiftest_orbel_xv2aeq)
         implicit none
         real(DP), value, intent(in)  :: mu
            !! Gravitational constant
         real(DP), value, intent(in)  :: rx, ry, rz
            !! Position vector
         real(DP), value, intent(in)  :: vx, vy, vz
            !! Velocity vector
         real(DP),        intent(out) :: a
            !! semimajor axis
         real(DP),        intent(out) :: e
            !! eccentricity
         real(DP),        intent(out) :: q
            !! periapsis
      end subroutine swiftest_orbel_xv2aeq

      pure module subroutine swiftest_orbel_xv2aqt(mu, rx, ry, rz, vx, vy, vz, a, q, capm, tperi)
         !$omp declare simd(swiftest_orbel_xv2aqt)
         implicit none
         real(DP), value, intent(in)  :: mu
            !! Gravitational constant
         real(DP), value, intent(in)  :: rx, ry, rz
            !! Position vector
         real(DP), value, intent(in)  :: vx, vy, vz
            !! Velocity vector
         real(DP),        intent(out) :: a
            !! semimajor axis
         real(DP),        intent(out) :: q
            !! periapsis
         real(DP),        intent(out) :: capm
            !! mean anomaly
         real(DP),        intent(out) :: tperi
            !! time of pericenter passage
      end subroutine swiftest_orbel_xv2aqt

      pure elemental module subroutine swiftest_orbel_xv2el(mu, rx, ry, rz, vx, vy, vz, &
                                                      a, e, inc, capom, omega, capm, varpi, lam, f, cape, capf)
         implicit none
         real(DP), intent(in)  :: mu
            !! Gravitational constant
         real(DP), intent(in)  :: rx, ry, rz
            !! Position vector
         real(DP), intent(in)  :: vx, vy, vz
            !! Velocity vector
         real(DP), intent(out) :: a
            !! semimajor axis
         real(DP), intent(out) :: e
            !! eccentricity
         real(DP), intent(out) :: inc
            !! inclination
         real(DP), intent(out) :: capom
            !! longitude of ascending node
         real(DP), intent(out) :: omega
            !! argument of periapsis
         real(DP), intent(out) :: capm
            !! mean anomaly
         real(DP), intent(out) :: varpi
            !! longitude of periapsis
         real(DP), intent(out) :: lam
            !! mean longitude
         real(DP), intent(out) :: f
            !! true anomaly
         real(DP), intent(out) :: cape
            !! eccentric anomaly (eccentric orbits)
         real(DP), intent(out) :: capf
            !! hyperbolic anomaly (hyperbolic orbits; dimensionless, not an angle)
      end subroutine swiftest_orbel_xv2el

      module subroutine swiftest_orbel_xv2el_vec(self, cb)
         implicit none
         class(swiftest_body), intent(inout) :: self
            !! Swiftest body object
         class(swiftest_cb),   intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_orbel_xv2el_vec

      module subroutine swiftest_util_setup_body(self, n, param)
         implicit none
         class(swiftest_body),       intent(inout) :: self
            !! Swiftest body object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_setup_body

      module subroutine swiftest_util_setup_construct_system(nbody_system, param)
         implicit none
         class(swiftest_nbody_system), allocatable, target, intent(inout) :: nbody_system
            !! Swiftest nbody_system object
         class(swiftest_parameters),                intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_setup_construct_system

      module subroutine swiftest_util_setup_initialize_particle_info_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_setup_initialize_particle_info_system

      module subroutine swiftest_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(swiftest_nbody_system),              target, intent(inout) :: self
            !! Swiftest nbody_system object
         class(swiftest_storage),      allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),                intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_setup_initialize_system

      module subroutine swiftest_util_setup_pl(self, n, param)
         implicit none
         class(swiftest_pl),         intent(inout) :: self
            !! Swiftest massive body object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_setup_pl

      module subroutine swiftest_util_setup_tp(self, n, param)
         implicit none
         class(swiftest_tp),         intent(inout) :: self
            !! Swiftest test particle object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parametersr
      end subroutine swiftest_util_setup_tp

      module subroutine swiftest_user_kick_getacch_body(self, nbody_system, param, t)
         implicit none
         class(swiftest_body),              intent(inout) :: self
            !! Swiftest massive body particle data structure
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody_system_object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                          intent(in)    :: t
            !! Current time
      end subroutine swiftest_user_kick_getacch_body
   end interface

   interface
      module function swiftest_ext_pert_getcwd() result(dir)
         !! author: David A. Minton
         !!
         !! The working directory of the process
         implicit none
         character(len=:), allocatable :: dir
            !! The working directory
      end function swiftest_ext_pert_getcwd

      elemental module function swiftest_obl_pot_one(GMcb, Mpl, j2rp2, j4rp4, zh, irh) result(oblpot)
         implicit none
         real(DP), intent(in) :: GMcb
            !! G*mass of the central body
         real(DP), intent(in) :: Mpl
            !! Mass of the body
         real(DP), intent(in) :: j2rp2
            !! J_2 R^2 of the central body
         real(DP), intent(in) :: j4rp4
            !! J_4 R^4 of the central body
         real(DP), intent(in) :: zh
            !! Component of the body's position relative to the central body along its spin axis
         real(DP), intent(in) :: irh
            !! Inverse of the body's distance from the central body
         real(DP)             :: oblpot
            !! Potential energy of the body in the zonal part of the field
      end function swiftest_obl_pot_one

      module subroutine swiftest_ext_pert_potential(nbody_system, param, t, U, dUdt)
         implicit none
         class(swiftest_nbody_system), target, intent(in)  :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(in)  :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)  :: t
            !! Time
         real(DP),                   optional, intent(out) :: U
            !! The potential energy in the perturbers' field
         real(DP),                   optional, intent(out) :: dUdt
            !! Its rate of change with the bodies held still
      end subroutine swiftest_ext_pert_potential

      pure module function swiftest_ext_pert_tidal(GM, rpert, rbody) result(acc)
         implicit none
         real(DP),                  intent(in) :: GM
            !! G*mass of the perturber
         real(DP), dimension(NDIM), intent(in) :: rpert
            !! Position of the perturber relative to the central body
         real(DP), dimension(NDIM), intent(in) :: rbody
            !! Position of the body relative to the central body
         real(DP), dimension(NDIM)             :: acc
            !! Acceleration of the body relative to the central body caused by the perturber
      end function swiftest_ext_pert_tidal

      pure module subroutine swiftest_ext_pert_position(self, t, rpert)
         implicit none
         type(swiftest_ext_pert),  intent(in)  :: self
            !! External perturbers
         real(DP),                 intent(in)  :: t
            !! Time
         real(DP), dimension(:,:), intent(out) :: rpert
            !! Position of each perturber relative to the host at time t
      end subroutine swiftest_ext_pert_position

      pure module subroutine swiftest_ext_pert_velocity(self, t, vpert)
         implicit none
         type(swiftest_ext_pert),  intent(in)  :: self
            !! External perturbers
         real(DP),                 intent(in)  :: t
            !! Time
         real(DP), dimension(:,:), intent(out) :: vpert
            !! Velocity of each perturber relative to the host at time t
      end subroutine swiftest_ext_pert_velocity

      pure module subroutine swiftest_ext_pert_positions_cb(self, t, GMcb, npl, Gmpl, rpl, rpert)
         implicit none
         type(swiftest_ext_pert),  intent(in)  :: self
            !! External perturbers
         real(DP),                 intent(in)  :: t
            !! Time
         real(DP),                 intent(in)  :: GMcb
            !! G*mass of the central body
         integer(I4B),             intent(in)  :: npl
            !! Number of massive bodies
         real(DP), dimension(:),   intent(in)  :: Gmpl
            !! G*mass of the massive bodies
         real(DP), dimension(:,:), intent(in)  :: rpl
            !! Heliocentric positions of the massive bodies at time t
         real(DP), dimension(:,:), intent(out) :: rpert
            !! Position of each perturber relative to the central body at time t
      end subroutine swiftest_ext_pert_positions_cb

      module subroutine swiftest_ext_pert_acc(self, t, GMcb, npl, Gmpl, rpl, n, r, lmask, acc, lbary, cb, GU, dUdt)
         implicit none
         type(swiftest_ext_pert),  intent(in)    :: self
            !! External perturbers
         real(DP),                 intent(in)    :: t
            !! Time
         real(DP),                 intent(in)    :: GMcb
            !! G*mass of the central body
         integer(I4B),             intent(in)    :: npl
            !! Number of massive bodies
         real(DP), dimension(:),   intent(in)    :: Gmpl
            !! G*mass of the massive bodies
         real(DP), dimension(:,:), intent(in)    :: rpl
            !! Heliocentric positions of the massive bodies at time t
         integer(I4B),             intent(in)    :: n
            !! Number of bodies to accelerate
         real(DP), dimension(:,:), intent(in)    :: r
            !! Heliocentric positions of the bodies to accelerate
         logical,  dimension(:),   intent(in)    :: lmask
            !! Bodies to accelerate
         real(DP), dimension(:,:), intent(inout) :: acc
            !! Accelerations, to which the perturbers' tidal accelerations are added
         logical,                  intent(in)    :: lbary
            !! Subtract the mass-weighted mean of the massive bodies' tidal accelerations, for integrators that kick
            !! barycentric velocities
         class(swiftest_cb),       intent(in),   optional :: cb
            !! Central body, given when its gravity is not spherical: the perturbers then pull on its figure, and every
            !! body takes the reflex of that pull
         real(DP),                 intent(in),   optional :: GU
            !! The gravitational constant, given with dUdt
         real(DP),                 intent(out),  optional :: dUdt
            !! The rate at which the field changes the energy with the bodies held still (swiftest_ext_pert_potential),
            !! when the bodies accelerated are the massive bodies
      end subroutine swiftest_ext_pert_acc

      module subroutine swiftest_ext_pert_spin_cb(nbody_system, param, dt, rpert)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Time over which the torque acts
         real(DP), dimension(:,:),     intent(in), optional :: rpert
            !! The perturbers' positions relative to the central body now, if the caller has them
      end subroutine swiftest_ext_pert_spin_cb

      module subroutine swiftest_ext_pert_torque_cb(nbody_system, param, t, rotphase, torque, lactive, rpert)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the torque
         real(DP),                     intent(in)    :: rotphase
            !! Rotation phase of the central body at t (degrees)
         real(DP), dimension(NDIM),    intent(out)   :: torque
            !! Torque on the central body's spin
         logical,                      intent(out)   :: lactive
            !! True if the central body's spin takes the torque
         real(DP), dimension(:,:),     intent(in), optional :: rpert
            !! The perturbers' positions relative to the central body at t, if the caller has them
      end subroutine swiftest_ext_pert_torque_cb

      module subroutine swiftest_ext_pert_apply_torque_cb(nbody_system, param, torque, dt)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP), dimension(NDIM),    intent(in)    :: torque
            !! Torque on the central body's spin
         real(DP),                     intent(in)    :: dt
            !! Time over which the torque acts
      end subroutine swiftest_ext_pert_apply_torque_cb

      module subroutine swiftest_ext_pert_accel_pl(nbody_system, param, t, lbary)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the kick
         logical,                      intent(in)    :: lbary
            !! The integrator kicks barycentric velocities
      end subroutine swiftest_ext_pert_accel_pl

      module subroutine swiftest_ext_pert_accel_tp(nbody_system, param, t, lbary)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the kick
         logical,                      intent(in)    :: lbary
            !! The integrator kicks barycentric velocities
      end subroutine swiftest_ext_pert_accel_tp

      recursive module subroutine swiftest_ext_pert_setup(child, nbody_system, param)
         implicit none
         type(swiftest_ext_pert_child), intent(inout) :: child
            !! External perturber simulation
         class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
            !! The system it perturbs
         class(swiftest_parameters),    intent(inout) :: param
            !! Run configuration parameters of the system it perturbs
      end subroutine swiftest_ext_pert_setup

      recursive module subroutine swiftest_ext_pert_advance(child, nbody_system, param)
         implicit none
         type(swiftest_ext_pert_child), intent(inout) :: child
            !! External perturber simulation
         class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
            !! The system it perturbs
         class(swiftest_parameters),    intent(inout) :: param
            !! Run configuration parameters of the system it perturbs
      end subroutine swiftest_ext_pert_advance

      recursive module subroutine swiftest_ext_pert_frame(child, nbody_system, param)
         implicit none
         type(swiftest_ext_pert_child), intent(inout) :: child
            !! External perturber simulation
         class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
            !! The system it perturbs
         class(swiftest_parameters),    intent(inout) :: param
            !! Run configuration parameters of the system it perturbs
      end subroutine swiftest_ext_pert_frame

      module subroutine swiftest_ext_pert_snapshot(nbody_system, snapshot)
         implicit none
         class(swiftest_nbody_system), intent(in)    :: nbody_system
            !! The system the perturbers act on
         class(swiftest_nbody_system), intent(inout) :: snapshot
            !! Its snapshot
      end subroutine swiftest_ext_pert_snapshot

      recursive module subroutine swiftest_ext_pert_dump(child, nbody_system, param)
         implicit none
         type(swiftest_ext_pert_child), intent(inout) :: child
            !! External perturber simulation
         class(swiftest_nbody_system),  target, intent(inout) :: nbody_system
            !! The system it perturbs
         class(swiftest_parameters),    intent(inout) :: param
            !! Run configuration parameters of the system it perturbs
      end subroutine swiftest_ext_pert_dump

      recursive module subroutine swiftest_ext_pert_report(child)
         implicit none
         type(swiftest_ext_pert_child), intent(inout) :: child
            !! External perturber simulation
      end subroutine swiftest_ext_pert_report

      recursive module subroutine swiftest_ext_pert_finish(child)
         implicit none
         type(swiftest_ext_pert_child), intent(inout) :: child
            !! External perturber simulation
      end subroutine swiftest_ext_pert_finish
   end interface

   interface
      module subroutine swiftest_addon_setup(self, nbody_system, param)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object, built but with no bodies read in yet
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters, read from the parameter file
      end subroutine swiftest_addon_setup

      module subroutine swiftest_addon_initialize(self, nbody_system, system_history, param)
         implicit none
         class(swiftest_addon),             target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system),      target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_storage), allocatable,      intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),                intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_initialize

      module subroutine swiftest_addon_before_orbits(self, nbody_system, param, t, dt)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time at the start of the step
         real(DP),                             intent(in)    :: dt
            !! Step size
      end subroutine swiftest_addon_before_orbits

      module subroutine swiftest_addon_after_orbits(self, nbody_system, param, t, dt)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time at the start of the step
         real(DP),                             intent(in)    :: dt
            !! Step size
      end subroutine swiftest_addon_after_orbits

      module subroutine swiftest_addon_add_conservation(self, nbody_system, param)
         implicit none
         class(swiftest_addon),                intent(in)    :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object, whose energy, angular momentum and mass are added to
         class(swiftest_parameters),           intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_add_conservation

      module subroutine swiftest_addon_prepare_snapshot(self, nbody_system, param)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_prepare_snapshot

      module subroutine swiftest_addon_swarm_bodies(self, nbody_system, lswarm, radius_member)
         implicit none
         class(swiftest_addon),                intent(in)    :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(in)    :: nbody_system
            !! Swiftest nbody system object
         logical,  dimension(:),               intent(inout) :: lswarm
            !! For each massive body, whether it is a swarm (set to true for the add-on's own swarms, left as is otherwise)
         real(DP), dimension(:),               intent(inout) :: radius_member
            !! For each massive body the add-on marks as a swarm, the radius of the bodies it stands for (left as is otherwise)
      end subroutine swiftest_addon_swarm_bodies

      module subroutine swiftest_addon_swarm_bodies_system(self, lswarm, radius_member)
         implicit none
         class(swiftest_nbody_system), target,  intent(in)  :: self
            !! Swiftest nbody system object
         logical,  dimension(:), allocatable,   intent(out) :: lswarm
            !! For each massive body, whether an add-on treats it as a swarm of smaller bodies
         real(DP), dimension(:), allocatable,   intent(out) :: radius_member
            !! For each swarm, the radius of the bodies it stands for (zero for a body that is not a swarm)
      end subroutine swiftest_addon_swarm_bodies_system

      module subroutine swiftest_addon_generate_collision(self, nbody_system, param, t, lhandled)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object, whose collider holds the impactors
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time of the collision
         logical,                              intent(out)   :: lhandled
            !! True if the add-on resolved the collision, so the run's collision model is not called
      end subroutine swiftest_addon_generate_collision

      module subroutine swiftest_addon_body_counts(self, nbody_system, labels, counts)
         implicit none
         class(swiftest_addon),                             intent(in)  :: self
            !! Add-on
         class(swiftest_nbody_system),                      intent(in)  :: nbody_system
            !! Swiftest nbody system object
         character(len=NAMELEN), dimension(:), allocatable, intent(out) :: labels
            !! Short name of each kind of body, as it appears in the status line
         integer(I8B),           dimension(:), allocatable, intent(out) :: counts
            !! Number of bodies of each kind
      end subroutine swiftest_addon_body_counts

      module subroutine swiftest_addon_dealloc(self)
         implicit none
         class(swiftest_addon), intent(inout) :: self
            !! Add-on
      end subroutine swiftest_addon_dealloc

      module function swiftest_addon_output_streams(self) result(names)
         implicit none
         class(swiftest_addon), intent(in) :: self
            !! Add-on
         character(len=STRMAX), dimension(:), allocatable :: names
            !! File names, in the output directory, of the add-on's streams that have a frame_id column
      end function swiftest_addon_output_streams

      module subroutine swiftest_addon_frame_columns(self, names, nbits)
         implicit none
         class(swiftest_addon),                             intent(in)  :: self
            !! Add-on
         character(len=NAMELEN), dimension(:), allocatable, intent(out) :: names
            !! Names of the integer columns the add-on adds to frames.arrows
         integer(I4B),           dimension(:), allocatable, intent(out) :: nbits
            !! Width of each, 32 or 64 bits
      end subroutine swiftest_addon_frame_columns

      module subroutine swiftest_addon_initialize_output(self, nbody_system, param)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_initialize_output

      module subroutine swiftest_addon_dump_output(self, system_history, islot, nframes, frame_id0, frame_values, param)
         implicit none
         class(swiftest_addon),                  intent(inout) :: self
            !! Add-on on the live system (or, without one, on the first buffered frame), which keeps any running counts
         class(swiftest_storage),        target, intent(inout) :: system_history
            !! The buffered frames: each is a snapshot of the system, holding a copy of the add-on in slot islot
         integer(I4B),                           intent(in)    :: islot
            !! The add-on's slot in each snapshot's list of add-ons
         integer(I4B),                           intent(in)    :: nframes
            !! Number of buffered frames to write
         integer(I8B),                           intent(in)    :: frame_id0
            !! frame_id of the first of them; the others follow in order
         integer(I8B), dimension(:,:),           intent(out)   :: frame_values
            !! The add-on's values of its frames.arrows columns, one row per frame and one column per frame_columns entry
         class(swiftest_parameters),             intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_dump_output

      module subroutine swiftest_addon_prepare_restart_output(self, nbody_system, keep_frames, param)
         implicit none
         class(swiftest_addon),        target, intent(inout) :: self
            !! Add-on on the live system
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         integer(I8B),                         intent(in)    :: keep_frames
            !! Number of frames the restart keeps: those with frame_id below it
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_prepare_restart_output

      module subroutine swiftest_addon_initialize_system(self, system_history, param)
         implicit none
         class(swiftest_nbody_system),         target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_storage), allocatable,         intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),                   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_addon_initialize_system

      module subroutine swiftest_addon_append_system(self, addon)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_addon),        intent(in)    :: addon
            !! An add-on of the class to append (only its dynamic type is used)
      end subroutine swiftest_addon_append_system
   end interface

   interface
      module function swiftest_extension_owns_param(param_name) result(lowns)
         implicit none
         character(len=*), intent(in) :: param_name
            !! Name of a parameter that Swiftest itself does not recognize, in upper case
         logical                      :: lowns
            !! True if the parameter belongs to an extension, which reads it from ext_param_name and ext_param_value
      end function swiftest_extension_owns_param

      module function swiftest_extension_integrator(name, integrator, extension) result(lfound)
         implicit none
         character(len=*),              intent(in)    :: name
            !! Integrator name given on the command line, in upper case
         character(len=:), allocatable, intent(inout) :: integrator
            !! The built-in integrator the extension's integrator runs as (one of the INT_ names), if it is found
         character(len=:), allocatable, intent(inout) :: extension
            !! The extension's own name for its integrator, as the run reports it, if it is found
         logical                                      :: lfound
            !! True if the name is the integrator of an extension
      end function swiftest_extension_integrator

      module subroutine swiftest_extension_construct_system(nbody_system, param, lhandled)
         implicit none
         class(swiftest_nbody_system), allocatable, target, intent(inout) :: nbody_system
            !! Swiftest nbody system object, to be allocated by the extension
         class(swiftest_parameters),                intent(inout) :: param
            !! Current run configuration parameters
         logical,                                   intent(out)   :: lhandled
            !! True if the extension built the system, so the integrator's own constructor is skipped
      end subroutine swiftest_extension_construct_system
   end interface

   interface
      pure module function yorp_rate(table, tilt) result(rate)
         type(swiftest_yorp_table), intent(in) :: table
         real(DP), intent(in) :: tilt
         real(DP) :: rate(2)
      end function yorp_rate

      module subroutine swiftest_source_mean_flux(r, v, mu, lum, normal, flux)
         real(DP), intent(in) :: r(3), v(3), mu, lum
         real(DP), intent(out) :: normal(3), flux
      end subroutine swiftest_source_mean_flux

      module subroutine swiftest_spin_read_yorp(param)
         implicit none
         type(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters. The YORP torque tables are read into it
      end subroutine swiftest_spin_read_yorp

      module subroutine swiftest_tides_validate(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(in)    :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_tides_validate

      module subroutine swiftest_tides_step_system(self, param, dt, lbeg)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Time over which the tides act
         logical,                      intent(in)    :: lbeg
            !! True at the start of the orbital step, false at its end
      end subroutine swiftest_tides_step_system

      module subroutine swiftest_tides_pair(param, source_mass, source_radius, source_Ip, source_response, target_mass, &
                                            dt, rsource, rtarget, vsource, vtarget, spin, delta_spin_momentum, heat)
         implicit none
         class(swiftest_parameters), intent(in)    :: param               !! Current run configuration parameters
         real(DP),                   intent(in)    :: source_mass         !! Mass of the body the tide is raised on
         real(DP),                   intent(in)    :: source_radius       !! Radius of the source
         real(DP),                   intent(in)    :: source_Ip           !! Normalized polar moment of inertia of the source
         real(DP),                   intent(in)    :: source_response     !! $k_2 / Q$ (constant Q) or $k_2 \tau$ (time lag)
         real(DP),                   intent(in)    :: target_mass         !! Mass of the body that raises the tide
         real(DP),                   intent(in)    :: dt                  !! Time over which the tide acts
         real(DP), dimension(NDIM),  intent(inout) :: rsource             !! Position of the source
         real(DP), dimension(NDIM),  intent(inout) :: rtarget             !! Position of the target
         real(DP), dimension(NDIM),  intent(inout) :: vsource             !! Velocity of the source
         real(DP), dimension(NDIM),  intent(inout) :: vtarget             !! Velocity of the target
         real(DP), dimension(NDIM),  intent(inout) :: spin                !! Spin vector of the source (rad / TU)
         real(DP), dimension(NDIM),  intent(inout) :: delta_spin_momentum !! Accumulated spin angular momentum change
         real(DP),                   intent(inout) :: heat                !! Accumulated tidal dissipation
      end subroutine swiftest_tides_pair

      pure module subroutine swiftest_tides_time_lag_pair(rsource, rtarget, inv_source_mass, inv_target_mass, &
                                                          target_mass2, inv_inertia, coefficient, dt, vsource, vtarget, &
                                                          spin, delta_spin_momentum, heat)
         implicit none
         real(DP), dimension(NDIM), intent(in)    :: rsource             !! Position of the source
         real(DP), dimension(NDIM), intent(in)    :: rtarget             !! Position of the target
         real(DP),                  intent(in)    :: inv_source_mass     !! 1 / mass of the body the tide is raised on
         real(DP),                  intent(in)    :: inv_target_mass     !! 1 / mass of the body that raises the tide
         real(DP),                  intent(in)    :: target_mass2        !! Mass of the target, squared
         real(DP),                  intent(in)    :: inv_inertia         !! 1 / polar moment of inertia of the source
         real(DP),                  intent(in)    :: coefficient         !! $6 G k_2 \tau R^5$ of the source
         real(DP),                  intent(in)    :: dt                  !! Time over which the tide acts
         real(DP), dimension(NDIM), intent(inout) :: vsource             !! Velocity of the source
         real(DP), dimension(NDIM), intent(inout) :: vtarget             !! Velocity of the target
         real(DP), dimension(NDIM), intent(inout) :: spin                !! Spin vector of the source (rad / TU)
         real(DP), dimension(NDIM), intent(inout) :: delta_spin_momentum !! Accumulated spin angular momentum change
         real(DP),                  intent(inout) :: heat                !! Accumulated tidal dissipation
      end subroutine swiftest_tides_time_lag_pair

      module subroutine swiftest_step_system(self, param, t, dt, lsync)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Step size
         logical, optional,            intent(in)    :: lsync
            !! Whether to finish the spin half-step that closes the step (default). False leaves it pending, to be
            !! combined with the opening half-step of the next one.
      end subroutine swiftest_step_system

      module subroutine swiftest_step_fast_none(self, param, nmax, ndone, lnever)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         integer(I8B),                         intent(in)    :: nmax
            !! The most steps to take
         integer(I8B),                         intent(out)   :: ndone
            !! The number of steps taken
         logical,                              intent(out)   :: lnever
            !! True if this system can never take the fast path
      end subroutine swiftest_step_fast_none

      module subroutine swiftest_spin_step_system(self, param, dt)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Time over which the spins evolve
      end subroutine swiftest_spin_step_system

      module subroutine swiftest_figure_kick_system(self, param, dt)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Time over which the figures act
      end subroutine swiftest_figure_kick_system

      module subroutine swiftest_figure_cb_core_friction(self, t, h)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         real(DP),                     intent(in)    :: t
            !! Time
         real(DP),                     intent(in)    :: h
            !! Time over which the friction acts
      end subroutine swiftest_figure_cb_core_friction

      module subroutine swiftest_rotation_ode_layout(self, param, t)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the state
      end subroutine swiftest_rotation_ode_layout

      module subroutine swiftest_rotation_ode_commit(self)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
      end subroutine swiftest_rotation_ode_commit

      module subroutine swiftest_rotation_ode_get(self, param, y)
         implicit none
         class(swiftest_nbody_system), intent(in)  :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)  :: param
            !! Current run configuration parameters
         real(DP), dimension(:),       intent(out) :: y
            !! The rotation
      end subroutine swiftest_rotation_ode_get

      module subroutine swiftest_rotation_ode_put(self, param, t, y)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the state
         real(DP), dimension(:),       intent(in)    :: y
            !! The rotation
      end subroutine swiftest_rotation_ode_put

      module subroutine swiftest_rotation_ode_rates(self, param, t, dydt, rates)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the state
         real(DP), dimension(:),       intent(out)   :: dydt
            !! Its rates of change
         real(DP), dimension(ROT_ODE_NRATES), intent(out) :: rates
            !! Power of the tides, power and torque of the external perturbers on the figures
      end subroutine swiftest_rotation_ode_rates

      module subroutine swiftest_figure_acc_points(self, t, rpl, n, r, lmask, acc)
         implicit none
         class(swiftest_nbody_system), intent(in)    :: self
            !! Swiftest nbody system object
         real(DP),                     intent(in)    :: t
            !! Time within the current step
         real(DP), dimension(:,:),     intent(in)    :: rpl
            !! Positions of the massive bodies at t
         integer(I4B),                 intent(in)    :: n
            !! Number of points
         real(DP), dimension(:,:),     intent(in)    :: r
            !! Positions of the points at t
         logical,  dimension(:),       intent(in)    :: lmask
            !! Points to accelerate
         real(DP), dimension(:,:),     intent(inout) :: acc
            !! Accelerations, to which those of the figures are added
      end subroutine swiftest_figure_acc_points

      module function swiftest_figure_potential(self) result(U)
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         real(DP)                                 :: U
            !! Potential energy
      end function swiftest_figure_potential

      module subroutine swiftest_figure_setup(self, param)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_figure_setup

      module subroutine swiftest_figure_start(self, param)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_figure_start

      pure module function swiftest_figure_principal(self, id) result(pq)
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         integer(I4B),                 intent(in) :: id
            !! Identifier of a massive body
         real(DP), dimension(4)                   :: pq
            !! Quaternion of its principal frame in its body frame, zero if they are the same
      end function swiftest_figure_principal

      pure module function swiftest_figure_index(self, id) result(k)
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         integer(I4B),                 intent(in) :: id
            !! Identifier of a massive body
         integer(I4B)                             :: k
            !! Its index in self%figures, zero if it has no field
      end function swiftest_figure_index

      module subroutine swiftest_figure_deform(self, param)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_figure_deform

      module subroutine swiftest_figure_deform_cb(self, t)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations
      end subroutine swiftest_figure_deform_cb

      module subroutine swiftest_figure_cb_kick_midpoint(self, param, dt, lbodies, rpert, torque, torque_ext, dtensor, &
                                                         lchange)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Length of the kick
         logical,                      intent(in)    :: lbodies
            !! The massive bodies' torque turns the spin in this kick
         real(DP), dimension(:,:),     intent(in)    :: rpert
            !! Positions relative to the central body of the perturbers whose torque turns it in this kick (none: size 0)
         real(DP), dimension(NDIM),    intent(inout) :: torque
            !! The massive bodies' torque: at the figure as it is, then at the middle of the kick
         real(DP), dimension(NDIM),    intent(inout) :: torque_ext
            !! The perturbers' torque: at the figure as it is, then at the middle of the kick
         real(DP), dimension(3,3),     intent(out)   :: dtensor
            !! Change of the inertia tensor at the middle of the kick, per M R^2, inertial frame
         logical,                      intent(out)   :: lchange
            !! The figure has an instantaneous part, which the middle of the kick changes
      end subroutine swiftest_figure_cb_kick_midpoint

      module subroutine swiftest_figure_cb_kick_pull(self, dtensor, lreflex, ltp)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         real(DP), dimension(3,3),     intent(in)    :: dtensor
            !! Change of the central body's inertia tensor, per M R^2, inertial frame
         logical,                      intent(in)    :: lreflex
            !! The field accelerations are relative to the central body (see swiftest_non_spherical_cb_acc_pl)
         logical,                      intent(in)    :: ltp
            !! The test particles' field accelerations change too
      end subroutine swiftest_figure_cb_kick_pull

      module subroutine swiftest_figure_index_build(self)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
      end subroutine swiftest_figure_index_build

      module subroutine swiftest_shape_read(self, dataset_dir, param)
         !! Reads the shapes of the bodies (shapes.arrows, shape_vertices.arrows and shape_faces.arrows) from a dataset
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         character(len=*),             intent(in)    :: dataset_dir
            !! Dataset directory
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_shape_read

      module subroutine swiftest_shape_write(self, outdir)
         !! Writes the shapes of the bodies to an output dataset, which a restart reads back
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         character(len=*),             intent(in) :: outdir
            !! Dataset directory
      end subroutine swiftest_shape_write

      module subroutine swiftest_shape_setup(self, param)
         !! Sets up the shapes that the collision geometry uses
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_shape_setup

      module subroutine swiftest_shape_index_build(self)
         !! Indexes the shapes by the ids of their bodies
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
      end subroutine swiftest_shape_index_build

      pure module function swiftest_shape_index(self, ipl) result(k)
         !! Index in shapes of the shape that stands in for a body in collision detection, 0 for its sphere
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         integer(I4B),                 intent(in) :: ipl
            !! Index of the massive body, 0 for the central body
         integer(I4B)                             :: k
            !! Index in shapes, 0 for none
      end function swiftest_shape_index

      module function swiftest_shape_pair_hit(self, ipl, Gmtot, xr, vr, radius, t, dt) result(lhit)
         !! Whether a sphere touched the shape of a body during a step
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         integer(I4B),                 intent(in) :: ipl
            !! Index of the shaped massive body, 0 for the central body
         real(DP),                     intent(in) :: Gmtot
            !! G times the mass of the pair
         real(DP), dimension(NDIM),    intent(in) :: xr
            !! Position of the sphere's centre relative to the body at the end of the step
         real(DP), dimension(NDIM),    intent(in) :: vr
            !! Velocity of the sphere relative to the body at the end of the step
         real(DP),                     intent(in) :: radius
            !! Radius of the sphere (0 for a point)
         real(DP),                     intent(in) :: t
            !! Time at the end of the step
         real(DP),                     intent(in) :: dt
            !! Length of the step
         logical                                  :: lhit
            !! The sphere touched the shape during the step
      end function swiftest_shape_pair_hit

      module function swiftest_shape_cb_inside(self, rh, t) result(linside)
         !! Whether a point is inside the shape of the central body
         implicit none
         class(swiftest_nbody_system), intent(in) :: self
            !! Swiftest nbody system object
         real(DP), dimension(NDIM),    intent(in) :: rh
            !! Position relative to the central body
         real(DP),                     intent(in) :: t
            !! Time
         logical                                  :: linside
            !! The point is inside the central body's shape
      end function swiftest_shape_cb_inside

      module subroutine swiftest_shape_cb_field(self, phase, axis, r, acc, lmask, pot)
         !! The central body's field beyond its monopole where its shape gives its gravity: the polyhedron's near it, the
         !! spherical harmonics' far from it, their potentials blended between (as shgrav_acc_points, which it stands in
         !! for)
         implicit none
         class(swiftest_nbody_system),         intent(in)    :: self
            !! Swiftest nbody system object
         real(DP),                             intent(in)    :: phase
            !! Rotation phase of the field (degrees), as swiftest_obl_cb_field_frame gives it
         real(DP), dimension(NDIM),            intent(in)    :: axis
            !! Pole of the field
         real(DP), dimension(:,:),             intent(in)    :: r
            !! Positions relative to the central body (NDIM, n)
         real(DP), dimension(:,:),             intent(inout) :: acc
            !! Accelerations beyond the monopole's (NDIM, n); left alone at masked points
         logical,  dimension(:),     optional, intent(in)    :: lmask
            !! The points to compute (default: all)
         real(DP), dimension(:),     optional, intent(inout) :: pot
            !! Potential energies per unit mass beyond the monopole's (n); left alone at masked points
      end subroutine swiftest_shape_cb_field

      module subroutine swiftest_shape_field(shp, gm, radius, clm, responding, phase, axis, r, acc, lmask, pot)
         type(swiftest_shape), intent(in) :: shp
         real(DP), intent(in) :: gm, radius, clm(:,:,:), phase, axis(NDIM), r(:,:)
         logical, intent(in) :: responding
         real(DP), intent(inout) :: acc(:,:)
         logical, optional, intent(in) :: lmask(:)
         real(DP), optional, intent(inout) :: pot(:)
      end subroutine swiftest_shape_field

      pure module subroutine swiftest_figure_frame(a, axis, phase)
         implicit none
         real(DP), dimension(NDIM, NDIM), intent(in)  :: a
            !! Rotation matrix from a body frame to the inertial frame
         real(DP), dimension(NDIM),       intent(out) :: axis
            !! Pole of the frame: its third axis
         real(DP),                        intent(out) :: phase
            !! Angle of its first axis from the node of its equator (degrees)
      end subroutine swiftest_figure_frame

      module subroutine swiftest_spin_rigid_drift(self, dt)
         !! author: David A. Minton
         !!
         !! Free rigid-body rotation over dt of the massive bodies that have an attitude
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
         real(DP),           intent(in)    :: dt
            !! Step size
      end subroutine swiftest_spin_rigid_drift

      module subroutine swiftest_spin_finish_pending(self, param)
         !! author: David A. Minton
         !!
         !! Apply any spin half-kick left pending by the fused WHM spin step
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         type(swiftest_parameters),    intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_spin_finish_pending

      module subroutine swiftest_yarkovsky_accel(nbody_system, param, t, n, lmask, mass, radius, r, v, rot, emissivity, &
                                                 gamma, heat_capacity, albedo, rot_k, rpl, vpl, thermal, acc)
         implicit none
         class(swiftest_nbody_system), intent(in)    :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the positions
         integer(I4B),                 intent(in)    :: n
            !! Number of bodies
         logical,  dimension(:),       intent(in)    :: lmask
            !! Bodies to include
         real(DP), dimension(:),       intent(in)    :: mass, radius, emissivity, gamma, heat_capacity, albedo, rot_k
            !! Physical and thermal properties of each body
         real(DP), dimension(:,:),     intent(in)    :: r, v, rot
            !! Positions and velocities relative to the central body, and spin vectors (degrees per TU)
         real(DP), dimension(:,:),     intent(in)    :: rpl, vpl
            !! Positions and velocities of the massive bodies relative to the central body
         real(DP), dimension(:,:), allocatable, intent(in) :: thermal
            !! Thermal states of the bodies (not allocated for the VERAS model)
         real(DP), dimension(:,:),     intent(inout) :: acc
            !! Accelerations, to which the Yarkovsky accelerations are added
      end subroutine swiftest_yarkovsky_accel

      module subroutine swiftest_yarkovsky_thermal_step(nbody_system, param)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_yarkovsky_thermal_step

      module subroutine swiftest_radiation_sources(nbody_system, t, lexclude_cb, nsrc, rsrc, lum, radius, rpl, vpl, vsrc, &
                                                   src_id, gm_src)
         !! author: David A. Minton
         !!
         !! The light sources of a system at time t: its luminous central body and massive bodies, and the luminous bodies of
         !! its external perturber simulation
         implicit none
         class(swiftest_nbody_system),          intent(in)  :: nbody_system
            !! Swiftest nbody system object
         real(DP),                              intent(in)  :: t
            !! Time
         logical,                               intent(in)  :: lexclude_cb
            !! Leave out the central body
         integer(I4B),                          intent(out) :: nsrc
            !! Number of light sources
         real(DP), dimension(:,:), allocatable, intent(out) :: rsrc
            !! Position of each source relative to the central body
         real(DP), dimension(:),   allocatable, intent(out) :: lum, radius
            !! Luminosity and radius of each source
         real(DP), dimension(:,:), optional,    intent(in)  :: rpl, vpl
            !! Positions and velocities of the massive bodies relative to the central body at time t (default pl%rh, pl%vh)
         real(DP), dimension(:,:), allocatable, optional, intent(out) :: vsrc
            !! Velocity of each source relative to the central body
         integer(I4B), dimension(:), allocatable, optional, intent(out) :: src_id
            !! Which body each source is: 0 for the central body, i for massive body i, -k for external perturber k
         real(DP), dimension(:), allocatable, optional, intent(out) :: gm_src
            !! G*mass of each source
      end subroutine swiftest_radiation_sources

      module subroutine swiftest_radiation_check_eclipse_sources(nbody_system, param)
         !! author: David A. Minton
         !!
         !! Stops the run if the Yarkovsky-Schach (eclipse) torque has no light source to be eclipsed
         implicit none
         class(swiftest_nbody_system), intent(in) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in) :: param
            !! Current run configuration parameters
      end subroutine swiftest_radiation_check_eclipse_sources

      pure elemental module function swiftest_radiation_occulted_fraction(alpha_occ, alpha_src, theta) result(frac)
         !! author: David A. Minton
         !!
         !! Fraction of a uniform source disk hidden by an occulting disk, on a flat sky
         implicit none
         real(DP), intent(in) :: alpha_occ
            !! Angular radius of the occulting body (radians)
         real(DP), intent(in) :: alpha_src
            !! Angular radius of the source (radians)
         real(DP), intent(in) :: theta
            !! Angular separation of their centres (radians)
         real(DP)             :: frac
            !! Fraction of the source hidden, between 0 and 1
      end function swiftest_radiation_occulted_fraction

      pure elemental module function swiftest_radiation_shadow_coefficient(rho, sin_beta, sin_alpha_src) result(c1)
         !! author: David A. Minton
         !!
         !! First Fourier coefficient of the shadow on a circular orbit in the occulter's equatorial plane
         implicit none
         real(DP), intent(in) :: rho
            !! Occulter radius divided by orbital radius
         real(DP), intent(in) :: sin_beta
            !! Sine of the source's declination over the orbital plane
         real(DP), intent(in) :: sin_alpha_src
            !! Sine of the source's angular radius (0 for a point source)
         real(DP)             :: c1
            !! The coefficient; sin(delta/2) / pi for a point source
      end function swiftest_radiation_shadow_coefficient

      pure elemental module function swiftest_radiation_eclipse_factor(rho, sin_beta, sin_alpha_src) result(f)
         !! author: David A. Minton
         !!
         !! The geometric factor of the Yarkovsky-Schach torque: the shadow coefficient times cos(beta), the projection of
         !! the source direction onto the orbital plane (c1 sin(theta_0) of Vokrouhlicky et al. 2007, Eq. 51)
         implicit none
         real(DP), intent(in) :: rho
            !! Occulter radius divided by orbital radius
         real(DP), intent(in) :: sin_beta
            !! Sine of the source's declination over the orbital plane
         real(DP), intent(in) :: sin_alpha_src
            !! Sine of the source's angular radius (0 for a point source)
         real(DP)             :: f
            !! The factor; sqrt(rho**2 - sin(beta)**2) / pi for a point source
      end function swiftest_radiation_eclipse_factor

      pure elemental module function swiftest_radiation_shadow_orbit_average(rho, sin_eps) result(avg)
         !! author: David A. Minton
         !!
         !! Average over a circular orbit of the occulter around a point source of sin(delta/2), the shadow half-width seen
         !! from a circular orbit in the occulter's equatorial plane
         implicit none
         real(DP), intent(in) :: rho
            !! Occulter radius divided by orbital radius
         real(DP), intent(in) :: sin_eps
            !! Sine of the occulter's obliquity
         real(DP)             :: avg
            !! The average
      end function swiftest_radiation_shadow_orbit_average

      pure elemental module function swiftest_radiation_seasonal_lag(lag_angle_constants, emissivity, gamma, albedo, period, &
                                                                    distance) result(zeta)
         !! author: Kaustub P. Anand and David A. Minton
         !!
         !! Thermal lag angle of a body heated with a period, at a distance from a source (Veras et al. 2015, Eqs. 19-20)
         implicit none
         real(DP), intent(in) :: lag_angle_constants
            !! 0.5 (sigma / pi**5)**(1/4) L**(3/4), for the source's luminosity L
         real(DP), intent(in) :: emissivity, gamma, albedo
            !! Emissivity, thermal inertia, and Bond albedo of the body
         real(DP), intent(in) :: period
            !! Period of the heating cycle
         real(DP), intent(in) :: distance
            !! Distance from the source
         real(DP)             :: zeta
            !! Lag angle (radians)
      end function swiftest_radiation_seasonal_lag

      module subroutine swiftest_facet_radiation(self, param, t, dt, torques)
         class(swiftest_nbody_system), target, intent(inout) :: self
         class(swiftest_parameters), intent(in) :: param
         real(DP), intent(in) :: t
         real(DP), optional, intent(in) :: dt
         real(DP), optional, intent(out) :: torques(:,0:)
      end subroutine swiftest_facet_radiation

      module function swiftest_spherical_mask(self, param) result(mask)
         class(swiftest_nbody_system), intent(in) :: self
         class(swiftest_parameters), intent(in) :: param
         logical :: mask(self%pl%nbody)
      end function swiftest_spherical_mask

      module subroutine swiftest_byorp(self, param, t, dt)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
         class(swiftest_parameters), intent(in) :: param
         real(DP), intent(in) :: t
         real(DP), optional, intent(in) :: dt
      end subroutine swiftest_byorp

      module subroutine swiftest_radiation_getacch_pl(pl, nbody_system, param, t, lbary, ldrag)
         implicit none
         class(swiftest_pl),           intent(inout) :: pl
            !! Swiftest massive body object (nbody_system%pl)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         logical,                      intent(in)    :: lbary
            !! The integrator carries barycentric velocities (pl%vb), not heliocentric ones
         logical,                      intent(in)    :: ldrag
            !! Include the Poynting-Robertson drag
      end subroutine swiftest_radiation_getacch_pl

      module subroutine swiftest_radiation_getacch_tp(tp, nbody_system, param, t, lbary, ldrag)
         implicit none
         class(swiftest_tp),           intent(inout) :: tp
            !! Swiftest test particle object (nbody_system%tp)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         logical,                      intent(in)    :: lbary
            !! The integrator carries barycentric velocities (tp%vb, pl%vb), not heliocentric ones
         logical,                      intent(in)    :: ldrag
            !! Include the Poynting-Robertson drag
      end subroutine swiftest_radiation_getacch_tp

      module subroutine swiftest_radiation_velocity_step_pl(pl, nbody_system, param, t, h, lbary)
         implicit none
         class(swiftest_pl),           intent(inout) :: pl
            !! Swiftest massive body object (nbody_system%pl)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the positions
         real(DP),                     intent(in)    :: h
            !! Length of the step
         logical,                      intent(in)    :: lbary
            !! The integrator carries barycentric velocities (pl%vb), not heliocentric ones (pl%vh)
      end subroutine swiftest_radiation_velocity_step_pl

      module subroutine swiftest_radiation_velocity_step_tp(tp, nbody_system, param, t, h, lbary, vbcb)
         implicit none
         class(swiftest_tp),           intent(inout) :: tp
            !! Swiftest test particle object (nbody_system%tp)
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the positions
         real(DP),                     intent(in)    :: h
            !! Length of the step
         logical,                      intent(in)    :: lbary
            !! The integrator carries barycentric velocities (tp%vb), not heliocentric ones (tp%vh)
         real(DP), dimension(:),       intent(in), optional :: vbcb
            !! Barycentric velocity of the central body, with lbary
      end subroutine swiftest_radiation_velocity_step_tp

      module subroutine swiftest_damping_update_planes(nbody_system, param, lforce)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         logical,                      intent(in)    :: lforce
            !! Update the planes whatever the number of steps since the last update
      end subroutine swiftest_damping_update_planes

      module subroutine swiftest_damping_matrix(nbody_system, param, n, lmask, rh, vh, dmat, dvec, ldamped)
         implicit none
         class(swiftest_nbody_system), intent(in)    :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         integer(I4B),                 intent(in)    :: n
            !! Number of test particles
         logical,  dimension(:),       intent(in)    :: lmask
            !! Active test particles
         real(DP), dimension(:,:),     intent(in)    :: rh
            !! Positions of the test particles relative to the central body
         real(DP), dimension(:,:),     intent(in)    :: vh
            !! Velocities of the test particles relative to the central body
         real(DP), dimension(:,:,:),   intent(inout) :: dmat
            !! (NDIM, NDIM, n) Drag matrices, to which the damping is added: the acceleration is -dmat v + dvec
         real(DP), dimension(:,:),     intent(inout) :: dvec
            !! (NDIM, n) Constant parts of the drag, to which the damping is added
         logical,  dimension(:),       intent(out)   :: ldamped
            !! Test particles that are damped
      end subroutine swiftest_damping_matrix

      module subroutine swiftest_facet_radiation_resolve(nbody_system, param)
         !! author: David A. Minton
         !!
         !! Settles whether the run resolves photon forces on the meshes, by the rule the Python frontend applies
         implicit none
         class(swiftest_nbody_system), intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_facet_radiation_resolve

      module subroutine swiftest_radiation_check_sources(nbody_system, param)
         !! author: David A. Minton
         !!
         !! Stops the run if radiation pressure or the Yarkovsky force has no light source, or a sized test particle has no
         !! density
         implicit none
         class(swiftest_nbody_system), intent(in) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in) :: param
            !! Current run configuration parameters
      end subroutine swiftest_radiation_check_sources

      pure module function swiftest_radiation_lit_fraction(rbody, rsrc, rad_src, nocc, rocc, rad_occ) result(f)
         implicit none
         real(DP), dimension(NDIM),   intent(in) :: rbody, rsrc
            !! Positions of the lit body and of the source
         real(DP),                    intent(in) :: rad_src
            !! Radius of the source
         integer(I4B),                intent(in) :: nocc
            !! Number of bodies that may block the light
         real(DP), dimension(:,:),    intent(in) :: rocc
            !! Positions of those bodies
         real(DP), dimension(:),      intent(in) :: rad_occ
            !! Radii of those bodies
         real(DP)                                :: f
            !! Fraction of the source's light that reaches the body, between 0 and 1
      end function swiftest_radiation_lit_fraction

      pure module function swiftest_radiation_accel_one(lum, mass, radius, albedo, d, vrel, inv_c, ldrag) result(acc)
         implicit none
         real(DP),                  intent(in) :: lum, mass, radius, albedo
            !! Luminosity of the source, and mass, radius and Bond albedo of the body
         real(DP), dimension(NDIM), intent(in) :: d, vrel
            !! Position and velocity of the body relative to the source
         real(DP),                  intent(in) :: inv_c
            !! 1/c in system units
         logical,                   intent(in) :: ldrag
            !! Include the Poynting-Robertson drag
         real(DP), dimension(NDIM)             :: acc
            !! Acceleration from radiation pressure and Poynting-Robertson drag, unshadowed
      end function swiftest_radiation_accel_one

   end interface

   interface util_append
      module subroutine swiftest_util_append_arr_info(arr, source, nold, lsource_mask)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout)        :: arr
            !! Destination array
         type(swiftest_particle_info), dimension(:), allocatable, intent(in)           :: source
            !! Array to append
         integer(I4B),                                            intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical,                      dimension(:),              intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine swiftest_util_append_arr_info

      module subroutine swiftest_util_append_arr_kin(arr, source, nold, lsource_mask)
         implicit none
         type(swiftest_kinship), dimension(:), allocatable, intent(inout)        :: arr
            !! Destination array
         type(swiftest_kinship), dimension(:), allocatable, intent(in)           :: source
            !! Array to append
         integer(I4B),                                      intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical,                dimension(:),              intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine swiftest_util_append_arr_kin
   end interface

   interface
      module subroutine swiftest_util_append_body(self, source, lsource_mask)
         implicit none
         class(swiftest_body),  intent(inout) :: self
            !! Swiftest body object
         class(swiftest_body),  intent(in)    :: source
            !! Source object to append
         logical, dimension(:), intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine swiftest_util_append_body

      module subroutine swiftest_util_append_pl(self, source, lsource_mask)
         implicit none
         class(swiftest_pl),    intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_body),  intent(in)    :: source
            !! Source object to append
         logical, dimension(:), intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine swiftest_util_append_pl

      module subroutine swiftest_util_append_tp(self, source, lsource_mask)
         implicit none
         class(swiftest_tp),    intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_body),  intent(in)    :: source
            !! Source object to append
         logical, dimension(:), intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine swiftest_util_append_tp

      module subroutine swiftest_util_coord_b2h_pl(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_b2h_pl

      module subroutine swiftest_util_coord_b2h_tp(self, cb)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_cb), intent(in)    :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_b2h_tp

      module subroutine swiftest_util_coord_h2b_pl(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_h2b_pl

      module subroutine swiftest_util_coord_h2b_tp(self, cb)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_cb), intent(in)    :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_h2b_tp

      module subroutine swiftest_util_coord_vb2vh_pl(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_vb2vh_pl

      module subroutine swiftest_util_coord_vb2vh_tp(self, vbcb)
         implicit none
         class(swiftest_tp),     intent(inout) :: self
            !! Swiftest test particle object
         real(DP), dimension(:), intent(in)    :: vbcb
            !! Barycentric velocity of the central body
      end subroutine swiftest_util_coord_vb2vh_tp

      module subroutine swiftest_util_coord_vh2vb_pl(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_vh2vb_pl

      module subroutine swiftest_util_coord_vh2vb_tp(self, vbcb)
         implicit none
         class(swiftest_tp),     intent(inout) :: self
            !! Swiftest test particle object
         real(DP), dimension(:), intent(in)    :: vbcb
            !! Barycentric velocity of the central body
      end subroutine swiftest_util_coord_vh2vb_tp

      module subroutine swiftest_util_coord_rh2rb_pl(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_rh2rb_pl

      module subroutine swiftest_util_coord_rh2rb_tp(self, cb)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_cb), intent(in) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_coord_rh2rb_tp

      module subroutine swiftest_util_copy_particle_info(self, source)
         implicit none
         class(swiftest_particle_info),  intent(inout) :: self
            !! Particle information object to copy into
         class(swiftest_particle_info),  intent(in)    :: source
            !! Particle information object to copy from
      end subroutine swiftest_util_copy_particle_info

      module subroutine swiftest_util_copy_particle_info_arr(source, dest, idx)
         implicit none
         class(swiftest_particle_info), dimension(:), intent(in)             :: source
            !! Source object to copy into
         class(swiftest_particle_info), dimension(:), intent(inout)          :: dest
            !! Swiftest body object with particle metadata information object
         integer(I4B),                  dimension(:), intent(in),   optional :: idx
            !! Optional array of indices to draw the source object
      end subroutine swiftest_util_copy_particle_info_arr

      module subroutine swiftest_util_dealloc_body(self)
         implicit none
         class(swiftest_body),  intent(inout) :: self
            !! Swiftest body object
      end subroutine swiftest_util_dealloc_body

      module subroutine swiftest_util_dealloc_kin(self)
         implicit none
         class(swiftest_kinship), intent(inout) :: self
            !! Swiftest kinship object
      end subroutine swiftest_util_dealloc_kin

      module subroutine swiftest_util_dealloc_cb(self)
         implicit none
         class(swiftest_cb), intent(inout) :: self
            !! Swiftest central body object
      end subroutine swiftest_util_dealloc_cb

      module subroutine swiftest_util_dealloc_pl(self)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
      end subroutine swiftest_util_dealloc_pl

      module subroutine swiftest_util_dealloc_storage(self)
         implicit none
         class(swiftest_storage), intent(inout) :: self
            !! Swiftest storage object
      end subroutine swiftest_util_dealloc_storage

      module subroutine swiftest_util_dealloc_system(self)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
      end subroutine swiftest_util_dealloc_system

      module subroutine swiftest_util_dealloc_tp(self)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest test particle object
      end subroutine swiftest_util_dealloc_tp

      module subroutine swiftest_util_fill_body(self, inserts, lfill_list)
         implicit none
         class(swiftest_body),  intent(inout) :: self
            !! Swiftest body object
         class(swiftest_body),  intent(in)    :: inserts
            !! Swiftest body object to be inserted
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine swiftest_util_fill_body

      module subroutine swiftest_util_fill_pl(self, inserts, lfill_list)
         implicit none
         class(swiftest_pl),    intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_body),  intent(in)    :: inserts
            !! Swiftest body object to be inserted
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine swiftest_util_fill_pl

      module subroutine swiftest_util_fill_tp(self, inserts, lfill_list)
         implicit none
         class(swiftest_tp),    intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_body),  intent(in)    :: inserts
            !! Swiftest body object to be inserted
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine swiftest_util_fill_tp
   end interface

   interface util_fill
      module subroutine swiftest_util_fill_arr_info(keeps, inserts, lfill_list)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         type(swiftest_particle_info), dimension(:), allocatable, intent(in)    :: inserts
            !! Array of values to insert into keep
         logical,                      dimension(:),              intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine swiftest_util_fill_arr_info

      module subroutine swiftest_util_fill_arr_kin(keeps, inserts, lfill_list)
         implicit none
         type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         type(swiftest_kinship), dimension(:), allocatable, intent(in)    :: inserts
            !! Array of values to insert into keep
         logical,                dimension(:),              intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine swiftest_util_fill_arr_kin
   end interface

   interface
      pure module function swiftest_util_nextra_state_pl(self) result(n)
         implicit none
         class(swiftest_pl), intent(in) :: self
            !! Swiftest massive body object
         integer(I4B)                   :: n
            !! Number of extra per-body state values
      end function swiftest_util_nextra_state_pl

      pure module function swiftest_util_extra_state_name_pl(self, k) result(name)
         implicit none
         class(swiftest_pl), intent(in) :: self
            !! Swiftest massive body object
         integer(I4B),       intent(in) :: k
            !! Index of the extra state value, 1 to nextra_state()
         character(len=:), allocatable  :: name
            !! Column name in pl_states.arrows
      end function swiftest_util_extra_state_name_pl

      pure module function swiftest_util_get_extra_state_pl(self, k, i) result(val)
         implicit none
         class(swiftest_pl), intent(in) :: self
            !! Swiftest massive body object
         integer(I4B),       intent(in) :: k
            !! Index of the extra state value, 1 to nextra_state()
         integer(I4B),       intent(in) :: i
            !! Index of the body
         real(DP)                       :: val
            !! The value
      end function swiftest_util_get_extra_state_pl

      module subroutine swiftest_util_set_extra_state_pl(self, k, i1, i2, vals)
         implicit none
         class(swiftest_pl),     intent(inout) :: self
            !! Swiftest massive body object
         integer(I4B),           intent(in)    :: k
            !! Index of the extra state value, 1 to nextra_state()
         integer(I4B),           intent(in)    :: i1, i2
            !! First and last index of the bodies to set
         real(DP), dimension(:), intent(in)    :: vals
            !! Values for bodies i1 to i2
      end subroutine swiftest_util_set_extra_state_pl
   end interface

   interface
      pure module subroutine swiftest_util_flatten_eucl_ij_to_k(n, i, j, k)
         !$omp declare simd(swiftest_util_flatten_eucl_ij_to_k)
         implicit none
         integer(I4B), value, intent(in)  :: n
            !! Number of bodies
         integer(I4B), value, intent(in)  :: i
            !! Index of the ith body
         integer(I4B), value, intent(in)  :: j
            !! Index of the jth body
         integer(I8B),        intent(out) :: k
            !! Index of the flattened matrix
      end subroutine swiftest_util_flatten_eucl_ij_to_k

      pure module subroutine swiftest_util_flatten_eucl_k_to_ij(n, k, i, j)
         implicit none
         integer(I4B), intent(in)  :: n
            !! Number of bodies
         integer(I8B), intent(in)  :: k
            !! Index of the flattened matrix
         integer(I4B), intent(out) :: i
            !! Index of the ith body
         integer(I4B), intent(out) :: j
            !! Index of the jth body
      end subroutine swiftest_util_flatten_eucl_k_to_ij

      module subroutine swiftest_util_flatten_eucl_plpl(self, param)
         implicit none
         class(swiftest_pl),         intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine

      module subroutine swiftest_util_flatten_eucl_pltp(self, pl, param)
         implicit none
         class(swiftest_tp),         intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_pl),         intent(in)    :: pl
            !! Swiftest massive body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine

      module subroutine swiftest_util_get_energy_and_momentum_system(self, param, pe_pairs)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(in)    :: param
            !! Current run configuration parameters
         real(DP), optional,                intent(in)    :: pe_pairs
            !! The pair potential energy of the massive bodies, when the caller already knows it. The O(N^2) pair sum is then
            !! skipped
      end subroutine swiftest_util_get_energy_and_momentum_system

      module subroutine swiftest_util_get_idvalues_system(self, idvals)
         implicit none
         class(swiftest_nbody_system),       target, intent(in)  :: self
            !! Encounter snapshot object
         integer(I4B), dimension(:), allocatable, intent(out) :: idvals
            !! Array of all id values saved in this snapshot
      end subroutine swiftest_util_get_idvalues_system
   end interface

   interface swiftest_util_get_potential_energy
      module subroutine swiftest_util_get_potential_energy_flat(npl, nplpl, k_plpl, lmask, GMcb, Gmass, mass, rb, pe, &
                                                                GMtiny, GMfull, pe_pairs)
         implicit none
         integer(I4B),                 intent(in)  :: npl
            !! Number of massive bodies
         integer(I8B),                 intent(in)  :: nplpl
            !! Number of massive body pairs in `k_plpl`
         integer(I4B), dimension(:,:), intent(in)  :: k_plpl
            !! Index pairs of the massive bodies, shape (2, `nplpl`)
         logical,      dimension(:),   intent(in)  :: lmask
            !! Mask of the bodies that contribute
         real(DP),                     intent(in)  :: GMcb
            !! G*mass of the central body
         real(DP),     dimension(:),   intent(in)  :: Gmass
            !! G*mass of each body
         real(DP),     dimension(:),   intent(in)  :: mass
            !! Mass of each body
         real(DP),     dimension(:,:), intent(in)  :: rb
            !! Position vectors of the bodies, shape (NDIM, `npl`); measured from the central body when `GMcb` is nonzero
         real(DP),                     intent(out) :: pe
            !! Total potential energy
         real(DP),     optional,       intent(in)  :: GMtiny
            !! G*mass below which a body is semi-interacting (default 0: no semi-interacting bodies)
         real(DP),     optional,       intent(in)  :: GMfull
            !! G*mass at or above which a body interacts with semi-interacting bodies (default `GMtiny`)
         real(DP),     optional,       intent(out) :: pe_pairs
            !! The part of `pe` from pairs of bodies, without the central body term
      end subroutine swiftest_util_get_potential_energy_flat

      module subroutine swiftest_util_get_potential_energy_triangular(npl, lmask, GMcb, Gmass, mass, rb, pe, GMtiny, GMfull, &
                                                                      pe_pairs)
         implicit none
         integer(I4B),                 intent(in)  :: npl
            !! Number of massive bodies
         logical,      dimension(:),   intent(in)  :: lmask
            !! Mask of the bodies that contribute
         real(DP),                     intent(in)  :: GMcb
            !! G*mass of the central body
         real(DP),     dimension(:),   intent(in)  :: Gmass
            !! G*mass of each body
         real(DP),     dimension(:),   intent(in)  :: mass
            !! Mass of each body
         real(DP),     dimension(:,:), intent(in)  :: rb
            !! Position vectors of the bodies, shape (NDIM, `npl`); measured from the central body when `GMcb` is nonzero
         real(DP),                     intent(out) :: pe
            !! Total potential energy
         real(DP),     optional,       intent(in)  :: GMtiny
            !! G*mass below which a body is semi-interacting (default 0: no semi-interacting bodies)
         real(DP),     optional,       intent(in)  :: GMfull
            !! G*mass at or above which a body interacts with semi-interacting bodies (default `GMtiny`)
         real(DP),     optional,       intent(out) :: pe_pairs
            !! The part of `pe` from pairs of bodies, without the central body term
      end subroutine swiftest_util_get_potential_energy_triangular
   end interface

   interface
      module subroutine swiftest_util_sort_pl_canonical(pl)
         implicit none
         class(swiftest_pl), intent(inout) :: pl
            !! Swiftest massive body object
      end subroutine swiftest_util_sort_pl_canonical

      pure module subroutine swiftest_util_sort_key_then_id(key, id, ind)
         implicit none
         real(DP),     dimension(:),              intent(in)  :: key
            !! Sort key of each body
         integer(I4B), dimension(:),              intent(in)  :: id
            !! Id of each body
         integer(I4B), dimension(:), allocatable, intent(out) :: ind
            !! Index array: key(ind(:)) is in ascending order, and so is id(ind(:)) where keys are equal
      end subroutine swiftest_util_sort_key_then_id

      pure module function swiftest_util_sort_is_identity(ind) result(lidentity)
         implicit none
         integer(I4B), dimension(:), allocatable, intent(in) :: ind
            !! Sorted index array from util_sort
         logical                                             :: lidentity
            !! True if ind leaves every body where it is (or is not allocated), so rearranging by it would change nothing
      end function swiftest_util_sort_is_identity

      elemental module function swiftest_util_pair_interacts(Gm1, Gm2, GMtiny, GMfull) result(linteract)
         implicit none
         real(DP), intent(in) :: Gm1
            !! G*mass of the first body
         real(DP), intent(in) :: Gm2
            !! G*mass of the second body
         real(DP), intent(in) :: GMtiny
            !! G*mass below which a body is semi-interacting
         real(DP), intent(in) :: GMfull
            !! G*mass at or above which a body interacts with semi-interacting bodies
         logical              :: linteract
            !! True if the two bodies attract each other
      end function swiftest_util_pair_interacts

      pure module function swiftest_util_binding_energy_change(GM, R, dGM, dR, GU) result(dbe)
         implicit none
         real(DP), intent(in) :: GM  !! G*mass of the body before the change
         real(DP), intent(in) :: R   !! Radius of the body before the change
         real(DP), intent(in) :: dGM !! Change in G*mass
         real(DP), intent(in) :: dR  !! Change in radius
         real(DP), intent(in) :: GU  !! Gravitational constant
         real(DP)             :: dbe !! Change in the self-gravitational binding energy -3 G M**2 / (5 R)
      end function swiftest_util_binding_energy_change

      pure module function swiftest_util_spin_energy_change_length(L, dLmag, I, dI) result(dke)
         implicit none
         real(DP), intent(in) :: L     !! Length of the spin angular momentum before the change
         real(DP), intent(in) :: dLmag !! Change in that length
         real(DP), intent(in) :: I     !! Moment of inertia (about the spin axis) before the change
         real(DP), intent(in) :: dI    !! Change in the moment of inertia
         real(DP)             :: dke   !! Change in the spin energy L**2 / (2 I)
      end function swiftest_util_spin_energy_change_length

      pure module function swiftest_util_spin_energy_change(L, dL, I, dI) result(dke)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: L   !! Spin angular momentum before the change
         real(DP), dimension(NDIM), intent(in) :: dL  !! Change in spin angular momentum
         real(DP),                  intent(in) :: I   !! Moment of inertia (about the spin axis) before the change
         real(DP),                  intent(in) :: dI  !! Change in the moment of inertia
         real(DP)                              :: dke !! Change in the spin energy |L|**2 / (2 I)
      end function swiftest_util_spin_energy_change

      module subroutine swiftest_util_mark_state_changed_system(self, param, lpositions)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         logical, intent(in) :: lpositions
            !! True if the positions changed as well as the velocities
      end subroutine swiftest_util_mark_state_changed_system

      module subroutine swiftest_util_register_ledger_entries_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_register_ledger_entries_system

      module subroutine swiftest_util_register_force_ledger_entries_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_register_force_ledger_entries_system

      module function swiftest_util_register_ledger_system(self, name) result(id)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         character(len=*),             intent(in)    :: name
            !! Name of the process
         integer(I4B)                                :: id
            !! Index of the ledger entry
      end function swiftest_util_register_ledger_system

      pure module function swiftest_util_get_ledger_id_system(self, name) result(id)
         implicit none
         class(swiftest_nbody_system), target, intent(in) :: self
            !! Swiftest nbody system object
         character(len=*),             intent(in) :: name
            !! Name of the process
         integer(I4B)                             :: id
            !! Index of the ledger entry, or 0 if there is none
      end function swiftest_util_get_ledger_id_system

      module subroutine swiftest_util_book_ledger_system(self, id, dE, dL, dGM)
         implicit none
         class(swiftest_nbody_system),        target, intent(inout) :: self
            !! Swiftest nbody system object
         integer(I4B),                        intent(in)    :: id
            !! Index of the ledger entry
         real(DP),                  optional, intent(in)    :: dE
            !! Change in nbody_system energy
         real(DP), dimension(NDIM), optional, intent(in)    :: dL
            !! Change in nbody_system angular momentum
         real(DP),                  optional, intent(in)    :: dGM
            !! Change in nbody_system G*mass
      end subroutine swiftest_util_book_ledger_system

      module subroutine swiftest_util_generate_collision_system(self, param, t)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the collision
      end subroutine swiftest_util_generate_collision_system

      pure module subroutine swiftest_util_get_ledger_totals_system(self, E, L, GM)
         implicit none
         class(swiftest_nbody_system), target, intent(in)  :: self
            !! Swiftest nbody system object
         real(DP),                     intent(out) :: E
            !! Sum of the energy changes over all ledger entries
         real(DP), dimension(NDIM),    intent(out) :: L
            !! Sum of the angular momentum changes over all ledger entries
         real(DP),                     intent(out) :: GM
            !! Sum of the G*mass changes over all ledger entries
      end subroutine swiftest_util_get_ledger_totals_system

      module subroutine swiftest_util_begin_ledger_accel_system(self, pl)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_pl),           intent(inout) :: pl
            !! Massive bodies whose accelerations are set aside
      end subroutine swiftest_util_begin_ledger_accel_system

      module subroutine swiftest_util_end_ledger_accel_system(self, pl, id)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_pl),           intent(inout) :: pl
            !! Massive bodies whose accelerations are restored
         integer(I4B),                 intent(in)    :: id
            !! Ledger entry of the process whose acceleration was just computed
      end subroutine swiftest_util_end_ledger_accel_system

      module subroutine swiftest_util_store_ledger_accel_system(self, id, ah)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         integer(I4B),                 intent(in)    :: id
            !! Ledger entry of the process
         real(DP), dimension(:,:),     intent(in)    :: ah
            !! The acceleration of the process on each body
      end subroutine swiftest_util_store_ledger_accel_system

      module subroutine swiftest_util_set_ledger_rate_system(self, id, rate)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         integer(I4B),                 intent(in)    :: id
            !! Ledger entry of the process
         real(DP),                     intent(in)    :: rate
            !! The rate at which the process changes the energy of the system
      end subroutine swiftest_util_set_ledger_rate_system

      module subroutine swiftest_util_book_ledger_kick_system(self, pl, v, dt, lbarycentric)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_pl),           intent(in)    :: pl
            !! Massive bodies that were just kicked with their total acceleration pl%ah
         real(DP), dimension(:,:),     intent(in)    :: v
            !! Velocities after the kick: barycentric (pl%vb) or heliocentric (pl%vh), as selected by lbarycentric
         real(DP),                     intent(in)    :: dt
            !! Length of the kick
         logical,                      intent(in)    :: lbarycentric
            !! True if v is barycentric with the central body velocity set by momentum balance (democratic heliocentric
            !! integrators); false if v is heliocentric (WHM)
      end subroutine swiftest_util_book_ledger_kick_system
   end interface

   interface
      module subroutine swiftest_util_get_vals_storage(self, idvals, tvals)
         implicit none
         class(swiftest_storage),              intent(in)  :: self
            !! Swiftest storage object
         integer(I4B), dimension(:), allocatable, intent(out) :: idvals
            !! Array of all id values in all snapshots
         real(DP),     dimension(:), allocatable, intent(out) :: tvals
            !! Array of all time values in all snapshots
      end subroutine swiftest_util_get_vals_storage

      module subroutine swiftest_util_index_array(ind_arr, n)
         implicit none
         integer(I4B), dimension(:), allocatable, intent(inout) :: ind_arr
            !! Index array. Input is a pre-existing index array where n /= size(ind_arr).
            !! Output is a new index array ind_arr = [1, 2, ... n]
         integer(I4B),                            intent(in)    :: n
            !! The new size of the index array
      end subroutine swiftest_util_index_array

      module subroutine swiftest_util_index_map_storage(self)
         implicit none
         class(swiftest_storage), intent(inout) :: self
            !! Swiftest storage object
      end subroutine swiftest_util_index_map_storage

      module subroutine swiftest_util_make_impactors_pl(self, idx)
         implicit none
         class(swiftest_pl),         intent(inout) :: self
            !! Massive body object
         integer(I4B), dimension(:), intent(in)    :: idx
            !! Array holding the indices of the two bodies involved in the collision)
      end subroutine swiftest_util_make_impactors_pl

      module subroutine swiftest_util_peri(n, m, r, v, atp, q, isperi, tdir)
         implicit none
         integer(I4B),                 intent(in)    :: n
            !! Number of bodies
         real(DP),     dimension(:),   intent(in)    :: m
            !! Mass term (mu for HELIO coordinates, and Gmtot for BARY)
         real(DP),     dimension(:,:), intent(in)    :: r
            !! Position vectors (rh for HELIO coordinates, rb for BARY)
         real(DP),     dimension(:,:), intent(in)    :: v
            !! Position vectors (vh for HELIO coordinates, rb for BARY)
         real(DP),     dimension(:),   intent(out)   :: atp
            !! Semimajor axis
         real(DP),     dimension(:),   intent(out)   :: q
            !! Periapsis
         integer(I4B), dimension(:),   intent(inout) :: isperi
            !! Periapsis passage flag
         real(DP),                     intent(in)    :: tdir
            !! Direction of time: the sign of the step (-1 for a backward run)
      end subroutine swiftest_util_peri

      module subroutine swiftest_util_peri_body(self, nbody_system, param)
         implicit none
         class(swiftest_body),         intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_peri_body

      module subroutine swiftest_util_rearray_pl(self, nbody_system, param)
         implicit none
         class(swiftest_pl),           intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_rearray_pl

      module subroutine swiftest_util_rearray_tp(self, nbody_system, param)
         implicit none
         class(swiftest_tp),           intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_rearray_tp

      module subroutine swiftest_util_rescale_system(self, param, mscale, dscale, tscale)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters. Returns with new values of the scale vectors and GU
         real(DP),                          intent(in)    :: mscale, dscale, tscale
            !! Scale factors for mass, distance, and time units, respectively.
      end subroutine swiftest_util_rescale_system

      module subroutine swiftest_util_reset_kinship_pl(self, idx)
         implicit none
         class(swiftest_pl),         intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B), dimension(:), intent(in)    :: idx
            !! Index array of bodies to reset
      end subroutine swiftest_util_reset_kinship_pl


   end interface


   interface util_resize
      module subroutine swiftest_util_resize_arr_info(arr, nnew)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                                            intent(in)    :: nnew
            !! New size
      end subroutine swiftest_util_resize_arr_info

      module subroutine swiftest_util_resize_arr_kin(arr, nnew)
         implicit none
         type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                                       intent(in)    :: nnew
            !! New size
      end subroutine swiftest_util_resize_arr_kin
   end interface

   interface
      module subroutine swiftest_util_save_discard_body(self, ldiscard_mask, nbody_system, snapshot)
         implicit none
         class(swiftest_body), intent(inout) :: self
            !! Swiftest body object
         logical, dimension(:), intent(in) :: ldiscard_mask
            !! Logical mask indicating which elements to discard
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(base_nbody_system), target, intent(inout) :: snapshot
            !! Nbody system object to store the snapshot of the discard system
      end subroutine swiftest_util_save_discard_body

      module subroutine swiftest_util_set_beg_end_pl(self, rbeg, rend, vbeg, tbeg, tend)
         implicit none
         class(swiftest_pl),       intent(inout)          :: self
            !! Swiftest massive body object
         real(DP), dimension(:,:), intent(in),   optional :: rbeg
            !! Position vectors at beginning of step
         real(DP), dimension(:,:), intent(in),   optional :: rend
            !! Positions vectors at end of step
         real(DP), dimension(:,:), intent(in),   optional :: vbeg
            !! Velocity vectors at the beginning of the step (used by RMVS)
         real(DP),                 intent(in),   optional :: tbeg
            !! Time of rbeg (required with rbeg)
         real(DP),                 intent(in),   optional :: tend
            !! Time of rend (required with rend)
      end subroutine swiftest_util_set_beg_end_pl

      pure module function swiftest_util_nsteps(t0, tstop, dt) result(n)
         implicit none
         real(DP), intent(in) :: t0
            !! Time of the grid's origin
         real(DP), intent(in) :: tstop
            !! Time to reach
         real(DP), intent(in) :: dt
            !! Step
         integer(I8B)         :: n
            !! Number of steps
      end function swiftest_util_nsteps

      module function swiftest_util_r_at_pl(self, t) result(r)
         implicit none
         class(swiftest_pl), target, intent(in) :: self
            !! Swiftest massive body object
         real(DP),                   intent(in) :: t
            !! Time
         real(DP), dimension(:,:), pointer      :: r
            !! Heliocentric positions of the massive bodies at time t
      end function swiftest_util_r_at_pl

      module subroutine swiftest_util_set_ir3h(self)
         implicit none
         class(swiftest_body), intent(inout) :: self
            !! Swiftest body object
      end subroutine swiftest_util_set_ir3h

      module subroutine swiftest_util_set_msys(self)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody_system object
      end subroutine swiftest_util_set_msys

      module subroutine swiftest_util_set_mu_pl(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_set_mu_pl

      module subroutine swiftest_util_set_mu_tp(self, cb)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_set_mu_tp

      module subroutine swiftest_util_set_particle_info(self, name, particle_type, status, origin_type, origin_time, collision_id, &
                                               origin_rh, origin_vh, discard_time, discard_rh, discard_vh, discard_body_id, &
                                               parent_id, discard_collision_id)
         implicit none
         class(swiftest_particle_info), intent(inout)           :: self
            !! Particle information object
         character(len=*),              intent(in),    optional :: name
            !! Non-unique name
         character(len=*),              intent(in),    optional :: particle_type
            !! String containing a description of the particle type (e.g. Central Body, Massive Body, Test Particle)
         character(len=*),              intent(in),    optional :: status
            !! Particle status description: Active, Merged, Fragmented, etc.
         character(len=*),              intent(in),    optional :: origin_type
            !! String containing a description of the origin of the particle (e.g. Initial Conditions, Disruption, etc.)
         real(DP),                      intent(in),    optional :: origin_time
            !! The time of the particle's formation
         integer(I4B),                  intent(in),    optional :: collision_id
            !! The ID fo the collision that formed the particle
         real(DP), dimension(:),        intent(in),    optional :: origin_rh
            !! The heliocentric distance vector at the time of the particle's formation
         real(DP), dimension(:),        intent(in),    optional :: origin_vh
            !! The heliocentric velocity vector at the time of the particle's formation
         real(DP),                      intent(in),    optional :: discard_time
            !! The time of the particle's discard
         real(DP), dimension(:),        intent(in),    optional :: discard_rh
            !! The heliocentric distance vector at the time of the particle's discard
         real(DP), dimension(:),        intent(in),    optional :: discard_vh
            !! The heliocentric velocity vector at the time of the particle's discard
         integer(I4B),                  intent(in),    optional :: discard_body_id
            !! The id of the other body involved in the discard (-1 if no other body involved)
         integer(I4B),                  intent(in),    optional :: parent_id
            !! The id of the parent body that spawned this fragment (-1 for initial conditions)
         integer(I4B),                  intent(in),    optional :: discard_collision_id
            !! The id of the collision event that discarded this body (0 if active)
      end subroutine swiftest_util_set_particle_info

      module subroutine swiftest_util_dealloc_body_registry(self)
         implicit none
         class(swiftest_body_registry), intent(inout) :: self
            !! Body registry object
      end subroutine swiftest_util_dealloc_body_registry

      pure module function swiftest_util_find_body_registry(self, id) result(idx)
         implicit none
         class(swiftest_body_registry), intent(in) :: self
            !! Body registry
         integer(I4B),                  intent(in) :: id
            !! Id of the body
         integer(I4B) :: idx
            !! Row of the body in the registry, or 0 if it is not there
      end function swiftest_util_find_body_registry

      module subroutine swiftest_util_upsert_body_registry(self, id, info, albedo, emissivity, rot_k, gamma, k2, Q, tlag, &
                                                           luminosity, heat_capacity, byorp_accel)
         implicit none
         class(swiftest_body_registry), intent(inout) :: self
            !! Body registry object
         integer(I4B),                  intent(in)    :: id
            !! Id of the body to insert or update
         class(swiftest_particle_info), intent(in)    :: info
            !! Particle information of the body
         real(DP), optional,            intent(in)    :: albedo
            !! Bond albedo of the body (left unchanged if absent)
         real(DP), optional,            intent(in)    :: emissivity
            !! Emissivity of the body for Yarkovsky calculations (left unchanged if absent)
         real(DP), optional,            intent(in)    :: rot_k
            !! Rotation-rate constant of the body for Yarkovsky calculations (left unchanged if absent)
         real(DP), optional,            intent(in)    :: gamma
            !! Thermal inertia of the body for Yarkovsky calculations (left unchanged if absent)
         real(DP), optional,            intent(in)    :: k2
            !! Tidal Love number of the body (left unchanged if absent)
         real(DP), optional,            intent(in)    :: Q
            !! Tidal quality factor of the body (left unchanged if absent)
         real(DP), optional,            intent(in)    :: tlag
            !! Tidal time lag of the body in simulation time units (left unchanged if absent)
         real(DP), optional,            intent(in)    :: luminosity
            !! Luminosity of the body
         real(DP), optional,            intent(in)    :: byorp_accel
         !! Signed acceleration along the secondary body frame +y axis (DU / TU**2)
         real(DP), optional,            intent(in)    :: heat_capacity
            !! Specific heat capacity of the body for the Yarkovsky thermal model (left unchanged if absent)
      end subroutine swiftest_util_upsert_body_registry

      module subroutine swiftest_util_record_cb_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object; its central body is recorded in the body registry
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_record_cb_system

      module subroutine swiftest_util_record_pl_system(self, pl, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object whose body registry is updated
         class(swiftest_pl),           intent(in)    :: pl
            !! Massive bodies to record
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_record_pl_system

      module subroutine swiftest_util_record_tp_system(self, tp)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object whose body registry is updated
         class(swiftest_tp),           intent(in)    :: tp
            !! Test particles to record
      end subroutine swiftest_util_record_tp_system

      module subroutine swiftest_util_set_rhill(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_set_rhill

      module subroutine swiftest_util_set_renc_I4B(self, scale)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         integer(I4B),       intent(in)    :: scale
            !! Input scale factor (multiplier of Hill's sphere size)
      end subroutine swiftest_util_set_renc_I4B

      module subroutine swiftest_util_set_renc_DP(self, scale)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         real(DP),           intent(in)    :: scale
            !! Input scale factor (multiplier of Hill's sphere size)
      end subroutine swiftest_util_set_renc_DP

      module subroutine swiftest_util_set_rhill_approximate(self, cb)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb), intent(inout) :: cb
            !! Swiftest central body object
      end subroutine swiftest_util_set_rhill_approximate

      module subroutine swiftest_util_frame_taken_system(self)
         implicit none
         class(swiftest_nbody_system), intent(inout) :: self
            !! Swiftest nbody system object
      end subroutine swiftest_util_frame_taken_system

      module subroutine swiftest_util_snapshot_system(self, param, nbody_system, t, arg)
         implicit none
         class(swiftest_storage),      intent(inout)        :: self
            !! Swiftest storage object
         class(swiftest_parameters),   intent(inout)        :: param
            !! Current run configuration parameters
         class(swiftest_nbody_system), target, intent(inout)        :: nbody_system
            !! Swiftest nbody system object to store
         real(DP),                     intent(in), optional :: t
            !! Time of snapshot if different from nbody_system time
         character(*),                 intent(in), optional :: arg
            !! Optional argument (needed for extended storage type used in collision snapshots)
      end subroutine swiftest_util_snapshot_system
   end interface


   interface util_sort_rearrange
      module subroutine swiftest_util_sort_rearrange_arr_info(arr, ind, n)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B),                 dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I4B),                                            intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
      end subroutine swiftest_util_sort_rearrange_arr_info

      pure module subroutine swiftest_util_sort_rearrange_arr_kin(arr, ind, n)
         implicit none
         type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B),           dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I4B),                                      intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
      end subroutine swiftest_util_sort_rearrange_arr_kin

   end interface util_sort_rearrange

   interface
      module subroutine swiftest_util_sort_rearrange_body(self, ind)
         implicit none
         class(swiftest_body),               intent(inout) :: self
            !! Swiftest body object
         integer(I4B),         dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine swiftest_util_sort_rearrange_body

      module subroutine swiftest_util_sort_rearrange_pl(self, ind)
         implicit none
         class(swiftest_pl),                 intent(inout) :: self
            !! Swiftest massive body object
         integer(I4B),         dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine swiftest_util_sort_rearrange_pl

      module subroutine swiftest_util_sort_rearrange_tp(self, ind)
         implicit none
         class(swiftest_tp),                 intent(inout) :: self
            !! Swiftest test particle object
         integer(I4B),         dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine swiftest_util_sort_rearrange_tp

      module subroutine swiftest_util_sort_body(self, sortby, ascending)
         implicit none
         class(swiftest_body), intent(inout) :: self
            !! Swiftest body object
         character(*),         intent(in)    :: sortby
            !! Sorting attribute
         logical,              intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine swiftest_util_sort_body

      module subroutine swiftest_util_sort_pl(self, sortby, ascending)
         implicit none
         class(swiftest_pl), intent(inout) :: self
            !! Swiftest body object
         character(*),       intent(in)    :: sortby
            !! Sorting attribute
         logical,            intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine swiftest_util_sort_pl

      module subroutine swiftest_util_sort_tp(self, sortby, ascending)
         implicit none
         class(swiftest_tp), intent(inout) :: self
            !! Swiftest body object
         character(*),       intent(in)    :: sortby
            !! Sorting attribute
         logical,            intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine swiftest_util_sort_tp

   end interface

   interface util_spill
      module subroutine swiftest_util_spill_arr_info(keeps, discards, lspill_list, ldestructive)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical,                      dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discardss
         logical,                                                 intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine swiftest_util_spill_arr_info

      module subroutine swiftest_util_spill_arr_kin(keeps, discards, lspill_list, ldestructive)
         implicit none
         type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         type(swiftest_kinship), dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical,                dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discardss
         logical,                                           intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine swiftest_util_spill_arr_kin
   end interface

   interface
      module subroutine swiftest_util_spill_body(self, discards, lspill_list, ldestructive)
         implicit none
         class(swiftest_body),  intent(inout) :: self
            !! Swiftest body object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine swiftest_util_spill_body

      module subroutine swiftest_util_spill_pl(self, discards, lspill_list, ldestructive)
         implicit none
         class(swiftest_pl),    intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine swiftest_util_spill_pl

      module subroutine swiftest_util_spill_tp(self, discards, lspill_list, ldestructive)
         implicit none
         class(swiftest_tp),    intent(inout) :: self
            !! Swiftest test particle object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine swiftest_util_spill_tp

   end interface

   interface
      module subroutine swiftest_util_valid_id_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system object
         class(swiftest_parameters),        intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_util_valid_id_system

      module subroutine swiftest_util_version()
         implicit none
      end subroutine swiftest_util_version
   end interface

#ifdef COARRAY
   interface
      module subroutine swiftest_coarray_balance_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_coarray_balance_system

      module subroutine swiftest_coarray_collect_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_coarray_collect_system

      module subroutine swiftest_coarray_distribute_system(self, param)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: self
            !! Swiftest nbody system
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine swiftest_coarray_distribute_system
   end interface

   interface coclone
      module subroutine swiftest_coarray_component_clone_info(var, src_img)
         implicit none
         type(swiftest_particle_info), intent(inout) :: var
            !! Variable to be cloned
         integer(I4B), intent(in), optional :: src_img
            !! Source image to clone from (default 1)
      end subroutine swiftest_coarray_component_clone_info

      module subroutine swiftest_coarray_component_clone_info_arr1D(var, src_img)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: var
            !! Variable to be cloned
         integer(I4B), intent(in), optional :: src_img
            !! Source image to clone from (default 1)
      end subroutine swiftest_coarray_component_clone_info_arr1D

      module subroutine swiftest_coarray_coclone_param(param)
         implicit none
         type(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters, broadcast from image 1
      end subroutine swiftest_coarray_coclone_param
   end interface

   interface coscatter
      module subroutine swiftest_coarray_component_scatter_info_arr1D(var, counts, src_img)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: var
            !! Variable to be scattered; on exit, each image holds only its own block of the source image's array
         integer(I4B), dimension(:), intent(in) :: counts
            !! Number of bodies that go to each image (the same on all images)
         integer(I4B), intent(in), optional :: src_img
            !! Source image to scatter from (default 1)
      end subroutine swiftest_coarray_component_scatter_info_arr1D
   end interface

   interface cocollect
      module subroutine swiftest_coarray_component_collect_info_arr1D(var, dest_img)
         implicit none
         type(swiftest_particle_info), dimension(:), allocatable, intent(inout) :: var
            !! Variable to be collected
         integer(I4B), intent(in), optional :: dest_img
            !! Destination image to collect to (default 1)
      end subroutine
   end interface

#endif

   contains
      subroutine swiftest_final_kin(self)
         !! author: David A. Minton
         !!
         !! Finalize the swiftest kinship object - deallocates all allocatables
         implicit none
         ! Argument
         type(swiftest_kinship),  intent(inout) :: self
            !! SyMBA kinship object
         call self%dealloc()
         return
      end subroutine swiftest_final_kin


      subroutine swiftest_final_storage(self)
         !! author: David A. Minton
         !!
         !! Finalizer for the storage data type
         implicit none
         ! Arguments
         type(swiftest_storage), intent(inout) :: self
            !! Swiftest storage object
         call self%dealloc()
         return
      end subroutine swiftest_final_storage

end module swiftest
