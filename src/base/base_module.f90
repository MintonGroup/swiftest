! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module base
         !! author: The Purdue Swiftest Team -  David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
         !!
         !! Base type definitions. This allows the collision and encounter modules to be defined before the swiftest module.
         !!
   use globals
#ifdef COARRAY
   use coarray
#endif
   implicit none
   public

   !> User defined parameters that are read in from the parameters input file.
   !>    Each parameter is initialized to a default values.
   type, abstract :: base_parameters
      character(STRMAX) :: integrator
         !! Name of the nbody integrator used. For an extension's integrator this is the built-in integrator it runs as
      character(STRMAX) :: extension = ""
         !! Name of the extension's integrator the run uses, such as one built on SyMBA outside this repository (see
         !! swiftest_extension.f90). Empty for a built-in integrator
      character(STRMAX) :: param_file_name
         !! The name of the parameter file
      real(DP)  :: t0 =  0.0_DP
         !! Integration reference time
      real(DP) :: tstart = -1.0_DP
         !! Integration start time
      real(DP) :: tstop = -1.0_DP
         !! Integration stop time
      real(DP) :: dt = -1.0_DP
         !! Time step
      real(DP) :: tgrid = 0.0_DP
         !! Origin of the grid of steps: step iloop ends at tgrid + iloop * dt. It is T0, unless a restart changed the
         !! step, which starts the grid afresh at the restart time (swiftest_arrow_read_step_grid)
      real(DP) :: tgrid_prev = 0.0_DP
         !! On a restart, the origin of the grid of steps of the run it continues
      real(DP) :: dt_prev = 0.0_DP
         !! On a restart, the step of the run it continues
      logical :: lregrid = .false.
         !! A restart that changed the step, so that its grid of steps starts at its restart time
      integer(I8B) :: iloop = 0_I8B
         !! Main loop counter
      integer(I8B) :: nloops = 0_I8B
         !! Total number of loops to execute
      integer(I8B) :: istart = 0_I8B
         !! Starting index for loop counter
      integer(I4B) :: iout = 0
         !! Output cadence counter
      integer(I4B) :: idump = 0
         !! Dump cadence counter
      integer(I4B)      :: nout                 = 0
         !! Current output step
      integer(I4B)      :: istep                = 0
         !! Current value of istep (used for time stretching)
      character(STRMAX) :: incbfile             = CB_INFILE
         !! Name of input file for the central body
      character(STRMAX) :: inplfile             = PL_INFILE
         !! Name of input file for massive bodies
      character(STRMAX) :: intpfile             = TP_INFILE
         !! Name of input file for test particles
      character(STRMAX) :: nc_in                = NC_INFILE
         !! Name of system input file or directory for binary/Arrow IPC input
      character(STRMAX) :: in_type              = "ARROW"
         !! Data representation type of input data files
      character(STRMAX) :: in_form              = "XV"
         !! Format of input data files ("EL" or ["XV"])
      integer(I4B)      :: istep_out            =  1
         !! Number of time steps between saved outputs
      integer(I4B)      :: nstep_out            = -1
         !! Total number of saved outputs
      real(DP)          :: fstep_out            = 1.0_DP
         !! The output step time stretching factor
      logical           :: ltstretch            = .false.
         !! Whether to employ time stretching or not
      character(STRMAX) :: outfile              = BIN_OUTFILE
         !! Name of output binary file
      character(STRMAX) :: out_type             = "ARROW"
         !! Binary format of output file
      character(STRMAX) :: out_form             = "XV"
         !! Data to write to output file
      character(STRMAX) :: out_stat             = 'NEW'
         !! Open status for output binary file
      integer(I4B)      :: dump_cadence         = -1
         !! When the buffered output frames are written to file: 1 as each frame is taken, n > 1 every n frames, 0 only at
         !! the end of the run. Unset (-1), Swiftest chooses: see dump_interval
      real(DP)          :: dump_interval        = 60.0_DP
         !! With dump_cadence unset, the buffered output frames are written once this many seconds of wall time have passed
         !! since the last write (or sooner, if the buffer grows large): a run with cheap frames writes them in batches and
         !! one with costly frames writes each as it is taken
      real(DP)          :: rmin                 = -1.0_DP
         !! Minimum heliocentric radius for test particle
      real(DP)          :: rmax                 = -1.0_DP
         !! Maximum heliocentric radius for test particle
      real(DP)          :: rmaxu                = -1.0_DP
         !! Maximum unbound heliocentric radius for test particle
      real(DP)          :: qmin                 = -1.0_DP
         !! Minimum pericenter distance for test particle
      character(STRMAX) :: qmin_coord           = "HELIO"
         !! Coordinate frame to use for qmin (["HELIO"] or "BARY")
      logical           :: lqmin_bary           = .false.
         !! qmin_coord is "BARY". Set by the parameter reader so the step does not compare strings
      real(DP)          :: qmin_alo             = -1.0_DP
         !! Minimum semimajor axis for qmin
      real(DP)          :: qmin_ahi             = -1.0_DP
         !! Maximum semimajor axis for qmin
      real(QP)          :: MU2KG                = -1.0_QP
         !! Converts mass units to grams
      real(QP)          :: TU2S                 = -1.0_QP
         !! Converts time units to seconds
      real(QP)          :: DU2M                 = -1.0_QP
         !! Converts distance unit to centimeters
      character(NAMELEN) :: MU_name             = ""
         !! MU_NAME: the display name of the mass unit (such as MSun, kg or a name of the user's own). It only labels the
         !! unit, which MU2KG defines; it is kept so that output and restarts carry it
      character(NAMELEN) :: DU_name             = ""
         !! DU_NAME: the display name of the distance unit
      character(NAMELEN) :: TU_name             = ""
         !! TU_NAME: the display name of the time unit
      real(DP)          :: GU                   = -1.0_DP
         !! Universal gravitational constant in the system units
      real(DP)          :: inv_c2               = -1.0_DP
         !! Inverse speed of light squared in the system units
      real(DP)          :: sigma_sys            = -1.0_DP
         !! Stefan-Boltzmann constant in system units (SIGMA converted to system units)
      real(DP)          :: yark_radius_threshold_sys = -1.0_DP
         !! Threshold radius for calculating the Yarkovsky effect on a body (YARK_RADIUS_THRESHOLD in m, converted to system
         !! units in the code)
      real(DP)          :: GMTINY               = -1.0_DP
         !! Smallest G*mass that is fully gravitating
      real(DP)          :: min_GMfrag           = -1.0_DP
         !! Smallest G*mass that can be produced in a fragmentation event
      real(DP)          :: nfrag_reduction      =  30.0_DP
         !! Reduction factor for limiting the number of collision fragments
      integer(I4B)      :: nfrag_max            =  100
         !! The number of fragments Fraggle makes from a collision whose debris has the reference mass nfrag_ref_GM
      real(DP)          :: nfrag_ref_GM         =  0.0_DP
         !! G*mass of the debris that makes nfrag_max fragments. When it is positive, the number of fragments grows as the cube
         !! root of the debris mass, and nfrag_reduction is not used. Zero keeps the logarithmic rule.
      real(DP)          :: bounce_mass_ratio    =  0.0_DP
         !! Fraggle resolves a disruption as a bounce when the smaller body has less than this fraction of the larger body's
         !! mass. Zero turns this off.
      real(DP)          :: restitution          =  1.0_DP
         !! Coefficient of restitution of bouncing collisions: the ratio of the separation speed to the approach speed along
         !! the line joining the centers
      integer(I4B), dimension(:), allocatable :: seed
         !! Random seeds for fragmentation modeling
      logical           :: lmtiny_pl            = .false.
         !! Include semi-interacting massive bodies
      character(STRMAX) :: collision_model      = "FRAGGLE"
         !! The Coll
      character(NAMELEN):: collision_geometry   = "SPHERE"
         !! What stands in for a body in collision detection: SPHERE (its radius), ELLIPSOID (its ellipsoid) or SHAPE
         !! (its shape model). A body without the one asked for falls back to its ellipsoid, then to its radius.
      integer(I4B)      :: icollision_geometry  = COLLISION_GEOMETRY_SPHERE
         !! Integer code of collision_geometry, set by the parameter reader
      real(DP)          :: shape_gravity_inner  = 1.5_DP
         !! Inside this many outer radii of its shape, the central body's shape gravity is the polyhedron's alone
      real(DP)          :: shape_gravity_outer  = 2.0_DP
         !! Beyond this many outer radii of its shape, the central body's shape gravity is its spherical harmonics alone;
         !! between the two the potentials are blended
      character(STRMAX) :: encounter_save       = "NONE"
         !! Indicate if and how encounter data should be saved
      logical           :: lenc_save_trajectory = .false.
         !! Indicates that when encounters are saved, the full trajectory through recursion steps are saved
      logical           :: lenc_save_closest    = .false.
         !! Indicates that when encounters are saved, the closest approach distance between pairs of bodies is saved
      character(NAMELEN):: interaction_loops    = "ADAPTIVE"
         !! Method used to compute interaction loops.
         !!    Options are "TRIANGULAR", "FLAT", or "ADAPTIVE"
      character(NAMELEN):: encounter_check_plpl = "SORTSWEEP"
         !! Method used to compute pl-pl encounter checks.
         !!    Options are "TRIANGULAR" or "SORTSWEEP"
      character(NAMELEN):: encounter_check_pltp = "SORTSWEEP"
         !! Method used to compute pl-tp encounter checks.
         !!    Options are "TRIANGULAR" or "SORTSWEEP"
      logical           :: lcoarray             = .false.
         !! Use Coarrays for test particle parallelization.

      ! The following are not set by the user, but instead are determined by the input value of INTERACTION_LOOPS
      logical :: lflatten_interactions     = .false.
         !! Use the flattened upper triangular matrix for pl-pl interaction loops
      logical :: lencounter_sas_plpl       = .false.
         !! Use the Sort and Sweep algorithm to prune the encounter list before checking for close encounters
      logical :: lencounter_sas_pltp       = .false.
         !! Use the Sort and Sweep algorithm to prune the encounter list before checking for close encounters

      ! Logical flags to turn on or off various features of the code
      logical :: lrhill_present = .false.
         !! Hill radii are given as an input rather than calculated by the code (can be used to  inflate close encounter regions
         !! manually)
      logical :: lextra_force   = .false.
         !! User defined force function turned on
      logical :: lbig_discard   = .false.
         !! Save big bodies on every discard
      logical :: lclose         = .true.
         !! Turn on close encounters
      logical :: lclose_plpl    = .true.
         !! Check for close encounters and collisions between massive bodies in SyMBA
      logical :: lenergy        = .true.
         !! Track the total energy of the system
      logical :: lnon_spherical_cb = .false.
         !! Calculate acceleration from oblate central body (automatically turns true if nonzero J2, J4, or c_lm is input)
      logical :: lrotation      = .true.
         !! Include rotation states of big bodies
      logical :: lrigid_rotation = .false.
         !! Some massive bodies carry an attitude (pl%attitude) and rotate as free rigid bodies instead of about a fixed principal
         !! axis. Set by the frontend when any body is given an attitude
      logical :: lfigure_response = .false.
         !! Some bodies with an attitude deform in response to their spin and the tides (swiftest_figure_deform). Set when
         !! the initial conditions give one a relaxation time
      integer(I4B) :: nfacet_state = 0
      integer(I4B) :: nfigure_mode = 0
         !! The most relaxation modes of any figure that responds, which sets the width of the deformation columns of the
         !! frames (swiftest_figure)
      logical :: lfigure_core = .false.
         !! Some bodies whose figure responds have a fluid core (swiftest_figure%core_inertia), whose angular velocity the
         !! frames save
      logical :: lgr            = .true.
         !! Turn on GR
      logical :: lgr_pseudovel  = .false.
         !! The velocities the integrator carries are the pseudovelocities of Saha & Tremaine (1994), as they are for the
         !! integrators that fold general relativity into their Kepler drift. Set from lgr and the integrator when the
         !! parameters are read. The output, restart files and the user see true velocities either way.
      character(STRMAX) :: composition = ""
         !! T+U composition. An omitted selection uses PEFRL.
      real(DP) :: ias15_epsilon = 1.0e-9_DP
         !! Accuracy of the IAS15 integrator's adaptive sub-steps (Pham, Rein & Spiegel 2024). Zero takes fixed sub-steps the
         !! length of the step, dt
      logical :: ltides         = .false.
         !! Include tidal dissipation
      logical :: lradiation_enabled = .true.
         !! RADIATION_ENABLED: the master switch of the effects of radiation. False turns all of them off
      logical :: lfacet_radiation_request = .true.
         !! FACET_RADIATION: resolve photon forces and torques on the illuminated rotating meshes wherever they apply
      logical :: lfacet_radiation = .false.
         !! Whether the run resolves them: FACET_RADIATION, resolved against the run by swiftest_facet_radiation_resolve
      character(NAMELEN) :: facet_self_interaction = "HEATING"
         !! What the facets of a mesh do to each other's light: NONE, SHADOW (block sunlight), RECAPTURE (also take back the
         !! momentum of the light they catch) or HEATING (also absorb, scatter and re-emit it)
      integer(I4B) :: ifacet_self = FACET_SELF_HEATING
         !! Integer code of facet_self_interaction, set by the parameter reader
      integer(I4B) :: facet_view_rays = 256
         !! Rays traced from each facet for the view factors
      logical :: lfacet_mutual_heating = .false.
         !! The meshes also receive the light that the other meshes scatter and radiate
      logical :: lradiation     = .false.
         !! Include radiation pressure and Poynting-Robertson drag from the luminous bodies, on the massive bodies and on the
         !! test particles that have a size
      real(DP) :: radiation_shadow_rmin = 0.0_DP
         !! Smallest radius of a massive body that can cast a shadow for the radiation forces (system units); 0 lets every
         !! massive body with a radius cast one
      logical :: lthermal_pl = .false.
         !! The massive bodies carry albedo, emissivity, thermal inertia and rot_k (set from lyarkovsky and lradiation)
      logical :: lyarkovsky = .false.
         !! Turn on Yarkovsky effect
      character(STRMAX) :: yarkovsky_model = "VOKROUHLICKY"
         !! Yarkovsky model: ["VOKROUHLICKY"] or "VERAS"
      integer(I4B) :: iyarkovsky_model = YARKOVSKY_MODEL_VOKROUHLICKY
         !! Integer code of yarkovsky_model, set by the parameter reader
      real(DP) :: yarkovsky_rho_cp = 1.02e6_DP
         !! Surface volumetric heat capacity in J/(m^3 K), independent of bulk density
      real(DP) :: yark_rho_cp_sys = -1.0_DP
         !! Volumetric heat capacity in simulation units
      integer(I4B) :: yarkovsky_nlayer = 32
         !! Number of radial layers of the thermal state that each body carries for the Yarkovsky force (VOKROUHLICKY
         !! model); more layers resolve the seasonal temperature wave better, at a cost proportional to their number
      logical :: lyarkovsky_schach = .false.
         !! Turn on Yarkovsky-Schach effect
      logical :: ltp_physical = .false.
         !! Test particles carry physical properties (radius, density, albedo, emissivity, rot_k, gamma and spin), for the
         !! non-gravitational forces. Set when the input (or, on a restart, the output) gives test particles a radius
      logical :: lno_output = .false.
         !! Internal: this process writes no output. Set for the external perturber simulation on every Coarray image but
         !! the first, which all step it alike while only the first writes its files
      logical :: ltp_migration = .false.
         !! Test particles carry a migration timescale tau_a, the e-folding time of the semimajor axis under the drag
         !! -v / (2 tau_a). Set when the input (or, on a restart, the output) gives test particles a tau_a
      logical :: ltp_damping = .false.
         !! Damp the random part of the test particles' orbits, relative to the mean plane and mean eccentricity vector of
         !! their annulus, an approximation of collisional damping in a ring. Set by the parameter reader when
         !! tp_damping_tau_e or tp_damping_tau_i is positive
      real(DP) :: tp_damping_tau_e = 0.0_DP
         !! E-folding time of the difference between a test particle's eccentricity vector and its annulus's mean, under the
         !! radial drag -2 (v_r - v_f) rhat / tau_e (see swiftest_damping.f90); 0 for none
      real(DP) :: tp_damping_tau_i = 0.0_DP
         !! E-folding time of the test particles' inclination to the mean plane of their annulus under the drag
         !! -2 (v . n) n / tau_i, where n is the plane's normal; 0 for none
      integer(I4B) :: tp_damping_nbin = 1
         !! Number of annuli, of equal width in distance from the central body between tp_damping_rmin and tp_damping_rmax
      real(DP) :: tp_damping_rmin = 0.0_DP
         !! Inner edge of the innermost annulus (system units)
      real(DP) :: tp_damping_rmax = 0.0_DP
         !! Outer edge of the outermost annulus (system units); 0 for none, with a single annulus. Test particles outside
         !! the annuli are not damped
      integer(I4B) :: tp_damping_plane_steps = 100
         !! Steps between updates of the annuli's mean planes and eccentricity vectors, which are also updated after every
         !! output frame
      logical           :: lringmoons           = .false.
         !! RINGMOONS: a Ringmoons ring and seeds ride on the system as an add-on, under SyMBA or under IAS15 with
         !! CHK_CLOSE
      logical           :: lringmoons_conversions = .false.
         !! RINGMOONS_CONVERSIONS: seeds that grow past MIN_GMFRAG become massive bodies, and bodies that are too small or
         !! inside the rigid Roche limit become seeds. Without the keyword this is on whenever MIN_GMFRAG is positive
      logical           :: lringmoons_conversions_given = .false.
         !! RINGMOONS_CONVERSIONS was set, by the parameter file or by an integrator alias
      integer(I4B)      :: ringmoons_nbins = 0
         !! RINGMOONS_NBINS: number of radial bins of the ring (0 if not given). The ring of a new run must have it
      real(DP)          :: ringmoons_r_inner = -1.0_DP
         !! RINGMOONS_R_INNER: inner edge of the ring grid at the start of the run (DU; not given if not positive). The
         !! edges then follow the central body as it accretes ring material
      real(DP)          :: ringmoons_r_outer = -1.0_DP
         !! RINGMOONS_R_OUTER: outer edge of the ring grid at the start of the run (DU; not given if not positive)
      real(DP)          :: ringmoons_particle_radius = -1.0_DP
         !! RINGMOONS_PARTICLE_RADIUS: radius of the ring particles (DU; not given if not positive)
      real(DP)          :: ringmoons_particle_density = -1.0_DP
         !! RINGMOONS_PARTICLE_DENSITY: bulk density of the ring particles (MU / DU^3; not given if not positive)
      real(DP)          :: ringmoons_albedo = -1.0_DP
         !! RINGMOONS_ALBEDO: Bond albedo of the ring particles, for the Yarkovsky-Schach torque (not given if negative)
      real(DP)          :: ringmoons_emissivity = -1.0_DP
         !! RINGMOONS_EMISSIVITY: emissivity of the ring particles, for the Yarkovsky-Schach torque (not given if negative)
      real(DP)          :: ringmoons_rot_k = -1.0_DP
         !! RINGMOONS_ROT_K: rotational constant K of the ring particles, for the Yarkovsky-Schach torque (not given if
         !! negative)
      real(DP)          :: ringmoons_gamma = -1.0_DP
         !! RINGMOONS_GAMMA: thermal inertia of the ring particles, for the Yarkovsky-Schach torque (system units; not
         !! given if negative)
      character(STRMAX) :: ring_file            = RING_FILE
         !! Name of binary file for ring data in Ringmoons
      character(STRMAX), dimension(:), allocatable :: ext_param_name
         !! Names of the parameters that belong to an extension (see swiftest_extension_owns_param), which the extension
         !! parses itself. They are written back out unchanged, so restarts keep them
      character(STRMAX), dimension(:), allocatable :: ext_param_value
         !! Values of the extension parameters, as text
      logical :: lext_pert = .false.
         !! A child simulation of external perturbers drives a tidal field on this one (set when ext_pert_dir is given)
      character(STRMAX) :: ext_pert_dir = ""
         !! Directory of the external perturber (child) simulation, relative to the run directory. It holds the child's own
         !! param.in, initial conditions and output
      character(STRMAX) :: ext_pert_integrator = "WHM"
         !! Integrator of the external perturber simulation
      integer(I4B) :: ext_pert_host_id = -1
         !! Id, in the external perturber simulation, of the body that stands for this whole system (its barycenter, with
         !! the total mass of this system's central body and massive bodies)
      integer(I4B), dimension(:), allocatable :: ext_pert_direct
         !! Ids, in the external perturber simulation, of the bodies that act on this system directly. The others are
         !! integrated in the external perturber simulation, and so move the host, but exert no tidal field here. If not
         !! allocated, all of them act directly
      integer(I4B) :: ext_pert_nsub = 1
         !! Number of steps of this simulation per step of the external perturber simulation (K)
      character(STRMAX) :: ext_pert_interp = "HERMITE"
         !! Interpolation of the perturbers' positions between the external perturber simulation's steps: ["HERMITE"] (cubic
         !! Hermite, from positions and velocities at both ends) or "LINEAR" (positions only, for comparison)
      logical :: lext_pert_linear = .false.
         !! .true. if ext_pert_interp is "LINEAR", set by the parameter reader

      ! Initial values to pass to the energy report subroutine (usually only used in the case of a restart, otherwise these will be
      ! updated with initial conditions values)
      real(DP)                  :: E_orbit_orig = 0.0_DP
         !! Initial orbital energy
      real(DP)                  :: GMtot_orig   = 0.0_DP
         !! Initial system mass
      real(DP), dimension(NDIM) :: L_total_orig = 0.0_DP
         !! Initial total angular momentum vector
      real(DP), dimension(NDIM) :: L_orbit_orig = 0.0_DP
         !! Initial orbital angular momentum
      real(DP), dimension(NDIM) :: L_rot_orig  = 0.0_DP
         !! Initial rotational angular momentum vector
      real(DP), dimension(NDIM) :: L_escape     = 0.0_DP
         !! Angular momentum of escaped bodies (used for bookeeping)
      real(DP)                  :: GMescape     = 0.0_DP
         !! Mass of bodies that escaped the system (used for bookeeping)
      real(DP)                  :: E_collisions = 0.0_DP
         !! Energy lost from system due to collisions
      real(DP)                  :: E_untracked  = 0.0_DP
         !! Energy gained from system due to escaped bodies
      logical                   :: lfirstenergy = .true.
         !! This is the first time computing energe
      logical                   :: lfirstkick   = .true.
         !! Initiate the first kick in a symplectic step
      logical                   :: lrestart     = .false.
         !! Indicates whether or not this is a restarted run
      logical                   :: lforce_restart = .false.
         !! Set before reading the parameter file to restart whatever it says (the external perturber simulation of a
         !! restarted run)
      character(NAMELEN)       :: display_style
         !! Style of the output display [{"PROGRESS"}, "CLASSIC", "QUIET", "COMPACT"]).
      integer(I4B)             :: display_unit = OUTPUT_UNIT
         !! File unit number for display (either to stdout or to a log file)
      logical                  :: log_output  = .false.
         !! Logs the output to file instead of displaying it on the terminal

      ! Future features not implemented or in development
      logical :: lbyorp = .false.
         !! Apply the prescribed body-frame BYORP recoil of massive secondaries
      logical :: lyorp      = .false.
         !! Turn on YORP effect
      logical :: lyarkovsky_pl = .false.
         !! Turn on Yarkovsky effect for planetary systems (planetary IR emission + Yarkovsky-Schach (YS) effect)
   contains
      procedure :: dealloc => base_util_dealloc_param
      procedure(abstract_io_dump_param),      deferred :: dump
      procedure(abstract_io_param_reader),    deferred :: reader
      procedure(abstract_io_param_writer),    deferred :: writer
      procedure(abstract_io_read_in_param),   deferred :: read_in
   end type base_parameters

   abstract interface
      subroutine abstract_io_dump_param(self, param_file_name)
         import base_parameters
         implicit none
         class(base_parameters), intent(in)    :: self
            !! Output collection of parameters
         character(len=*),      intent(in)    :: param_file_name
            !! Parameter input file name (i.e. param.in)
      end subroutine abstract_io_dump_param

      subroutine abstract_io_param_reader(self, unit, iotype, v_list, iostat, iomsg)
         import base_parameters, I4B
         implicit none
         class(base_parameters), intent(inout) :: self
            !! Collection of parameters
         integer(I4B),           intent(in)    :: unit
            !! File unit number
         character(len=*),       intent(in)    :: iotype
            !! Dummy argument passed to the  input/output procedure contains the  text from the char-literal-constant, prefixed with
            !! DT. If you do not include a char-literal-constant, the iotype argument contains  only DT.
         character(len=*),       intent(in)    :: v_list(:)
            !! The first element passes the integrator code to the reader
         integer(I4B),           intent(out)   :: iostat
               !! IO status code
         character(len=*),       intent(inout) :: iomsg
            !! Message to pass if iostat /= 0
      end subroutine abstract_io_param_reader

      subroutine abstract_io_param_writer(self, unit, iotype, v_list, iostat, iomsg)
         import base_parameters, I4B
         implicit none
         class(base_parameters), intent(in)    :: self
            !! Collection of parameters
         integer(I4B),           intent(in)    :: unit
            !! File unit number
         character(len=*),       intent(in)    :: iotype
            !! Dummy argument passed to the  input/output procedure contains the

            !!    text from the char-literal-constant, prefixed with DT. If you do

            !!    not include a char-literal-constant, the iotype argument contains

            !!    only DT.
         integer(I4B),           intent(in)    :: v_list(:)
            !! Not used in this procedure
         integer(I4B),           intent(out)   :: iostat
            !! IO status code
         character(len=*),       intent(inout) :: iomsg
            !! Message to pass if iostat /= 0
      end subroutine abstract_io_param_writer

      subroutine abstract_io_read_in_param(self, param_file_name)
         import base_parameters
         implicit none
         class(base_parameters), intent(inout) :: self
            !! Current run configuration parameters
         character(len=*),       intent(in)    :: param_file_name
            !! Parameter input file name (i.e. param.in)
      end subroutine abstract_io_read_in_param
   end interface


   type :: base_storage_frame
      class(*), allocatable :: item
   contains
      procedure :: store         => base_util_copy_store
            !! Stores a snapshot of the nbody system so that later it can be

            !!    retrieved for saving to file.
      generic   :: assignment(=) => store
      final     ::                  base_final_storage_frame
   end type


   type, abstract :: base_storage

         !! An class that establishes the pattern for various storage objects
      integer(I4B) :: nframes
         !! Total number of frames that can be stored An class that establishes the pattern for various storage objects
      type(base_storage_frame), dimension(:), allocatable :: frame
         !! Array of stored frames
      integer(I4B)                                        :: iframe = 0
         !! Index of the last frame stored in the system
      integer(I4B)                                        :: nid
         !! Number of unique id values in all saved snapshots
      integer(I4B),             dimension(:), allocatable :: idvals
         !! The set of unique id values contained in the snapshots
      integer(I4B),             dimension(:), allocatable :: idmap
         !! The id value -> index map
      integer(I4B)                                        :: nt
         !! Number of unique time values in all saved snapshots
      real(DP),                 dimension(:), allocatable :: tvals
         !! The set of unique time values contained in the snapshots
      integer(I4B),             dimension(:), allocatable :: tmap
         !! The t value -> index map
   contains
      procedure :: dealloc => base_util_dealloc_storage
         !! Deallocates all allocatables
      procedure :: reset   => base_util_reset_storage
         !! Resets the storage object back to its original state by removing all of the saved items from the storage frames
      procedure :: resize  => base_util_resize_storage
         !! Resizes storage if it is too small
      procedure :: setup   => base_util_setup_storage
         !! Sets up a storage system with a set number of frames
      procedure :: save    => base_util_snapshot_save
         !! Takes a snapshot of the current system
   end type base_storage


   !> Class definition for the particle origin information object. This object is used to track time, location, and collisional
   !> regime of fragments produced in collisional events.
   type, abstract :: base_particle_info
   end type base_particle_info


   !> An abstract class for a generic collection of Swiftest bodies
   type, abstract :: base_object
   contains
      procedure(abstract_util_dealloc_object), deferred :: dealloc
   end type base_object

   abstract interface
      subroutine abstract_util_dealloc_object(self)
         import base_object
         implicit none
         class(base_object), intent(inout) :: self
            !! Generic Swiftest object type
      end subroutine abstract_util_dealloc_object
   end interface


   !> Class definition for the kinship relationships used in bookkeeping multiple collisions bodies in a single time step.
   type, abstract :: base_kinship
   end type base_kinship


   !> An abstract class for a basic Swiftest nbody system
   type, abstract :: base_nbody_system
   end type base_nbody_system


   interface util_append
      module procedure base_util_append_arr_char_string
      module procedure base_util_append_arr_DP
      module procedure base_util_append_arr_DPvec
      module procedure base_util_append_arr_I4B
      module procedure base_util_append_arr_logical
   end interface

   interface util_fill
      module procedure base_util_fill_arr_char_string
      module procedure base_util_fill_arr_DP
      module procedure base_util_fill_arr_DPvec
      module procedure base_util_fill_arr_I4B
      module procedure base_util_fill_arr_logical
   end interface

   interface util_resize
      module procedure base_util_resize_arr_char_string
      module procedure base_util_resize_arr_DP
      module procedure base_util_resize_arr_DPvec
      module procedure base_util_resize_arr_I4B
      module procedure base_util_resize_arr_logical
   end interface

   interface util_sort
      module procedure base_util_sort_i4b
      module procedure base_util_sort_index_i4b
      module procedure base_util_sort_index_I4B_I8Bind
      module procedure base_util_sort_index_I8B_I8Bind
      module procedure base_util_sort_sp
      module procedure base_util_sort_index_sp
      module procedure base_util_sort_dp
      module procedure base_util_sort_index_dp
   end interface

   interface util_sort_rearrange
      module procedure base_util_sort_rearrange_arr_char_string
      module procedure base_util_sort_rearrange_arr_DP
      module procedure base_util_sort_rearrange_arr_DPvec
      module procedure base_util_sort_rearrange_arr_I4B
      module procedure base_util_sort_rearrange_arr_I4B_I8Bind
      module procedure base_util_sort_rearrange_arr_logical
      module procedure base_util_sort_rearrange_arr_logical_I8Bind
   end interface

   interface util_spill
      module procedure base_util_spill_arr_char_string
      module procedure base_util_spill_arr_DP
      module procedure base_util_spill_arr_DPvec
      module procedure base_util_spill_arr_I4B
      module procedure base_util_spill_arr_I8B
      module procedure base_util_spill_arr_logical
   end interface

   interface util_unique
      module procedure base_util_unique_DP
      module procedure base_util_unique_I4B
   end interface

   contains

      subroutine base_util_append_arr_char_string(arr, source, nold, lsource_mask)
         !! author: David A. Minton
         !!
         !! Append a single array of character string type onto another. If the destination array is not allocated, or is not big
         !! enough, this will allocate space for it.
         implicit none
         ! Arguments
         character(len=STRMAX), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         character(len=STRMAX), dimension(:), allocatable, intent(in)    :: source
            !! Array to append
         integer(I4B), intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at  arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical, dimension(:), intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
         ! Internals
         integer(I4B) :: nnew, nsrc, nend_orig

         if (.not.allocated(source)) return

         if (present(lsource_mask)) then
            nsrc = count(lsource_mask(:))
         else
            nsrc = size(source)
         end if
         if (nsrc == 0) return

         if (.not.allocated(arr)) then
            nend_orig = 0
            allocate(arr(nsrc))
         else
            if (present(nold)) then
               nend_orig = nold
            else
               nend_orig = size(arr)
            end if
            call util_resize(arr, nend_orig + nsrc)
         end if
         nnew = nend_orig + nsrc

         if (present(lsource_mask)) then
            arr(nend_orig + 1:nnew) = pack(source(1:size(lsource_mask)), lsource_mask(:))
         else
            arr(nend_orig + 1:nnew) = source(1:nsrc)
         end if

         return
      end subroutine base_util_append_arr_char_string


      subroutine base_util_append_arr_DP(arr, source, nold, lsource_mask)
         !! author: David A. Minton
         !!
         !! Append a single array of double precision type onto another. If the destination array is not allocated, or is not big
         !! enough, this will allocate space for it.
         implicit none
         ! Arguments
         real(DP), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         real(DP), dimension(:), allocatable, intent(in) :: source
            !! Array to append
         integer(I4B), intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical,  dimension(:), intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
         ! Internals
         integer(I4B) :: nnew, nsrc, nend_orig

         if (.not.allocated(source)) return

         if (present(lsource_mask)) then
            nsrc = count(lsource_mask(:))
         else
            nsrc = size(source)
         end if
         if (nsrc == 0) return

         if (.not.allocated(arr)) then
            nend_orig = 0
            allocate(arr(nsrc))
         else
            if (present(nold)) then
               nend_orig = nold
            else
               nend_orig = size(arr)
            end if
            call util_resize(arr, nend_orig + nsrc)
         end if
         nnew = nend_orig + nsrc

         if (present(lsource_mask)) then
            arr(nend_orig + 1:nnew) = pack(source(1:size(lsource_mask)), lsource_mask(:))
         else
            arr(nend_orig + 1:nnew) = source(1:nsrc)
         end if

         return
      end subroutine base_util_append_arr_DP


      subroutine base_util_append_arr_DPvec(arr, source, nold, lsource_mask)
         !! author: David A. Minton
         !!
         !! Append a single array of double precision vectors of size (m, n) onto another, usually m = NDIM. If the destination
         !! array is not allocated, or is not big enough, this will allocate space for it, with the source's first extent.
         implicit none
         ! Arguments
         real(DP), dimension(:,:), allocatable, intent(inout) :: arr
            !! Destination array
         real(DP), dimension(:,:), allocatable, intent(in) :: source
            !! Array to append
         integer(I4B), intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical,  dimension(:), intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
         ! Internals
         integer(I4B) :: nnew, nsrc, nend_orig, j

         if (.not.allocated(source)) return

         if (present(lsource_mask)) then
            nsrc = count(lsource_mask(:))
         else
            nsrc = size(source, dim=2)
         end if
         if (nsrc == 0) return

         if (.not.allocated(arr)) then
            nend_orig = 0
            allocate(arr(size(source, dim=1), nsrc))
         else
            if (present(nold)) then
               nend_orig = nold
            else
               nend_orig = size(arr, dim=2)
            end if
            call util_resize(arr, nend_orig + nsrc)
         end if
         nnew = nend_orig + nsrc

         if (present(lsource_mask)) then
            do j = 1, size(arr, dim=1)
               arr(j, nend_orig + 1:nnew) = pack(source(j, 1:size(lsource_mask)), lsource_mask(:))
            end do
         else
            arr(:, nend_orig + 1:nnew) = source(:, 1:nsrc)
         end if

         return
      end subroutine base_util_append_arr_DPvec


      subroutine base_util_append_arr_I4B(arr, source, nold, lsource_mask)
         !! author: David A. Minton
         !!
         !! Append a single array of integer(I4B) onto another. If the destination array is not allocated, or is not big enough,
         !! this will allocate space for it.
         implicit none
         ! Arguments
         integer(I4B), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B), dimension(:), allocatable, intent(in)    :: source
            !! Array to append
         integer(I4B), intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical, dimension(:), intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
         ! Internals
         integer(I4B) :: nnew, nsrc, nend_orig

         if (.not.allocated(source)) return

         if (present(lsource_mask)) then
            nsrc = count(lsource_mask(:))
         else
            nsrc = size(source)
         end if
         if (nsrc == 0) return

         if (.not.allocated(arr)) then
            nend_orig = 0
            allocate(arr(nsrc))
         else
            if (present(nold)) then
               nend_orig = nold
            else
               nend_orig = size(arr)
            end if
            call util_resize(arr, nend_orig + nsrc)
         end if
         nnew = nend_orig + nsrc

         if (present(lsource_mask)) then
            arr(nend_orig + 1:nnew) = pack(source(1:size(lsource_mask)), lsource_mask(:))
         else
            arr(nend_orig + 1:nnew) = source(1:nsrc)
         end if

         return
      end subroutine base_util_append_arr_I4B


      subroutine base_util_append_arr_logical(arr, source, nold, lsource_mask)
         !! author: David A. Minton
         !!
         !! Append a single array of logical type onto another. If the destination array is not allocated, or is not big enough,
         !! this will allocate space for it.
         implicit none
         ! Arguments
         logical, dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         logical, dimension(:), allocatable, intent(in)    :: source
            !! Array to append
         integer(I4B), intent(in), optional :: nold
            !! Extent of original array. If passed, the source array will begin at arr(nold+1).
            !! Otherwise, the size of arr will be used.
         logical, dimension(:), intent(in), optional :: lsource_mask
            !! Logical mask indicating which elements to append to
         ! Internals
         integer(I4B) :: nnew, nsrc, nend_orig

         if (.not.allocated(source)) return

         if (present(lsource_mask)) then
            nsrc = count(lsource_mask(:))
         else
            nsrc = size(source)
         end if
         if (nsrc == 0) return

         if (.not.allocated(arr)) then
            nend_orig = 0
            allocate(arr(nsrc))
         else
            if (present(nold)) then
               nend_orig = nold
            else
               nend_orig = size(arr)
            end if
            call util_resize(arr, nend_orig + nsrc)
         end if
         nnew = nend_orig + nsrc

         if (present(lsource_mask)) then
            arr(nend_orig + 1:nnew) = pack(source(1:size(lsource_mask)), lsource_mask(:))
         else
            arr(nend_orig + 1:nnew) = source(:)
         end if

         return
      end subroutine base_util_append_arr_logical


      subroutine base_util_copy_store(self, source)
         !! author: David A. Minton
         !!
         !! Stores a snapshot of the nbody system so that later it can be retrieved for saving to file.
         implicit none
         class(base_storage_frame),  intent(inout) :: self
            !! Swiftest storage frame object
         class(*),                   intent(in)    :: source
            !! Swiftest n-body system object

         if (allocated(self%item)) deallocate(self%item)
         allocate(self%item, source=source)

         return
      end subroutine base_util_copy_store


      subroutine base_util_dealloc_param(self)
         !! author: David A. Minton
         !!
         !! Deallocates all allocatables
         implicit none
         ! Arguments
         class(base_parameters), intent(inout)  :: self
            !! Collection of parameters

         if (allocated(self%seed)) deallocate(self%seed)

         return
      end subroutine base_util_dealloc_param


      subroutine base_util_dealloc_storage(self)
         !! author: David A. Minton
         !!
         !! Resets a storage object by deallocating all items and resetting the frame counter to 0
         implicit none
         ! Arguments
         class(base_storage), intent(inout) :: self
            !! Swiftest storage object

         call self%reset()
         if (allocated(self%frame)) deallocate(self%frame)
         self%nframes = 0

         return
      end subroutine base_util_dealloc_storage


      subroutine base_util_exit(code, unit)
         !! author: David A. Minton
         !!
         !! Print termination message and exit program
         !!
         !! Adapted from David E. Kaufmann's Swifter routine: util_exit.f90
         !! Adapted from Hal Levison's Swift routine util_exit.f
         implicit none
         ! Arguments
         integer(I4B), intent(in) :: code
            !! Exit code: SUCCESS, USAGE, HELP, or any other value for an error
         integer(I4B), intent(in), optional :: unit
            !! Unit to write the termination message to (default OUTPUT_UNIT)
         ! Internals
         character(*), parameter :: BAR = '("-----------------------------------------------------")'
         character(*), parameter :: SUCCESS_MSG = '(/, "Normal termination of Swiftest (version ", A, ")")'
         character(*), parameter :: FAIL_MSG    = '(/, "Terminating Swiftest (version ", A, ") due to error!")'
         character(*), parameter :: USAGE_MSG = '("Usage: swiftest <param.yaml> [style]", /, "or: swiftest ' // &
                                                '<whm|helio|rmvs|symba|tu|tu4|ias15> ' // &
                                                '<paramfile> [{progress}|classic|quiet]")'
         character(*), parameter :: HELP_MSG = USAGE_MSG(:len(USAGE_MSG)-1) // &
            ',/,"  --init bodies.csv [--output init_cond.swiftest] [--t0 TIME]",/,' // &
            '"      [--units MU2KG DU2M TU2S]",/,' // &
            '"  --follow NAME [--follow NAME ...] | --left | --list",/,' // &
            '"      [--input data.swiftest] [--output FILE]",/,' // &
            '"  --coarray <solver arguments>",/,"  --migrate --param param.in | --migrate <arguments>",/,' // &
            '"See swiftest(1) for details.")'
         integer(I4B) :: iu

         if (present(unit)) then
            iu = unit
         else
            iu = OUTPUT_UNIT
         end if
#ifdef COARRAY
         if ((code /= SUCCESS .and. code /= USAGE .and. code /= HELP) .or. (this_image() == 1)) then
#endif
         select case(code)
         case(SUCCESS)
            write(iu, SUCCESS_MSG) VERSION
            write(iu, BAR)
         case(USAGE)
            write(iu, USAGE_MSG)
         case(HELP)
            write(iu, HELP_MSG)
         case default
            write(iu, FAIL_MSG) VERSION
            write(iu, BAR)
            flush(iu) ! error termination need not flush files, and this may be the log file
            error stop 1 ! The message is written above; FAIL_MSG is a format, not a message
         end select
#ifdef COARRAY
         end if
#endif
         stop
         return
      end subroutine base_util_exit


      subroutine base_util_fill_arr_char_string(keeps, inserts, lfill_list)
         !! author: David A. Minton
         !!
         !! Performs a fill operation on a single array of type character strings.
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         character(len=STRMAX), dimension(:), allocatable, intent(inout) :: keeps
         !! Array of values to keep
         character(len=STRMAX), dimension(:), allocatable, intent(in)    :: inserts
         !! Array of values to insert into keep
         logical,               dimension(:),              intent(in)    :: lfill_list
         !! Logical array of bodies to merge into the keeps

         if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

         keeps(:) = unpack(keeps(:),   .not.lfill_list(:), keeps(:))
         keeps(:) = unpack(inserts(:),      lfill_list(:), keeps(:))

         return
      end subroutine base_util_fill_arr_char_string


      subroutine base_util_fill_arr_DP(keeps, inserts, lfill_list)
         !! author: David A. Minton
         !!
         !! Performs a fill operation on a single array of type DP.
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         real(DP), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         real(DP), dimension(:), allocatable, intent(in)    :: inserts
            !! Array of values to insert into keep
         logical,  dimension(:),              intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps

         if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

         keeps(:) = unpack(keeps(:),   .not.lfill_list(:), keeps(:))
         keeps(:) = unpack(inserts(:),      lfill_list(:), keeps(:))

         return
      end subroutine base_util_fill_arr_DP


      subroutine base_util_fill_arr_DPvec(keeps, inserts, lfill_list)
         !! author: David A. Minton
         !!
         !! Performs a fill operation on a single array of DP vectors with shape (m, n), usually m = NDIM
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         real(DP), dimension(:,:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         real(DP), dimension(:,:), allocatable, intent(in)    :: inserts
            !! Array of values to insert into keep
         logical,  dimension(:),                intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
         ! Internals
         integer(I4B) :: i

         if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

         do i = 1, size(keeps, dim=1)
            keeps(i, :) = unpack(keeps(i, :),   .not.lfill_list(:), keeps(i, :))
            keeps(i, :) = unpack(inserts(i, :),      lfill_list(:), keeps(i, :))
         end do

         return
      end subroutine base_util_fill_arr_DPvec


      subroutine base_util_fill_arr_I4B(keeps, inserts, lfill_list)
         !! author: David A. Minton
         !!
         !! Performs a fill operation on a single array of type I4B
                  !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         integer(I4B), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         integer(I4B), dimension(:), allocatable, intent(in)    :: inserts
            !! Array of values to insert into keep
         logical,      dimension(:),              intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps

         if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

         keeps(:) = unpack(keeps(:),   .not.lfill_list(:), keeps(:))
         keeps(:) = unpack(inserts(:),      lfill_list(:), keeps(:))

         return
      end subroutine base_util_fill_arr_I4B


      subroutine base_util_fill_arr_logical(keeps, inserts, lfill_list)
         !! author: David A. Minton
         !!
         !! Performs a fill operation on a single array of logicals
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         logical, dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         logical, dimension(:), allocatable, intent(in)    :: inserts
            !! Array of values to insert into keep
         logical, dimension(:),              intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps

         if (.not.allocated(keeps) .or. .not.allocated(inserts)) return

         keeps(:) = unpack(keeps(:),   .not.lfill_list(:), keeps(:))
         keeps(:) = unpack(inserts(:),      lfill_list(:), keeps(:))

         return
      end subroutine base_util_fill_arr_logical

      subroutine base_util_reset_storage(self)
         !! author: David A. Minton
         !!
         !! Resets the storage object back to its original state by removing all of the saved items from the storage frames, but
         !! does not deallocate the frames
         implicit none
         ! Arguments
         class(base_storage), intent(inout) :: self
            !! Storage object
         ! Internals
         integer(I4B) :: i

         if (allocated(self%frame)) then
            do i = 1, self%nframes
               if (allocated(self%frame(i)%item)) deallocate(self%frame(i)%item)
            end do
         end if

         if (allocated(self%idmap)) deallocate(self%idmap)
         if (allocated(self%idvals)) deallocate(self%idvals)
         if (allocated(self%tmap)) deallocate(self%tmap)
         if (allocated(self%tvals)) deallocate(self%tvals)
         self%nid = 0
         self%nt = 0
         self%iframe = 0

         return
      end subroutine base_util_reset_storage


      subroutine base_util_resize_arr_char_string(arr, nnew)
         !! author: David A. Minton
         !!
         !! Resizes an array component of type character string. If nnew == 0, reallocates an allocated array to size 0 and leaves
         !! an unallocated array unallocated.
         implicit none
         ! Arguments
         character(len=STRMAX), dimension(:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                                     intent(in)    :: nnew
            !! New size
         ! Internals
         character(len=STRMAX), dimension(:), allocatable :: tmp
            !! Temp. storage array in case the input array is already allocated
         integer(I4B) :: nold
            !! Old size

         if (nnew < 0) return
         if (nnew == 0 .and. .not. allocated(arr)) return

         if (allocated(arr)) then
            nold = size(arr)
         else
            nold = 0
         end if

         if (nnew == nold) return

         allocate(tmp(nnew))
         if (nold > 0) then
            if (nnew > nold) then
               tmp(1:nold) = arr(1:nold)
               tmp(nold+1:nnew) = ""
            else
               tmp(1:nnew) = arr(1:nnew)
            end if
         else
            tmp(1:nnew) = ""
         end if
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_resize_arr_char_string


      subroutine base_util_resize_arr_DP(arr, nnew)
         !! author: David A. Minton
         !!
         !! Resizes an array component of double precision type. If nnew == 0, reallocates an allocated array to size 0 and leaves
         !! an unallocated array unallocated.
         implicit none
         ! Arguments
         real(DP), dimension(:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                        intent(in)    :: nnew
            !! New size
         ! Internals
         real(DP), dimension(:), allocatable :: tmp
            !! Temporary storage array in case the input array is already allocated
         integer(I4B) :: nold
            !! Old size
         real(DP), parameter :: init_val = 0.0_DP

         if (nnew < 0) return
         if (nnew == 0 .and. .not. allocated(arr)) return

         if (allocated(arr)) then
            nold = size(arr)
         else
            nold = 0
         end if

         if (nnew == nold) return

         allocate(tmp(nnew))
         if (nold > 0) then
            if (nnew > nold) then
               tmp(1:nold) = arr(1:nold)
               tmp(nold+1:nnew) = init_val
            else
               tmp(1:nnew) = arr(1:nnew)
            end if
         else
            tmp(1:nnew) = init_val
         end if
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_resize_arr_DP


      subroutine base_util_resize_arr_DPvec(arr, nnew)
         !! author: David A. Minton
         !!
         !! Resizes an array component of double precision vectors of size (m, n), keeping m (NDIM for an array not yet
         !! allocated). If nnew == 0, reallocates an allocated array to size (m, 0) and leaves an unallocated array unallocated.
         implicit none
         ! Arguments
         real(DP), dimension(:,:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                          intent(in)    :: nnew
            !! New size
         ! Internals
         real(DP), dimension(:,:), allocatable :: tmp
            !! Temporary storage array in case the input array is already allocated
         integer(I4B) :: nold
            !! Old size
         integer(I4B) :: m

         if (nnew < 0) return
         if (nnew == 0 .and. .not. allocated(arr)) return

         if (allocated(arr)) then
            nold = size(arr, dim=2)
            m = size(arr, dim=1)
         else
            nold = 0
            m = NDIM
         end if

         if (nnew == nold) return

         allocate(tmp(m, nnew))
         tmp(:, :) = 0.0_DP
         if (nold > 0) tmp(:, 1:min(nold, nnew)) = arr(:, 1:min(nold, nnew))
         call move_alloc(tmp, arr)

         return

         return
      end subroutine base_util_resize_arr_DPvec


      subroutine base_util_resize_arr_I4B(arr, nnew)
         !! author: David A. Minton
         !!
         !! Resizes an array component of integer type. If nnew == 0, reallocates an allocated array to size 0 and leaves an
         !! unallocated array unallocated.
         implicit none
         ! Arguments
         integer(I4B), dimension(:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                            intent(in)    :: nnew
            !! New size
         ! Internals
         integer(I4B), dimension(:), allocatable :: tmp
            !! Temporary storage array in case the input array is already allocated
         integer(I4B) :: nold
            !! Old size
         integer(I4B), parameter :: init_val = -1

         if (nnew < 0) return
         if (nnew == 0 .and. .not. allocated(arr)) return

         if (allocated(arr)) then
            nold = size(arr)
         else
            nold = 0
         end if

         if (nnew == nold) return

         allocate(tmp(nnew))
         if (nold > 0) then
            if (nnew > nold) then
               tmp(1:nold) = arr(1:nold)
               tmp(nold+1:nnew) = init_val
            else
               tmp(1:nnew) = arr(1:nnew)
            end if
         else
            tmp(1:nnew) = init_val
         end if
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_resize_arr_I4B


      subroutine base_util_resize_arr_logical(arr, nnew)
         !! author: David A. Minton
         !!
         !! Resizes an array component of logical type. If nnew == 0, reallocates an allocated array to size 0 and leaves an
         !! unallocated array unallocated.
         implicit none
         ! Arguments
         logical, dimension(:), allocatable, intent(inout) :: arr
            !! Array to resize
         integer(I4B),                       intent(in)    :: nnew
            !! New size
         ! Internals
         logical, dimension(:), allocatable :: tmp
            !! Temporary storage array in case the input array is already allocated
         integer(I4B) :: nold
            !! Old size
         logical, parameter :: init_val = .false.

         if (nnew < 0) return
         if (nnew == 0 .and. .not. allocated(arr)) return

         if (allocated(arr)) then
            nold = size(arr)
         else
            nold = 0
         end if

         if (nnew == nold) return

         allocate(tmp(nnew))
         if (nold > 0) then
            if (nnew > nold) then
               tmp(1:nold) = arr(1:nold)
               tmp(nold+1:nnew) = init_val
            else
               tmp(1:nnew) = arr(1:nnew)
            end if
         else
            tmp = init_val
         end if
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_resize_arr_logical


      subroutine base_util_resize_storage(self, nnew)
         !! author: David A. Minton
         !!
         !! Checks the current size of a Swiftest against the requested size and resizes it if it is too small.
         implicit none
         ! Arguments
         class(base_storage), intent(inout) :: self
            !! Storage object
         integer(I4B),        intent(in)    :: nnew
            !! New size
         ! Internals
         class(base_storage_frame), dimension(:), allocatable :: tmp
         integer(I4B) :: i, nold, nbig

         nold = self%nframes
         if (nnew <= nold) return

         nbig = max(nold, 1)
         do while (nbig < nnew)
            nbig = nbig * 2
         end do
         call move_alloc(self%frame, tmp)
         allocate(self%frame(nbig))
         self%nframes = nbig
         do i = 1, nold
            if (allocated(tmp(i)%item)) call move_alloc(tmp(i)%item, self%frame(i)%item)
         end do

         return
      end subroutine base_util_resize_storage


      subroutine base_util_setup_storage(self, n)
         !! author: David A. Minton
         !!
         !! Checks the current size of a Swiftest against the requested size and resizes it if it is too small.
         implicit none
         ! Arguments
         class(base_storage), intent(inout) :: self
            !! Storage object
         integer(I4B),        intent(in)    :: n
            !! New size

         if (allocated(self%frame)) deallocate(self%frame)
         allocate(self%frame(n))
         self%nframes = n

         return
      end subroutine base_util_setup_storage


      subroutine base_util_snapshot_save(self, snapshot)
         !! author: David A. Minton
         !!
         !! Checks the current size of the storage object against the required size and extends it by a factor of 2 more than
         !! requested if it is too small.
         !! Note: The reason to extend it by a factor of 2 is for performance. When there are many encounters per step, resizing
         !! every time you want to add an encounter takes significant computational effort. Resizing by a factor of 2 is a tradeoff
         !! between performance (fewer resize calls) and memory management. Memory usage grows by a factor of 2 each time it fills
         !! up, but no more.
         implicit none
         ! Arguments
         class(base_storage), intent(inout) :: self
            !! Storage encounter storage object
         class(*),            intent(in)    :: snapshot
            !! Object to snapshot
         ! Internals
         integer(I4B) :: nnew, nold

         ! Advance the snapshot frame counter
         self%iframe = self%iframe + 1

         nnew = self%iframe
         nold = self%nframes

         ! Check to make sure the current storage  object is big enough. If not, grow it by a factor of 2
         if (nnew > nold) call self%resize(nnew)

         self%frame(nnew) = snapshot

         return
      end subroutine base_util_snapshot_save


      subroutine base_util_spill_arr_char_string(keeps, discards, lspill_list, ldestructive)
         !! author: David A. Minton
         !!
         !! Performs a spill operation on a single array of type character strings
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         character(len=STRMAX), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         character(len=STRMAX), dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical,               dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,                                          intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
         ! Internals
         integer(I4B) :: nspill, nkeep, nlist
         character(len=STRMAX), dimension(:), allocatable                :: tmp
            !! Array of values to keep

         nkeep = count(.not.lspill_list(:))
         nspill = count(lspill_list(:))
         nlist = size(lspill_list(:))

         if (.not.allocated(keeps) .or. nspill == 0) return
         if (size(keeps) < nkeep) return
         if (.not.allocated(discards)) then
            allocate(discards(nspill))
         else if (size(discards) /= nspill) then
            deallocate(discards)
            allocate(discards(nspill))
         end if

         discards(:) = pack(keeps(1:nlist), lspill_list(1:nlist))
         if (ldestructive) then
            allocate(tmp(nkeep))
            if (nkeep > 0) tmp(:) = pack(keeps(1:nlist), .not. lspill_list(1:nlist))
            call move_alloc(tmp, keeps)
         end if

         return
      end subroutine base_util_spill_arr_char_string


      subroutine base_util_spill_arr_DP(keeps, discards, lspill_list, ldestructive)
         !! author: David A. Minton
         !!
         !! Performs a spill operation on a single array of type DP
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         real(DP), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         real(DP), dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical,  dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discardss
         logical,                             intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
         ! Internals
         integer(I4B) :: nspill, nkeep, nlist
         real(DP), dimension(:), allocatable                :: tmp
            !! Array of values to keep

         nkeep = count(.not.lspill_list(:))
         nspill = count(lspill_list(:))
         nlist = size(lspill_list(:))

         if (.not.allocated(keeps) .or. nspill == 0) return
         if (size(keeps) < nkeep) return
         if (.not.allocated(discards)) then
            allocate(discards(nspill))
         else if (size(discards) /= nspill) then
            deallocate(discards)
            allocate(discards(nspill))
         end if

         discards(:) = pack(keeps(1:nlist), lspill_list(1:nlist))
         if (ldestructive) then
            allocate(tmp(nkeep))
            if (nkeep > 0) tmp(:) = pack(keeps(1:nlist), .not. lspill_list(1:nlist))
            call move_alloc(tmp, keeps)
         end if

         return
      end subroutine base_util_spill_arr_DP


      subroutine base_util_spill_arr_DPvec(keeps, discards, lspill_list, ldestructive)
         !! author: David A. Minton
         !!
         !! Performs a spill operation on a single array of DP vectors with shape (m, n), usually m = NDIM
         !! This is the inverse of a fill operation
         implicit none
         ! Arguments
         real(DP), dimension(:,:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         real(DP), dimension(:,:), allocatable, intent(inout) :: discards
            !! Array discards
         logical,  dimension(:),                intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,                               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
         ! Internals
         integer(I4B) :: i, nspill, nkeep, nlist
         real(DP), dimension(:,:), allocatable                :: tmp
            !! Array of values to keep

         nkeep = count(.not.lspill_list(:))
         nspill = count(lspill_list(:))
         nlist = size(lspill_list(:))

         if (.not.allocated(keeps) .or. nspill == 0) return
         if (size(keeps) < nkeep) return
         if (.not.allocated(discards)) then
            allocate(discards(size(keeps, dim=1), nspill))
         else if ((size(discards, dim=2) /= nspill) .or. (size(discards, dim=1) /= size(keeps, dim=1))) then
            deallocate(discards)
            allocate(discards(size(keeps, dim=1), nspill))
         end if

         do i = 1, size(keeps, dim=1)
            discards(i, :) = pack(keeps(i, 1:nlist), lspill_list(1:nlist))
         end do
         if (ldestructive) then
            allocate(tmp(size(keeps, dim=1), nkeep))
            if (nkeep > 0) then
               do i = 1, size(keeps, dim=1)
                  tmp(i, :) = pack(keeps(i, 1:nlist), .not. lspill_list(1:nlist))
               end do
            end if
            call move_alloc(tmp, keeps)
         end if

         return
      end subroutine base_util_spill_arr_DPvec


      subroutine base_util_spill_arr_I4B(keeps, discards, lspill_list, ldestructive)
         !! author: David A. Minton
         !!
         !! Performs a spill operation on a single array of type I4B
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         integer(I4B), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         integer(I4B), dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical,      dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,                                 intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
         ! Internals
         integer(I4B) :: nspill, nkeep, nlist
         integer(I4B), dimension(:), allocatable                :: tmp
            !! Array of values to keep

         nkeep = count(.not.lspill_list(:))
         nspill = count(lspill_list(:))
         nlist = size(lspill_list(:))

         if (.not.allocated(keeps) .or. nspill == 0) return
         if (size(keeps) < nkeep) return
         if (.not.allocated(discards)) then
            allocate(discards(nspill))
         else if (size(discards) /= nspill) then
            deallocate(discards)
            allocate(discards(nspill))
         end if

         discards(:) = pack(keeps(1:nlist), lspill_list(1:nlist))
         if (ldestructive) then
            allocate(tmp(nkeep))
            if (nkeep > 0) tmp(:) = pack(keeps(1:nlist), .not. lspill_list(1:nlist))
            call move_alloc(tmp, keeps)
         end if

         return
      end subroutine base_util_spill_arr_I4B


      subroutine base_util_spill_arr_I8B(keeps, discards, lspill_list, ldestructive)
         !! author: David A. Minton
         !!
         !! Performs a spill operation on a single array of type I4B
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         integer(I8B), dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         integer(I8B), dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical,      dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,                                 intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
         ! Internals
         integer(I4B) :: nspill, nkeep, nlist
         integer(I8B), dimension(:), allocatable                :: tmp
            !! Array of values to keep

         nkeep = count(.not.lspill_list(:))
         nspill = count(lspill_list(:))
         nlist = size(lspill_list(:))

         if (.not.allocated(keeps) .or. nspill == 0) return
         if (size(keeps) < nkeep) return
         if (.not.allocated(discards)) then
            allocate(discards(nspill))
         else if (size(discards) /= nspill) then
            deallocate(discards)
            allocate(discards(nspill))
         end if

         discards(:) = pack(keeps(1:nlist), lspill_list(1:nlist))
         if (ldestructive) then
            allocate(tmp(nkeep))
            if (nkeep > 0) tmp(:) = pack(keeps(1:nlist), .not. lspill_list(1:nlist))
            call move_alloc(tmp, keeps)
         end if

         return
      end subroutine base_util_spill_arr_I8B


      subroutine base_util_spill_arr_logical(keeps, discards, lspill_list, ldestructive)
         !! author: David A. Minton
         !!
         !! Performs a spill operation on a single array of logicals
         !! This is the inverse of a spill operation
         implicit none
         ! Arguments
         logical, dimension(:), allocatable, intent(inout) :: keeps
            !! Array of values to keep
         logical, dimension(:), allocatable, intent(inout) :: discards
            !! Array of discards
         logical, dimension(:),              intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,                            intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation

            !!    should alter the keeps array or no
         ! Internals
         integer(I4B) :: nspill, nkeep, nlist
         logical, dimension(:), allocatable                :: tmp
            !! Array of values to keep

         nkeep = count(.not.lspill_list(:))
         nspill = count(lspill_list(:))
         nlist = size(lspill_list(:))

         if (.not.allocated(keeps) .or. nspill == 0) return
         if (size(keeps) < nkeep) return
         if (.not.allocated(discards)) then
            allocate(discards(nspill))
         else if (size(discards) /= nspill) then
            deallocate(discards)
            allocate(discards(nspill))
         end if

         discards(:) = pack(keeps(1:nlist), lspill_list(1:nlist))
         if (ldestructive) then
            allocate(tmp(nkeep))
            if (nkeep > 0) tmp(:) = pack(keeps(1:nlist), .not. lspill_list(1:nlist))
            call move_alloc(tmp, keeps)
         end if

         return
      end subroutine base_util_spill_arr_logical


      pure subroutine base_util_sort_dp(arr)
         !! author: David A. Minton
         !!
         !! Sort input DP precision array in place into ascending numerical order using quicksort.
         implicit none
         ! Arguments
         real(DP), dimension(:), intent(inout) :: arr
            !! Array to sort in place

         call base_util_sort_qsort_DP(arr)

         return
      end subroutine base_util_sort_dp


      pure subroutine base_util_sort_index_dp(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input DP precision array by index in ascending numerical order using quick sort.
         !! This algorithm works well for partially sorted arrays (which is usually the case here).
         !! If ind is supplied already allocated, we assume it is an existing index array (e.g. a previously
         !! sorted array). If it is not allocated, this subroutine swiftest_allocates it.
         implicit none
         ! Arguments
         real(DP),     dimension(:),              intent(in)    :: arr
            !! Array to sort (not modified)
         integer(I4B), dimension(:), allocatable, intent(inout) :: ind
            !! Index array: on return, arr(ind(:)) is in ascending order. If allocated on input, the sort starts from it
         ! Internals
         integer(I4B) :: n, i
         real(DP), dimension(:), allocatable :: tmparr

         n = size(arr)
         if (.not.allocated(ind)) then
            allocate(ind(n))
            ind = [(i, i=1, n)]
         end if
         allocate(tmparr, mold=arr)
         tmparr(:) = arr(ind(:))
         call base_util_sort_qsort_DP(tmparr, ind)

         return
      end subroutine base_util_sort_index_dp


      recursive pure subroutine base_util_sort_qsort_DP(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input DP precision array by index in ascending numerical order using quicksort sort.
         implicit none
         ! Arguments
         real(DP), dimension(:), intent(inout)           :: arr
            !! Array to sort in place
         integer(I4B), dimension(:), intent(out), optional :: ind
            !! Index array, permuted in step with arr

         ! Internals
         integer :: iq

         if (size(arr) > 1) then
            if (present(ind)) then
               call base_util_sort_partition_DP(arr, iq, ind)
               call base_util_sort_qsort_DP(arr(:iq-1), ind(:iq-1))
               call base_util_sort_qsort_DP(arr(iq:),  ind(iq:))
            else
               call base_util_sort_partition_DP(arr, iq)
               call base_util_sort_qsort_DP(arr(:iq-1))
               call base_util_sort_qsort_DP(arr(iq:))
            end if
         end if

         return
      end subroutine base_util_sort_qsort_DP


      pure subroutine base_util_sort_partition_DP(arr, marker, ind)
         !! author: David A. Minton
         !!
         !! Partition function for quicksort on DP type
         !!
         implicit none
         ! Arguments
         real(DP),     intent(inout), dimension(:)           :: arr
            !! Array to partition in place
         integer(I4B), intent(inout), dimension(:), optional :: ind
            !! Index array, permuted in step with arr
         integer(I4B), intent(out)                           :: marker
            !! Start of the upper partition: arr(:marker-1) <= arr(marker:)
         ! Internals
         integer(I4B) :: i, j, itmp, narr, ipiv
         real(DP) :: temp
         real(DP) :: x   ! pivot point

         narr = size(arr)

         ! Get center as pivot, as this is likely partially sorted
         ipiv = narr / 2
         x = arr(ipiv)
         i = 0
         j = narr + 1

         do
            j = j - 1
            do
               if (arr(j) <= x) exit
               if (j == 1) exit ! Never taken, but without it the compiler may read ahead of the array
               j = j - 1
            end do
            i = i + 1
            do
               if (arr(i) >= x) exit
               if (i == narr) exit ! Never taken, but without it the compiler may read past the array
               i = i + 1
            end do
            if (i < j) then
               ! exchange A(i) and A(j)
               temp = arr(i)
               arr(i) = arr(j)
               arr(j) = temp
               if (present(ind)) then
                  itmp = ind(i)
                  ind(i) = ind(j)
                  ind(j) = itmp
               end if
            else if (i == j) then
               marker = i + 1
               return
            else
               marker = i
               return
            endif
         end do

         return
      end subroutine base_util_sort_partition_DP


      pure subroutine base_util_sort_i4b(arr)
         !! author: David A. Minton
         !!
         !! Sort input integer array in place into ascending numerical order using quick sort.
         !! This algorithm works well for partially sorted arrays (which is usually the case here)
         implicit none
         ! Arguments
         integer(I4B), dimension(:), intent(inout) :: arr
            !! Array to sort in place

         call base_util_sort_qsort_I4B(arr)

         return
      end subroutine base_util_sort_i4b


      pure subroutine base_util_sort_index_I4B(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input integer array by index in ascending numerical order using quicksort.
         !! If ind is supplied already allocated, we assume it is an existing index array (e.g. a previously
         !! sorted array). If it is not allocated, this subroutine swiftest_allocates it.
         implicit none
         ! Arguments
         integer(I4B), dimension(:),              intent(in)  :: arr
            !! Array to sort (not modified)
         integer(I4B), dimension(:), allocatable, intent(inout) :: ind
            !! Index array: on return, arr(ind(:)) is in ascending order. If allocated on input, the sort starts from it
         ! Internals
         integer(I4B) :: n, i
         integer(I4B), dimension(:), allocatable :: tmparr

         n = size(arr)
         if (.not.allocated(ind)) then
            allocate(ind(n))
            ind = [(i, i=1, n)]
         end if
         allocate(tmparr, mold=arr)
         tmparr(:) = arr(ind(:))
         call base_util_sort_qsort_I4B(tmparr, ind)

         return
      end subroutine base_util_sort_index_I4B


      pure subroutine base_util_sort_index_I4B_I8Bind(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input integer array by index in ascending numerical order using quicksort.
         !! If ind is supplied already allocated, we assume it is an existing index array (e.g. a previously
         !! sorted array). If it is not allocated, this subroutine swiftest_allocates it.
         implicit none
         ! Arguments
         integer(I4B), dimension(:),              intent(in)  :: arr
            !! Array to sort (not modified)
         integer(I8B), dimension(:), allocatable, intent(inout) :: ind
            !! Index array: on return, arr(ind(:)) is in ascending order. If allocated on input, the sort starts from it
         ! Internals
         integer(I8B) :: n, i
         integer(I4B), dimension(:), allocatable :: tmparr

         n = size(arr)
         if (.not.allocated(ind)) then
            allocate(ind(n))
            ind = [(i, i=1_I8B, n)]
         end if
         allocate(tmparr, mold=arr)
         tmparr(:) = arr(ind(:))
         call base_util_sort_qsort_I4B_I8Bind(tmparr, ind)

         return
      end subroutine base_util_sort_index_I4B_I8Bind


      pure subroutine base_util_sort_index_I8B_I8Bind(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input integer array by index in ascending numerical order using quicksort.
         !! If ind is supplied already allocated, we assume it is an existing index array (e.g. a previously
         !! sorted array). If it is not allocated, this subroutine swiftest_allocates it.
         implicit none
         ! Arguments
         integer(I8B), dimension(:),              intent(in)  :: arr
            !! Array to sort (not modified)
         integer(I8B), dimension(:), allocatable, intent(inout) :: ind
            !! Index array: on return, arr(ind(:)) is in ascending order. If allocated on input, the sort starts from it
         ! Internals
         integer(I8B) :: n, i
         integer(I8B), dimension(:), allocatable :: tmparr

         n = size(arr)
         if (.not.allocated(ind)) then
            allocate(ind(n))
            ind = [(i, i=1_I8B, n)]
         end if
         allocate(tmparr, mold=arr)
         tmparr(:) = arr(ind(:))
         call base_util_sort_qsort_I8B_I8Bind(tmparr, ind)

         return
      end subroutine base_util_sort_index_I8B_I8Bind


      recursive pure subroutine base_util_sort_qsort_I4B(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input I4B array by index in ascending numerical order using quicksort.
         implicit none
         ! Arguments
         integer(I4B), dimension(:), intent(inout)          :: arr
            !! Array to sort in place
         integer(I4B), dimension(:), intent(out),  optional :: ind
            !! Index array, permuted in step with arr
         ! Internals
         integer(I4B) :: iq

         if (size(arr) > 1) then
            if (present(ind)) then
               call base_util_sort_partition_I4B(arr, iq, ind)
               call base_util_sort_qsort_I4B(arr(:iq-1), ind(:iq-1))
               call base_util_sort_qsort_I4B(arr(iq:),  ind(iq:))
            else
               call base_util_sort_partition_I4B(arr, iq)
               call base_util_sort_qsort_I4B(arr(:iq-1))
               call base_util_sort_qsort_I4B(arr(iq:))
            end if
         end if

         return
      end subroutine base_util_sort_qsort_I4B


      recursive pure subroutine base_util_sort_qsort_I4B_I8Bind(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input I4B array by index in ascending numerical order using quicksort.
         !!
         implicit none
         ! Arguments
         integer(I4B), dimension(:), intent(inout)          :: arr
            !! Array to sort in place
         integer(I8B), dimension(:), intent(out),  optional :: ind
            !! Index array, permuted in step with arr
         ! Internals
         integer(I8B) :: iq

         if (size(arr) > 1_I8B) then
            if (present(ind)) then
               call base_util_sort_partition_I4B_I8Bind(arr, iq, ind)
               call base_util_sort_qsort_I4B_I8Bind(arr(:iq-1_I8B), ind(:iq-1_I8B))
               call base_util_sort_qsort_I4B_I8Bind(arr(iq:),  ind(iq:))
            else
               call base_util_sort_partition_I4B_I8Bind(arr, iq)
               call base_util_sort_qsort_I4B_I8Bind(arr(:iq-1_I8B))
               call base_util_sort_qsort_I4B_I8Bind(arr(iq:))
            end if
         end if

         return
      end subroutine base_util_sort_qsort_I4B_I8Bind


      recursive pure subroutine base_util_sort_qsort_I8B_I8Bind(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input I8B array by index in ascending numerical order using quicksort.
         implicit none
         ! Arguments
         integer(I8B), dimension(:), intent(inout)          :: arr
            !! Array to sort in place
         integer(I8B), dimension(:), intent(out),  optional :: ind
            !! Index array, permuted in step with arr
         ! Internals
         integer(I8B) :: iq

         if (size(arr) > 1_I8B) then
            if (present(ind)) then
               call base_util_sort_partition_I8B_I8Bind(arr, iq, ind)
               call base_util_sort_qsort_I8B_I8Bind(arr(:iq-1_I8B), ind(:iq-1_I8B))
               call base_util_sort_qsort_I8B_I8Bind(arr(iq:),  ind(iq:))
            else
               call base_util_sort_partition_I8B_I8Bind(arr, iq)
               call base_util_sort_qsort_I8B_I8Bind(arr(:iq-1_I8B))
               call base_util_sort_qsort_I8B_I8Bind(arr(iq:))
            end if
         end if

         return
      end subroutine base_util_sort_qsort_I8B_I8Bind


      pure subroutine base_util_sort_partition_I4B(arr, marker, ind)

            !! author: David A. Minton

            !!

            !! Partition function for quicksort on I4B type

            !!
         implicit none
         ! Arguments
         integer(I4B), intent(inout), dimension(:)           :: arr
            !! Array to partition in place
         integer(I4B), intent(inout), dimension(:), optional :: ind
            !! Index array, permuted in step with arr
         integer(I4B), intent(out)                           :: marker
            !! Start of the upper partition: arr(:marker-1) <= arr(marker:)
         ! Internals
         integer(I4B) :: i, j, itmp, narr, ipiv
         integer(I4B) :: temp
         integer(I4B) :: x   ! pivot point

         narr = size(arr)

         ! Get center as pivot, as this is likely partially sorted
         ipiv = narr / 2
         x = arr(ipiv)
         i = 0
         j = narr + 1

         do
            j = j - 1
            do
               if (arr(j) <= x) exit
               if (j == 1) exit ! Never taken, but without it the compiler may read ahead of the array
               j = j - 1
            end do
            i = i + 1
            do
               if (arr(i) >= x) exit
               if (i == narr) exit ! Never taken, but without it the compiler may read past the array
               i = i + 1
            end do
            if (i < j) then
               ! exchange A(i) and A(j)
               temp = arr(i)
               arr(i) = arr(j)
               arr(j) = temp
               if (present(ind)) then
                  itmp = ind(i)
                  ind(i) = ind(j)
                  ind(j) = itmp
               end if
            else if (i == j) then
               marker = i + 1
               return
            else
               marker = i
               return
            endif
         end do

         return
      end subroutine base_util_sort_partition_I4B


      pure subroutine base_util_sort_partition_I4B_I8Bind(arr, marker, ind)
         !! author: David A. Minton
         !!
         !! Partition function for quicksort on I4B type
         implicit none
         ! Arguments
         integer(I4B), intent(inout), dimension(:)           :: arr
            !! Array to partition in place
         integer(I8B), intent(inout), dimension(:), optional :: ind
            !! Index array, permuted in step with arr
         integer(I8B), intent(out)                           :: marker
            !! Start of the upper partition: arr(:marker-1) <= arr(marker:)
         ! Internals
         integer(I8B) :: i, j, itmp, narr, ipiv
         integer(I4B) :: temp
         integer(I8B) :: x   ! pivot point

         narr = size(arr)

         ! Get center as pivot, as this is likely partially sorted
         ipiv = narr / 2_I8B
         x = arr(ipiv)
         i = 0_I8B
         j = narr + 1_I8B

         do
            j = j - 1_I8B
            do
               if (arr(j) <= x) exit
               if (j == 1_I8B) exit ! Never taken, but without it the compiler may read ahead of the array
               j = j - 1_I8B
            end do
            i = i + 1_I8B
            do
               if (arr(i) >= x) exit
               if (i == narr) exit ! Never taken, but without it the compiler may read past the array
               i = i + 1_I8B
            end do
            if (i < j) then
               ! exchange A(i) and A(j)
               temp = arr(i)
               arr(i) = arr(j)
               arr(j) = temp
               if (present(ind)) then
                  itmp = ind(i)
                  ind(i) = ind(j)
                  ind(j) = itmp
               end if
            else if (i == j) then
               marker = i + 1_I8B
               return
            else
               marker = i
               return
            endif
         end do

         return
      end subroutine base_util_sort_partition_I4B_I8Bind


      pure subroutine base_util_sort_partition_I8B_I8Bind(arr, marker, ind)
         !! author: David A. Minton
         !!
         !! Partition function for quicksort on I8B type with I8B index
         implicit none
         ! Arguments
         integer(I8B), intent(inout), dimension(:)           :: arr
            !! Array to partition in place
         integer(I8B), intent(inout), dimension(:), optional :: ind
            !! Index array, permuted in step with arr
         integer(I8B), intent(out)                           :: marker
            !! Start of the upper partition: arr(:marker-1) <= arr(marker:)
         ! Internals
         integer(I8B) :: i, j, itmp, narr, ipiv
         integer(I8B) :: temp
         integer(I8B) :: x   ! pivot point

         narr = size(arr)

         ! Get center as pivot, as this is likely partially sorted
         ipiv = narr / 2_I8B
         x = arr(ipiv)
         i = 0_I8B
         j = narr + 1_I8B

         do
            j = j - 1_I8B
            do
               if (arr(j) <= x) exit
               if (j == 1_I8B) exit ! Never taken, but without it the compiler may read ahead of the array
               j = j - 1_I8B
            end do
            i = i + 1_I8B
            do
               if (arr(i) >= x) exit
               if (i == narr) exit ! Never taken, but without it the compiler may read past the array
               i = i + 1_I8B
            end do
            if (i < j) then
               ! exchange A(i) and A(j)
               temp = arr(i)
               arr(i) = arr(j)
               arr(j) = temp
               if (present(ind)) then
                  itmp = ind(i)
                  ind(i) = ind(j)
                  ind(j) = itmp
               end if
            else if (i == j) then
               marker = i + 1_I8B
               return
            else
               marker = i
               return
            endif
         end do

         return
      end subroutine base_util_sort_partition_I8B_I8Bind


      pure subroutine base_util_sort_sp(arr)
         !! author: David A. Minton
         !!
         !! Sort input DP precision array in place into ascending numerical order using quicksort.
         !!
         implicit none
         ! Arguments
         real(SP), dimension(:), intent(inout) :: arr
            !! Array to sort in place

         call base_util_sort_qsort_SP(arr)

         return
      end subroutine base_util_sort_sp


      pure subroutine base_util_sort_index_sp(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input DP precision array by index in ascending numerical order using quicksort.
         !! If ind is supplied already allocated, we assume it is an existing index array (e.g. a previously
         !! sorted array). If it is not allocated, this subroutine swiftest_allocates it.
         implicit none
         ! Arguments
         real(SP),     dimension(:),              intent(in)    :: arr
            !! Array to sort (not modified)
         integer(I4B), dimension(:), allocatable, intent(inout) :: ind
            !! Index array: on return, arr(ind(:)) is in ascending order. If allocated on input, the sort starts from it
         ! Internals
         integer(I4B) :: n, i
         real(SP), dimension(:), allocatable :: tmparr

         n = size(arr)
         if (.not.allocated(ind)) then
            allocate(ind(n))
            ind = [(i, i=1, n)]
         end if
         allocate(tmparr, mold=arr)
         tmparr(:) = arr(ind(:))
         call base_util_sort_qsort_SP(tmparr, ind)

         return
      end subroutine base_util_sort_index_sp


      recursive pure subroutine base_util_sort_qsort_SP(arr, ind)
         !! author: David A. Minton
         !!
         !! Sort input DP precision array by index in ascending numerical order using quicksort.
         implicit none
         ! Arguments
         real(SP), dimension(:), intent(inout)           :: arr
            !! Array to sort in place
         integer(I4B), dimension(:), intent(out), optional :: ind
            !! Index array, permuted in step with arr

         ! Internals
         integer :: iq

         if (size(arr) > 1) then
            if (present(ind)) then
               call base_util_sort_partition_SP(arr, iq, ind)
               call base_util_sort_qsort_SP(arr(:iq-1), ind(:iq-1))
               call base_util_sort_qsort_SP(arr(iq:),  ind(iq:))
            else
               call base_util_sort_partition_SP(arr, iq)
               call base_util_sort_qsort_SP(arr(:iq-1))
               call base_util_sort_qsort_SP(arr(iq:))
            end if
         end if

         return
      end subroutine base_util_sort_qsort_SP


      pure subroutine base_util_sort_partition_SP(arr, marker, ind)
         !! author: David A. Minton
         !!
         !! Partition function for quicksort on SP type
         implicit none
         ! Arguments
         real(SP),     intent(inout), dimension(:)           :: arr
            !! Array to partition in place
         integer(I4B), intent(inout), dimension(:), optional :: ind
            !! Index array, permuted in step with arr
         integer(I4B), intent(out)                           :: marker
            !! Start of the upper partition: arr(:marker-1) <= arr(marker:)
         ! Internals
         integer(I4B) :: i, j, itmp, narr, ipiv
         real(SP) :: temp
         real(SP) :: x   ! pivot point

         narr = size(arr)

         ! Get center as pivot, as this is likely partially sorted
         ipiv = narr / 2
         x = arr(ipiv)
         i = 0
         j = narr + 1

         do
            j = j - 1
            do
               if (arr(j) <= x) exit
               if (j == 1) exit ! Never taken, but without it the compiler may read ahead of the array
               j = j - 1
            end do
            i = i + 1
            do
               if (arr(i) >= x) exit
               if (i == narr) exit ! Never taken, but without it the compiler may read past the array
               i = i + 1
            end do
            if (i < j) then
               ! exchange A(i) and A(j)
               temp = arr(i)
               arr(i) = arr(j)
               arr(j) = temp
               if (present(ind)) then
                  itmp = ind(i)
                  ind(i) = ind(j)
                  ind(j) = itmp
               end if
            else if (i == j) then
               marker = i + 1
               return
            else
               marker = i
               return
            endif
         end do

         return
      end subroutine base_util_sort_partition_SP


      pure subroutine base_util_sort_rearrange_arr_char_string(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of character string in-place from an index list.
         implicit none
         ! Arguments
         character(len=STRMAX), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B),          dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I4B),                                     intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         character(len=STRMAX), dimension(:), allocatable  :: tmp
            !! Temporary copy of arry used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0) return
         allocate(tmp, mold=arr)
         tmp(1:n) = arr(ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_char_string


      pure subroutine base_util_sort_rearrange_arr_DP(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of DP type in-place from an index list.
         implicit none
         ! Arguments
         real(DP),     dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B), dimension(:),              intent(in)  :: ind
            !! Index to rearrange against
         integer(I4B),                            intent(in)  :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         real(DP), dimension(:), allocatable :: tmp
            !! Temporary copy of array used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0) return
         allocate(tmp, mold=arr)
         tmp(1:n) = arr(ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_DP


      pure subroutine base_util_sort_rearrange_arr_DPvec(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of (m,n) DP-type vectors in-place from an index list.
         implicit none
         ! Arguments
         real(DP),     dimension(:,:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B), dimension(:),                intent(in)    :: ind
            !! Index to rearrange against
         integer(I4B),                              intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         real(DP), dimension(:,:), allocatable :: tmp
            !! Temporary copy of array used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0) return
         allocate(tmp, mold=arr)
         tmp(:, 1:n) = arr(:, ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_DPvec


      pure subroutine base_util_sort_rearrange_arr_I4B(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of integers in-place from an index list.
         implicit none
         ! Arguments
         integer(I4B), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B), dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I4B),                             intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         integer(I4B), dimension(:), allocatable                :: tmp
            !! Temporary copy of array used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0) return
         allocate(tmp, mold=arr)
         tmp(1:n) = arr(ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_I4B

      pure subroutine base_util_sort_rearrange_arr_I4B_I8Bind(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of integers in-place from an index list.
         implicit none
         ! Arguments
         integer(I4B), dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I8B), dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I8B),                            intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         integer(I4B), dimension(:), allocatable                :: tmp
            !! Temporary copy of array used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0_I8B) return
         allocate(tmp, mold=arr)
         tmp(1:n) = arr(ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_I4B_I8Bind


      pure subroutine base_util_sort_rearrange_arr_logical_I8Bind(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of logicals in-place from an index list.
         implicit none
         ! Arguments
         logical,      dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I8B), dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I8B),                            intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         logical, dimension(:), allocatable                :: tmp
            !! Temporary copy of array used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0) return
         allocate(tmp, mold=arr)
         tmp(1:n) = arr(ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_logical_I8Bind


      pure subroutine base_util_sort_rearrange_arr_logical(arr, ind, n)
         !! author: David A. Minton
         !!
         !! Rearrange a single array of logicals in-place from an index list.
         implicit none
         ! Arguments
         logical,      dimension(:), allocatable, intent(inout) :: arr
            !! Destination array
         integer(I4B), dimension(:),              intent(in)    :: ind
            !! Index to rearrange against
         integer(I4B),                            intent(in)    :: n
            !! Number of elements in arr and ind to rearrange
         ! Internals
         logical, dimension(:), allocatable                :: tmp
            !! Temporary copy of array used during rearrange operation

         if (.not. allocated(arr) .or. n <= 0) return
         allocate(tmp, mold=arr)
         tmp(1:n) = arr(ind)
         call move_alloc(tmp, arr)

         return
      end subroutine base_util_sort_rearrange_arr_logical


      subroutine base_util_unique_DP(input_array, output_array, index_map)
         !! author: David A. Minton
         !!
         !! Takes an input unsorted real array and returns a new array of sorted, unique values (DP version). Values within a
         !! relative epsilon of the first value of their group count as one. It sorts once and groups neighbors, so it costs
         !! O(n log n).
         implicit none
         ! Arguments
         real(DP),     dimension(:),              intent(in)  :: input_array
            !! Unsorted input array
         real(DP),     dimension(:), allocatable, intent(out) :: output_array
            !! Sorted array of unique values
         integer(I4B), dimension(:), allocatable, intent(out) :: index_map
            !! An array of the same size as input_array that such  that any for any index i,
            !!    output_array(index_map(i)) = input_array(i)
         ! Internals
         real(DP), dimension(:), allocatable :: unique_array
         integer(I4B), dimension(:), allocatable :: ind
         integer(I4B) :: i, n

         allocate(index_map(size(input_array)))
         if (size(input_array) == 0) then
            allocate(output_array(0))
            return
         end if
         allocate(unique_array, mold=input_array)
         call base_util_sort_index_DP(input_array, ind)

         n = 1
         unique_array(1) = input_array(ind(1))
         index_map(ind(1)) = 1
         do i = 2, size(input_array)
            if (abs(input_array(ind(i)) - unique_array(n)) >= epsilon(1.0_DP) * abs(unique_array(n))) then
               n = n + 1
               unique_array(n) = input_array(ind(i))
            end if
            index_map(ind(i)) = n
         end do
         allocate(output_array(n), source=unique_array(1:n))

         return
      end subroutine base_util_unique_DP


      subroutine base_util_unique_I4B(input_array, output_array, index_map)
         !! author: David A. Minton
         !!
         !! Takes an input unsorted integer array and returns a new array of sorted, unique values (I4B version). It sorts
         !! once and groups equal neighbors, so it costs O(n log n) (finding each next value by a scan of the whole array
         !! took minutes for a million bodies).
         implicit none
         ! Arguments
         integer(I4B), dimension(:),              intent(in)  :: input_array
            !! Unsorted input array
         integer(I4B), dimension(:), allocatable, intent(out) :: output_array
            !! Sorted array of unique values
         integer(I4B), dimension(:), allocatable, intent(out) :: index_map
            !! An array of the same size as input_array that such  that any for any index i,
            !! output_array(index_map(i)) = input_array(i)
         ! Internals
         integer(I4B), dimension(:), allocatable :: unique_array, ind
         integer(I4B) :: i, n

         allocate(index_map, mold=input_array)
         if (size(input_array) == 0) then
            allocate(output_array(0))
            return
         end if
         allocate(unique_array, mold=input_array)
         call base_util_sort_index_I4B(input_array, ind)

         n = 1
         unique_array(1) = input_array(ind(1))
         index_map(ind(1)) = 1
         do i = 2, size(input_array)
            if (input_array(ind(i)) /= unique_array(n)) then
               n = n + 1
               unique_array(n) = input_array(ind(i))
            end if
            index_map(ind(i)) = n
         end do
         allocate(output_array(n), source=unique_array(1:n))

         return
      end subroutine base_util_unique_I4B


      subroutine base_final_storage(self)
         !! author: David A. Minton
         !!
         !! Finalizer for the storage object
         implicit none
         ! Arguments
         class(base_storage), intent(inout) :: self
            !! Storage object

         call self%dealloc()
         return
      end subroutine base_final_storage


      subroutine base_final_storage_frame(self)
         !! author: David A. Minton
         !!
         !! Finalizer for the storage frame data type
         implicit none
         ! Arguments
         type(base_storage_frame), intent(inout) :: self
            !! Swiftest storage frame object

         if (allocated(self%item)) deallocate(self%item)

         return
      end subroutine base_final_storage_frame


end module base
