! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module ringmoons
   !! author: Andrew Hesselbrock and David A. Minton
   !!
   !! Definition of classes and methods specific to the Ringmoons add-on
   use swiftest
   implicit none
   public

   integer(I4B), parameter        :: LOOPMAX = 2147483646
   integer(I4B), public, parameter  :: N_DISK_FACTOR = 10000
   real(DP),     parameter        :: BODY_DT_FRAC = 0.3_DP
      !! Largest fraction by which a step may change the mass or angular momentum of any seed or body that interacts with
      !! the ring (see ringmoons_step_bodies)
   real(DP),     parameter        :: BODY_DT_SLACK = 2.0_DP
      !! A step this many times longer than BODY_DT_FRAC allows is repeated with a shorter one
   real(DP),     parameter        :: RING_DT_FAC = 0.5_DP
      !! Largest fac * nu of the ring step (see ringmoons_util_get_dt_ring)

   type, extends(base_object) :: ringmoons_seed
      integer(I4B)                                            :: nbody = 0
         !! Number of seed bodies
      integer(I4B),                 dimension(:), allocatable :: id
         !! Identifier
      type(swiftest_particle_info), dimension(:), allocatable :: info
         !! Particle metadata information
      integer(I4B),                 dimension(:), allocatable :: status
         !! Active or inactive status indicator
      real(DP),                     dimension(:), allocatable :: a
         !! Semimajor axis
      real(DP),                     dimension(:), allocatable :: mass
         !! Body mass (units MU)
      real(DP),                     dimension(:), allocatable :: Gmass
         !! Mass gravitational term G * mass (units GU * MU)
      real(DP),                     dimension(:), allocatable :: mu
         !! G * (central body mass + seed mass)
      real(DP),                     dimension(:), allocatable :: rhill
         !! Hill's radius (units DU)
      real(DP),                     dimension(:), allocatable :: radius
         !! Body radius (units DU)
      real(DP),                     dimension(:), allocatable :: density
         !! Body mass density - calculated internally (units MU / DU**3)
      integer(I4B),                 dimension(:), allocatable :: ringbin
         !! Ring bin location of seed
      real(DP),                     dimension(:), allocatable :: Torque
         !! Total torque acting on the seed
      real(DP)                                                :: feeding_zone_factor = 10._DP
         !! Width of feeding zone for seed mergers in units of mutual Hill's sphere
      real(DP)                                                :: mass_init
         !! initial mass of seeds
      integer(I4B)                                            :: maxid
         !! Current maximum id of the system, set automatically from the nbody_system object
   contains
      procedure :: setup       => ringmoons_util_setup_seed
         !! Sets up a new seed system from an input file
      procedure :: dealloc     => ringmoons_util_dealloc_seed
         !! Deallocates all allocatable arrays
      procedure :: restructure => ringmoons_step_restructure_seed
         !! Restructures the seed system by merging seeds that are within each other's feeding zones and reassigning ring bins
         !! based on current semimajor axes
      procedure :: step        => ringmoons_step_seed
         !! Advances the evolution of the seeds by one time step, including accretion and spawning events
      procedure :: spawn       => ringmoons_util_spawn_seed
         !! Spawn new seeds from the ring at the FRL
      procedure :: compact     => ringmoons_util_compact_seed
         !! Packs all active seeds into 1:nbody and zeroes the unused tail of the arrays
      procedure :: append      => ringmoons_util_append_seed
         !! Appends seeds from another seed object to the end of this one
      procedure :: assign_ids  => ringmoons_util_assign_ids_seed
         !! Gives permanent ids to any active seeds that still have a temporary (negative) id
      final     ::                ringmoons_final_seed
   end type ringmoons_seed

   type, extends(base_object) :: ringmoons_ring
      integer(I4B) :: nbins
         !! number of bins in ring
      integer(I4B) :: inside = 1
         !! bin id of innermost ring bin (can increase if primary accretes a lot mass through updates)
      real(DP)     :: r_outer
         !! outside radius of ring in simulation length units
      real(DP)     :: X_outer
         !! outside radius of ring in X units (see Bath & Pringle 1981)
      real(DP)     :: r_inner
         !! inside radius of ring in simulation length units
      real(DP)     :: X_inner
         !! inside radius of ring in X units (see Bath & Pringle 1981)
      real(DP)     :: deltaX
         !! variable changed bin width used for viscosity calculations in X units
      real(DP)     :: RRL, FRL
         !! Rigid and fluid Roche limits
      integer(I4B) :: iRRL, iFRL
         !! Indexes of Roche limit bins
      real(DP), dimension(:), allocatable :: r
         !! radial distance of center of bin in simulation length units
      real(DP), dimension(:), allocatable :: r_hstar
         !! normalized ring Hill's radius in simulation length units
      real(DP), dimension(:), allocatable :: X
         !! distance variable X bin center used for viscosity calculations
      real(DP), dimension(:), allocatable :: X2
         !! distance variable X**2 bin center  used for viscosity calculations
      real(DP), dimension(:), allocatable :: deltaA
         !! differential surface area of ring
      real(DP), dimension(:), allocatable :: mass
         !! mass of ring particles in bin
      real(DP), dimension(:), allocatable :: sigma
         !! surface mass density of ring bin
      real(DP), dimension(:), allocatable :: Gsigma
         !! G*surface mass density of ring bin
      real(DP), dimension(:), allocatable :: tau
         !! ring optical depth
      real(DP), dimension(:), allocatable :: nu
         !! viscosity of the ring bin
      real(DP), dimension(:), allocatable :: Q
         !! Toomre parameter of the ring bin
      real(DP), dimension(:), allocatable :: Iz
         !! polar moment of inertia of ring bin
      real(DP), dimension(:), allocatable :: nkep
         !! Keplerian angular velocity of ring bin
      real(DP), dimension(:), allocatable :: Torque
         !! Torque on the ring bin that no body takes up: the correction for the change of the central body's mass in
         !! ringmoons_util_accrete_cb and the Yarkovsky-Schach torque
      real(DP), dimension(:), allocatable :: Torque_body
         !! Lindblad torque of the seeds and massive bodies on the ring bin, averaged over the step
      real(DP), dimension(:), allocatable :: torque_frac
         !! Fraction of Torque_body that the last ring step took up in each bin (see ringmoons_step_ring)
         !! Fraction of Torque_body that the last ring step took up in each bin (see ringmoons_step_ring)
      real(DP), dimension(:), allocatable :: r_p
         !! ring particle radius per bin
      real(DP), dimension(:), allocatable :: m_p
         !! ring particle mass per bin
      real(DP), dimension(:), allocatable :: rho_p
         !! ring particle mass density per bin
      real(DP), dimension(:), allocatable :: vrel_p
         !! ring particle relative velocity per bin
      real(DP), allocatable   :: albedo
         !! Bond albedo of ring particles for Yarkovsky acceleration calculations
      real(DP), allocatable   :: emissivity
         !! Emissivity for Yarkovsky acceleration calculations
      real(DP), allocatable   :: rot_k
         !! Constant based on rotation rate for Yarkovsky calculations
      real(DP), allocatable   :: gamma
         !! Thermal inertia for Yarkovsky-Schach calculations
      integer(I4B)                          :: nlight = 0
         !! Number of light sources lighting the ring (set before each half-step by ringmoons_step_set_lighting)
      real(DP), dimension(:,:), allocatable :: light_r
         !! Position of each light source relative to the central body
      real(DP), dimension(:),   allocatable :: light_lum
         !! Luminosity of each light source
      real(DP), dimension(:),   allocatable :: light_radius
         !! Radius of each light source

      real(DP)                        :: t = -1.0_DP
         !! Integration current time (set internally from the nbody_system)
   contains
      procedure :: setup                   => ringmoons_util_setup_ring
         !! Sets up a new ring system from an input file
      procedure :: reset                   => ringmoons_util_reset_ring
         !! Resets ring torques and recomputes all dimensional quantities, such as ring extent and limits based on the current
         !! surface mass density and central body properties.
      procedure :: update                  => ringmoons_util_update_ring
         !! Updates the ring velocity dispersion, Toomre parameter, and viscosity values
      procedure :: step                    => ringmoons_step_ring
         !! Advances the evolution of the ring by one time step.
      procedure :: find_bin                => ringmoons_util_find_bin
         !! Returns the bin containing radius r from the input ring.
      procedure :: get_dt                  => ringmoons_util_get_dt_ring
         !! Calculates the maximum stable timestep for the surface mass density evolution that is not larger than dtin.
      procedure :: set_velocity_dispersion => ringmoons_util_velocity_dispersion_ring
         !! Calculates the velocity dispersion of the ring particles in each bin
      procedure :: get_lindblad_torque     => ringmoons_torque_lindblad_ring
         !! Calculates the lindblad torques between each ring element and an input body.
      procedure :: dealloc                 => ringmoons_util_dealloc_ring
         !! Deallocates allocatable arrays
      procedure :: yark_schach_torque      => ringmoons_torque_yarkovsky_schach_ring
         !! Calculates the torque from the Yarkovsky-Schach effect on the ring
      final     ::                            ringmoons_final_ring
         !! Finalizes the ringmoons ring object - deallocates all allocatables
   end type ringmoons_ring

   !> The Ringmoons add-on: a ring of material around the central body and the satellite seeds that grow from it. It
   !> advances the ring and seeds for half a step before the orbital step and for the other half after it, so that
   !> the ring, seeds and n-body system are all at the end of the step together (see ringmoons_addon_before_orbits).
   type, extends(swiftest_addon) :: ringmoons_addon
      class(ringmoons_ring), allocatable :: ring
         !! Ringmoons ring object
      class(ringmoons_seed), allocatable :: seed
         !! Ringmoons seed object
      real(DP)                           :: demote_fraction = 0.5_DP
         !! A massive body turns back into a seed when its G * mass falls below this fraction of param%min_GMfrag. The
         !! gap between the two thresholds keeps a body near min_GMfrag, such as a collision fragment made at exactly
         !! that mass, from changing back and forth.
      integer(I4B)                       :: ledger_id = 0
         !! Ledger entry "ringmoons": energy the ring, seeds and bodies change through ring evolution, accretion, seed
         !! mergers and seed destruction (0 when energy is not tracked)
      integer(I4B)                       :: ledger_id_conversions = 0
         !! Ledger entry "ringmoons_conversions": energy changed when seeds and massive bodies turn into each other
      integer(I8B)                       :: arrow_seed_offset = 0_I8B
         !! Number of seed rows written so far to seed_states.arrows, where the next frame's seeds start
   contains
      procedure :: initialize       => ringmoons_addon_initialize
         !! Reads the ring and seeds and sets up the ring from them
      procedure :: before_orbits    => ringmoons_addon_before_orbits
         !! Advances the ring and seeds by the first half of the step
      procedure :: after_orbits     => ringmoons_addon_after_orbits
         !! Advances the ring and seeds by the second half of the step, then converts seeds and bodies into each other
      procedure :: add_conservation => ringmoons_addon_add_conservation
         !! Adds the energy, angular momentum and mass of the ring and seeds to those of the system
      procedure :: body_counts      => ringmoons_addon_body_counts
         !! Counts the seeds, for the run's status line
      procedure :: prepare_snapshot => ringmoons_addon_prepare_snapshot
         !! Gives permanent ids to new seeds and records them in the body registry
      procedure :: dealloc          => ringmoons_addon_dealloc
         !! Deallocates the ring and seeds
      procedure :: output_streams   => ringmoons_io_output_streams
         !! Names ring_states.arrows, the stream with a row per frame
      procedure :: frame_columns    => ringmoons_io_frame_columns
         !! Adds nseed and seed_offset to frames.arrows: where each frame's seeds are in seed_states.arrows
      procedure :: initialize_output => ringmoons_io_initialize_output
         !! Starts ring_states.arrows and seed_states.arrows on a new run
      procedure :: dump_output      => ringmoons_io_dump_output
         !! Writes the ring and seeds of the buffered frames
      procedure :: prepare_restart_output => ringmoons_io_prepare_restart_output
         !! Cuts ring_states.arrows and seed_states.arrows back to the frames a restart keeps
      procedure :: convert_to_pl    => ringmoons_util_convert_to_symba_pl
         !! Converts seeds that are massive enough into massive bodies
      procedure :: convert_to_seed  => ringmoons_util_convert_to_ringmoons_seed
         !! Converts massive bodies that are too small or inside the rigid Roche limit into seeds
      procedure :: merge_into_pl    => ringmoons_util_merge_seeds_into_pl
         !! Merges seeds into the massive bodies whose feeding zones they are in
      final     ::                     ringmoons_final_addon
         !! Finalizes the add-on - deallocates all allocatables
   end type ringmoons_addon

   interface
      module subroutine ringmoons_step_restructure_seed(self, cb, ring, param)
         implicit none
         class(ringmoons_seed),      intent(inout) :: self
            !! Ringmoons seed object
         class(swiftest_cb),         intent(inout) :: cb
            !! Swiftest central body object
         class(ringmoons_ring),      intent(inout) :: ring
            !! Ringmoons ring object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_step_restructure_seed

      module subroutine ringmoons_step_ring(self, cb, dt, param, stepfail)
         implicit none
         class(ringmoons_ring),      intent(inout) :: self
            !! Ringmoons ring object
         class(swiftest_cb),         intent(in)    :: cb
            !! Swiftest central body object
         real(DP),                   intent(in)    :: dt
            !! Stepsize
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         logical,                    intent(out)   :: stepfail
            !! True if the step failed
      end subroutine ringmoons_step_ring

      module subroutine ringmoons_step_seed(self, cb, ring, dt, param, stepfail, dTorque_bin, dtnext)
         implicit none
         class(ringmoons_seed),      intent(inout) :: self
            !! Ringmoons seed object
         class(swiftest_cb),         intent(inout) :: cb
            !! Swiftest central body object
         class(ringmoons_ring),      intent(inout) :: ring
            !! Ringmoons ring object
         real(DP),                   intent(in)    :: dt
            !! Stepsize
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         logical,                    intent(out)   :: stepfail
            !! True if the step failed to converge
         real(DP), dimension(:,:), allocatable, intent(out), optional :: dTorque_bin
            !! Lindblad torque of each seed (second index) on each ring bin (first index, from 0), integrated over dt
         real(DP),                   intent(out), optional :: dtnext
            !! Longest step the seeds allow next. If dt was too long, the step fails and this is the step to repeat it with
      end subroutine ringmoons_step_seed

      module subroutine ringmoons_step_ring_pl(self, cb, ring, dt, param, apl, mpl, stepfail, iring_out, dTorque_bin, &
                                     dtnext, lswarm)
         implicit none
         class(swiftest_pl),                  intent(in)    :: self
            !! Swiftest massive body object
         class(swiftest_cb),                  intent(in)    :: cb
            !! Swiftest central body object
         class(ringmoons_ring),               intent(inout) :: ring
            !! Ringmoons ring object
         real(DP),                            intent(in)    :: dt
            !! Time to advance the bodies and the ring
         class(swiftest_parameters),          intent(in)    :: param
            !! Current run configuration parameters
         real(DP), dimension(:), allocatable, intent(inout) :: apl
            !! 1D semimajor axis of each body for the current half-step. Set from the bodies' orbits if not allocated
         real(DP), dimension(:), allocatable, intent(inout) :: mpl
            !! 1D mass of each body for the current half-step. Set from the bodies' masses if not allocated
         logical,                             intent(out)   :: stepfail
            !! Set to .true. if the integration did not finish
         integer(I4B), dimension(:), allocatable, intent(out), optional :: iring_out
            !! Index of each body that interacts with the ring
         real(DP), dimension(:,:), allocatable, intent(out), optional :: dTorque_bin
            !! Lindblad torque of each body in iring_out (second index) on each ring bin (first index, from 0),
            !! integrated over dt
         real(DP),                             intent(out), optional :: dtnext
            !! Longest step the bodies allow next. If dt was too long, the step fails and this is the step to repeat it
            !! with
         logical, dimension(:),                intent(in),  optional :: lswarm
            !! For each body, whether it is a swarm of smaller bodies (see swiftest_addon_swarm_bodies), which does not
            !! interact with the ring as one body
      end subroutine ringmoons_step_ring_pl

      module subroutine ringmoons_step_kick_pl(self, cb, param, apl, mpl)
         implicit none
         class(swiftest_pl),         intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_cb),         intent(inout) :: cb
            !! Swiftest central body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP), dimension(:),     intent(in)    :: apl
            !! 1D semimajor axis of each body from ring_step
         real(DP), dimension(:),     intent(in)    :: mpl
            !! 1D mass of each body from ring_step
      end subroutine ringmoons_step_kick_pl

      module subroutine ringmoons_addon_before_orbits(self, nbody_system, param, t, dt)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time at the start of the step
         real(DP),                             intent(in)    :: dt
            !! Step size
      end subroutine ringmoons_addon_before_orbits

      module subroutine ringmoons_addon_after_orbits(self, nbody_system, param, t, dt)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time at the start of the step
         real(DP),                             intent(in)    :: dt
            !! Step size
      end subroutine ringmoons_addon_after_orbits

      module subroutine ringmoons_addon_add_conservation(self, nbody_system, param)
         implicit none
         class(ringmoons_addon),               intent(in)    :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object, whose energy, angular momentum and mass are added to
         class(swiftest_parameters),           intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_addon_add_conservation

      module subroutine ringmoons_addon_body_counts(self, nbody_system, labels, counts)
         implicit none
         class(ringmoons_addon),                            intent(in)  :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system),                      intent(in)  :: nbody_system
            !! Swiftest nbody system object
         character(len=NAMELEN), dimension(:), allocatable, intent(out) :: labels
            !! "seeds"
         integer(I8B),           dimension(:), allocatable, intent(out) :: counts
            !! Number of seeds
      end subroutine ringmoons_addon_body_counts

      module subroutine ringmoons_addon_prepare_snapshot(self, nbody_system, param)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ringmoons_addon_prepare_snapshot

      module subroutine ringmoons_addon_dealloc(self)
         implicit none
         class(ringmoons_addon), intent(inout) :: self
            !! Ringmoons add-on
      end subroutine ringmoons_addon_dealloc

      module function ringmoons_io_output_streams(self) result(names)
         implicit none
         class(ringmoons_addon), intent(in) :: self
            !! Ringmoons add-on
         character(len=STRMAX), dimension(:), allocatable :: names
            !! File names of the streams with a frame_id column
      end function ringmoons_io_output_streams

      module subroutine ringmoons_io_frame_columns(self, names, nbits)
         implicit none
         class(ringmoons_addon),                            intent(in)  :: self
            !! Ringmoons add-on
         character(len=NAMELEN), dimension(:), allocatable, intent(out) :: names
            !! Column names
         integer(I4B),           dimension(:), allocatable, intent(out) :: nbits
            !! Width of each column, 32 or 64 bits
      end subroutine ringmoons_io_frame_columns

      module subroutine ringmoons_io_initialize_output(self, nbody_system, param)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ringmoons_io_initialize_output

      module subroutine ringmoons_io_dump_output(self, system_history, islot, nframes, frame_id0, frame_values, param)
         implicit none
         class(ringmoons_addon),                 intent(inout) :: self
            !! Ringmoons add-on on the live system, which keeps the seed row count
         class(swiftest_storage),        target, intent(inout) :: system_history
            !! The buffered frames
         integer(I4B),                           intent(in)    :: islot
            !! The add-on's slot in each snapshot's list of add-ons
         integer(I4B),                           intent(in)    :: nframes
            !! Number of buffered frames to write
         integer(I8B),                           intent(in)    :: frame_id0
            !! frame_id of the first of them
         integer(I8B), dimension(:,:),           intent(out)   :: frame_values
            !! nseed and seed_offset of each frame
         class(swiftest_parameters),             intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ringmoons_io_dump_output

      module subroutine ringmoons_io_prepare_restart_output(self, nbody_system, keep_frames, param)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on on the live system
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         integer(I8B),                         intent(in)    :: keep_frames
            !! Number of frames the restart keeps
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ringmoons_io_prepare_restart_output

      module subroutine ringmoons_io_read_ring_and_seed(ring, seed, t, dataset_dir, param, reg_opt)
         implicit none
         class(ringmoons_ring),                 intent(inout) :: ring
            !! Ringmoons ring object that receives the ring state
         class(ringmoons_seed),                 intent(inout) :: seed
            !! Ringmoons seed object that receives the seed states
         real(DP),                              intent(in)    :: t
            !! Time to read
         character(len=*),                      intent(in)    :: dataset_dir
            !! Arrow dataset directory
         class(swiftest_parameters),            intent(in)    :: param
            !! Current run configuration parameters
         type(swiftest_body_registry), optional, intent(in)   :: reg_opt
            !! Body genealogy registry
      end subroutine ringmoons_io_read_ring_and_seed

      module function ringmoons_addon_of(nbody_system) result(addon)
         implicit none
         class(swiftest_nbody_system), target, intent(in) :: nbody_system
            !! Swiftest nbody system object
         class(ringmoons_addon), pointer                  :: addon
            !! The system's Ringmoons add-on, or null if it has none
      end function ringmoons_addon_of

      module function ringmoons_torque_lindblad_ring(self, cb, a, mass, Tbody, param, Torque_by_body) result(Torque)
         implicit none
         class(ringmoons_ring),      intent(inout) :: self
            !! Ringmoons ring object
         class(swiftest_cb),         intent(in)    :: cb
            !! Swiftest central body object
         real(DP), dimension(:),     intent(in)    :: a
            !! Semimajor axis of each body
         real(DP), dimension(:),     intent(in)    :: mass
            !! Mass of each body
         real(DP), dimension(:),     intent(inout) :: Tbody
            !! Torque on each body. The Lindblad torque from the ring is added to the body and vice versa
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         real(DP), dimension(0:, :),  intent(out), optional :: Torque_by_body
            !! Lindblad torque of each body (second index) on each ring bin (first index)
         real(DP), dimension(0:self%nbins+1)       :: Torque
            !! Lindblad torque on each ring bin
      end function ringmoons_torque_lindblad_ring

      module subroutine ringmoons_util_accrete_cb(self, ring, seed, param, dt)
         implicit none
         class(swiftest_cb),         intent(inout) :: self
            !! Swiftest central body object
         class(ringmoons_ring),      intent(inout) :: ring
            !! Ringmoons ring object
         class(ringmoons_seed),      intent(inout) :: seed
            !! Ringmoons seed object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: dt
            !! Current time step size
      end subroutine ringmoons_util_accrete_cb

      module subroutine ringmoons_util_dealloc_ring(self)
         !! author: David A. Minton
         !!
         !! Deallocates all allocatable arrays
         implicit none
         ! Arguments
         class(ringmoons_ring),  intent(inout) :: self
            !! Ringmoons ring object
      end subroutine ringmoons_util_dealloc_ring

      module subroutine ringmoons_util_dealloc_seed(self)
         !! author: David A. Minton
         !!
         !! Deallocates all allocatable arrays
         implicit none
         ! Arguments
         class(ringmoons_seed),  intent(inout) :: self
            !! Ringmoons seed object
      end subroutine ringmoons_util_dealloc_seed

      pure elemental module function ringmoons_util_find_bin(self, r) result(bin)
         implicit none
         class(ringmoons_ring), intent(in)      :: self
            !! Ringmoons ring object
         real(DP), intent(in)                   :: r
            !! Radial distance at which to search for the bin
         integer(I4B)                           :: bin
            !! The bin containing radial distance r
      end function ringmoons_util_find_bin

      module function ringmoons_util_get_dt_ring(self, dtin) result(dtout)
         implicit none
         class(ringmoons_ring), intent(in)  :: self
            !! Ringmoons ring object
         real(DP), intent(in)               :: dtin
            !! Input time step size, which serves as a maximum for dtout
         real(DP)                           :: dtout
            !! Output time step size, where dtout <= dtin
      end function ringmoons_util_get_dt_ring

      module subroutine ringmoons_util_update_ring(self, cb, param)
         implicit none
         class(ringmoons_ring),      intent(inout) :: self
            !! Ringmoons ring object
         class(swiftest_cb),         intent(in)    :: cb
            !! Swiftest central body object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_update_ring

      module subroutine ringmoons_util_reset_ring(self, seed, cb, param)
         implicit none
         class(ringmoons_ring),      intent(inout) :: self
            !! Ringmoons ring object
         class(ringmoons_seed),      intent(inout) :: seed
            !! Ringmoons seed object
         class(swiftest_cb),         intent(in)    :: cb
            !! Swiftest central body object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_reset_ring

      module subroutine ringmoons_addon_initialize(self, nbody_system, system_history, param)
         implicit none
         class(ringmoons_addon),               target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system),         target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_storage), allocatable,         intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),                   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ringmoons_addon_initialize

      module subroutine ringmoons_util_setup_ring(self, n, param)
         implicit none
         class(ringmoons_ring),      intent(inout) :: self
            !! Ringmoons ring object
         integer(I4B),               intent(in)    :: n
            !! Number of bins to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_setup_ring

      module subroutine ringmoons_util_setup_seed(self, n, param)
         implicit none
         class(ringmoons_seed),      intent(inout) :: self
            !! Ringmoons seed object
         integer(I4B),               intent(in)    :: n
            !! Number of seeds to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_setup_seed

      module subroutine ringmoons_util_assign_ids_seed(self, maxid)
         implicit none
         class(ringmoons_seed), intent(inout) :: self
            !! Ringmoons seed object
         integer(I4B),          intent(inout) :: maxid
            !! Current maximum id of the nbody system. Incremented for each id assigned
      end subroutine ringmoons_util_assign_ids_seed

      module subroutine ringmoons_util_compact_seed(self, ring)
         implicit none
         class(ringmoons_seed), intent(inout) :: self
            !! Ringmoons seed object
         class(ringmoons_ring), intent(in)    :: ring
            !! Ringmoons ring object, used to reassign the ring bins of the active seeds
      end subroutine ringmoons_util_compact_seed

      module subroutine ringmoons_util_append_seed(self, source, lsource_mask)
         implicit none
         class(ringmoons_seed),  intent(inout) :: self
            !! Ringmoons seed object to append to
         class(ringmoons_seed),  intent(in)    :: source
            !! Ringmoons seed object to append from
         logical, dimension(:),  intent(in)    :: lsource_mask
            !! Which of the source's seeds (1:source%nbody) to append
      end subroutine ringmoons_util_append_seed

      module subroutine ringmoons_util_spawn_seed(self, cb, ring, ring_bin, param)
         implicit none
         class(ringmoons_seed),      intent(inout) :: self
            !! Ringmoons seed object
         class(ringmoons_ring),      intent(inout) :: ring
            !! Ringmoons ring object
         class(swiftest_cb),         intent(in)    :: cb
            !! Swiftest central body object
         integer(I4B),               intent(in)    :: ring_bin
            !! Ring bin to spawn the seed from
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_spawn_seed

      module subroutine ringmoons_util_convert_to_symba_pl(self, nbody_system, param, t)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time of the conversion
      end subroutine ringmoons_util_convert_to_symba_pl

      module subroutine ringmoons_util_convert_to_ringmoons_seed(self, nbody_system, param, t)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: t
            !! Time of the conversion
      end subroutine ringmoons_util_convert_to_ringmoons_seed

      module subroutine ringmoons_util_restore_lz(nbody_system, param, Lz_target, id, weight)
         implicit none
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                             intent(in)    :: Lz_target
            !! The system's z angular momentum to restore
         integer(I4B), dimension(:),           intent(in)    :: id
            !! Ids of the bodies that take up the change
         real(DP),     dimension(:),           intent(in)    :: weight
            !! Share of the change each of them takes, in proportion
      end subroutine ringmoons_util_restore_lz

      module subroutine ringmoons_util_merge_seeds_into_pl(self, nbody_system, param)
         implicit none
         class(ringmoons_addon),       target, intent(inout) :: self
            !! Ringmoons add-on
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),           intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_merge_seeds_into_pl

      module subroutine ringmoons_util_velocity_dispersion_ring(self, cb, param)
         implicit none
         class(ringmoons_ring),      intent(inout) :: self
            !! Ringmoons ring object
         class(swiftest_cb),         intent(in)    :: cb
            !! Swiftest central body object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine ringmoons_util_velocity_dispersion_ring

      elemental pure module function ringmoons_transition_function(yin) result(kappa)
         implicit none
         real(DP), intent(in) :: yin
            !! Transition variable
         real(DP)             :: kappa
            !! Transition function value, between 0 and 1
      end function ringmoons_transition_function

      module subroutine ringmoons_torque_yarkovsky_schach_ring(self, cb, param, Torque)
         implicit none
         class(ringmoons_ring),               intent(inout) :: self
            !! Ringmoons ring object
         class(swiftest_cb),                  intent(in)    :: cb
            !! Swiftest central body object
         class(swiftest_parameters),          intent(in)    :: param
            !! Current run configuration parameters
         real(DP), dimension(0:self%nbins+1), intent(inout) :: Torque
            !! Torque on each ring bin, to which the Yarkovsky-Schach torque is added
      end subroutine ringmoons_torque_yarkovsky_schach_ring

   end interface

   contains
      subroutine ringmoons_final_addon(self)
         !! author: David A. Minton
         !!
         !! Finalize the Ringmoons add-on - deallocates all allocatables
         implicit none
         ! Argument
         type(ringmoons_addon),  intent(inout) :: self
            !! Ringmoons add-on
         call self%dealloc()
         return
      end subroutine ringmoons_final_addon

      subroutine ringmoons_final_ring(self)
         !! author: David A. Minton
         !!
         !! Finalize the ringmoons ring object - deallocates all allocatables
         implicit none
         ! Argument
         type(ringmoons_ring),  intent(inout) :: self
            !! Ringmoons ring object
         call self%dealloc()
         return
      end subroutine ringmoons_final_ring

      subroutine ringmoons_final_seed(self)
         !! author: David A. Minton
         !!
         !! Finalize the ringmoons seed object - deallocates all allocatables
         implicit none
         ! Argument
         type(ringmoons_seed),  intent(inout) :: self
            !! Ringmoons seed object
         call self%dealloc()
         return
      end subroutine ringmoons_final_seed

end module ringmoons