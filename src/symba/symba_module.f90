! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module symba
   !! author: The Purdue Swiftest Team - David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
   !!
   !! Definition of classes and methods specific to the SyMBA integrator
   !! Adapted from David E. Kaufmann's Swifter routine: module_symba.f90
   use swiftest
   use helio
   implicit none
   public

   integer(I4B), private, parameter :: NENMAX  = 32767
   integer(I4B), private, parameter :: NTENC   = 3
   real(DP),     private, parameter :: RSHELL  = 0.48075_DP
      !! Ratio of the encounter radii of successive recursion levels, NTENC**(-2/3), so that the free-fall time across a
      !! shell keeps the same ratio to the step size of its level
   ! The constants of the outermost encounter shell, SYMBA_SHELL_G1 and SYMBA_RHSCALE, are in the globals module, where the small-system
   ! fast path of SyMBA, which shares the code of Helio's, finds them too

   !> SyMBA central body particle class
   type, extends(helio_cb) :: symba_cb
   end type symba_cb


   !> SyMBA massive body class
   type, extends(helio_pl) :: symba_pl
      integer(I4B),              dimension(:), allocatable :: levelg
         !! level at which this body should be moved
      integer(I4B),              dimension(:), allocatable :: levelm
         !! deepest encounter level achieved this time step
      real(DP)                                             :: dt_shell = 0.0_DP
         !! Step size that sets the encounter radii (see symba_util_shell_radius)
      real(DP),                  dimension(:), allocatable :: rhill_shell
         !! Hill radius at the body's distance from the central body at the start of the step, which sets the smallest
         !! encounter radius (see symba_util_shell_radius_pl)
      real(DP),                  dimension(:), allocatable :: rshell_ff
         !! Cache of symba_util_shell_radius(Gmass, dt_shell) of each body, valid where rshell_ff_gm equals the body's Gmass and
         !! rshell_ff_dt equals dt_shell (see symba_util_set_rhill_shell)
      real(DP),                  dimension(:), allocatable :: rshell_ff_gm
         !! Gmass that rshell_ff was computed from
      real(DP)                                             :: rshell_ff_dt = -huge(1.0_DP)
         !! dt_shell that rshell_ff was computed from
      real(DP),                  dimension(:), allocatable :: hill_fac
         !! Cache of (G m / 3 G M)**(1/3) of each body, valid where hill_fac_gm equals the body's Gmass and hill_fac_gmcb equals
         !! the central body's (see symba_util_set_rhill_shell)
      real(DP),                  dimension(:), allocatable :: hill_fac_gm
         !! Gmass that hill_fac was computed from
      real(DP)                                             :: hill_fac_gmcb = -huge(1.0_DP)
         !! G * mass of the central body that hill_fac was computed from
      logical,                   dimension(:), allocatable :: ltaken
         !! Scratch flags of symba_util_pl_at_level, all false between calls
   contains
      procedure :: flatten         => symba_util_flatten_eucl_plpl
         !! Sets up the (i, j) -> k indexing used for the single-loop blocking Euclidean distance matrix
      procedure :: discard         => symba_discard_pl
         !! Process massive body discards
      procedure :: drift           => symba_drift_pl
         !! Method for Kepler drift in Democratic Heliocentric coordinates. Sets the mask to the current recursion level
      procedure :: encounter_check => symba_encounter_check_pl
         !! Checks if massive bodies are going through close encounters with each other
      procedure :: gr_pos_kick     => symba_gr_p4_pl
         !! Position kick due to p**4 term in the post-Newtonian correction
      procedure :: accel_int       => symba_kick_getacch_int_pl
         !! Compute direct cross (third) term heliocentric accelerations of massive bodiess, with no mutual interactions between
         !! bodies below GMTINY
      procedure :: accel           => symba_kick_getacch_pl
         !! Compute heliocentric accelerations of massive bodies
      procedure :: kick            => symba_kick_vb_pl
         !! Kicks the barycentric velocities of massive bodies, reusing end-of-step full accelerations
      procedure :: collision_radius => symba_util_collision_radius
         !! Returns the separation at which an encountering pair of massive bodies is considered to collide (the sum of the
         !! physical radii in SyMBA). Integrators built on SyMBA may override it
      procedure :: encounter_pair_gm => symba_util_encounter_pair_gm
         !! Returns the G*mass that pulls each body of an encountering pair in the close encounter kicks, and the ledger
         !! entry of any part of the pair's force that is not conservative. Integrators built on SyMBA may override it
      procedure :: setup           => symba_util_setup_pl
         !! Constructor method - Allocates space for the input number of bodies
      procedure :: append          => symba_util_append_pl
         !! Appends elements from one structure to another
      procedure :: dealloc         => symba_util_dealloc_pl
         !! Deallocates all allocatable arrays
      procedure :: fill            => symba_util_fill_pl
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: resize          => symba_util_resize_pl
         !! Checks the current size of a SyMBA massive body against the requested size and resizes it if it is too small.
      procedure :: set_renc_I4B    => symba_util_set_renc
         !! Sets the critical radius for encounter given an input recursion depth
      procedure :: shell_radius    => symba_util_shell_radius_pl
         !! The body's share of the outermost encounter radius of a pair. Integrators built on SyMBA may override it
      procedure :: sort            => symba_util_sort_pl
         !! Sorts body arrays by a sortable componen
      procedure :: rearrange       => symba_util_sort_rearrange_pl
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill           => symba_util_spill_pl
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
   end type symba_pl


   !> SyMBA test particle class
   type, extends(helio_tp) :: symba_tp
      integer(I4B), dimension(:), allocatable :: levelg
         !! level at which this particle should be moved
      integer(I4B), dimension(:), allocatable :: levelm
         !! deepest encounter level achieved this time step
      logical,      dimension(:), allocatable :: ltaken
         !! Scratch flags of symba_util_tp_at_level, all false between calls
   contains
      procedure :: drift           => symba_drift_tp
         !! Method for Kepler drift in Democratic Heliocentric coordinates. Sets the mask to the current recursion level
      procedure :: encounter_check => symba_encounter_check_tp
         !! Checks if any test particles are undergoing a close encounter with a massive body
      procedure :: gr_pos_kick     => symba_gr_p4_tp
         !! Position kick due to p**4 term in the post-Newtonian correction
      procedure :: accel           => symba_kick_getacch_tp
         !! Compute heliocentric accelerations of test particles
      procedure :: kick            => symba_kick_vb_tp
         !! Kicks the barycentric velocities of test particles, reusing end-of-step full accelerations
      procedure :: setup           => symba_util_setup_tp
         !! Constructor method - Allocates space for the input number of bodies
      procedure :: append          => symba_util_append_tp
         !! Appends elements from one structure to another
      procedure :: dealloc         => symba_util_dealloc_tp
         !! Deallocates all allocatable arrays
      procedure :: fill            => symba_util_fill_tp
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: resize          => symba_util_resize_tp
         !! Checks the current size of a Swiftest body against the requested size and resizes it if it is too small.
      procedure :: sort            => symba_util_sort_tp
         !! Sorts body arrays by a sortable componen
      procedure :: rearrange       => symba_util_sort_rearrange_tp
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill           => symba_util_spill_tp
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
   end type symba_tp


   !> SyMBA class for tracking close encounters in a step
   type, extends(collision_list_plpl) :: symba_list_plpl
   contains
      procedure :: encounter_check => symba_encounter_check_list_plpl
         !! Checks if massive bodies are going through close encounters with each other
      procedure :: kick            => symba_kick_list_plpl
         !! Kick barycentric velocities of active massive bodies within SyMBA recursion
   end type symba_list_plpl


   !> SyMBA class for tracking close encounters in a step
   type, extends(collision_list_pltp) :: symba_list_pltp
   contains
      procedure :: encounter_check => symba_encounter_check_list_pltp
         !! Checks if massive bodies are going through close encounters with test particles
      procedure :: kick            => symba_kick_list_pltp
         !! Kick barycentric velocities of active test particles within SyMBA recursion
   end type symba_list_pltp


   type, extends(helio_nbody_system) :: symba_nbody_system
      integer(I4B)  :: irec = -1
         !! nbody_system recursion level
      integer(I4B), dimension(:), allocatable :: pl_deep
         !! Massive bodies inside the recursion (level >= 0) found after the last collision resolved in it in this step. A
         !! collision can leave bodies inside the recursion that are in no encounter list, such as a merged body, which takes
         !! the level of the larger impactor. Only pl_deep(1:npl_deep) is meaningful.
      integer(I4B)  :: npl_deep = 0
         !! Number of bodies in pl_deep
   contains
      procedure :: dealloc         => symba_util_dealloc_system
         !! Deallocates all allocatables
      procedure :: initialize       => symba_util_setup_initialize_system
         !! Performs SyMBA-specific initilization steps
      procedure :: step_orbits => symba_step_orbits
         !! Advance the SyMBA nbody system forward in time by one step
      procedure :: interp           => symba_step_interp_system
         !! Perform an interpolation step on the SymBA nbody system
      procedure :: set_recur_levels => symba_step_set_recur_levels_system
         !! Sets recursion levels of bodies and encounter lists to the current nbody_system level
      procedure :: recursive_step   => symba_step_recur_system
         !! Step interacting planets and active test particles ahead in democratic heliocentric coordinates at the current recursion
         !! level, if applicable, and descend to the next deeper level if necessary
      procedure :: reset            => symba_step_reset_system
      procedure :: fast_steps       => symba_fast_steps
         !! Take many steps without close encounters of a system of a few massive bodies at once (the small-system fast path)
         !! Resets pl, tp,and encounter structures at the start of a new step
      procedure :: register_ledger_entries => symba_util_register_ledger_entries_system
         !! Registers the ledger entries of the processes active in this run, without "discards"
   end type symba_nbody_system

   interface
      module subroutine symba_parts(nbody_system, sys, cb, pl, tp, plpl_encounter, pltp_encounter)
         implicit none
         class(base_nbody_system), target, intent(inout) :: nbody_system
            !! The system, of any type
         class(symba_nbody_system), pointer, optional, intent(out) :: sys
            !! The system, as its own type
         class(symba_cb),           pointer, optional, intent(out) :: cb
            !! The central body
         class(symba_pl),           pointer, optional, intent(out) :: pl
            !! The massive bodies
         class(symba_tp),           pointer, optional, intent(out) :: tp
            !! The test particles
         class(symba_list_plpl),    pointer, optional, intent(out) :: plpl_encounter
            !! The pl-pl encounter list
         class(symba_list_pltp),    pointer, optional, intent(out) :: pltp_encounter
            !! The pl-tp encounter list
      end subroutine symba_parts
   end interface

   interface
      module subroutine symba_discard_pl(self, nbody_system, param)
         implicit none
         class(symba_pl),              intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine symba_discard_pl

      module subroutine symba_drift_pl(self, nbody_system, param, dt)
         implicit none
         class(symba_pl),              intent(inout) :: self
            !! Helio massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine symba_drift_pl

      module subroutine symba_drift_tp(self, nbody_system, param, dt)
         implicit none
         class(symba_tp),              intent(inout) :: self
            !! Helio massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine symba_drift_tp

      module function symba_encounter_check_pl(self, param, nbody_system, dt, irec) result(lany_encounter)
         implicit none
         class(symba_pl),            intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_parameters), intent(inout) :: param
            !! Current Swiftest run configuration parameters
         class(symba_nbody_system),  target, intent(inout) :: nbody_system
            !! SyMBA nbody system object
         real(DP),                   intent(in)    :: dt
            !! step size
         integer(I4B),               intent(in)    :: irec
            !! Current recursion level
         logical                                   :: lany_encounter
            !! Returns true if there is at least one close encounter
      end function symba_encounter_check_pl

      module function symba_encounter_check_list_plpl(self, param, nbody_system, dt, irec) result(lany_encounter)
         implicit none
         class(symba_list_plpl),     intent(inout) :: self
            !! SyMBA pl-pl encounter list object
         class(swiftest_parameters), intent(inout) :: param
            !! Current Swiftest run configuration parameters
         class(symba_nbody_system),  target, intent(inout) :: nbody_system
            !! SyMBA nbody system object
         real(DP),                   intent(in)    :: dt
            !! step size
         integer(I4B),               intent(in)    :: irec
            !! Current recursion level
         logical                                   :: lany_encounter
            !! Returns true if there is at least one close encounter
      end function symba_encounter_check_list_plpl

      module function symba_encounter_check_list_pltp(self, param, nbody_system, dt, irec) result(lany_encounter)
         implicit none
         class(symba_list_pltp),     intent(inout) :: self
            !! SyMBA pl-tp encounter list object
         class(swiftest_parameters), intent(inout) :: param
            !! Current Swiftest run configuration parameters
         class(symba_nbody_system),  target, intent(inout) :: nbody_system
            !! SyMBA nbody system object
         real(DP),                   intent(in)    :: dt
            !! step size
         integer(I4B),               intent(in)    :: irec
            !! Current recursion level
         logical                                   :: lany_encounter
            !! Returns true if there is at least one close encounter
      end function symba_encounter_check_list_pltp

      module function symba_encounter_check_tp(self, param, nbody_system, dt, irec) result(lany_encounter)
         implicit none
         class(symba_tp),            intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_parameters), intent(inout) :: param
            !! Current Swiftest run configuration parameters
         class(symba_nbody_system),  target, intent(inout) :: nbody_system
            !! SyMBA nbody system object
         real(DP),                   intent(in)    :: dt
            !! step size
         integer(I4B),               intent(in)    :: irec
            !! Current recursion level
         logical                                   :: lany_encounter
            !! Returns true if there is at least one close encounter
      end function symba_encounter_check_tp

      pure module subroutine symba_gr_p4_pl(self, nbody_system, param, dt)
         implicit none
         class(symba_pl),              intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine symba_gr_p4_pl

      pure module subroutine symba_gr_p4_tp(self, nbody_system, param, dt)
         implicit none
         class(symba_tp),              intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine symba_gr_p4_tp

      pure module subroutine symba_util_pl_at_level(pl, plpl, pltp, extra, nextra, ilev, plist, m)
         !! Lists the massive bodies at recursion level `ilev`, each once.
         implicit none
         class(symba_pl),                         intent(inout) :: pl
            !! SyMBA massive body object
         class(encounter_list),                   intent(in)    :: plpl
            !! pl-pl encounter list
         class(encounter_list),                   intent(in)    :: pltp
            !! pl-tp encounter list
         integer(I4B), dimension(:), allocatable, intent(in)    :: extra
            !! Other massive bodies that may be inside the recursion (symba_nbody_system%pl_deep)
         integer(I4B),                            intent(in)    :: nextra
            !! Number of bodies in extra
         integer(I4B),                            intent(in)    :: ilev
            !! Recursion level
         integer(I4B), dimension(:), allocatable, intent(inout) :: plist
            !! Indices of the massive bodies at the level. Only plist(1:m) is meaningful.
         integer(I4B),                            intent(out)   :: m
            !! Number of massive bodies at the level
      end subroutine symba_util_pl_at_level

      pure module subroutine symba_util_tp_at_level(tp, pltp, ilev, lset_mask, jlist, m)
         !! Lists the test particles at recursion level `ilev` in the pl-tp encounter list, each once.
         implicit none
         class(symba_tp),                         intent(inout) :: tp
            !! SyMBA test particle object
         class(encounter_list),                   intent(in)    :: pltp
            !! pl-tp encounter list
         integer(I4B),                            intent(in)    :: ilev
            !! Recursion level
         logical,                                 intent(in)    :: lset_mask
            !! Set tp%lmask of every listed test particle to whether it is active, as the drift does
         integer(I4B), dimension(:), allocatable, intent(inout) :: jlist
            !! Indices of the test particles at the level. Only jlist(1:m) is meaningful.
         integer(I4B),                            intent(out)   :: m
            !! Number of test particles at the level
      end subroutine symba_util_tp_at_level

      pure module subroutine symba_util_pl_at_level_buf(pl, plpl, pltp, extra, nextra, ilev, plist, m)
         !! Zero-allocation version of symba_util_pl_at_level filling caller-provided buffer `plist`.
         implicit none
         class(symba_pl),               intent(inout) :: pl
         class(encounter_list),         intent(in)    :: plpl
         class(encounter_list),         intent(in)    :: pltp
         integer(I4B), dimension(:),    intent(in)    :: extra
         integer(I4B),                  intent(in)    :: nextra
         integer(I4B),                  intent(in)    :: ilev
         integer(I4B), dimension(:),    intent(out)   :: plist
         integer(I4B),                  intent(out)   :: m
      end subroutine symba_util_pl_at_level_buf

      pure module subroutine symba_util_tp_at_level_buf(tp, pltp, ilev, lset_mask, jlist, m)
         !! Zero-allocation version of symba_util_tp_at_level filling caller-provided buffer `jlist`.
         implicit none
         class(symba_tp),               intent(inout) :: tp
         class(encounter_list),         intent(in)    :: pltp
         integer(I4B),                  intent(in)    :: ilev
         logical,                       intent(in)    :: lset_mask
         integer(I4B), dimension(:),    intent(out)   :: jlist
         integer(I4B),                  intent(out)   :: m
      end subroutine symba_util_tp_at_level_buf

      elemental module function symba_util_shell_radius(Gmass, dt) result(r)
         !! Returns the body's share of the outermost encounter radius of a pair, $(G m)^{1/3} (\mathrm{SHELL\_G1}\, dt)^{2/3}$.
         implicit none
         real(DP), intent(in) :: Gmass
            !! G * mass of the body
         real(DP), intent(in) :: dt
            !! Step size of the outermost level
         real(DP)             :: r
            !! The body's share of the outermost encounter radius of a pair
      end function symba_util_shell_radius

      pure module function symba_util_shell_radius_pl(self, i) result(r)
         !! Returns the share of body `i` of the outermost encounter radius of a pair.
         implicit none
         class(symba_pl), intent(in) :: self
            !! SyMBA massive body object
         integer(I4B),    intent(in) :: i
            !! Index of the body
         real(DP)                    :: r
            !! The body's share of the outermost encounter radius of a pair
      end function symba_util_shell_radius_pl

      pure module subroutine symba_util_set_rhill_shell(pl, cb, idx)
         !! Sets the Hill radii that floor the encounter radii of the bodies `idx` from their current distance from the central
         !! body.
         implicit none
         class(symba_pl),        intent(inout) :: pl
            !! SyMBA massive body object
         class(swiftest_cb),     intent(in)    :: cb
            !! Central body
         integer(I4B), dimension(:), intent(in) :: idx
            !! Indices of the bodies to set
      end subroutine symba_util_set_rhill_shell

      module subroutine symba_util_set_renc(self, scale)
         implicit none
         class(symba_pl), intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B),    intent(in)    :: scale
            !! Current recursion depth
      end subroutine symba_util_set_renc

      module subroutine symba_kick_getacch_int_pl(self, param)
         implicit none
         class(symba_pl),            intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current Swiftest run configuration parameters
      end subroutine symba_kick_getacch_int_pl

      pure module subroutine symba_util_encounter_pair_gm(self, i, j, Gm_on_i, Gm_on_j, id)
         implicit none
         class(symba_pl), intent(in)  :: self
            !! SyMBA massive body object
         integer(I4B),    intent(in)  :: i, j
            !! Indices of the pair of bodies
         real(DP),        intent(out) :: Gm_on_i
            !! G*mass whose attraction body i feels from body j
         real(DP),        intent(out) :: Gm_on_j
            !! G*mass whose attraction body j feels from body i
         integer(I4B),    intent(out) :: id
            !! Ledger entry to book the pair's force to if it is not conservative, or 0
      end subroutine symba_util_encounter_pair_gm

      pure module function symba_util_collision_radius(self, i, j) result(rlim)
         implicit none
         class(symba_pl), intent(in) :: self
            !! SyMBA massive body object
         integer(I4B),    intent(in) :: i, j
            !! Indices of the pair of bodies
         real(DP)                    :: rlim
            !! Separation at which the pair is considered to collide
      end function symba_util_collision_radius

      module subroutine symba_kick_getacch_pl(self, nbody_system, param, t)
         implicit none
         class(symba_pl),              intent(inout) :: self
            !! SyMBA massive body particle data structure
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current simulation time
      end subroutine symba_kick_getacch_pl

      module subroutine symba_kick_getacch_tp(self, nbody_system, param, t)
         implicit none
         class(symba_tp),              intent(inout) :: self
            !! SyMBA test particle data structure
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
      end subroutine symba_kick_getacch_tp

      module subroutine symba_kick_vb_pl(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(symba_pl),              intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         real(DP),                     intent(in)    :: dt
            !! Stepsize
         logical,                      intent(in)    :: lbeg
            !! Logical flag indicating whether this is the beginning of the half step or not
      end subroutine symba_kick_vb_pl

      module subroutine symba_kick_vb_tp(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(symba_tp),              intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         real(DP),                     intent(in)    :: dt
            !! Stepsize
         logical,                      intent(in)    :: lbeg
            !! Logical flag indicating whether this is the beginning of the half step or not
      end subroutine symba_kick_vb_tp

      module subroutine symba_kick_list_plpl(self, nbody_system, dt, irec, sgn, sub, nsub)
         !! Kicks the barycentric velocities of massive bodies within SyMBA recursion.
         implicit none
         class(symba_list_plpl),    intent(in)    :: self
            !! SyMBA pl-tp encounter list object
         class(symba_nbody_system), target, intent(inout) :: nbody_system
            !! SyMBA nbody system object
         real(DP),                  intent(in)    :: dt
            !! step size
         integer(I4B),              intent(in)    :: irec
            !! Current recursion level
         integer(I4B),              intent(in)    :: sgn
            !! sign to be applied to acceleration
         integer(I8B), dimension(:), intent(in), optional :: sub
            !! List indices that contain every entry that can take part at this level (default: all of them)
         integer(I8B),              intent(in), optional :: nsub
            !! Valid element count in `sub` (default: size(sub))
      end subroutine symba_kick_list_plpl

      module subroutine symba_kick_list_pltp(self, nbody_system, dt, irec, sgn, sub, nsub)
         !! Kicks the barycentric velocities of active test particles within SyMBA recursion.
         implicit none
         class(symba_list_pltp),    intent(in)    :: self
            !! SyMBA pl-tp encounter list object
         class(symba_nbody_system), target, intent(inout) :: nbody_system
            !! SyMBA nbody system object
         real(DP),                  intent(in)    :: dt
            !! step size
         integer(I4B),              intent(in)    :: irec
            !! Current recursion level
         integer(I4B),              intent(in)    :: sgn
            !! sign to be applied to acceleration
         integer(I8B), dimension(:), intent(in), optional :: sub
            !! List indices that contain every entry that can take part at this level (default: all of them)
         integer(I8B),              intent(in), optional :: nsub
            !! Valid element count in `sub` (default: size(sub))
      end subroutine symba_kick_list_pltp

      module subroutine symba_util_dealloc_system(self)
         implicit none
         class(symba_nbody_system), target, intent(inout) :: self
            !! SyMBA nbody system object
      end subroutine symba_util_dealloc_system


      module subroutine symba_util_register_ledger_entries_system(self, param)
         !! Registers the ledger entries of the processes active in a SyMBA run.
         implicit none
         class(symba_nbody_system),  target, intent(inout) :: self
            !! SyMBA nbody_system object
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine symba_util_register_ledger_entries_system

      module subroutine symba_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(symba_nbody_system),               target, intent(inout) :: self
            !! SyMBA nbody_system object
         class(swiftest_storage),    allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),              intent(inout) :: param
            !! Current run configuration parameters
      end subroutine symba_util_setup_initialize_system

      module subroutine symba_util_setup_pl(self, n, param)
         implicit none
         class(symba_pl),            intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine symba_util_setup_pl

      module subroutine symba_util_setup_tp(self, n, param)
         implicit none
         class(symba_tp),            intent(inout) :: self
            !! SyMBA test particle object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameter
      end subroutine symba_util_setup_tp

      module subroutine symba_step_orbits(self, param, t, dt)
         implicit none
         class(symba_nbody_system),  target, intent(inout) :: self
            !! SyMBA nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Current stepsize
      end subroutine symba_step_orbits

      module subroutine symba_step_interp_system(self, param, t, dt)
         implicit none
         class(symba_nbody_system),  target, intent(inout) :: self
            !! SyMBA nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Current stepsize
      end subroutine symba_step_interp_system

      module subroutine symba_step_set_recur_levels_system(self, ireci)
         implicit none
         class(symba_nbody_system),  target, intent(inout) :: self
            !! SyMBA nbody system objec
         integer(I4B),               intent(in)    :: ireci
            !! Input recursion level
      end subroutine symba_step_set_recur_levels_system

      recursive module subroutine symba_step_recur_system(self, param, t, ireci)
         implicit none
         class(symba_nbody_system),  target, intent(inout) :: self
            !! SyMBA nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Current simulation time
         integer(I4B),               intent(in)    :: ireci
            !! input recursion level
      end subroutine symba_step_recur_system

      module subroutine symba_fast_steps(self, param, nmax, ndone, lnever)
         implicit none
         class(symba_nbody_system),  target, intent(inout) :: self
            !! SyMBA nbody system object
         class(swiftest_parameters),         intent(inout) :: param
            !! Current run configuration parameters
         integer(I8B),                       intent(in)    :: nmax
            !! The most steps to take
         integer(I8B),                       intent(out)   :: ndone
            !! The number of steps taken
         logical,                            intent(out)   :: lnever
            !! True if this system can never take the fast path
      end subroutine symba_fast_steps

      module subroutine symba_step_reset_system(self, param)
         implicit none
         class(symba_nbody_system), target, intent(inout) :: self
            !! SyMBA nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters with SyMBA additions
      end subroutine symba_step_reset_system

      module subroutine symba_util_append_pl(self, source, lsource_mask)
         implicit none
         class(symba_pl),                 intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_body),            intent(in)    :: source
            !! Source object to append
         logical, dimension(:),           intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine symba_util_append_pl

      module subroutine symba_util_append_tp(self, source, lsource_mask)
         implicit none
         class(symba_tp),                 intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_body),            intent(in)    :: source
            !! Source object to append
         logical, dimension(:),           intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine symba_util_append_tp

      module subroutine symba_util_dealloc_pl(self)
         implicit none
         class(symba_pl),  intent(inout) :: self
            !! SyMBA massive body object
      end subroutine symba_util_dealloc_pl

      module subroutine symba_util_dealloc_tp(self)
         implicit none
         class(symba_tp),  intent(inout) :: self
            !! SyMBA test particle object
      end subroutine symba_util_dealloc_tp
   end interface


   interface
      module subroutine symba_util_fill_pl(self, inserts, lfill_list)
         implicit none
         class(symba_pl),       intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_body),  intent(in)    :: inserts
            !! Inserted object
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine symba_util_fill_pl

      module subroutine symba_util_fill_tp(self, inserts, lfill_list)
         implicit none
         class(symba_tp),       intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_body),  intent(in)    :: inserts
            !! Inserted object
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine symba_util_fill_tp

      module subroutine symba_util_flatten_eucl_plpl(self, param)
         implicit none
         class(symba_pl),            intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine symba_util_flatten_eucl_plpl

   end interface

   interface
      module subroutine symba_util_resize_pl(self, nnew)
         implicit none
         class(symba_pl), intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B),    intent(in)    :: nnew
            !! New size neded
      end subroutine symba_util_resize_pl

      module subroutine symba_util_resize_tp(self, nnew)
         implicit none
         class(symba_tp), intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B),    intent(in)    :: nnew
            !! New size neded
      end subroutine symba_util_resize_tp

      module subroutine symba_util_sort_pl(self, sortby, ascending)
         implicit none
         class(symba_pl), intent(inout) :: self
            !! SyMBA massive body object
         character(*),    intent(in)    :: sortby
            !! Sorting attribute
         logical,         intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine symba_util_sort_pl

      module subroutine symba_util_sort_tp(self, sortby, ascending)
         implicit none
         class(symba_tp), intent(inout) :: self
            !! SyMBA test particle object
         character(*),    intent(in)    :: sortby
            !! Sorting attribute
         logical,         intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine symba_util_sort_tp
   end interface

   interface
      module subroutine symba_util_sort_rearrange_pl(self, ind)
         implicit none
         class(symba_pl),               intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B),    dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine symba_util_sort_rearrange_pl

      module subroutine symba_util_sort_rearrange_tp(self, ind)
         implicit none
         class(symba_tp),               intent(inout) :: self
            !! SyMBA massive body object
         integer(I4B),    dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine symba_util_sort_rearrange_tp
   end interface

   interface
      module subroutine symba_util_spill_pl(self, discards, lspill_list, ldestructive)
         implicit none
         class(symba_pl),       intent(inout) :: self
            !! SyMBA massive body object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine symba_util_spill_pl

      module subroutine symba_util_spill_tp(self, discards, lspill_list, ldestructive)
         implicit none
         class(symba_tp),       intent(inout) :: self
            !! SyMBA test particle object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine symba_util_spill_tp
   end interface

#ifdef COARRAY
   interface coclone
      module procedure symba_coarray_coclone_tp
   end interface

   interface cocollect
      module procedure symba_coarray_cocollect_tp
   end interface

contains

   subroutine symba_coarray_coclone_tp(tp)
      !! author: David A. Minton
      !!
      !! Broadcasts the image 1 symba_tp object to all other images
      implicit none
      type(symba_tp), intent(inout) :: tp !! SyMBA test particle object

      call co_broadcast(tp%lfirst, 1)
      call co_broadcast(tp%nbody, 1)
      call coclone(tp%levelg)
      call coclone(tp%levelm)
      if (allocated(tp%ltaken)) deallocate(tp%ltaken)
      call coclone(tp%id)
      call coclone(tp%info)
      call coclone(tp%lmask)
      call coclone(tp%status)
      call coclone(tp%ldiscard)
      call coclone(tp%lcollision)
      call coclone(tp%lencounter)
      call coclone(tp%mu)
      call coclone(tp%rh)
      call coclone(tp%vh)
      call coclone(tp%rb)
      call coclone(tp%vb)
      call coclone(tp%ah)
      call coclone(tp%aobl)
      call coclone(tp%agr)
      call coclone(tp%ir3h)
      call coclone(tp%isperi)
      call coclone(tp%peri)
      call coclone(tp%atp)
      call coclone(tp%a)
      call coclone(tp%e)
      call coclone(tp%inc)
      call coclone(tp%capom)
      call coclone(tp%omega)
      call coclone(tp%capm)
      call coclone(tp%radius)
      call coclone(tp%density)
      call coclone(tp%albedo)
      call coclone(tp%emissivity)
      call coclone(tp%rot_k)
      call coclone(tp%gamma)
      call coclone(tp%heat_capacity)
      call coclone(tp%rot)
      call coclone(tp%thermal)
      call coclone(tp%tau_a)
      call coclone(tp%nplenc)
      return
   end subroutine symba_coarray_coclone_tp

   subroutine symba_coarray_cocollect_tp(tp)
      !! author: David A. Minton
      !!
      !! Collects all symba_tp array components from all images into image 1
      implicit none
      type(symba_tp), intent(inout) :: tp !! SyMBA test particle object

      call cocollect(tp%levelg)
      call cocollect(tp%levelm)
      if (allocated(tp%ltaken)) deallocate(tp%ltaken)
      call co_sum(tp%npltp, 1)
      call cocollect(tp%nplenc)
      call co_sum(tp%nbody, 1)
      call cocollect(tp%id)
      call cocollect(tp%info)
      call cocollect(tp%lmask)
      call cocollect(tp%status)
      call cocollect(tp%ldiscard)
      call cocollect(tp%lcollision)
      call cocollect(tp%lencounter)
      call cocollect(tp%mu)
      call cocollect(tp%rh)
      call cocollect(tp%vh)
      call cocollect(tp%rb)
      call cocollect(tp%vb)
      call cocollect(tp%ah)
      call cocollect(tp%aobl)
      call cocollect(tp%agr)
      call cocollect(tp%ir3h)
      call cocollect(tp%isperi)
      call cocollect(tp%peri)
      call cocollect(tp%atp)
      call cocollect(tp%a)
      call cocollect(tp%e)
      call cocollect(tp%inc)
      call cocollect(tp%capom)
      call cocollect(tp%omega)
      call cocollect(tp%capm)
      call cocollect(tp%radius)
      call cocollect(tp%density)
      call cocollect(tp%albedo)
      call cocollect(tp%emissivity)
      call cocollect(tp%rot_k)
      call cocollect(tp%gamma)
      call cocollect(tp%heat_capacity)
      call cocollect(tp%rot)
      call cocollect(tp%thermal)
      call cocollect(tp%tau_a)
      return
   end subroutine symba_coarray_cocollect_tp
#endif

end module symba