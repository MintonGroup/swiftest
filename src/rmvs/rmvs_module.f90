! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module rmvs
   !! author: David A. Minton
   !!
   !! Definition of classes and methods specific to the Regularized Mixed Variable Symplectic (INT_RMVS) integrator
   !! Partially adapted from David E. Kaufmann's Swifter module: module_rmvs.f90
   use swiftest
   use whm
   implicit none
   public

   integer(I4B), private, parameter :: NTENC = 10
   integer(I4B), private, parameter :: NTPHENC = 3
   integer(I4B), private, parameter :: NTPENC = NTENC * NTPHENC
   real(DP),     private, parameter :: RHSCALE = 3.5_DP
   real(DP),     private, parameter :: RHPSCALE = 1.0_DP
   real(DP),     private, parameter :: FACQDT = 2.0_DP


   !> In the RMVS integrator, pl-tp encounters are handeled, but not pl-pl
   type, extends(whm_nbody_system) :: rmvs_nbody_system
      logical                               :: lplanetocentric = .false.
         !! Flag that indicates that the object is a planetocentric set of masive bodies used for close encounter calculations
      real(DP)                              :: rts
         !! fraction of Hill's sphere radius to use as radius of encounter region
      real(DP), dimension(:,:), allocatable :: vbeg
         !! Planet velocities at beginning ot step
      class(swiftest_nbody_system), pointer :: helio => null()
         !! The heliocentric system of a planetocentric one, during the encounter steps (see rmvs_step_in)
   contains
      !> Replace the abstract procedures with concrete ones
      procedure :: dealloc    => rmvs_util_dealloc_system
         !! Performs RMVS-specific deallocation
      procedure :: initialize => rmvs_util_setup_initialize_system
         !! Performs RMVS-specific initilization steps, including generating the close encounter planetocentric structures
      procedure :: step_orbits => rmvs_step_orbits
         !! Advance the RMVS nbody system forward in time by one step
      procedure :: fast_steps  => rmvs_fast_steps
         !! The small-system fast path: steps without encounters, as WHM's (issue #273)
   end type rmvs_nbody_system

   type, private :: rmvs_interp
      real(DP), dimension(:, :), allocatable :: x
         !! interpolated heliocentric planet position for outer encounter
      real(DP), dimension(:, :), allocatable :: v
         !! interpolated heliocentric planet velocity for outer encounter
      real(DP), dimension(:, :), allocatable :: aobl
         !! Encountering planet's oblateness acceleration value
      real(DP), dimension(:, :), allocatable :: rext
         !! Positions of the external perturbers relative to the encountering planet (param%lext_pert)
   contains
      procedure :: dealloc => rmvs_util_dealloc_interp
         !! Deallocates all allocatable arrays
      final ::   rmvs_final_interp
         !! Finalizes the RMVS interpolated nbody_system variables object - deallocates all allocatables
   end type rmvs_interp


   !> RMVS central body particle class
   type, extends(whm_cb) :: rmvs_cb
      type(rmvs_interp), dimension(:), allocatable :: outer
         !! interpolated heliocentric central body position for outer encounters
      type(rmvs_interp), dimension(:), allocatable :: inner
         !! interpolated heliocentric central body position for inner encounters
      logical                                      :: lplanetocentric = .false.
         !! Flag that indicates that the object is a planetocentric set of masive bodies used for close encounter calculations
      real(DP), dimension(:), allocatable          :: Gmext
         !! G*mass of the external perturbers, for a planetocentric central body (param%lext_pert)
   contains
      procedure :: dealloc => rmvs_util_dealloc_cb
         !! Deallocates all allocatable arrays
      final     ::            rmvs_final_cb
         !! Finalizes the RMVS central body object - deallocates all allocatables
   end type rmvs_cb


   !! RMVS test particle class
   type, extends(whm_tp) :: rmvs_tp
      !! Note to developers: If you add componenets to this class, be sure to update methods and subroutines that traverse the
      !!    component list, such as rmvs_util_setup_tp and rmvs_util_spill_tp
      ! encounter steps)
      logical, dimension(:),   allocatable :: lperi
         !! planetocentric pericenter passage flag (persistent for a full rmvs time step) over a full RMVS time step)
      integer(I4B), dimension(:),   allocatable :: plperP
         !! index of planet associated with pericenter distance peri (persistent over a full RMVS time step)
      integer(I4B), dimension(:),   allocatable :: plencP
         !! index of planet that test particle is encountering (not persistent for a full RMVS time step)

      ! The following are used to correctly set the oblateness values of the acceleration during an inner encounter with a planet
      type(rmvs_cb)                             :: cb_heliocentric
         !! Copy of original central body object passed to close encounter (used for oblateness acceleration during planetocentric
         !! encoountters)
      real(DP),     dimension(:,:), allocatable :: rheliocentric
         !! original heliocentric position (used for oblateness calculation during close encounters)
      integer(I4B)                              :: index
         !!  inner substep number within current set
      integer(I4B)                              :: ipleP
         !!  index value of encountering planet
      logical                                   :: lplanetocentric = .false.
         !! Flag that indicates that the object is a planetocentric set of masive bodies used for close encounter calculations
   contains
      procedure :: discard         => rmvs_discard_tp
         !! Check to see if test particles should be discarded based on pericenter passage distances with respect to planets
         !! encountered
      procedure :: encounter_check => rmvs_encounter_check_tp
         !! Checks if any test particles are undergoing a close encounter with a massive body
      procedure :: accel           => rmvs_kick_getacch_tp
         !! Calculates either the standard or modified version of the acceleration depending if the

         !!    if the test particle is undergoing a close encounter or not
      procedure :: setup           => rmvs_util_setup_tp
         !! Constructor method - Allocates space for the input number of bodiess
      procedure :: append          => rmvs_util_append_tp
         !! Appends elements from one structure to another
      procedure :: dealloc         => rmvs_util_dealloc_tp
         !! Deallocates all allocatable arrays
      procedure :: fill            => rmvs_util_fill_tp
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: resize          => rmvs_util_resize_tp
         !! Checks the current size of a Swiftest body against the requested size and resizes it if it is too small.
      procedure :: sort            => rmvs_util_sort_tp
         !! Sorts body arrays by a sortable componen
      procedure :: rearrange       => rmvs_util_sort_rearrange_tp
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill           => rmvs_util_spill_tp
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
      final     ::                    rmvs_final_tp
         !! Finalizes the RMVS test particle object - deallocates all allocatables
   end type rmvs_tp


   !> RMVS massive body particle class
   type, extends(whm_pl) :: rmvs_pl
      integer(I4B),             dimension(:), allocatable :: nenc
         !! number of test particles encountering planet this full rmvs time step
      integer(I4B),             dimension(:), allocatable :: tpenc1P
         !! index of first test particle encountering planet
      integer(I4B),             dimension(:), allocatable :: plind
         !! Connects the planetocentric indices back to the heliocentric planet list
      type(rmvs_interp),        dimension(:), allocatable :: outer
         !! interpolated heliocentric central body position for outer encounters
      type(rmvs_interp),        dimension(:), allocatable :: inner
         !! interpolated heliocentric central body position for inner encounters
      class(rmvs_nbody_system), dimension(:), allocatable :: planetocentric
         !! Planetocentric version of the massive body objects (one for each massive body)
      logical                                             :: lplanetocentric = .false.
         !! Flag that indicates that the object is a planetocentric set of masive bodies used for close encounter calculations
   contains
      procedure :: setup     => rmvs_util_setup_pl
         !! Constructor method - Allocates space for the input number of bodiess
      procedure :: append    => rmvs_util_append_pl
         !! Appends elements from one structure to another
      procedure :: dealloc   => rmvs_util_dealloc_pl
         !! Deallocates all allocatable arrays
      procedure :: fill      => rmvs_util_fill_pl
         !! "Fills" bodies from one object into another depending on the results of a mask (uses the UNPACK intrinsic)
      procedure :: resize    => rmvs_util_resize_pl
         !! Checks the current size of a Swiftest body against the requested size and resizes it if it is too small.
      procedure :: sort      => rmvs_util_sort_pl
         !! Sorts body arrays by a sortable componen
      procedure :: rearrange => rmvs_util_sort_rearrange_pl
         !! Rearranges the order of array elements of body based on an input index array. Used in sorting methods
      procedure :: spill     => rmvs_util_spill_pl
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
      final     ::              rmvs_final_pl
         !! Finalizes the RMVS massive body object - deallocates all allocatables
   end type rmvs_pl

   interface
      module subroutine rmvs_parts(nbody_system, sys, cb, pl, tp)
         implicit none
         class(base_nbody_system), target, intent(inout) :: nbody_system
            !! The system, of any type
         class(rmvs_nbody_system), pointer, optional, intent(out) :: sys
            !! The system, as its own type
         class(rmvs_cb),           pointer, optional, intent(out) :: cb
            !! The central body
         class(rmvs_pl),           pointer, optional, intent(out) :: pl
            !! The massive bodies
         class(rmvs_tp),           pointer, optional, intent(out) :: tp
            !! The test particles
      end subroutine rmvs_parts
   end interface

   interface
      module subroutine rmvs_fast_steps(self, param, nmax, ndone, lnever)
         implicit none
         class(rmvs_nbody_system),   target, intent(inout) :: self
            !! RMVS nbody system object
         class(swiftest_parameters),         intent(inout) :: param
            !! Current run configuration parameters
         integer(I8B),                       intent(in)    :: nmax
            !! The most steps to take
         integer(I8B),                       intent(out)   :: ndone
            !! The number of steps taken
         logical,                            intent(out)   :: lnever
            !! True if this system can never take the fast path
      end subroutine rmvs_fast_steps

      module subroutine rmvs_discard_tp(self, nbody_system, param)
         implicit none
         class(rmvs_tp),               intent(inout) :: self
            !! RMVS test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
      end subroutine rmvs_discard_tp

      module function rmvs_encounter_check_tp(self, param, nbody_system, dt) result(lencounter)
         implicit none
         class(rmvs_tp),             intent(inout) :: self
            !! RMVS test particle object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         class(rmvs_nbody_system),   target, intent(inout) :: nbody_system
            !! RMVS nbody system object
         real(DP),                   intent(in)    :: dt
            !! step size
         logical                                   :: lencounter
            !! Returns true if there is at least one close encounter
      end function rmvs_encounter_check_tp

      module subroutine rmvs_kick_getacch_tp(self, nbody_system, param, t)
         implicit none
         class(rmvs_tp),               intent(inout) :: self
            !! RMVS test particle data structure
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest central body particle data structuree
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
      end subroutine rmvs_kick_getacch_tp

      module subroutine rmvs_util_setup_pl(self, n, param)
         implicit none
         class(rmvs_pl),             intent(inout) :: self
            !! RMVS massive body object
         integer(I4B),               intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine rmvs_util_setup_pl

      module subroutine rmvs_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(rmvs_nbody_system),                target, intent(inout) :: self
            !! RMVS system object
         class(swiftest_storage),    allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),              intent(inout) :: param
            !! Current run configuration parameters
      end subroutine rmvs_util_setup_initialize_system

      module subroutine rmvs_util_setup_tp(self, n, param)
         implicit none
         class(rmvs_tp),            intent(inout) :: self
            !! RMVS test particle object
         integer(I4B),              intent(in)    :: n
            !! Number of particles to allocate space for
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parametere
      end subroutine rmvs_util_setup_tp

      module subroutine rmvs_util_append_pl(self, source, lsource_mask)
         implicit none
         class(rmvs_pl),                  intent(inout) :: self
            !! RMVS massive body object
         class(swiftest_body),            intent(in)    :: source
            !! Source object to append
         logical, dimension(:),           intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine rmvs_util_append_pl

      module subroutine rmvs_util_append_tp(self, source, lsource_mask)
         implicit none
         class(rmvs_tp),                  intent(inout) :: self
            !! RMVS test particle object
         class(swiftest_body),            intent(in)    :: source
            !! Source object to append
         logical, dimension(:),           intent(in)    :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine rmvs_util_append_tp

      module subroutine rmvs_util_dealloc_cb(self)
         implicit none
         class(rmvs_cb),  intent(inout) :: self
            !! RMVS central body object
      end subroutine rmvs_util_dealloc_cb

      module subroutine rmvs_util_dealloc_interp(self)
         implicit none
         class(rmvs_interp),  intent(inout) :: self
            !! RMVS interpolated nbody_system variables object
      end subroutine rmvs_util_dealloc_interp

      module subroutine rmvs_util_dealloc_pl(self)
         implicit none
         class(rmvs_pl),  intent(inout) :: self
            !! RMVS massive body object
      end subroutine rmvs_util_dealloc_pl

      module subroutine rmvs_util_dealloc_system(self)
         implicit none
         class(rmvs_nbody_system), target, intent(inout) :: self
            !! RMVS nbody system object
      end subroutine rmvs_util_dealloc_system

      module subroutine rmvs_util_dealloc_tp(self)
         implicit none
         class(rmvs_tp),  intent(inout) :: self
            !! RMVS test particle object
      end subroutine rmvs_util_dealloc_tp

      module subroutine rmvs_util_fill_pl(self, inserts, lfill_list)
         implicit none
         class(rmvs_pl),        intent(inout) :: self
            !! RMVS massive body object
         class(swiftest_body),  intent(in)    :: inserts
            !! Inserted object
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine rmvs_util_fill_pl

      module subroutine rmvs_util_fill_tp(self, inserts, lfill_list)
         implicit none
         class(rmvs_tp),        intent(inout) :: self
            !! RMVS massive body object
         class(swiftest_body),  intent(in)    :: inserts
            !!  Inserted object
         logical, dimension(:), intent(in)    :: lfill_list
            !! Logical array of bodies to merge into the keeps
      end subroutine rmvs_util_fill_tp

      module subroutine rmvs_util_resize_pl(self, nnew)
         implicit none
         class(rmvs_pl), intent(inout) :: self
            !! RMVS massive body object
         integer(I4B),   intent(in)    :: nnew
            !! New size neded
      end subroutine rmvs_util_resize_pl

      module subroutine rmvs_util_resize_tp(self, nnew)
         implicit none
         class(rmvs_tp), intent(inout) :: self
            !! RMVS test particle object
         integer(I4B),   intent(in)    :: nnew
            !! New size neded
      end subroutine rmvs_util_resize_tp

      module subroutine rmvs_util_sort_pl(self, sortby, ascending)
         implicit none
         class(rmvs_pl), intent(inout) :: self
            !! RMVS massive body object
         character(*),   intent(in)    :: sortby
            !! Sorting attribute
         logical,        intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine rmvs_util_sort_pl

      module subroutine rmvs_util_sort_tp(self, sortby, ascending)
         implicit none
         class(rmvs_tp), intent(inout) :: self
            !! RMVS test particle object
         character(*),   intent(in)    :: sortby
            !! Sorting attribute
         logical,        intent(in)    :: ascending
            !! Logical flag indicating whether or not the sorting should be in ascending or descending order
      end subroutine rmvs_util_sort_tp

      module subroutine rmvs_util_sort_rearrange_pl(self, ind)
         implicit none
         class(rmvs_pl),               intent(inout) :: self
            !! RMVS massive body object
         integer(I4B),   dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine rmvs_util_sort_rearrange_pl

      module subroutine rmvs_util_sort_rearrange_tp(self, ind)
         implicit none
         class(rmvs_tp),                intent(inout) :: self
            !! RMVS test particle object
         integer(I4B),    dimension(:), intent(in)    :: ind
            !! Index array used to restructure the body (should contain all 1:n index values in the desired order)
      end subroutine rmvs_util_sort_rearrange_tp

      module subroutine rmvs_util_spill_pl(self, discards, lspill_list, ldestructive)
         implicit none
         class(rmvs_pl),        intent(inout) :: self
            !! RMVS massive body object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine rmvs_util_spill_pl

      module subroutine rmvs_util_spill_tp(self, discards, lspill_list, ldestructive)
         implicit none
         class(rmvs_tp),        intent(inout) :: self
            !! RMVS test particle object
         class(swiftest_body),  intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter the keeps array or not
      end subroutine rmvs_util_spill_tp

      module subroutine rmvs_step_orbits(self, param, t, dt)
         implicit none
         class(rmvs_nbody_system),   target, intent(inout) :: self
            !! RMVS nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time
         real(DP),                   intent(in)    :: dt
            !! Current stepsize
      end subroutine rmvs_step_orbits

   end interface


#ifdef COARRAY
   interface coclone
      module procedure rmvs_coarray_coclone_tp
   end interface

   interface cocollect
      module procedure rmvs_coarray_cocollect_tp
   end interface

#endif

   contains

      subroutine rmvs_final_cb(self)
         !! author: David A. Minton
         !!
         !! Finalize the RMVS massive body object - deallocates all allocatables
         implicit none
         ! Arguments
         type(rmvs_cb),  intent(inout) :: self
            !! RMVS central body object
         call self%dealloc()
         return
      end subroutine rmvs_final_cb


      subroutine rmvs_final_interp(self)
         !! author: David A. Minton
         !!
         !! Finalize the RMVS nbody system object - deallocates all allocatables
         implicit none
         ! Arguments
         type(rmvs_interp),  intent(inout) :: self
            !! RMVS nbody system object
         call self%dealloc()
         return
      end subroutine rmvs_final_interp


      subroutine rmvs_final_pl(self)
         !! author: David A. Minton
         !!
         !! Finalize the RMVS massive body object - deallocates all allocatables
         implicit none
         ! Arguments
         type(rmvs_pl),  intent(inout) :: self
            !! RMVS massive body object
         call self%dealloc()
         return
      end subroutine rmvs_final_pl


      subroutine rmvs_final_tp(self)
         !! author: David A. Minton
         !!
         !! Finalize the RMVS test particle object - deallocates all allocatables
         implicit none
         ! Arguments
         type(rmvs_tp),  intent(inout) :: self
            !! RMVS test particle object
         call self%dealloc()
         return
      end subroutine rmvs_final_tp


#ifdef COARRAY

   subroutine rmvs_coarray_coclone_tp(tp)
      !! author: David A. Minton
      !!
      !! Broadcasts the image 1 object to all other images
      implicit none
      ! Arguments
      type(rmvs_tp), intent(inout) :: tp  !! RMVS tp object

      call coclone(tp%lperi)
      call coclone(tp%plperP)
      call coclone(tp%plencP)
      call co_broadcast(tp%index, 1)
      call co_broadcast(tp%ipleP, 1)
      call co_broadcast(tp%lplanetocentric, 1)

      call co_broadcast(tp%lfirst, 1)
      call co_broadcast(tp%nbody, 1)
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
   end subroutine rmvs_coarray_coclone_tp


   subroutine rmvs_coarray_cocollect_tp(tp)
      !! author: David A. Minton
      !!
      !! Collects all object array components from all images into image 1
      implicit none
      ! Arguments
      type(rmvs_tp), intent(inout) :: tp  !! RMVS tp object

      call cocollect(tp%lperi)
      call cocollect(tp%plperP)
      call cocollect(tp%plencP)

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
   end subroutine rmvs_coarray_cocollect_tp

#endif


end module rmvs
