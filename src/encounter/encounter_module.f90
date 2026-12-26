! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module encounter
   !! author: The Purdue Swiftest Team - David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
   !!
   !! Definition of classes and methods used to determine close encounters
   use globals
   use base
   implicit none
   public

   real(DP), parameter :: RSWEEP_PAD_REL = 1.0e-11_DP
      !! Relative floating-point safety cushion for step bounding intervals and AABBs
   integer(I4B), parameter :: PLPL_BRUTE_THRESHOLD = 32
      !! Below this massive body count, triangular loop is faster than sorting
   integer(I8B), parameter :: DOUBLE_BRUTE_THRESHOLD = 256_I8B
      !! Below this pair count (n1 * n2), triangular loop is faster than broad-phase setup
   integer(I4B), parameter :: ENC_FLUSH_NFRAMES = 16384
      !! Buffered encounter snapshots that trigger a write of the encounter history before the next dump. Each snapshot holds
      !! its own body objects, over 10 kB even for one body, so this bounds the buffer at about 200 MB
   integer(I4B), parameter :: ENC_FLUSH_NBODIES = 131072
      !! Bodies buffered in trajectory snapshots that trigger the same write, for snapshots of many bodies

   type, abstract :: encounter_list
      integer(I8B)                              :: nenc = 0
         !! Total number of encounters
      real(DP)                                  :: t
         !! Time of encounter
      logical                                   :: lcollision
         !! Indicates if the encounter resulted in at least one collision
      real(DP),     dimension(:),   allocatable :: tcollision
         !! Time of collision
      logical,      dimension(:),   allocatable :: lclosest
         !! indicates that thie pair of bodies is in currently at its closest approach point
      logical,      dimension(:),   allocatable :: lvdotr
         !! relative vdotr flag
      integer(I4B), dimension(:),   allocatable :: status
         !! status of the interaction
      integer(I4B), dimension(:),   allocatable :: index1
         !! position of the first body in the encounter
      integer(I4B), dimension(:),   allocatable :: index2
         !! position of the second body in the encounter
      integer(I4B), dimension(:),   allocatable :: id1
         !! id of the first body in the encounter
      integer(I4B), dimension(:),   allocatable :: id2
         !! id of the second body in the encounter
      real(DP),     dimension(:,:), allocatable :: r1
         !! the position of body 1 in the encounter
      real(DP),     dimension(:,:), allocatable :: r2
         !! the position of body 2 in the encounter
      real(DP),     dimension(:,:), allocatable :: v1
         !! the velocity of body 1 in the encounter
      real(DP),     dimension(:,:), allocatable :: v2
         !! the velocity of body 2 in the encounter
      integer(I4B), dimension(:),   allocatable :: level
         !! Recursion level (used in SyMBA)
   contains
      procedure :: setup   => encounter_util_setup_list
         !! A constructor that sets the number of encounters and allocates and initializes all arrays
      procedure :: append  => encounter_util_append_list
         !! Appends elements from one structure to another
      procedure :: copy    => encounter_util_copy_list
         !! Copies elements from the source encounter list into self.
      procedure :: dealloc => encounter_util_dealloc_list
         !! Deallocates all allocatables
      procedure :: spill   => encounter_util_spill_list
         !! "Spills" bodies from one object to another depending on the results of a mask (uses the PACK intrinsic)
      procedure :: resize  => encounter_util_resize_list
         !! Checks the current size of the encounter list against the required size and extends it by a factor of 2 more than
         !! requested if it is too small.
   end type encounter_list


   !> A simplified version of a SyMBA nbody system object for storing minimal snapshots of the system state during encounters
   type, extends(base_object) :: encounter_snapshot
      class(base_object), allocatable :: pl
         !! Massive body data structure
      class(base_object), allocatable :: tp
         !! Test particle data structure
      real(DP)                        :: t
         !! Simulation time when snapshot was taken
      integer(I8B)                    :: iloop = 0_I8B
         !! Loop number at time of snapshot
      integer(I4B)                    :: irec = 0_I4B
         !! Recursion level at time of snapshot
      character(len=16)               :: kind = "trajectory"
         !! Snapshot kind ("trajectory" or "closest")
   contains
      procedure :: dealloc     => encounter_util_dealloc_snapshot
         !! Deallocates all allocatables
      procedure :: get_idvals  => encounter_util_get_idvalues_snapshot
         !! Gets an array of all id values saved in this snapshot
      final     ::                encounter_final_snapshot
   end type encounter_snapshot


   !> A class that that is used to store simulation history data between file output
   type, extends(base_storage) :: encounter_storage
      integer(I8B) :: arrow_enc_frame_count = 0_I8B
         !! Cumulative number of frames written to encounter_frames.arrows
      integer(I8B) :: arrow_enc_pl_offset   = 0_I8B
         !! Cumulative number of rows written to encounter_pl_states.arrows
      integer(I8B) :: arrow_enc_tp_offset   = 0_I8B
         !! Cumulative number of rows written to encounter_tp_states.arrows
      logical      :: lflush = .false.
         !! The buffer may be written before the next dump once it is large (set at the first dump, after a restart has
         !! trimmed the old output, which would otherwise drop the rows written early)
   contains
      procedure :: dump             => encounter_io_dump
         !! Dumps contents of encounter history to file
      procedure :: dealloc          => encounter_util_dealloc_storage
         !! Deallocates all allocatables
      procedure :: get_index_values => encounter_util_get_vals_storage
         !! Gets the unique values of the indices of a storage object (i.e. body id or time value)
      procedure :: make_index_map   => encounter_util_index_map
         !! Maps body id values to storage index values so we don't have to use unlimited dimensions for id
      procedure :: take_snapshot    => encounter_util_snapshot
         !! Take a minimal snapshot of the system through an encounter
      final     ::                     encounter_final_storage
   end type encounter_storage


   type encounter_plpl_cache
      !! Persistent broad-phase cache for single-list (pl-pl) radial sort-and-sweep
      integer(I4B)                            :: n = 0
         !! Cached number of bodies
      integer(I8B)                            :: last_iloop = -1_I8B
         !! Last simulation step index
      integer(I4B), dimension(:), allocatable :: perm
         !! Persistent permutation of body indices sorted by exact step rmin
   contains
      procedure :: dealloc => encounter_util_dealloc_plpl_cache
         !! Deallocates all allocatables
      final     ::            encounter_final_plpl_cache
         !! Finalize the pl-pl broad-phase cache
   end type encounter_plpl_cache


   type encounter_opik_cache
      !! Persistent two-tier Opik [q, Q] Verlet-skin and radial broad-phase cache for double-list (plm-plt / pl-tp) checks
      logical                                 :: linitialized = .false.
         !! Indicates whether the cache has been initialized
      logical                                 :: luse_csr = .true.
         !! Indicates whether Tier 2 uses per-planet CSR (Path A) or sorted radial binary search (Path B)
      logical                                 :: lperm_valid = .false.
         !! Indicates whether perm_cross holds a previously sorted radial permutation
      integer(I4B)                            :: n1 = 0
         !! Cached number of group-1 bodies (planets / fully interacting embryos)
      integer(I4B)                            :: n2 = 0
         !! Cached number of group-2 bodies (test particles / planetesimals)
      integer(I4B)                            :: ncross = 0
         !! Number of group-2 bodies whose Opik [q, Q] skin overlaps at least one group-1 body
      integer(I8B)                            :: cand_total = 0_I8B
         !! Total number of Opik-overlapping (i, j) pairs across all group-1 bodies
      integer(I8B)                            :: last_iloop = -1_I8B
         !! Last simulation step index
      real(DP)                                :: dt = 0.0_DP
         !! Cached time step
      real(DP)                                :: gmcb = -1.0_DP
         !! Cached central body GM
      real(DP),     dimension(:), allocatable :: r_in2_1
         !! Group-1 inner radial guard squared
      real(DP),     dimension(:), allocatable :: r_out2_1
         !! Group-1 outer radial guard squared
      real(DP),     dimension(:), allocatable :: renc_c1
         !! Group-1 cached encounter radius guard
      real(DP),     dimension(:), allocatable :: q_lo1
         !! Group-1 outer Opik lower radial envelope
      real(DP),     dimension(:), allocatable :: q_hi1
         !! Group-1 outer Opik upper radial envelope
      real(DP),     dimension(:), allocatable :: r_in2_2
         !! Group-2 inner radial guard squared
      real(DP),     dimension(:), allocatable :: r_out2_2
         !! Group-2 outer radial guard squared
      real(DP),     dimension(:), allocatable :: renc_c2
         !! Group-2 cached encounter radius guard
      real(DP),     dimension(:), allocatable :: q_lo2
         !! Group-2 outer Opik lower radial envelope
      real(DP),     dimension(:), allocatable :: q_hi2
         !! Group-2 outer Opik upper radial envelope
      integer(I4B), dimension(:), allocatable :: cross_idx2
         !! Indices (in 1..n2) of group-2 bodies that can encounter at least one group-1 body
      integer(I4B), dimension(:), allocatable :: perm_cross
         !! Persistent permutation of 1..ncross sorted by exact step rmin (used in Path B)
      integer(I8B), dimension(:), allocatable :: cand_offset
         !! CSR offsets of length n1 + 1 (used in Path A)
      integer(I4B), dimension(:), allocatable :: cand_idx2
         !! CSR group-2 body indices of length cand_total (used in Path A)
      ! Persistent Path-B scratch buffers (zero per-step heap allocations)
      real(DP),     dimension(:), allocatable :: rmin_c
      real(DP),     dimension(:), allocatable :: rmax_c
      real(DP),     dimension(:), allocatable :: rmin_s
      real(DP),     dimension(:), allocatable :: rmax_s
      real(DP),     dimension(:), allocatable :: rmax_prefix
      integer(I4B), dimension(:), allocatable :: orig_j_s
      ! Persistent sort permutations of the envelope rebuild, which change little from one rebuild to the next, so that
      ! sort_perm_adaptive can update them in about linear time instead of sorting from scratch
      integer(I4B), dimension(:), allocatable :: perm_lo2
         !! Order of the valid group-2 lower envelopes
      integer(I4B), dimension(:), allocatable :: perm_hi2
         !! Order of the valid group-2 upper envelopes
      integer(I4B), dimension(:), allocatable :: perm_start
         !! Order of the lower envelopes of both groups (list_opik_overlaps)
      integer(I4B), dimension(:), allocatable :: perm_end
         !! Order of the upper envelopes of both groups (list_opik_overlaps)
   contains
      procedure :: dealloc => encounter_util_dealloc_opik_cache
         !! Deallocates all allocatables
      final     ::            encounter_final_opik_cache
         !! Finalize the Opik broad-phase cache
   end type encounter_opik_cache


   interface
      module subroutine encounter_check_all_plpl(param, npl, r, v, renc, dt, nenc, index1, index2, lvdotr)
         !! Checks for encounters between massive bodies.
         use base, only: base_parameters
         implicit none
         class(base_parameters),                  intent(inout) :: param
            !! Current Swiftest run configuration parameters
         integer(I4B),                            intent(in)    :: npl
            !! Total number of massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: r
            !! Position vectors of massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: v
            !! Velocity vectors of massive bodies
         real(DP),     dimension(:),              intent(in)    :: renc
            !! Critical radii of massive bodies that defines an encounter
         real(DP),                                intent(in)    :: dt
            !! Step size
         logical,      dimension(:), allocatable, intent(out)   :: lvdotr
            !! Logical flag indicating the sign of v .dot. x
         integer(I4B), dimension(:), allocatable, intent(out)   :: index1
            !! List of indices for body 1 in each encounter
         integer(I4B), dimension(:), allocatable, intent(out)   :: index2
            !! List of indices for body 2 in each encounter
         integer(I8B),                            intent(out)   :: nenc
            !! Total number of encounters
      end subroutine encounter_check_all_plpl

      module subroutine encounter_check_all_plplm(param, nplm, nplt, rplm, vplm, rplt, vplt, rencm, renct, dt, &
                                                  nenc, index1, index2, lvdotr, GMcb)
         !! Checks for encounters between fully and partially interacting massive bodies.
         use base, only: base_parameters
         implicit none
         class(base_parameters),                  intent(inout) :: param
            !! Current Swiftest run configuration parameters
         integer(I4B),                            intent(in)    :: nplm
            !! Total number of fully interacting massive bodies
         integer(I4B),                            intent(in)    :: nplt
            !! Total number of partially interacting masive bodies (GM < GMTINY)
         real(DP),     dimension(:,:),            intent(in)    :: rplm
            !! Position vectors of fully interacting massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: vplm
            !! Velocity vectors of fully interacting massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: rplt
            !! Position vectors of partially interacting massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: vplt
            !! Velocity vectors of partially interacting massive bodies
         real(DP),     dimension(:),              intent(in)    :: rencm
            !! Critical radii of fully interacting massive bodies that defines an encounter
         real(DP),     dimension(:),              intent(in)    :: renct
            !! Critical radii of partially interacting massive bodies that defines an encounter
         real(DP),                                intent(in)    :: dt
            !! Step size
         integer(I8B),                            intent(out)   :: nenc
            !! Total number of encounters
         integer(I4B), dimension(:), allocatable, intent(out)   :: index1
            !! List of indices for body 1 in each encounter
         integer(I4B), dimension(:), allocatable, intent(out)   :: index2
            !! List of indices for body 2 in each encounter
         logical,      dimension(:), allocatable, intent(out)   :: lvdotr
            !! Logical flag indicating the sign of v .dot. x
         real(DP),                      optional, intent(in)    :: GMcb
            !! Optional central body G*mass (used by orbital-element broad-phase)
      end subroutine encounter_check_all_plplm

      module subroutine encounter_check_all_pltp(param, npl, ntp, rpl, vpl, rtp, vtp, renc, dt, nenc, index1, index2, lvdotr, &
                                                  lbrute)
         !! Checks for encounters between massive bodies and test particles.
         use base, only: base_parameters
         implicit none
         class(base_parameters),                  intent(inout) :: param
            !! Current Swiftest run configuration parameters
         integer(I4B),                            intent(in)    :: npl
            !! Total number of massive bodies
         integer(I4B),                            intent(in)    :: ntp
            !! Total number of test particles
         real(DP),     dimension(:,:),            intent(in)    :: rpl
            !! Position vectors of massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: vpl
            !! Velocity vectors of massive bodies
         real(DP),     dimension(:,:),            intent(in)    :: rtp
            !! Position vectors of test particles
         real(DP),     dimension(:,:),            intent(in)    :: vtp
            !! Velocity vectors of test particles
         real(DP),     dimension(:),              intent(in)    :: renc
            !! Critical radii of massive bodies that defines an encounter
         real(DP),                                intent(in)    :: dt
            !! Step size
         integer(I8B),                            intent(out)   :: nenc
            !! Total number of encounters
         integer(I4B), dimension(:), allocatable, intent(out)   :: index1
            !! List of indices for body 1 in each encounter
         integer(I4B), dimension(:), allocatable, intent(out)   :: index2
            !! List of indices for body 2 in each encounter
         logical,      dimension(:), allocatable, intent(out)   :: lvdotr
            !! Logical flag indicating the sign of v .dot. x
         logical,                       optional, intent(in)    :: lbrute
            !! Check every pair directly (cheaper for a handful of test particles)
      end subroutine encounter_check_all_pltp

      elemental module subroutine encounter_check_one(xr, yr, zr, vxr, vyr, vzr, renc, dt, lencounter, lvdotr)
         !$omp declare simd(encounter_check_one)
         implicit none
         real(DP), value, intent(in)  :: xr, yr, zr
            !! Relative distance vector components
         real(DP), value, intent(in)  :: vxr, vyr, vzr
            !! Relative velocity vector components
         real(DP), value, intent(in)  :: renc
            !! Critical encounter distance
         real(DP), value, intent(in)  :: dt
            !! Step size
         logical,         intent(out) :: lencounter
            !! Flag indicating that an encounter has occurred
         logical,         intent(out) :: lvdotr
            !! Logical flag indicating the direction of the v .dot. r vector
      end subroutine encounter_check_one

      module subroutine encounter_check_collapse_ragged_list(ragged_list, n1, nenc, index1, index2, lvdotr)
         implicit none
         class(encounter_list), dimension(:),             intent(in)            :: ragged_list
            !! The ragged encounter list
         integer(I4B),                                    intent(in)            :: n1
            !! Number of bodies 1
         integer(I8B),                                    intent(out)           :: nenc
            !! Total number of encountersj
         integer(I4B),         dimension(:), allocatable, intent(out)           :: index1
            !! Array of indices for body 1
         integer(I4B),         dimension(:), allocatable, intent(out)           :: index2
            !! Array of indices for body 1
         logical,              dimension(:), allocatable, intent(out), optional :: lvdotr
            !! Array indicating which bodies are approaching
      end subroutine encounter_check_collapse_ragged_list

      module subroutine encounter_io_dump(self, param)
         !! Dumps the buffered encounter history to the Arrow IPC dataset.
         implicit none
         class(encounter_storage), intent(inout)        :: self
            !! Encounter storage object
         class(base_parameters),   intent(inout)        :: param
            !! Current run configuration parameters
      end subroutine encounter_io_dump

      module subroutine encounter_util_setup_list(self, n)
         implicit none
         class(encounter_list), intent(inout) :: self
            !! Swiftest encounter structure
         integer(I8B),          intent(in)    :: n
            !! Number of encounters to allocate space for
      end subroutine encounter_util_setup_list

      module subroutine encounter_util_append_list(self, source, lsource_mask)
         implicit none
         class(encounter_list), intent(inout)        :: self
            !! Swiftest encounter list object
         class(encounter_list), intent(in)           :: source
            !! Source object to append
         logical, dimension(:), intent(in)           :: lsource_mask
            !! Logical mask indicating which elements to append to
      end subroutine encounter_util_append_list

      module subroutine encounter_util_copy_list(self, source)
         implicit none
         class(encounter_list), intent(inout) :: self
            !! Encounter list
         class(encounter_list), intent(in)    :: source
            !! Source object to copy into
      end subroutine encounter_util_copy_list

      module subroutine encounter_util_dealloc_plpl_cache(self)
         !! Deallocates all allocatables in the pl-pl broad-phase cache.
         implicit none
         class(encounter_plpl_cache), intent(inout) :: self
            !! Single-list broad-phase cache
      end subroutine encounter_util_dealloc_plpl_cache

      module subroutine encounter_util_dealloc_opik_cache(self)
         !! Deallocates all allocatables in the Opik broad-phase cache.
         implicit none
         class(encounter_opik_cache), intent(inout) :: self
            !! Double-list Opik broad-phase cache
      end subroutine encounter_util_dealloc_opik_cache

      module subroutine encounter_util_dealloc_list(self)
         implicit none
         class(encounter_list), intent(inout) :: self
            !! Encounter list object
      end subroutine encounter_util_dealloc_list

      module subroutine encounter_util_dealloc_snapshot(self)
         implicit none
         class(encounter_snapshot), intent(inout) :: self
            !! Encounter shapshot object
      end subroutine encounter_util_dealloc_snapshot

      module subroutine encounter_util_dealloc_storage(self)
         implicit none
         class(encounter_storage), intent(inout) :: self
            !! Encounter storage object
      end subroutine encounter_util_dealloc_storage

      module subroutine encounter_util_get_idvalues_snapshot(self, idvals)
         implicit none
         class(encounter_snapshot),               intent(in)  :: self
            !! Encounter snapshot object
         integer(I4B), dimension(:), allocatable, intent(out) :: idvals
            !! Array of all id values saved in this snapshot
      end subroutine encounter_util_get_idvalues_snapshot

      module subroutine encounter_util_get_vals_storage(self, idvals, tvals)
         class(encounter_storage), intent(in)               :: self
            !! Encounter storages object
         integer(I4B), dimension(:),  allocatable, intent(out) :: idvals
            !! Array of all id values in all snapshots
         real(DP),     dimension(:),  allocatable, intent(out) :: tvals
            !! Array of all time values in all snapshots
      end subroutine encounter_util_get_vals_storage

      module subroutine encounter_util_index_map(self)
         implicit none
         class(encounter_storage), intent(inout) :: self
            !! Encounter storage object
      end subroutine encounter_util_index_map

      module subroutine encounter_util_resize_list(self, nnew)
         implicit none
         class(encounter_list), intent(inout) :: self
            !! Swiftest encounter list
         integer(I8B),          intent(in)    :: nnew
            !! New size of list needed
      end subroutine encounter_util_resize_list

      module subroutine encounter_util_snapshot(self, param, nbody_system, t, arg)
         implicit none
         class(encounter_storage),  intent(inout)        :: self
            !! Swiftest storage object
         class(base_parameters),    intent(inout)        :: param
            !! Current run configuration parameters
         class(base_nbody_system),  target, intent(inout)        :: nbody_system
            !! Swiftest nbody system object to store
         real(DP),                  intent(in), optional :: t
            !! Time of snapshot if different from system time
         character(*),              intent(in), optional :: arg
            !! Optional argument (needed for extended storage type used in collision snapshots)
      end subroutine encounter_util_snapshot

      module subroutine encounter_util_spill_list(self, discards, lspill_list, ldestructive)
         implicit none
         class(encounter_list), intent(inout) :: self
            !! Swiftest encounter list
         class(encounter_list), intent(inout) :: discards
            !! Discarded object
         logical, dimension(:), intent(in)    :: lspill_list
            !! Logical array of bodies to spill into the discards
         logical,               intent(in)    :: ldestructive
            !! Logical flag indicating whether or not this operation should alter body by removing the discard list
      end subroutine encounter_util_spill_list

   end interface

   contains

      subroutine encounter_final_plpl_cache(self)
         !! author: David A. Minton
         !!
         !! Finalize the pl-pl broad-phase cache
         implicit none
         ! Arguments
         type(encounter_plpl_cache), intent(inout) :: self !! pl-pl broad-phase cache

         call self%dealloc()

         return
      end subroutine encounter_final_plpl_cache

      subroutine encounter_final_opik_cache(self)
         !! author: David A. Minton
         !!
         !! Finalize the Opik broad-phase cache
         implicit none
         ! Arguments
         type(encounter_opik_cache), intent(inout) :: self !! Opik broad-phase cache

         call self%dealloc()

         return
      end subroutine encounter_final_opik_cache


      subroutine encounter_final_snapshot(self)
         !! author: David A. Minton
         !!
         !! Deallocates allocatable arrays in an encounter snapshot
         implicit none
         ! Arguments
         type(encounter_snapshot),  intent(inout) :: self
         !! Encounter storage object

         if (allocated(self%pl)) deallocate(self%pl)
         if (allocated(self%tp)) deallocate(self%tp)
         self%t = 0.0_DP

         return
      end subroutine encounter_final_snapshot


      subroutine encounter_final_storage(self)
         !! author: David A. Minton
         !!
         !! Deallocates allocatable arrays in an encounter snapshot
         implicit none
         ! Arguments
         type(encounter_storage),  intent(inout) :: self
         !! Encounter storage object

         call self%dealloc()

         return
      end subroutine encounter_final_storage

end module encounter

