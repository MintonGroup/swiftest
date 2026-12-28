! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(swiftest) s_swiftest_addon
   !! The default hooks of an add-on, which do nothing, and the loops over a system's add-ons
   use swiftest_arrow_store, only: swiftest_arrow_truncate_by_frame_id, swiftest_arrow_join_path
   implicit none

contains

   module subroutine swiftest_addon_setup(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Prepares the add-on as soon as the system is built, before any body is read in: for example, it reads its own
      !! parameters (see ext_param_name) when they decide how many extra state columns its bodies carry. Does nothing by
      !! default.
      implicit none
      ! Arguments
      class(swiftest_addon),        target, intent(inout) :: self
         !! Add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object, built but with no bodies read in yet
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters, read from the parameter file

      return
   end subroutine swiftest_addon_setup


   module subroutine swiftest_addon_initialize(self, nbody_system, system_history, param)
      !! author: David A. Minton
      !!
      !! Sets up the add-on once the system has been read in. Does nothing by default.
      implicit none
      ! Arguments
      class(swiftest_addon),             target, intent(inout) :: self
         !! Add-on
      class(swiftest_nbody_system),      target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_storage), allocatable,      intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),                intent(inout) :: param
         !! Current run configuration parameters

      return
   end subroutine swiftest_addon_initialize


   module subroutine swiftest_addon_before_orbits(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Acts on the system just before its orbital step. Does nothing by default.
      implicit none
      ! Arguments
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

      return
   end subroutine swiftest_addon_before_orbits


   module subroutine swiftest_addon_after_orbits(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Acts on the system just after its orbital step. Does nothing by default.
      implicit none
      ! Arguments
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

      return
   end subroutine swiftest_addon_after_orbits


   module subroutine swiftest_addon_add_conservation(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Adds the add-on's own energy, angular momentum and mass to those of the system. An add-on that holds none adds
      !! nothing, which is the default.
      implicit none
      ! Arguments
      class(swiftest_addon),                intent(in)    :: self
         !! Add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object, whose energy, angular momentum and mass are added to
      class(swiftest_parameters),           intent(in)    :: param
         !! Current run configuration parameters

      return
   end subroutine swiftest_addon_add_conservation


   module subroutine swiftest_addon_prepare_snapshot(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Brings the add-on's state on the live system up to date before a snapshot of it is taken. Does nothing by default.
      implicit none
      ! Arguments
      class(swiftest_addon),        target, intent(inout) :: self
         !! Add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters

      return
   end subroutine swiftest_addon_prepare_snapshot


   module subroutine swiftest_addon_generate_collision(self, nbody_system, param, t, lhandled)
      !! author: David A. Minton
      !!
      !! Resolves the collision whose impactors the system's collider holds, in place of the run's collision model, for an
      !! add-on whose bodies collide by rules of their own. Takes no collision by default.
      implicit none
      ! Arguments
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

      lhandled = .false.

      return
   end subroutine swiftest_addon_generate_collision


   module subroutine swiftest_addon_body_counts(self, nbody_system, labels, counts)
      !! author: David A. Minton
      !!
      !! Names the kinds of body the add-on keeps track of, and counts each, for the status line that
      !! swiftest_io_display_run_information writes after the system's own counts of pl, plm and tp. The base add-on
      !! names none.
      implicit none
      ! Arguments
      class(swiftest_addon),                             intent(in)  :: self
         !! Add-on
      class(swiftest_nbody_system),                      intent(in)  :: nbody_system
         !! Swiftest nbody system object
      character(len=NAMELEN), dimension(:), allocatable, intent(out) :: labels
         !! Short name of each kind of body, as it appears in the status line
      integer(I8B),           dimension(:), allocatable, intent(out) :: counts
         !! Number of bodies of each kind

      allocate(labels(0), counts(0))

      return
   end subroutine swiftest_addon_body_counts


   module subroutine swiftest_addon_dealloc(self)
      !! author: David A. Minton
      !!
      !! Deallocates all allocatables. The base add-on holds none.
      implicit none
      ! Arguments
      class(swiftest_addon), intent(inout) :: self
         !! Add-on

      return
   end subroutine swiftest_addon_dealloc


   module function swiftest_addon_output_streams(self) result(names)
      !! author: David A. Minton
      !!
      !! Names the add-on's output streams that have a frame_id column, which the default prepare_restart_output cuts back
      !! on a restart. The base add-on has none.
      implicit none
      ! Arguments
      class(swiftest_addon), intent(in) :: self
         !! Add-on
      ! Result
      character(len=STRMAX), dimension(:), allocatable :: names
         !! File names, in the output directory

      allocate(names(0))

      return
   end function swiftest_addon_output_streams


   module subroutine swiftest_addon_frame_columns(self, names, nbits)
      !! author: David A. Minton
      !!
      !! Names the integer columns the add-on adds to frames.arrows, after the body counts and offsets, and gives each one's
      !! width. They are written on every frame of the run, and a restart writes the same ones, so the list must depend
      !! only on the add-on's configuration. The base add-on adds none.
      implicit none
      ! Arguments
      class(swiftest_addon),                             intent(in)  :: self
         !! Add-on
      character(len=NAMELEN), dimension(:), allocatable, intent(out) :: names
         !! Column names
      integer(I4B),           dimension(:), allocatable, intent(out) :: nbits
         !! Width of each column, 32 or 64 bits

      allocate(names(0), nbits(0))

      return
   end subroutine swiftest_addon_frame_columns


   module subroutine swiftest_addon_initialize_output(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Starts the add-on's output streams, empty, in the output directory of a new run, once the add-on is initialized.
      !! A restart keeps the streams it continues. Does nothing by default.
      implicit none
      ! Arguments
      class(swiftest_addon),        target, intent(inout) :: self
         !! Add-on
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters

      return
   end subroutine swiftest_addon_initialize_output


   module subroutine swiftest_addon_dump_output(self, system_history, islot, nframes, frame_id0, frame_values, param)
      !! author: David A. Minton
      !!
      !! Writes the add-on's rows for the frames buffered in system_history, before the frames are written themselves, and
      !! gives its values of the columns it adds to frames.arrows. Frame i (1 to nframes) is system_history%frame(i), a
      !! snapshot of the system taken after the add-on's prepare_snapshot; its copy of the add-on is in slot islot of the
      !! snapshot's list of add-ons, and its frame_id is frame_id0 + i - 1. Writes nothing by default.
      implicit none
      ! Arguments
      class(swiftest_addon),                  intent(inout) :: self
         !! Add-on on the live system (or, without one, on the first buffered frame)
      class(swiftest_storage),        target, intent(inout) :: system_history
         !! The buffered frames
      integer(I4B),                           intent(in)    :: islot
         !! The add-on's slot in each snapshot's list of add-ons
      integer(I4B),                           intent(in)    :: nframes
         !! Number of buffered frames to write
      integer(I8B),                           intent(in)    :: frame_id0
         !! frame_id of the first of them
      integer(I8B), dimension(:,:),           intent(out)   :: frame_values
         !! The add-on's values of its frames.arrows columns, one row per frame
      class(swiftest_parameters),             intent(inout) :: param
         !! Current run configuration parameters

      frame_values(:,:) = 0_I8B

      return
   end subroutine swiftest_addon_dump_output


   module subroutine swiftest_addon_prepare_restart_output(self, nbody_system, keep_frames, param)
      !! author: David A. Minton
      !!
      !! Cuts each of the add-on's streams named by output_streams back to the rows whose frame_id is below keep_frames, the
      !! frames a restart keeps, before the restart writes its first frame. A stream that does not exist is left alone.
      implicit none
      ! Arguments
      class(swiftest_addon),        target, intent(inout) :: self
         !! Add-on on the live system
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      integer(I8B),                         intent(in)    :: keep_frames
         !! Number of frames the restart keeps
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      character(len=STRMAX), dimension(:), allocatable :: names
      integer(I4B) :: i

      names = self%output_streams()
      do i = 1, size(names)
         call swiftest_arrow_truncate_by_frame_id(swiftest_arrow_join_path(trim(adjustl(param%outfile)), trim(names(i))), &
                                                 keep_frames, "truncate " // trim(names(i)))
      end do

      return
   end subroutine swiftest_addon_prepare_restart_output


   module subroutine swiftest_addon_swarm_bodies(self, nbody_system, lswarm, radius_member)
      !! author: David A. Minton
      !!
      !! Marks the massive bodies the add-on treats as swarms: a body that stands for many smaller bodies of one size,
      !! such as a LIPAD tracer, rather than for one coherent body. Other add-ons use this to treat a swarm by the size of
      !! its members (Ringmoons, for one, does not torque a swarm as one body). An add-on marks only its own swarms and
      !! leaves the other entries as they are. It marks none by default.
      implicit none
      ! Arguments
      class(swiftest_addon),                intent(in)    :: self
         !! Add-on
      class(swiftest_nbody_system), target, intent(in)    :: nbody_system
         !! Swiftest nbody system object
      logical,  dimension(:),               intent(inout) :: lswarm
         !! For each massive body, whether it is a swarm
      real(DP), dimension(:),               intent(inout) :: radius_member
         !! For each massive body marked as a swarm, the radius of the bodies it stands for

      return
   end subroutine swiftest_addon_swarm_bodies


   module subroutine swiftest_addon_swarm_bodies_system(self, lswarm, radius_member)
      !! author: David A. Minton
      !!
      !! Gathers from every add-on the massive bodies that are swarms of smaller bodies (see swiftest_addon_swarm_bodies),
      !! and the radius of each swarm's members. With no add-on that marks any, no body is a swarm.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in)  :: self
         !! Swiftest nbody system object
      logical,  dimension(:), allocatable,  intent(out) :: lswarm
         !! For each massive body, whether an add-on treats it as a swarm
      real(DP), dimension(:), allocatable,  intent(out) :: radius_member
         !! For each swarm, the radius of the bodies it stands for (zero for a body that is not a swarm)
      ! Internals
      integer(I4B) :: i, npl

      npl = 0
      if (allocated(self%pl)) npl = self%pl%nbody
      allocate(lswarm(npl), radius_member(npl))
      lswarm(:) = .false.
      radius_member(:) = 0.0_DP
      if ((npl == 0) .or. (.not. allocated(self%addons))) return
      do i = 1, size(self%addons)
         call self%addons(i)%item%swarm_bodies(self, lswarm, radius_member)
      end do

      return
   end subroutine swiftest_addon_swarm_bodies_system


   module subroutine swiftest_addon_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Sets up each of the system's add-ons, in order, once the system itself has been initialized, and on a new run starts
      !! each one's output
      implicit none
      ! Arguments
      class(swiftest_nbody_system),         target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_storage), allocatable,         intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),                   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i

      if (.not. allocated(self%addons)) return
      do i = 1, size(self%addons)
         call self%addons(i)%item%initialize(self, system_history, param)
         ! A new run starts the add-on's output now that the add-on knows its own shape (a restart continues its streams)
         if (.not. param%lrestart) call self%addons(i)%item%initialize_output(self, param)
      end do

      return
   end subroutine swiftest_addon_initialize_system


   module subroutine swiftest_addon_append_system(self, addon)
      !! author: David A. Minton
      !!
      !! Adds a new add-on, of the dynamic type of addon, after the add-ons the system already has. Add-ons are called in
      !! this order before the orbits and in the reverse order after them, so that their operators nest symmetrically
      !! about the orbit step. Factories build their own add-ons with this, so that add-ons from different sources stack
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_addon),        intent(in)    :: addon
         !! An add-on of the class to append (only its dynamic type is used)
      ! Internals
      type(swiftest_addon_slot), dimension(:), allocatable :: slots
      integer(I4B) :: i, n

      n = 0
      if (allocated(self%addons)) n = size(self%addons)
      allocate(slots(n + 1))
      do i = 1, n
         call move_alloc(self%addons(i)%item, slots(i)%item)
      end do
      allocate(slots(n + 1)%item, mold=addon)
      call move_alloc(slots, self%addons)

      return
   end subroutine swiftest_addon_append_system

end submodule s_swiftest_addon
