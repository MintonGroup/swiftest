! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(helio) s_helio_util
   use swiftest
contains

   module subroutine helio_parts(nbody_system, sys, cb, pl, tp)
      !! author: David A. Minton
      !!
      !! Pointers to a Helio system and its parts, as their Helio types. A system is passed around as its base class,
      !! and its parts are declared as the base classes of the bodies, so a procedure that needs the Helio components
      !! would otherwise open a select type for each. Ask for only the parts needed. A system or part of another type is
      !! an error. The pointers stay associated as long as the system does, so the actual argument must have the target
      !! attribute (as every dummy argument that holds a system does).
      implicit none
      ! Arguments
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! The system, of any type
      class(helio_nbody_system), pointer, optional, intent(out) :: sys
         !! The system, as its own type
      class(helio_cb),           pointer, optional, intent(out) :: cb
         !! The central body
      class(helio_pl),           pointer, optional, intent(out) :: pl
         !! The massive bodies
      class(helio_tp),           pointer, optional, intent(out) :: tp
         !! The test particles

      select type(s => nbody_system)
      class is (helio_nbody_system)
         if (present(sys)) sys => s
         if (present(cb)) then
            select type(x => s%cb)
            class is (helio_cb)
               cb => x
            class default
               call helio_parts_error("central body")
            end select
         end if
         if (present(pl)) then
            select type(x => s%pl)
            class is (helio_pl)
               pl => x
            class default
               call helio_parts_error("massive bodies")
            end select
         end if
         if (present(tp)) then
            select type(x => s%tp)
            class is (helio_tp)
               tp => x
            class default
               call helio_parts_error("test particles")
            end select
         end if
      class default
         call helio_parts_error("system")
      end select

      return

   contains

      subroutine helio_parts_error(what)
         !! Stop the run: a part of the system is not of the expected type
         character(len=*), intent(in) :: what
            !! The part
         write(*,*) "helio_parts: the " // what // " is not of the Helio type"
         call base_util_exit(FAILURE)
      end subroutine helio_parts_error

   end subroutine helio_parts


   module subroutine helio_util_dealloc_cb(self)
      !! author: David A. Minton
      !!
      !! Finalize the Helio central body object - deallocates all allocatables and resets values to defaults.
      implicit none
      ! Arguments
      class(helio_cb), intent(inout) :: self
         !! Helio central body object

      call swiftest_util_dealloc_cb(self)
      self%ptbeg = 0.0_DP
      self%ptend = 0.0_DP
      self%vbbeg = 0.0_DP

      return
   end subroutine helio_util_dealloc_cb


   module subroutine helio_util_mark_state_changed_system(self, param, lpositions)
      !! author: David A. Minton
      !!
      !! Helio and SyMBA carry the barycentric velocities and the accelerations of the last kick over from one step to the
      !! next. Rebuild the barycentric velocities from the changed heliocentric ones now rather than at the next step,
      !! because the SyMBA discard and collision passes convert the stored barycentric velocities back to heliocentric ones
      !! before then, and invalidate cached accelerations when the positions changed or an acceleration depends on the
      !! velocities.
      implicit none
      ! Arguments
      class(helio_nbody_system),  target, intent(inout) :: self       !! Helio nbody system object
      class(swiftest_parameters), intent(inout) :: param      !! Current run configuration parameters
      logical,                    intent(in)    :: lpositions !! True if the positions changed as well as the velocities

      call self%pl%vh2vb(self%cb)
      if (self%tp%nbody > 0) call self%tp%vh2vb(vbcb = self%cb%vb)
      if (lpositions .or. param%lgr .or. param%lyarkovsky_schach .or. param%lextra_force) then
         self%pl%lfirst = .true.
         self%tp%lfirst = .true.
         param%lfirstkick = .true.
      end if

      return
   end subroutine helio_util_mark_state_changed_system


   module subroutine helio_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Initialize a Helio nbody system from files, converting all heliocentric quantities to barycentric.
      !!
      implicit none
      ! Arguments
      class(helio_nbody_system),               target, intent(inout) :: self
         !! Helio nbody system object
      class(swiftest_storage),    allocatable, intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),              intent(inout) :: param
         !! Current run configuration parameters

      call swiftest_util_setup_initialize_system(self, system_history, param)
      call swiftest_util_sort_pl_canonical(self%pl)
      call self%pl%vh2vb(self%cb)
      call self%tp%h2b(self%cb)

      ! Make sure that the discard list gets allocated initially
      call self%pl_discards%setup(0, param)
      call self%tp_discards%setup(0, param)
      call self%pl%set_mu(self%cb)
      call self%tp%set_mu(self%cb)

      if (param%lgr_pseudovel .and. param%in_type == "ASCII") then
         !! pseudovelocity conversion for Arrow IPC input files is handled by Arrow I/O routines
         call self%pl%v2pv(param)
         call self%tp%v2pv(param)
      end if

      call self%pl%flatten(param)

      return
   end subroutine helio_util_setup_initialize_system

end submodule s_helio_util
