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

      return
   end subroutine helio_util_dealloc_cb


   module subroutine helio_util_mark_state_changed_system(self, param, lpositions)
      !! author: David A. Minton
      !!
      !! Helio and SyMBA carry the barycentric velocities over from one step to the next and recompute every acceleration
      !! in each kick. Rebuild the barycentric velocities from the changed heliocentric ones now rather than at the next
      !! step, because the SyMBA discard and collision passes convert the stored barycentric velocities back to
      !! heliocentric ones before then. The barycentric velocities of the test particles do not change, as tides are
      !! internal to the massive bodies, but their heliocentric velocities took up the recoil of the central body.
      implicit none
      ! Arguments
      class(helio_nbody_system),  intent(inout) :: self       !! Helio nbody system object
      class(swiftest_parameters), intent(inout) :: param      !! Current run configuration parameters
      logical,                    intent(in)    :: lpositions !! True if the positions changed as well as the velocities

      call self%pl%vh2vb(self%cb)
      if (self%tp%nbody > 0) call self%tp%vh2vb(vbcb = self%cb%vb)

      return
   end subroutine helio_util_mark_state_changed_system


   module subroutine helio_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Initialize a Helio nbody system from files, converting all heliocentric quantities to barycentric.
      !!
      implicit none
      ! Arguments
      class(helio_nbody_system),               intent(inout) :: self   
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

      if (param%lgr .and. param%in_type == "ASCII") then 
         !! pseudovelocity conversion for Arrow IPC input files is handled by Arrow I/O routines
         call self%pl%v2pv(param)
         call self%tp%v2pv(param)
      end if

      call self%pl%flatten(param)

      return
   end subroutine helio_util_setup_initialize_system

end submodule s_helio_util
