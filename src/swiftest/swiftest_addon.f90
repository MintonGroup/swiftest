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


   module subroutine swiftest_addon_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Sets up each of the system's add-ons, in order, once the system itself has been initialized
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
      end do

      return
   end subroutine swiftest_addon_initialize_system

end submodule s_swiftest_addon
