! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(tu4) s_tu4_util
   implicit none
contains

   module subroutine tu4_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Initializes a T+U system: sorts the massive bodies, sets up the interaction lists and the discard lists, and sets
      !! the gravitational parameters used for orbital elements. The velocities are the bodies' true velocities, also with
      !! general relativity: T+U does not use the pseudovelocities of the integrators built on a Kepler drift.
      implicit none
      ! Arguments
      class(tu4_nbody_system),                target, intent(inout) :: self
         !! T+U nbody system object
      class(swiftest_storage),    allocatable, intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),             intent(inout) :: param
         !! Current run configuration parameters

      call swiftest_util_setup_initialize_system(self, system_history, param)
      call swiftest_util_sort_pl_canonical(self%pl)
      call self%pl%flatten(param)
      call self%pl_discards%setup(0, param)
      call self%tp_discards%setup(0, param)
      call self%pl%set_mu(self%cb)
      call self%tp%set_mu(self%cb)
      ! The kicks apply the external perturbers' torque on the central body's spin (see tu4_kick_system)
      self%lext_pert_spin_in_orbits = .true.

      return
   end subroutine tu4_util_setup_initialize_system

end submodule s_tu4_util
