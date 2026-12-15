! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ias15) s_ias15_kick
   implicit none
contains

   module subroutine ias15_kick_getacch_pl(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! The accelerations of the massive bodies and the test particles at time t. They are computed together, from the
      !! same positions (see swiftest_kick_accel_total_system).
      implicit none
      ! Arguments
      class(ias15_pl),                intent(inout) :: self
         !! IAS15 massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the accelerations

      call nbody_system%accel_total(param, t)

      return
   end subroutine ias15_kick_getacch_pl


   module subroutine ias15_kick_getacch_tp(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! The accelerations of the massive bodies and the test particles at time t. They are computed together, from the
      !! same positions (see swiftest_kick_accel_total_system).
      implicit none
      ! Arguments
      class(ias15_tp),                intent(inout) :: self
         !! IAS15 test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the accelerations

      call nbody_system%accel_total(param, t)

      return
   end subroutine ias15_kick_getacch_tp


   module subroutine ias15_kick_vh_pl(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kicks the heliocentric velocities of the massive bodies with the accelerations last computed for them (pl%ah). IAS15
      !! does not use it: it integrates the velocities over its sub-steps (see ias15_step_orbits).
      implicit none
      ! Arguments
      class(ias15_pl),              intent(inout) :: self
         !! IAS15 massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      real(DP),                     intent(in)    :: dt
         !! Length of the kick, which may be negative
      logical,                      intent(in)    :: lbeg
         !! Not used
      ! Internals
      integer(I4B) :: i

      associate(pl => self, npl => self%nbody)
         do i = 1, npl
            if (pl%lmask(i)) pl%vh(:, i) = pl%vh(:, i) + pl%ah(:, i) * dt
         end do
      end associate

      return
   end subroutine ias15_kick_vh_pl


   module subroutine ias15_kick_vh_tp(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kicks the heliocentric velocities of the test particles with the accelerations last computed for them (tp%ah). IAS15
      !! does not use it: it integrates the velocities over its sub-steps (see ias15_step_orbits).
      implicit none
      ! Arguments
      class(ias15_tp),                intent(inout) :: self
         !! IAS15 test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      real(DP),                     intent(in)    :: dt
         !! Length of the kick, which may be negative
      logical,                      intent(in)    :: lbeg
         !! Not used
      ! Internals
      integer(I4B) :: i

      associate(tp => self, ntp => self%nbody)
         do i = 1, ntp
            if (tp%lmask(i)) tp%vh(:, i) = tp%vh(:, i) + tp%ah(:, i) * dt
         end do
      end associate

      return
   end subroutine ias15_kick_vh_tp

end submodule s_ias15_kick
