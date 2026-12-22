! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a subroutine (declarations and statements): one body's pericenter-passage flag, advanced as
! swiftest_util_peri advances it, and its semimajor axis and pericenter distance when it has just passed pericenter.
! isperi is -1 while the body comes in, 1 while it goes out, and 0 at the step it turned. Included by
! swiftest_util_peri and the small-system fast path (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP),     intent(in)    :: mu          !! Mass term (mu for heliocentric coordinates, Gmtot for barycentric)
      real(DP),     intent(in)    :: rx, ry, rz  !! Position of the body
      real(DP),     intent(in)    :: vx, vy, vz  !! Velocity of the body
      real(DP),     intent(in)    :: tdir        !! Direction of time: the sign of the step
      integer(I4B), intent(inout) :: isperi      !! Pericenter-passage flag
      real(DP),     intent(inout) :: atp         !! Semimajor axis, set at a passage
      real(DP),     intent(inout) :: q           !! Pericenter distance, set at a passage
      ! Internals
      real(DP) :: vdotr, e

      ! r.v along the direction of time: negative while the body approaches pericenter, whichever way time runs
      vdotr = tdir * (rx * vx + ry * vy + rz * vz)
      if (isperi == -1) then
         if (vdotr >= 0.0_DP) then
            isperi = 0
            call swiftest_orbel_xv2aeq(mu, rx, ry, rz, vx, vy, vz, atp, e, q)
         end if
      else
         if (vdotr > 0.0_DP) then
            isperi = 1    ! going out
         else
            isperi = -1   ! coming in
         end if
      end if
