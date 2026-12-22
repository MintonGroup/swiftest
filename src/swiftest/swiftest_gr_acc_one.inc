! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure elemental subroutine (declarations and statements): the GR acceleration of one body,
! c r / |r|^4, with c = -2 mu^2 / c^2. Included by swiftest_gr_kick_getacch and the small-system fast path
! (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP), intent(in)  :: c           !! -2 mu^2 / c^2 of the body
      real(DP), intent(in)  :: rx, ry, rz  !! Position of the body
      real(DP), intent(out) :: ax, ay, az  !! GR acceleration of the body
      ! Internals
      real(DP) :: r2, f

      r2 = rx * rx + ry * ry + rz * rz
      f = c / (r2 * r2)
      ax = f * rx
      ay = f * ry
      az = f * rz
