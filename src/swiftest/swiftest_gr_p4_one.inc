! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure elemental subroutine (declarations and statements): the GR position kick of one body over dt,
! from its velocity (Saha & Tremaine 1994). Included by swiftest_gr_p4_pos_kick, swiftest_gr_p4_all and the
! small-system fast path (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP), intent(in)    :: inv_c2      !! 1 / c^2
      real(DP), intent(inout) :: rx, ry, rz  !! Position of the body
      real(DP), intent(in)    :: vx, vy, vz  !! Velocity of the body
      real(DP), intent(in)    :: dt          !! Step size
      ! Internals
      real(DP) :: vmag2

      vmag2 = vx * vx + vy * vy + vz * vz
      rx = rx + (-2 * inv_c2 * vmag2 * vx) * dt
      ry = ry + (-2 * inv_c2 * vmag2 * vy) * dt
      rz = rz + (-2 * inv_c2 * vmag2 * vz) * dt
