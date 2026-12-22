! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure elemental subroutine (declarations and statements): the acceleration of one body by the zonal
! field (J2 and J4) of the central body, symmetric about the unit spin axis (shx, shy, shz). Included by
! swiftest_obl_acc and by the small-system fast path (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP), intent(in)  :: gmcb          !! G M of the central body
      real(DP), intent(in)  :: j2rp2, j4rp4  !! J2 R^2 and J4 R^4 of the central body
      real(DP), intent(in)  :: shx, shy, shz !! Unit vector along the spin axis
      real(DP), intent(in)  :: rx, ry, rz    !! Position of the body relative to the central body
      real(DP), intent(out) :: ax, ay, az    !! Acceleration of the body
      ! Internals
      real(DP) :: r2, irh, rinv2, zh, t0, t1, t2, t3, fac1, fac2

      ! In a frame with the spin axis s along z the acceleration is fac1 r + fac2 z z_hat, so in any frame it is
      ! fac1 r + fac2 (r . s) s
      r2 = rx * rx + ry * ry + rz * rz
      irh = 1.0_DP / sqrt(r2)
      rinv2 = irh**2
      zh = rx * shx + ry * shy + rz * shz
      t0 = -gmcb * rinv2 * rinv2 * irh
      t1 = 1.5_DP * j2rp2
      t2 = zh * zh * rinv2
      t3 = 1.875_DP * j4rp4 * rinv2
      fac1 = t0 * (t1 - t3 - (5 * t1 - (14.0_DP - 21.0_DP * t2) * t3) * t2)
      fac2 = 2 * t0 * (t1 - (2.0_DP - (14.0_DP * t2 / 3.0_DP)) * t3)
      ax = fac1 * rx + (fac2 * zh) * shx
      ay = fac1 * ry + (fac2 * zh) * shy
      az = fac1 * rz + (fac2 * zh) * shz
