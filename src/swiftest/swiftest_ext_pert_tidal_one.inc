! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure elemental subroutine (declarations and statements): the tidal acceleration of one external
! perturber on one body, relative to the central body, in Battin's form (see swiftest_ext_pert_tidal), added to (ax, ay,
! az). Included by ext_pert_tidal_all and by the small-system fast path (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP), intent(in)    :: cfac        !! -G m / |r_p|^3 of the perturber
      real(DP), intent(in)    :: r2p         !! |r_p|^2 of the perturber
      real(DP), intent(in)    :: px, py, pz  !! Position of the perturber
      real(DP), intent(in)    :: rx, ry, rz  !! Position of the body
      real(DP), intent(inout) :: ax, ay, az  !! Acceleration of the body
      ! Internals
      real(DP) :: q, s, f, fs

      q = (rx * (rx - 2 * px) + ry * (ry - 2 * py) + rz * (rz - 2 * pz)) / r2p
      s = (1.0_DP + q) * sqrt(1.0_DP + q)
      f = q * (3.0_DP + q * (3.0_DP + q)) / (1.0_DP + s)
      fs = f / s
      ! The parentheses keep the term rounded before it is added, as it was when it came from a function call: a fused
      ! multiply-add would round the sum differently
      ax = ax + (cfac * (rx + fs * (px - rx)))
      ay = ay + (cfac * (ry + fs * (py - ry)))
      az = az + (cfac * (rz + fs * (pz - rz)))
