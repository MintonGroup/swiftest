! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure elemental subroutine (declarations and statements): the fraction of a uniform source disk of angular
! radius alpha_src hidden by an occulting disk of angular radius alpha_occ whose centre is theta away on a flat sky.
! Included by radiation_occulted_one in s_swiftest_radiation and available for inlined physics kernels.
      ! Arguments
      real(DP), intent(in)  :: alpha_occ
         !! Angular radius of the occulting body (radians)
      real(DP), intent(in)  :: alpha_src
         !! Angular radius of the source (radians)
      real(DP), intent(in)  :: theta
         !! Angular separation of their centres (radians)
      real(DP), intent(out) :: frac
         !! Fraction of the source hidden, between 0 and 1
      ! Internals
      real(DP) :: a, b, d, area, ca, cb, k

      a = alpha_occ
      b = alpha_src
      d = abs(theta)
      if (b <= 0.0_DP) then
         frac = merge(1.0_DP, 0.0_DP, d < a)
         return
      end if
      if (d >= a + b) then
         frac = 0.0_DP
      else if (d <= abs(a - b)) then
         frac = min(1.0_DP, (min(a, b) / b)**2)
      else
         ca = max(-1.0_DP, min(1.0_DP, (d**2 + a**2 - b**2) / (2 * d * a)))
         cb = max(-1.0_DP, min(1.0_DP, (d**2 + b**2 - a**2) / (2 * d * b)))
         k = max(0.0_DP, (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b))
         area = a**2 * acos(ca) + b**2 * acos(cb) - 0.5_DP * sqrt(k)
         frac = max(0.0_DP, min(1.0_DP, area / (PI * b**2)))
      end if
