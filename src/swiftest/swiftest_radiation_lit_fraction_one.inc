! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure subroutine (declarations and statements): the visible fraction of one source's light reaching a body
! past all nearer occulting bodies, in umbra or penumbra. Calls radiation_occulted_one (swiftest_radiation_occulted_one.inc)
! so that radiation pressure, Poynting-Robertson drag, and all Yarkovsky models share one eclipse/shadow visibility kernel.
      ! Arguments
      real(DP), dimension(NDIM), intent(in)  :: rbody, rsrc
         !! Positions of the lit body and of the source
      real(DP),                  intent(in)  :: rad_src
         !! Radius of the source
      integer(I4B),              intent(in)  :: nocc
         !! Number of bodies that may block the light
      real(DP), dimension(:,:),  intent(in)  :: rocc
         !! Positions of those bodies
      real(DP), dimension(:),    intent(in)  :: rad_occ
         !! Radii of those bodies
      real(DP),                  intent(out) :: f
         !! Fraction of the source's light that reaches the body, between 0 and 1
      ! Internals
      integer(I4B) :: k
      real(DP) :: dist, odist, along, alpha_src, alpha_occ, theta, occ_frac
      real(DP), dimension(NDIM) :: w, o

      f = 1.0_DP
      w(:) = rsrc(:) - rbody(:)
      dist = sqrt(dot_product(w, w))
      if (dist <= 0.0_DP) return
      w(:) = w(:) / dist
      alpha_src = asin(min(1.0_DP, rad_src / dist))
      do k = 1, nocc
         o(:) = rocc(:, k) - rbody(:)
         along = dot_product(o, w)
         if (along <= 0.0_DP) cycle ! Behind the body
         odist = sqrt(dot_product(o, o))
         if ((odist <= rad_occ(k)) .or. (odist >= dist)) cycle
         alpha_occ = asin(rad_occ(k) / odist)
         theta = acos(min(1.0_DP, along / odist))
         if (theta >= alpha_occ + alpha_src) cycle
         call radiation_occulted_one(alpha_occ, alpha_src, theta, occ_frac)
         f = f * (1.0_DP - occ_frac)
         if (f <= 0.0_DP) then
            f = 0.0_DP
            return
         end if
      end do
