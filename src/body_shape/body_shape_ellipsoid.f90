! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (body_shape) s_body_shape_ellipsoid
   !! author: David A. Minton
   !!
   !! Collision queries against a triaxial ellipsoid. The exact distance is Eberly's robust root of the closest-point
   !! condition (Eberly 2013, "Distance from a Point to an Ellipse, an Ellipsoid, or a Hyperellipsoid", Geometric Tools),
   !! by bisection, so it never fails to converge, even on the medial axis inside the body.
   implicit none

   integer(I4B), parameter :: MAX_BISECT = 2000   !! Most bisection steps of a root (it stops when the bracket stops shrinking)
   integer(I4B), parameter :: MAX_ADVANCE = 1000  !! Most conservative-advancement steps of a swept sphere

contains

   module subroutine body_shape_ellipsoid_setup(self, semi, axes)
      !! author: David A. Minton
      !!
      !! Sets an ellipsoid from its semi-axes and their directions in the body's frame
      implicit none
      ! Arguments
      class(body_shape_ellipsoid),     intent(inout)        :: self
      real(DP), dimension(NDIM),       intent(in)           :: semi
      real(DP), dimension(NDIM, NDIM), intent(in), optional :: axes

      self%semi(:) = semi(:)
      if (present(axes)) then
         self%axes(:,:) = axes(:,:)
      else
         self%axes(:,:) = 0.0_DP
         self%axes(1, 1) = 1.0_DP
         self%axes(2, 2) = 1.0_DP
         self%axes(3, 3) = 1.0_DP
      end if
      self%r_out = maxval(semi)
      self%r_in = minval(semi)

      return
   end subroutine body_shape_ellipsoid_setup


   module function body_shape_ellipsoid_distance(self, x) result(s)
      !! author: David A. Minton
      !!
      !! Exact signed distance from the ellipsoid. By symmetry the point is taken into the octant of positive coordinates
      !! and the axes sorted from longest to shortest, which is the form of Eberly's algorithm.
      implicit none
      ! Arguments
      class(body_shape_ellipsoid), intent(in) :: self
      real(DP), dimension(NDIM),   intent(in) :: x
      real(DP)                                :: s
      ! Internals
      real(DP), dimension(NDIM)    :: y, e, ys, es
      integer(I4B), dimension(NDIM) :: order
      real(DP)                     :: g

      y(:) = abs(matmul(x, self%axes))
      e(:) = self%semi(:)
      order = sort3_descending(e)
      es(:) = e(order)
      ys(:) = y(order)
      s = distance_point_ellipsoid(es(1), es(2), es(3), ys(1), ys(2), ys(3))
      g = sum((y / e)**2) - 1.0_DP
      if (g < 0.0_DP) s = -s

      return
   end function body_shape_ellipsoid_distance


   module subroutine body_shape_ellipsoid_bounds(self, x, slo, shi)
      !! author: David A. Minton
      !!
      !! Bounds from the scaled radius $\rho = |y / e|$, in whose coordinates the ellipsoid is the unit sphere: a step in
      !! them is between the shortest and the longest semi-axis times as long in the body's frame, so the distance is
      !! between $e_\mathrm{min} (\rho - 1)$ and $e_\mathrm{max} (\rho - 1)$ outside, and the other way round inside
      implicit none
      ! Arguments
      class(body_shape_ellipsoid), intent(in)  :: self
      real(DP), dimension(NDIM),   intent(in)  :: x
      real(DP),                    intent(out) :: slo
      real(DP),                    intent(out) :: shi
      ! Internals
      real(DP) :: rho

      rho = norm2(matmul(x, self%axes) / self%semi) - 1.0_DP
      if (rho >= 0.0_DP) then
         slo = self%r_in * rho
         shi = self%r_out * rho
      else
         slo = self%r_out * rho
         shi = self%r_in * rho
      end if

      return
   end subroutine body_shape_ellipsoid_bounds


   module function body_shape_ellipsoid_segment_hit(self, p0, p1, radius, t, dev) result(lhit)
      !! author: David A. Minton
      !!
      !! Swept test. For a point, the smaller root of the segment's crossing of the ellipsoid, a quadratic in the scaled
      !! coordinates. For a sphere, conservative advancement along the segment by the exact distance, which never steps
      !! past a contact.
      implicit none
      ! Arguments
      class(body_shape_ellipsoid), intent(in)           :: self
      real(DP), dimension(NDIM),   intent(in)           :: p0
      real(DP), dimension(NDIM),   intent(in)           :: p1
      real(DP),                    intent(in)           :: radius
      real(DP),                    intent(out)          :: t
      real(DP),                    intent(in), optional :: dev
      logical                                           :: lhit
      ! Internals
      real(DP)                  :: reff, slo0, shi0, slo1, shi1, len, s, tol, qa, qb, qc, disc
      real(DP), dimension(NDIM) :: d, u0, du
      integer(I4B)              :: it

      reff = radius
      if (present(dev)) reff = radius + max(dev, 0.0_DP)
      t = 1.0_DP
      lhit = .false.
      d(:) = p1(:) - p0(:)
      len = norm2(d)
      call self%bounds(p0, slo0, shi0)
      call self%bounds(p1, slo1, shi1)
      if ((min(slo0, slo1) > reff) .and. (0.5_DP * (slo0 + slo1 - len) > reff)) return

      if (reff <= 0.0_DP) then
         ! |u0 + t du|^2 = 1 in the scaled coordinates
         u0(:) = matmul(p0, self%axes) / self%semi
         du(:) = matmul(d, self%axes) / self%semi
         qc = dot_product(u0, u0) - 1.0_DP
         if (qc <= 0.0_DP) then
            t = 0.0_DP
            lhit = .true.
            return
         end if
         qa = dot_product(du, du)
         qb = dot_product(u0, du)
         if ((qa <= 0.0_DP) .or. (qb >= 0.0_DP)) return
         disc = qb**2 - qa * qc
         if (disc < 0.0_DP) return
         ! The smaller root, written so that it does not cancel: t = c / (-b + sqrt(disc))
         t = qc / (-qb + sqrt(disc))
         lhit = (t <= 1.0_DP)
         if (.not. lhit) t = 1.0_DP
         return
      end if

      s = self%distance(p0)
      if (s <= reff) then
         t = 0.0_DP
         lhit = .true.
         return
      end if
      if (len <= 0.0_DP) return
      tol = 1.0e-9_DP * max(reff, self%r_out)
      t = 0.0_DP
      do it = 1, MAX_ADVANCE
         t = t + (s - reff) / len
         if (t > 1.0_DP) then
            t = 1.0_DP
            return
         end if
         s = self%distance(p0 + t * d)
         if (s - reff <= tol) then
            lhit = .true.
            return
         end if
      end do
      ! Not converged: a pass that grazes the surface for the whole segment. Count it as a contact, which errs on the
      ! side of the shape being there
      lhit = .true.

      return
   end function body_shape_ellipsoid_segment_hit


   pure function sort3_descending(e) result(order)
      !! The order that sorts three values from largest to smallest
      implicit none
      real(DP), dimension(NDIM), intent(in) :: e     !! The values
      integer(I4B), dimension(NDIM)         :: order !! Their indices, largest first
      integer(I4B) :: tmp

      order = [1, 2, 3]
      if (e(order(1)) < e(order(2))) then
         tmp = order(1); order(1) = order(2); order(2) = tmp
      end if
      if (e(order(2)) < e(order(3))) then
         tmp = order(2); order(2) = order(3); order(3) = tmp
      end if
      if (e(order(1)) < e(order(2))) then
         tmp = order(1); order(1) = order(2); order(2) = tmp
      end if

      return
   end function sort3_descending


   pure function robust_length(v) result(len)
      !! Length of a vector, without overflow or underflow of its squares
      implicit none
      real(DP), dimension(:), intent(in) :: v   !! The vector
      real(DP)                           :: len !! Its length
      real(DP) :: vmax

      vmax = maxval(abs(v))
      if (vmax > 0.0_DP) then
         len = vmax * norm2(v / vmax)
      else
         len = 0.0_DP
      end if

      return
   end function robust_length


   pure function root_ellipse(r0, z0, z1, g0) result(s)
      !! Root of $(r_0 z_0 / (s + r_0))^2 + (z_1 / (s + 1))^2 = 1$ by bisection (Eberly's GetRoot for an ellipse)
      implicit none
      real(DP), intent(in) :: r0, z0, z1, g0
      real(DP)             :: s
      real(DP)     :: n0, s0, s1, ratio0, ratio1, g
      integer(I4B) :: i

      n0 = r0 * z0
      s0 = z1 - 1.0_DP
      if (g0 < 0.0_DP) then
         s1 = 0.0_DP
      else
         s1 = robust_length([n0, z1]) - 1.0_DP
      end if
      s = 0.0_DP
      do i = 1, MAX_BISECT
         s = 0.5_DP * (s0 + s1)
         if ((s == s0) .or. (s == s1)) exit
         ratio0 = n0 / (s + r0)
         ratio1 = z1 / (s + 1.0_DP)
         g = ratio0**2 + ratio1**2 - 1.0_DP
         if (g > 0.0_DP) then
            s0 = s
         else if (g < 0.0_DP) then
            s1 = s
         else
            exit
         end if
      end do

      return
   end function root_ellipse


   pure function root_ellipsoid(r0, r1, z0, z1, z2, g0) result(s)
      !! Root of $\sum_i (r_i z_i / (s + r_i))^2 = 1$, $r_2 = 1$, by bisection (Eberly's GetRoot for an ellipsoid)
      implicit none
      real(DP), intent(in) :: r0, r1, z0, z1, z2, g0
      real(DP)             :: s
      real(DP)     :: n0, n1, s0, s1, ratio0, ratio1, ratio2, g
      integer(I4B) :: i

      n0 = r0 * z0
      n1 = r1 * z1
      s0 = z2 - 1.0_DP
      if (g0 < 0.0_DP) then
         s1 = 0.0_DP
      else
         s1 = robust_length([n0, n1, z2]) - 1.0_DP
      end if
      s = 0.0_DP
      do i = 1, MAX_BISECT
         s = 0.5_DP * (s0 + s1)
         if ((s == s0) .or. (s == s1)) exit
         ratio0 = n0 / (s + r0)
         ratio1 = n1 / (s + r1)
         ratio2 = z2 / (s + 1.0_DP)
         g = ratio0**2 + ratio1**2 + ratio2**2 - 1.0_DP
         if (g > 0.0_DP) then
            s0 = s
         else if (g < 0.0_DP) then
            s1 = s
         else
            exit
         end if
      end do

      return
   end function root_ellipsoid


   pure function distance_point_ellipse(e0, e1, y0, y1) result(dist)
      !! Distance from (y0, y1), both >= 0, to the ellipse with semi-axes e0 >= e1 > 0
      implicit none
      real(DP), intent(in) :: e0, e1, y0, y1
      real(DP)             :: dist
      real(DP) :: z0, z1, g, r0, sbar, x0, x1, numer0, denom0, xde0

      if (y1 > 0.0_DP) then
         if (y0 > 0.0_DP) then
            z0 = y0 / e0
            z1 = y1 / e1
            g = z0**2 + z1**2 - 1.0_DP
            if (g /= 0.0_DP) then
               r0 = (e0 / e1)**2
               sbar = root_ellipse(r0, z0, z1, g)
               x0 = r0 * y0 / (sbar + r0)
               x1 = y1 / (sbar + 1.0_DP)
               dist = sqrt((x0 - y0)**2 + (x1 - y1)**2)
            else
               dist = 0.0_DP
            end if
         else
            dist = abs(y1 - e1)
         end if
      else
         numer0 = e0 * y0
         denom0 = e0**2 - e1**2
         if (numer0 < denom0) then
            xde0 = numer0 / denom0
            x0 = e0 * xde0
            x1 = e1 * sqrt(1.0_DP - xde0**2)
            dist = sqrt((x0 - y0)**2 + x1**2)
         else
            dist = abs(y0 - e0)
         end if
      end if

      return
   end function distance_point_ellipse


   pure function distance_point_ellipsoid(e0, e1, e2, y0, y1, y2) result(dist)
      !! Distance from (y0, y1, y2), all >= 0, to the ellipsoid with semi-axes e0 >= e1 >= e2 > 0
      implicit none
      real(DP), intent(in) :: e0, e1, e2, y0, y1, y2
      real(DP)             :: dist
      real(DP) :: z0, z1, z2, g, r0, r1, sbar, x0, x1, x2, denom0, denom1, numer0, numer1, xde0, xde1, discr
      logical  :: lcomputed

      if (y2 > 0.0_DP) then
         if (y1 > 0.0_DP) then
            if (y0 > 0.0_DP) then
               z0 = y0 / e0
               z1 = y1 / e1
               z2 = y2 / e2
               g = z0**2 + z1**2 + z2**2 - 1.0_DP
               if (g /= 0.0_DP) then
                  r0 = (e0 / e2)**2
                  r1 = (e1 / e2)**2
                  sbar = root_ellipsoid(r0, r1, z0, z1, z2, g)
                  x0 = r0 * y0 / (sbar + r0)
                  x1 = r1 * y1 / (sbar + r1)
                  x2 = y2 / (sbar + 1.0_DP)
                  dist = sqrt((x0 - y0)**2 + (x1 - y1)**2 + (x2 - y2)**2)
               else
                  dist = 0.0_DP
               end if
            else
               dist = distance_point_ellipse(e1, e2, y1, y2)
            end if
         else
            if (y0 > 0.0_DP) then
               dist = distance_point_ellipse(e0, e2, y0, y2)
            else
               dist = abs(y2 - e2)
            end if
         end if
      else
         denom0 = e0**2 - e2**2
         denom1 = e1**2 - e2**2
         numer0 = e0 * y0
         numer1 = e1 * y1
         lcomputed = .false.
         if ((numer0 < denom0) .and. (numer1 < denom1)) then
            xde0 = numer0 / denom0
            xde1 = numer1 / denom1
            discr = 1.0_DP - xde0**2 - xde1**2
            if (discr > 0.0_DP) then
               x0 = e0 * xde0
               x1 = e1 * xde1
               x2 = e2 * sqrt(discr)
               dist = sqrt((x0 - y0)**2 + (x1 - y1)**2 + x2**2)
               lcomputed = .true.
            end if
         end if
         if (.not. lcomputed) dist = distance_point_ellipse(e0, e1, y0, y1)
      end if

      return
   end function distance_point_ellipsoid

end submodule s_body_shape_ellipsoid
