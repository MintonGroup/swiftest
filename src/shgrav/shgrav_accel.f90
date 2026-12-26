!! Copyright 2026 - The Minton Group at Purdue University
!! This file is part of Swiftest.
!! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!! You should have received a copy of the GNU General Public License along with Swiftest.
!! If not, see: https://www.gnu.org/licenses.


!! Swiftest submodule to calculate higher order terms for gravitational acceleration given spherical harmonic coefficients (c_lm)

submodule (shgrav) s_shgrav_accel
   use swiftest
   implicit none

   integer(I4B), parameter :: NLANE = 8
      !! Points evaluated together, one per SIMD lane

   type :: shgrav_table
      !! Recurrence tables of shgrav_tables up to some degree. A table for a degree holds the one for every lower degree as
      !! its first elements, so one table serves every field up to its degree.
      integer(I4B) :: l_max = -1
      real(DP), dimension(:), allocatable :: f1, f2, rn, sqr
   end type shgrav_table

   type(shgrav_table), pointer, save :: shgrav_cache => null()
      !! The tables for the largest degree asked for so far. A larger degree replaces the pointer with a new table and
      !! leaves the old one allocated, so a thread still reading the old one is never left with freed memory.

contains

   function shgrav_table_for(l_max) result(tab)
      !! author: David A. Minton
      !!
      !! The recurrence tables for fields up to degree l_max, built the first time a degree that large is asked for
      implicit none
      integer(I4B), intent(in) :: l_max
         !! Largest degree
      type(shgrav_table), pointer :: tab
      integer(I4B) :: nlm

      !$omp critical (shgrav_table_cache)
      if (associated(shgrav_cache)) then
         if (shgrav_cache%l_max < l_max) nullify(shgrav_cache)
      end if
      if (.not. associated(shgrav_cache)) then
         allocate(shgrav_cache)
         nlm = (l_max + 1) * (l_max + 2) / 2
         allocate(shgrav_cache%f1(nlm), shgrav_cache%f2(nlm), shgrav_cache%rn(nlm), shgrav_cache%sqr(2 * l_max + 3))
         call shgrav_tables(l_max, shgrav_cache%f1, shgrav_cache%f2, shgrav_cache%sqr, shgrav_cache%rn)
         shgrav_cache%l_max = l_max
      end if
      tab => shgrav_cache
      !$omp end critical (shgrav_table_cache)

      return
   end function shgrav_table_for


   module function shgrav_body_frame(rot) result(E)
      !! author: David A. Minton
      !!
      !! Rows of the central body's frame: the node of its equator on the reference plane, z x s (x if the spin s is along
      !! z or zero), the direction 90 degrees ahead of it along the equator, and the spin axis s. The rotation phase is
      !! measured from the node, as the IAU measures the prime meridian angle W. With the spin along z the frame is the
      !! reference frame, so the harmonics are evaluated as they were before the frame followed the spin. The node is
      !! not carried along with the body as the axis moves; the phase makes up for that (see
      !! swiftest_drift_cb_phase_twist).
      implicit none
      real(DP), dimension(NDIM), intent(in) :: rot
         !! Spin vector of the central body (any units)
      real(DP), dimension(NDIM, NDIM) :: E
      ! Internals
      real(DP), dimension(NDIM) :: s, n
      real(DP) :: smag

      E(:,:) = 0.0_DP
      E(1, 1) = 1.0_DP; E(2, 2) = 1.0_DP; E(3, 3) = 1.0_DP
      smag = sqrt(dot_product(rot, rot))
      if (.not. (smag > 0.0_DP)) return
      s(:) = rot(:) / smag
      n(:) = swiftest_drift_equator_node(s)
      E(1, :) = n(:)
      E(2, :) = s .cross. n
      E(3, :) = s(:)

      return
   end function shgrav_body_frame


   subroutine shgrav_tables(l_max, f1, f2, sqr, rn)
      !! author: David A. Minton
      !!
      !! Factors of the recurrences for the 4-pi normalized associated Legendre functions, the same as SHTOOLS's PlmBar uses
      !! (and so the same values to the last bit), and the factors that renormalize P(l, m+1) to the norm of P(l, m). Both
      !! depend only on the degree, so a field evaluated at many points builds them once.
      implicit none
      integer(I4B), intent(in) :: l_max
         !! Largest degree
      real(DP), dimension(:), intent(out) :: f1, f2
         !! Recurrence factors, indexed as PlmIndex(l, m) = l * (l + 1) / 2 + m + 1
      real(DP), dimension(:), intent(out) :: sqr
         !! sqr(n) = sqrt(n), for n = 1 .. 2 * l_max + 3
      real(DP), dimension(:), intent(out) :: rn
         !! Factor that takes P(l, m+1) to the norm of P(l, m), indexed as f1 (0 for m = l)
      integer(I4B) :: k, l, m

      do l = 1, size(sqr)
         sqr(l) = sqrt(real(l, DP))
      end do
      f1(:) = 0.0_DP
      f2(:) = 0.0_DP
      k = 3
      do l = 2, l_max
         k = k + 1
         f1(k) = sqr(2*l-1) * sqr(2*l+1) / real(l, DP)
         f2(k) = real(l-1, DP) * sqr(2*l+1) / sqr(2*l-3) / real(l, DP)
         do m = 1, l - 2
            k = k + 1
            f1(k) = sqr(2*l+1) * sqr(2*l-1) / sqr(l+m) / sqr(l-m)
            f2(k) = sqr(2*l+1) * sqr(l-m-1) * sqr(l+m-1) / sqr(2*l-3) / sqr(l+m) / sqr(l-m)
         end do
         k = k + 2
      end do

      do l = 0, l_max
         do m = 0, l
            k = l * (l + 1) / 2 + m + 1
            if (m == l) then
               rn(k) = 0.0_DP
            else if (m == 0) then
               rn(k) = sqrt((l + m + 1) * (l - m) / 2.0_DP)
            else
               rn(k) = sqrt((l + m + 1) * (l - m) * 1.0_DP)
            end if
         end do
      end do

      return
   end subroutine shgrav_tables


   pure subroutine shgrav_plmbar(nb, nlm, p, pd, l_max, z, u, f1, f2, sqr)
      !! author: David A. Minton
      !!
      !! The 4-pi normalized associated Legendre functions at z = cos(theta), without the Condon-Shortley phase, at nb points
      !! at once (one per SIMD lane): the algorithm of SHTOOLS's PlmBar (Holmes and Featherstone 2002, with its scaling
      !! against underflow), with the recurrence factors passed in. PlmBar keeps them in saved variables, which makes it
      !! unsafe to call from threads. Also returns P(l, m) / sin(theta) for m >= 1, from the same recurrence with one power
      !! of sin(theta) fewer, so it holds on the pole too, where the m = 1 functions over sin(theta) do not vanish. The values
      !! up to a degree do not depend on l_max, so points that need fewer degrees can share the recurrence.
      implicit none
      integer(I4B), intent(in) :: nb
         !! Number of points (at most NLANE)
      integer(I4B), intent(in) :: nlm
         !! Size of the second dimension of p and pd, at least (l_max + 1) * (l_max + 2) / 2
      real(DP), dimension(NLANE, nlm), intent(out) :: p
         !! The functions, indexed as (point, PlmIndex(l, m) = l * (l + 1) / 2 + m + 1)
      real(DP), dimension(NLANE, nlm), intent(out) :: pd
         !! The functions over sin(theta), indexed as p (0 for m = 0)
      integer(I4B), intent(in) :: l_max
         !! Largest degree
      real(DP), dimension(NLANE), intent(in) :: z, u
         !! cos(theta) and sin(theta). PlmBar takes sin(theta) as sqrt(1 - z**2), which loses digits near the poles
      real(DP), dimension(:), intent(in) :: f1, f2, sqr
         !! Recurrence factors and square roots (see shgrav_tables)
      real(DP), parameter :: scalef = 1.0e-280_DP
      real(DP) :: pmm, pmm_top
      real(DP), dimension(NLANE) :: rescalem, rescale1
      integer(I4B) :: i, k, kstart, l, m

      p(1:nb, 1) = 1.0_DP
      pd(1:nb, 1) = 0.0_DP
      if (l_max == 0) return
      do i = 1, nb
         p(i, 2) = sqr(3) * z(i)
      end do
      pd(1:nb, 2) = 0.0_DP
      k = 2
      do l = 2, l_max
         k = k + l
         do i = 1, nb
            p(i, k) = f1(k) * z(i) * p(i, k-l) - f2(k) * p(i, k-2*l+1)
            pd(i, k) = 0.0_DP
         end do
      end do

      pmm = sqr(2) * scalef
      rescalem(1:nb) = 1.0_DP / scalef
      kstart = 1
      do m = 1, l_max - 1
         do i = 1, nb
            rescale1(i) = rescalem(i)          ! sin(theta)**(m-1) / scalef
            rescalem(i) = rescalem(i) * u(i)   ! sin(theta)**m / scalef
         end do
         kstart = kstart + m + 1
         pmm = pmm * sqr(2*m+1) / sqr(2*m)
         k = kstart + m + 1
         do i = 1, nb
            p(i, kstart) = pmm
            p(i, k) = z(i) * sqr(2*m+3) * pmm
         end do
         do l = m + 2, l_max
            k = k + l
            do i = 1, nb
               p(i, k) = z(i) * f1(k) * p(i, k-l) - f2(k) * p(i, k-2*l+1)
               pd(i, k-2*l+1) = p(i, k-2*l+1) * rescale1(i)
               p(i, k-2*l+1) = p(i, k-2*l+1) * rescalem(i)
            end do
         end do
         do i = 1, nb
            pd(i, k) = p(i, k) * rescale1(i)
            p(i, k) = p(i, k) * rescalem(i)
            pd(i, k-l_max) = p(i, k-l_max) * rescale1(i)
            p(i, k-l_max) = p(i, k-l_max) * rescalem(i)
         end do
      end do
      kstart = kstart + l_max + 1
      pmm_top = pmm * sqr(2*l_max+1) / sqr(2*l_max)
      do i = 1, nb
         rescale1(i) = rescalem(i)
         rescalem(i) = rescalem(i) * u(i)
         pd(i, kstart) = pmm_top * rescale1(i)
         p(i, kstart) = pmm_top * rescalem(i)
      end do

      return
   end subroutine shgrav_plmbar


   pure subroutine shgrav_g_batch(nb, GMcb, r_0, cpc, spc, rl, c_lm, l_max, nlm, f1, f2, sqr, rn, env, lpot, p, pd, cm, &
                                  sm, g, u)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Acceleration from the spherical harmonic terms (degree 1 and up) at nb points at once (one per SIMD lane), in the
      !! central body's frame. The angles come from the position's components, cos and sin of m * phi from the angle-sum
      !! recurrence, and r_0**l / r**l from a running product, so a point costs one Legendre recurrence and no trigonometric
      !! functions. The sum at a point stops at the first degree l from which all of the terms together are below the
      !! machine epsilon times the monopole: with q = r_0 / r < 1, they are below env(l) * q**l / (1 - q) times it (see
      !! shgrav_envelope), which takes the size of the coefficients into account, so the cut is right for a body whose
      !! coefficients grow with the degree (an elongated body with r_0 its mean radius) and comes early for one with small
      !! coefficients. Inside r_0 every degree is summed. The points share the recurrence up to the largest of their degrees;
      !! a point's terms above its own degree are added as zeros, so each point gets the same sum, to the bit, as on its own.
      !! With lpot, also returns the potential energy per unit mass of the same terms, so that the acceleration is minus its
      !! gradient.
      implicit none
      integer(I4B), intent(in) :: nb
         !! Number of points (at most NLANE)
      real(DP), intent(in) :: GMcb, r_0
         !! G * mass and radius of the central body
      real(DP), intent(in) :: cpc, spc
         !! cos and sin of the central body's rotation phase
      real(DP), dimension(NLANE, NDIM), intent(in) :: rl
         !! Positions in the central body's frame
      real(DP), dimension(:, :, :), intent(in) :: c_lm
         !! Spherical harmonic coefficients
      integer(I4B), intent(in) :: l_max, nlm
         !! Largest degree, and (l_max + 1) * (l_max + 2) / 2
      real(DP), dimension(:), intent(in) :: f1, f2, sqr, rn
         !! Tables from shgrav_tables
      real(DP), dimension(:), intent(in) :: env
         !! Bounds on the terms of each degree and above, relative to the monopole (l_max; see shgrav_envelope)
      logical, intent(in) :: lpot
         !! Whether to compute the potential too
      real(DP), dimension(NLANE, nlm), intent(out) :: p, pd
         !! Work space for the Legendre functions
      real(DP), dimension(NLANE, 0:l_max), intent(out) :: cm, sm
         !! Work space for cos and sin of m * phi
      real(DP), dimension(NLANE, NDIM), intent(out) :: g
         !! Accelerations in the central body's frame
      real(DP), dimension(NLANE), intent(out) :: u
         !! Potential energies per unit mass, if lpot
      real(DP), dimension(NLANE) :: rho, r_mag, cos_theta, sin_theta, cphi, sphi, cpb, spb, z, q, r_fac
      integer(I4B), dimension(NLANE) :: l_top
      real(DP) :: plm, plm1, ccss, cssc, fac1, fac2, c, s, ql, rf
      integer(I4B) :: i, l, m, k, l_all

      g(1:nb, :) = 0.0_DP
      u(1:nb) = 0.0_DP
      do i = 1, nb
         rho(i) = sqrt(rl(i, 1)**2 + rl(i, 2)**2)
         r_mag(i) = sqrt(rho(i)**2 + rl(i, 3)**2)
         cos_theta(i) = rl(i, 3) / r_mag(i)
         sin_theta(i) = rho(i) / r_mag(i)
         if (rho(i) > 0.0_DP) then
            cphi(i) = rl(i, 1) / rho(i)
            sphi(i) = rl(i, 2) / rho(i)
         else
            cphi(i) = 1.0_DP
            sphi(i) = 0.0_DP
         end if
         q(i) = r_0 / r_mag(i)
      end do
      ! The degrees that are above the rounding of the monopole at each point
      do i = 1, nb
         l_top(i) = l_max
         if (q(i) >= 1.0_DP) cycle
         ql = 1.0_DP
         do l = 1, l_max
            ql = ql * q(i)
            if (env(l) * ql < epsilon(1.0_DP) * (1.0_DP - q(i))) then
               l_top(i) = l - 1
               exit
            end if
         end do
      end do
      l_all = maxval(l_top(1:nb))
      if (l_all == 0) return

      ! The phase of each point relative to the central body's
      do i = 1, nb
         cpb(i) = cphi(i) * cpc + sphi(i) * spc
         spb(i) = sphi(i) * cpc - cphi(i) * spc
         cm(i, 0) = 1.0_DP
         sm(i, 0) = 0.0_DP
      end do
      do m = 1, l_all
         do i = 1, nb
            cm(i, m) = cm(i, m-1) * cpb(i) - sm(i, m-1) * spb(i)
            sm(i, m) = sm(i, m-1) * cpb(i) + cm(i, m-1) * spb(i)
         end do
      end do

      ! A cos_theta too small underflows in the recurrence
      do i = 1, nb
         z(i) = cos_theta(i)
         if (abs(z(i)) < epsilon(0.0_DP)) z(i) = 0.0_DP
      end do
      call shgrav_plmbar(nb, nlm, p, pd, l_all, z, sin_theta, f1, f2, sqr)

      do i = 1, nb
         r_fac(i) = -GMcb / r_mag(i)**2
      end do
      do l = 1, l_all ! skipping the l = 0 term; It is the spherical body term
         do i = 1, nb
            r_fac(i) = r_fac(i) * q(i)  ! -GMcb * r_0**l / r_mag**(l + 2)
         end do
         do m = 0, l
            c = c_lm(m+1, l+1, 1)
            s = c_lm(m+1, l+1, 2)
            ! If c_lm is too small, skip the iteration to improve performance
            if (abs(c) < epsilon(0.0_DP) .and. abs(s) < epsilon(0.0_DP)) cycle

            k = l * (l + 1) / 2 + m + 1
            ! Two versions of the loop, so that the acceleration alone costs no more for the potential
            if (lpot) then
               do i = 1, nb
                  plm = p(i, k)
                  ccss = c * cm(i, m) + s * sm(i, m)    ! C_lm * cos(m * phi_bar) + S_lm * sin(m * phi_bar)
                  cssc = -c * sm(i, m) + s * cm(i, m)   ! - C_lm * sin(m * phi_bar) + S_lm * cos(m * phi_bar), d/dphi / m
                  if (m < l) then
                     plm1 = p(i, k+1) * rn(k)           ! p_l,m+1, renormalized to the norm of p_l,m
                  else
                     plm1 = 0.0_DP
                  end if

                  fac1 = m * pd(i, k)                   ! m * p_l,m / sin(theta), which stays finite on the pole for m = 1
                  fac2 = plm * (l + m + 1) * sin_theta(i) + plm1 * cos_theta(i)

                  ! Zero beyond the point's own degrees
                  rf = merge(r_fac(i), 0.0_DP, l <= l_top(i))
                  g(i, 1) = g(i, 1) + rf * (cssc * fac1 * sphi(i) + ccss * (fac2 - fac1) * cphi(i))
                  g(i, 2) = g(i, 2) + rf * (-cssc * fac1 * cphi(i) + ccss * (fac2 - fac1) * sphi(i))
                  g(i, 3) = g(i, 3) + rf * ccss * (plm * (l + m + 1) * cos_theta(i) - plm1 * sin_theta(i))
                  ! The potential over r_mag
                  u(i) = u(i) + rf * plm * ccss
               end do
            else
               do i = 1, nb
                  plm = p(i, k)
                  ccss = c * cm(i, m) + s * sm(i, m)    ! C_lm * cos(m * phi_bar) + S_lm * sin(m * phi_bar)
                  cssc = -c * sm(i, m) + s * cm(i, m)   ! - C_lm * sin(m * phi_bar) + S_lm * cos(m * phi_bar), d/dphi / m
                  if (m < l) then
                     plm1 = p(i, k+1) * rn(k)           ! p_l,m+1, renormalized to the norm of p_l,m
                  else
                     plm1 = 0.0_DP
                  end if

                  fac1 = m * pd(i, k)                   ! m * p_l,m / sin(theta), which stays finite on the pole for m = 1
                  fac2 = plm * (l + m + 1) * sin_theta(i) + plm1 * cos_theta(i)

                  ! Zero beyond the point's own degrees
                  rf = merge(r_fac(i), 0.0_DP, l <= l_top(i))
                  g(i, 1) = g(i, 1) + rf * (cssc * fac1 * sphi(i) + ccss * (fac2 - fac1) * cphi(i))
                  g(i, 2) = g(i, 2) + rf * (-cssc * fac1 * cphi(i) + ccss * (fac2 - fac1) * sphi(i))
                  g(i, 3) = g(i, 3) + rf * ccss * (plm * (l + m + 1) * cos_theta(i) - plm1 * sin_theta(i))
               end do
            end if
         end do
      end do
      if (lpot) then
         do i = 1, nb
            u(i) = u(i) * r_mag(i)  ! -GMcb * r_0**l / r_mag**(l + 1) * p_l,m * (C_lm cos + S_lm sin)
         end do
      end if

      return
   end subroutine shgrav_g_batch


   pure subroutine shgrav_envelope(c_lm, l_max, env)
      !! author: David A. Minton
      !!
      !! Bounds on the acceleration of the terms of each degree and above, relative to the monopole's GMcb / r**2, for
      !! q = r_0 / r < 1: the degree l terms are at most (2l + 1) sqrt(l + 1) sigma_l q**l times it, where sigma_l is the
      !! root sum of squares of their coefficients. With 4-pi normalization the squares of the harmonics of a degree sum to
      !! 2l + 1 everywhere, which bounds the potential of the terms by sqrt(2l + 1) sigma_l q**l GMcb / r, and their
      !! gradient's radial part by (l + 1) and its other part by sqrt(l (l + 1)) times that over r. env(l) is the largest of
      !! these factors from degree l up, so that the terms from degree l up are below env(l) * q**l / (1 - q) times the
      !! monopole, however the sizes of the coefficients vary with the degree (the odd terms of a symmetric body vanish).
      implicit none
      real(DP), dimension(:,:,:), intent(in) :: c_lm
         !! Spherical harmonic coefficients
      integer(I4B), intent(in) :: l_max
         !! Largest degree
      real(DP), dimension(:), intent(out) :: env
         !! The bounds (l_max)
      integer(I4B) :: l

      do l = 1, l_max
         env(l) = (2 * l + 1) * sqrt((l + 1) * (sum(c_lm(1:l+1, l+1, 1)**2) + sum(c_lm(1:l+1, l+1, 2)**2)))
      end do
      do l = l_max - 1, 1, -1
         env(l) = max(env(l), env(l + 1))
      end do

      return
   end subroutine shgrav_envelope


   module subroutine shgrav_acc_points(GMcb, r_0, phase, rot, c_lm, r, acc, lmask, pot)
      !! author: David A. Minton
      !!
      !! Acceleration from the spherical harmonic terms (degree 1 and up) of the central body's field at a set of points.
      !! The frame and the rotation phase are set up once for all of the points, and the recurrence tables once for every
      !! field of the same or a lower degree. The points are taken NLANE at a time, one per SIMD lane, and the batches are
      !! spread over the OpenMP threads when there are enough of them. With one thread, as for the few points of a small
      !! system, it enters no parallel region, whose team costs as much as the field at a point or two, and it keeps its
      !! work space between calls unless it is called from within a parallel region. With pot, also returns the potential
      !! energy per unit mass of the same terms, from the same recurrence, so that the acceleration is minus its gradient
      !! (as for shgrav_pot_one, but with the same degrees as the acceleration).
      use omp_tuning, only: omp_tuning_nthreads
      !$ use omp_lib, only: omp_in_parallel
      implicit none
      real(DP), intent(in) :: GMcb, r_0
         !! G * mass and radius of the central body
      real(DP), intent(in) :: phase
         !! Rotation phase of the central body (radians)
      real(DP), dimension(:), intent(in) :: rot
         !! Spin vector of the central body, which sets its pole (zero: the pole is the z axis)
      real(DP), dimension(:,:,:), intent(in) :: c_lm
         !! Spherical harmonic coefficients
      real(DP), dimension(:,:), intent(in) :: r
         !! Positions relative to the central body (NDIM, n)
      real(DP), dimension(:,:), intent(inout) :: acc
         !! Accelerations (NDIM, n); left alone at masked points
      logical, dimension(:), intent(in), optional :: lmask
         !! The points to compute (default: all)
      real(DP), dimension(:), intent(inout), optional :: pot
         !! Potential energies per unit mass of the degree 1 and up terms (n); left alone at masked points
      ! Internals
      integer(I4B) :: j, n, na, nbatch, l_max, nlm, nth
      real(DP) :: cpc, spc
      real(DP), dimension(NDIM, NDIM) :: E
      integer(I4B), dimension(:), allocatable :: idx
      real(DP), dimension(:,:), allocatable :: p, pd, cm, sm
      type(shgrav_table), pointer :: tab
      ! The work space of the serial path, kept between calls
      integer(I4B), dimension(:), allocatable, save :: idx_saved
      real(DP), dimension(:,:), allocatable, save :: p_saved, pd_saved, cm_saved, sm_saved
      logical :: lsaved
      real(DP), dimension(size(c_lm, 2) - 1) :: env

      n = size(r, 2)
      if (n == 0) return
      l_max = size(c_lm, 2) - 1
      nlm = (l_max + 1) * (l_max + 2) / 2
      call shgrav_envelope(c_lm, l_max, env)
      lsaved = .true.
      !$ lsaved = .not. omp_in_parallel()
      if (lsaved) then
         if (allocated(idx_saved)) then
            if (size(idx_saved) < n) deallocate(idx_saved)
         end if
         if (.not. allocated(idx_saved)) allocate(idx_saved(n))
         call index_points(idx_saved, na)
      else
         allocate(idx(n))
         call index_points(idx, na)
      end if
      if (na == 0) return
      tab => shgrav_table_for(l_max)
      cpc = cos(phase)
      spc = sin(phase)
      E = shgrav_body_frame(rot(1:NDIM))
      nbatch = (na + NLANE - 1) / NLANE

      nth = 1
      !$ nth = omp_tuning_nthreads(int(na, I8B) * int(nlm, I8B))
      if (nth > 1) then
         ! nth > 1 only outside a parallel region, so the index is the saved one
         !$omp parallel num_threads(nth) default(shared) private(p, pd, cm, sm)
         ! Work space for each thread, set up once
         allocate(p(NLANE, nlm), pd(NLANE, nlm), cm(NLANE, 0:l_max), sm(NLANE, 0:l_max))
         call batches(idx_saved, p, pd, cm, sm)
         deallocate(p, pd, cm, sm)
         !$omp end parallel
      else if (lsaved) then
         if (allocated(p_saved)) then
            if (size(p_saved, 2) /= nlm) deallocate(p_saved, pd_saved, cm_saved, sm_saved)
         end if
         if (.not. allocated(p_saved)) allocate(p_saved(NLANE, nlm), pd_saved(NLANE, nlm), cm_saved(NLANE, 0:l_max), &
                                                sm_saved(NLANE, 0:l_max))
         call batches(idx_saved, p_saved, pd_saved, cm_saved, sm_saved)
      else
         allocate(p(NLANE, nlm), pd(NLANE, nlm), cm(NLANE, 0:l_max), sm(NLANE, 0:l_max))
         call batches(idx, p, pd, cm, sm)
      end if

      return

   contains

      subroutine index_points(ix, nx)
         !! author: David A. Minton
         !!
         !! The indices of the points to compute
         integer(I4B), dimension(:), intent(out) :: ix !! Their indices, in the first nx elements
         integer(I4B),               intent(out) :: nx !! Their number

         nx = 0
         do j = 1, n
            if (present(lmask)) then
               if (.not. lmask(j)) cycle
            end if
            nx = nx + 1
            ix(nx) = j
         end do
      end subroutine index_points

      subroutine batches(ix, pw, pdw, cmw, smw)
         !! author: David A. Minton
         !!
         !! The field at the points, NLANE at a time, the batches spread over the threads of an enclosing parallel region
         integer(I4B), dimension(:),               intent(in)    :: ix  !! Indices of the points
         real(DP),     dimension(NLANE, nlm),      intent(inout) :: pw, pdw !! Work space for the Legendre functions
         real(DP),     dimension(NLANE, 0:l_max),  intent(inout) :: cmw, smw !! Work space for the longitude terms
         integer(I4B) :: i, k, ib, nb
         real(DP), dimension(NLANE, NDIM) :: rl, g
         real(DP), dimension(NLANE) :: u

         !$omp do schedule(static)
         do ib = 1, nbatch
            nb = min(NLANE, na - (ib - 1) * NLANE)
            do i = 1, nb
               k = ix((ib - 1) * NLANE + i)
               rl(i, :) = E(:, 1) * r(1, k) + E(:, 2) * r(2, k) + E(:, 3) * r(3, k)
            end do
            call shgrav_g_batch(nb, GMcb, r_0, cpc, spc, rl, c_lm, l_max, nlm, tab%f1, tab%f2, tab%sqr, tab%rn, env, &
                                present(pot), pw, pdw, cmw, smw, g, u)
            do i = 1, nb
               k = ix((ib - 1) * NLANE + i)
               ! Back to the reference frame with the transpose of E
               acc(1:NDIM, k) = E(1, :) * g(i, 1) + E(2, :) * g(i, 2) + E(3, :) * g(i, 3)
            end do
            if (present(pot)) then
               do i = 1, nb
                  pot(ix((ib - 1) * NLANE + i)) = u(i)
               end do
            end if
         end do
         !$omp end do
      end subroutine batches

   end subroutine shgrav_acc_points


   module subroutine shgrav_g_acc_one(GMcb, r_0, phi_cb, rh, c_lm, g_sph, GMpl, aoblcb, rot)
      !! author: Kaustub P. Anand
      !!
      !! Calculate the acceleration terms for one pair of bodies given c_lm, theta, phi, r. The coefficients are in the
      !! central body's frame (see shgrav_body_frame), whose pole is the spin axis rot; without rot the pole is the z axis.
      !! A set of points in one field goes through shgrav_acc_points, which sets up the tables once.
      implicit none
      ! Arguments
      real(DP), intent(in) :: GMcb
         !! GMass of the central body
      real(DP), intent(in) :: r_0
         !! radius of the central body
      real(DP), intent(in) :: phi_cb
         !! rotation phase angle of the central body
      real(DP), intent(in), dimension(:) :: rh
         !! distance vector of body
      real(DP), intent(in), dimension(:, :, :) :: c_lm
         !! Spherical Harmonic coefficients
      real(DP), intent(out), dimension(NDIM) :: g_sph
         !! acceleration vector
      real(DP), intent(in),  optional :: GMpl
         !! Mass of input body if it is not a test particle
      real(DP), dimension(:), intent(inout), optional :: aoblcb
         !! Barycentric acceleration of central body (only for massive input bodies)
      real(DP), dimension(:), intent(in), optional :: rot
         !! Spin vector of the central body, which sets its pole
      ! Internals
      real(DP), dimension(NDIM, 1) :: r1, g1
      real(DP), dimension(NDIM) :: pole

      r1(:, 1) = rh(1:NDIM)
      pole(:) = 0.0_DP
      if (present(rot)) pole(:) = rot(1:NDIM)
      call shgrav_acc_points(GMcb, r_0, phi_cb, pole, c_lm, r1, g1)
      g_sph(:) = g1(:, 1)

      if (present(GMpl) .and. present(aoblcb)) then
         aoblcb(:) = aoblcb(:) - GMpl * g_sph(:) / GMcb
      end if

      return
   end subroutine shgrav_g_acc_one


   module subroutine shgrav_acc(body, nbody_system, t)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Calculate the acceleration terms for bodies given c_lm values for the central body (see shgrav_acc_points)
      implicit none
      ! Arguments
      class(swiftest_body), intent(inout) :: body
         !! Swiftest body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      real(DP),             intent(in)    :: t
         !! Time of the accelerations, which sets the central body's rotation phase
      ! Internals
      integer(I4B) :: i, n
      real(DP) :: phase
      real(DP), dimension(NDIM) :: axis

      associate(cb => nbody_system%cb)
         cb%aobl(:) = 0.0_DP
         n = body%nbody
         if (n == 0) return
         ! Test particles take the axis of the massive bodies' kick at time t, if there was one (see swiftest_obl_cb_rot_at)
         select type(body)
         class is (swiftest_tp)
            call cb%field_frame(t, cb%rot_at(t), cb%rotphase_at(t), axis, phase)
         class default
            call cb%field_frame(t, cb%rot, cb%rotphase_at(t), axis, phase)
         end select
         if (nbody_system%ishape_gravity > 0) then
            ! The central body's shape gives its gravity near it
            call swiftest_shape_cb_field(nbody_system, phase, axis, body%rh(:, 1:n), body%aobl(:, 1:n), body%lmask(1:n))
         else
            call shgrav_acc_points(cb%Gmass, cb%radius, phase * DEG2RAD, axis, cb%c_lm, body%rh(:, 1:n), &
                                   body%aobl(:, 1:n), body%lmask(1:n))
         end if

         ! The reaction on the central body, summed in body order so that it does not depend on the threads
         select type(body)
         class is (swiftest_pl)
            do i = 1, n
               if (body%lmask(i)) cb%aobl(:) = cb%aobl(:) - body%Gmass(i) * body%aobl(:, i) / cb%Gmass
            end do
         end select
      end associate
      return
   end subroutine shgrav_acc

end submodule s_shgrav_accel
