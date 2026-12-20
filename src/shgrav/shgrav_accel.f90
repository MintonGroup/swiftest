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

contains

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
      smag = norm2(rot)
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


   pure subroutine shgrav_plmbar(p, pd, l_max, z, u, f1, f2, sqr)
      !! author: David A. Minton
      !!
      !! The 4-pi normalized associated Legendre functions at z = cos(theta), without the Condon-Shortley phase: the
      !! algorithm of SHTOOLS's PlmBar (Holmes and Featherstone 2002, with its scaling against underflow), with the
      !! recurrence factors passed in. PlmBar keeps them in saved variables, which makes it unsafe to call from threads.
      !! Also returns P(l, m) / sin(theta) for m >= 1, from the same recurrence with one power of sin(theta) fewer, so it
      !! holds on the pole too, where the m = 1 functions over sin(theta) do not vanish.
      implicit none
      real(DP), dimension(:), intent(out) :: p
         !! The functions, indexed as PlmIndex(l, m) = l * (l + 1) / 2 + m + 1
      real(DP), dimension(:), intent(out) :: pd
         !! The functions over sin(theta), indexed as p (0 for m = 0)
      integer(I4B), intent(in) :: l_max
         !! Largest degree
      real(DP), intent(in) :: z, u
         !! cos(theta) and sin(theta). PlmBar takes sin(theta) as sqrt(1 - z**2), which loses digits near the poles
      real(DP), dimension(:), intent(in) :: f1, f2, sqr
         !! Recurrence factors and square roots (see shgrav_tables)
      real(DP), parameter :: scalef = 1.0e-280_DP
      real(DP) :: pmm, rescalem, rescale1
      integer(I4B) :: k, kstart, l, m

      p(1) = 1.0_DP
      pd(1) = 0.0_DP
      if (l_max == 0) return
      p(2) = sqr(3) * z
      pd(2) = 0.0_DP
      k = 2
      do l = 2, l_max
         k = k + l
         p(k) = f1(k) * z * p(k-l) - f2(k) * p(k-2*l+1)
         pd(k) = 0.0_DP
      end do

      pmm = sqr(2) * scalef
      rescalem = 1.0_DP / scalef
      kstart = 1
      do m = 1, l_max - 1
         rescale1 = rescalem          ! sin(theta)**(m-1) / scalef
         rescalem = rescalem * u      ! sin(theta)**m / scalef
         kstart = kstart + m + 1
         pmm = pmm * sqr(2*m+1) / sqr(2*m)
         p(kstart) = pmm
         k = kstart + m + 1
         p(k) = z * sqr(2*m+3) * pmm
         do l = m + 2, l_max
            k = k + l
            p(k) = z * f1(k) * p(k-l) - f2(k) * p(k-2*l+1)
            pd(k-2*l+1) = p(k-2*l+1) * rescale1
            p(k-2*l+1) = p(k-2*l+1) * rescalem
         end do
         pd(k) = p(k) * rescale1
         p(k) = p(k) * rescalem
         pd(k-l_max) = p(k-l_max) * rescale1
         p(k-l_max) = p(k-l_max) * rescalem
      end do
      rescale1 = rescalem
      rescalem = rescalem * u
      kstart = kstart + l_max + 1
      pd(kstart) = pmm * sqr(2*l_max+1) / sqr(2*l_max) * rescale1
      p(kstart) = pmm * sqr(2*l_max+1) / sqr(2*l_max) * rescalem

      return
   end subroutine shgrav_plmbar


   pure subroutine shgrav_g_body(GMcb, r_0, cpc, spc, rl, c_lm, l_max, f1, f2, sqr, rn, g)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Acceleration from the spherical harmonic terms (degree 1 and up) at one point, in the central body's frame. The
      !! angles come from the position's components, cos and sin of m * phi from the angle-sum recurrence, and r_0**l / r**l
      !! from a running product, so a point costs one Legendre recurrence and no trigonometric functions.
      implicit none
      real(DP), intent(in) :: GMcb, r_0
         !! G * mass and radius of the central body
      real(DP), intent(in) :: cpc, spc
         !! cos and sin of the central body's rotation phase
      real(DP), dimension(NDIM), intent(in) :: rl
         !! Position in the central body's frame
      real(DP), dimension(:, :, :), intent(in) :: c_lm
         !! Spherical harmonic coefficients
      integer(I4B), intent(in) :: l_max
         !! Largest degree
      real(DP), dimension(:), intent(in) :: f1, f2, sqr, rn
         !! Tables from shgrav_tables
      real(DP), dimension(NDIM), intent(out) :: g
         !! Acceleration in the central body's frame
      real(DP), dimension((l_max + 1) * (l_max + 2) / 2) :: p, pd
      real(DP), dimension(0:l_max) :: cm, sm
      real(DP) :: rho, r_mag, cos_theta, sin_theta, cphi, sphi, cpb, spb, z
      real(DP) :: plm, plm1, ccss, cssc, fac1, fac2, r_fac, q, c, s
      integer(I4B) :: l, m, k

      g(:) = 0.0_DP
      rho = sqrt(rl(1)**2 + rl(2)**2)
      r_mag = sqrt(rho**2 + rl(3)**2)
      cos_theta = rl(3) / r_mag
      sin_theta = rho / r_mag
      if (rho > 0.0_DP) then
         cphi = rl(1) / rho
         sphi = rl(2) / rho
      else
         cphi = 1.0_DP
         sphi = 0.0_DP
      end if
      ! The phase of the point relative to the central body's
      cpb = cphi * cpc + sphi * spc
      spb = sphi * cpc - cphi * spc
      cm(0) = 1.0_DP
      sm(0) = 0.0_DP
      do m = 1, l_max
         cm(m) = cm(m-1) * cpb - sm(m-1) * spb
         sm(m) = sm(m-1) * cpb + cm(m-1) * spb
      end do

      ! A cos_theta too small underflows in the recurrence
      z = cos_theta
      if (abs(z) < epsilon(0.0_DP)) z = 0.0_DP
      call shgrav_plmbar(p, pd, l_max, z, sin_theta, f1, f2, sqr)

      q = r_0 / r_mag
      r_fac = -GMcb / r_mag**2
      do l = 1, l_max ! skipping the l = 0 term; It is the spherical body term
         r_fac = r_fac * q  ! -GMcb * r_0**l / r_mag**(l + 2)
         do m = 0, l
            c = c_lm(m+1, l+1, 1)
            s = c_lm(m+1, l+1, 2)
            ! If c_lm is too small, skip the iteration to improve performance
            if (abs(c) < epsilon(0.0_DP) .and. abs(s) < epsilon(0.0_DP)) cycle

            k = l * (l + 1) / 2 + m + 1
            plm = p(k)
            ccss = c * cm(m) + s * sm(m)    ! C_lm * cos(m * phi_bar) + S_lm * sin(m * phi_bar)
            cssc = -c * sm(m) + s * cm(m)   ! - C_lm * sin(m * phi_bar) + S_lm * cos(m * phi_bar), the phi derivative / m
            if (m < l) then
               plm1 = p(k+1) * rn(k)        ! p_l,m+1, renormalized to the norm of p_l,m
            else
               plm1 = 0.0_DP
            end if

            fac1 = m * pd(k)                ! m * p_l,m / sin(theta), which stays finite on the pole for m = 1
            fac2 = plm * (l + m + 1) * sin_theta + plm1 * cos_theta

            g(1) = g(1) + r_fac * (cssc * fac1 * sphi + ccss * (fac2 - fac1) * cphi)
            g(2) = g(2) + r_fac * (-cssc * fac1 * cphi + ccss * (fac2 - fac1) * sphi)
            g(3) = g(3) + r_fac * ccss * (plm * (l + m + 1) * cos_theta - plm1 * sin_theta)
         end do
      end do

      return
   end subroutine shgrav_g_body


   module subroutine shgrav_g_acc_one(GMcb, r_0, phi_cb, rh, c_lm, g_sph, GMpl, aoblcb, rot)
      !! author: Kaustub P. Anand
      !!
      !! Calculate the acceleration terms for one pair of bodies given c_lm, theta, phi, r. The coefficients are in the
      !! central body's frame (see shgrav_body_frame), whose pole is the spin axis rot; without rot the pole is the z axis.
      !! Many points in one field go through shgrav_acc, which builds the tables once.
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
      real(DP), dimension(NDIM, NDIM) :: E
      real(DP), dimension(NDIM) :: rl
      real(DP), dimension(:), allocatable :: f1, f2, sqr, rn
      integer(I4B) :: l_max, n

      l_max = size(c_lm, 2) - 1
      n = (l_max + 1) * (l_max + 2) / 2
      allocate(f1(n), f2(n), rn(n), sqr(2 * l_max + 3))
      call shgrav_tables(l_max, f1, f2, sqr, rn)
      if (present(rot)) then
         E = shgrav_body_frame(rot)
         rl(:) = matmul(E, rh(1:NDIM))
      else
         rl(:) = rh(1:NDIM)
      end if
      call shgrav_g_body(GMcb, r_0, cos(phi_cb), sin(phi_cb), rl, c_lm, l_max, f1, f2, sqr, rn, g_sph)
      ! Back to the reference frame
      if (present(rot)) g_sph(:) = matmul(transpose(E), g_sph(:))

      if (present(GMpl) .and. present(aoblcb)) then
         aoblcb(:) = aoblcb(:) - GMpl * g_sph(:) / GMcb
      end if

      return
   end subroutine shgrav_g_acc_one


   module subroutine shgrav_acc(body, nbody_system, t)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Calculate the acceleration terms for bodies given c_lm values for the central body. The tables, the frame and the
      !! rotation phase are set up once for all the bodies, and the bodies are spread over the OpenMP threads.
      use omp_tuning, only: omp_tuning_nthreads
      implicit none
      ! Arguments
      class(swiftest_body), intent(inout) :: body
         !! Swiftest body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      real(DP),             intent(in)    :: t
         !! Time of the accelerations, which sets the central body's rotation phase
      ! Internals
      integer(I4B) :: i, n, l_max, nlm
      real(DP) :: phase, cpc, spc, GMcb, r_0
      real(DP), dimension(NDIM, NDIM) :: E, Et
      real(DP), dimension(:), allocatable :: f1, f2, sqr, rn
      real(DP), dimension(:,:,:), allocatable :: c_lm

      associate(cb => nbody_system%cb)
         cb%aobl(:) = 0.0_DP
         n = body%nbody
         if (n == 0) return
         phase = cb%rotphase_at(t) * DEG2RAD
         cpc = cos(phase)
         spc = sin(phase)
         GMcb = cb%Gmass
         r_0 = cb%radius
         E = shgrav_body_frame(cb%rot)
         Et = transpose(E)
         l_max = size(cb%c_lm, 2) - 1
         nlm = (l_max + 1) * (l_max + 2) / 2
         allocate(f1(nlm), f2(nlm), rn(nlm), sqr(2 * l_max + 3))
         call shgrav_tables(l_max, f1, f2, sqr, rn)
         c_lm = cb%c_lm
         call field_acc(n, body%rh, body%lmask, body%aobl)

         ! The reaction on the central body, summed in body order so that it does not depend on the threads
         select type(body)
         class is (swiftest_pl)
            do i = 1, n
               if (body%lmask(i)) cb%aobl(:) = cb%aobl(:) - body%Gmass(i) * body%aobl(:, i) / GMcb
            end do
         end select
      end associate
      return

   contains

      subroutine field_acc(n, rh, lmask, aobl)
         !! The field's acceleration at each unmasked body, over the OpenMP threads when there are enough of them
         implicit none
         integer(I4B), intent(in) :: n
            !! Number of bodies
         real(DP), dimension(:,:), intent(in) :: rh
            !! Positions relative to the central body
         logical, dimension(:), intent(in) :: lmask
            !! The bodies to compute
         real(DP), dimension(:,:), intent(inout) :: aobl
            !! Accelerations
         integer(I4B) :: j, nth
         real(DP), dimension(NDIM) :: rl, g

         nth = 1
         !$ nth = omp_tuning_nthreads(int(count(lmask(1:n)), I8B) * int(nlm, I8B))
         !$omp parallel do num_threads(nth) default(private) schedule(static) if(nth > 1) &
         !$omp shared(n, rh, lmask, aobl, E, Et, GMcb, r_0, cpc, spc, c_lm, l_max, f1, f2, sqr, rn)
         do j = 1, n
            if (.not. lmask(j)) cycle
            rl(:) = matmul(E, rh(:, j))
            call shgrav_g_body(GMcb, r_0, cpc, spc, rl, c_lm, l_max, f1, f2, sqr, rn, g)
            aobl(:, j) = matmul(Et, g)
         end do
         !$omp end parallel do

         return
      end subroutine field_acc

   end subroutine shgrav_acc

end submodule s_shgrav_accel
