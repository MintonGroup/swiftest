! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_threebody
   !! author: David A. Minton
   !!
   !! Numerical integration of a three-body problem (a central body and two bodies), used where LIPAD resolves single
   !! encounters directly: the slow encounters of viscous stirring (LIPAD routine vs_encounter) and the encounters of a
   !! sub-embryo with single planetesimals that drive its migration (LIPAD routine migr_integrate). LIPAD integrates them
   !! with SyMBA; here a Bulirsch-Stoer integrator is used.
   implicit none

   integer(I4B), parameter :: BS_KMAX = 8
      !! Number of rows of the Bulirsch-Stoer extrapolation table (substep sequence 2, 4, ..., 2 * BS_KMAX)
   integer(I4B), parameter :: BS_NSTEP_MAX = 100000
      !! Most Bulirsch-Stoer steps in one call
   real(DP),     parameter :: BS_RTOL = 1.0e-12_DP
      !! Relative tolerance of the Bulirsch-Stoer integrator, per step

contains

   pure module subroutine lipad_kernel_integrate_three_body(GMcb, Gm0, Gm1, rcontact, x0, w0, x1, w1, tspan, lbad, &
                                                            hguess, lcontact)
      !! author: David A. Minton
      !!
      !! Integrates two bodies and a central body over tspan with a Bulirsch-Stoer integrator (modified midpoint steps,
      !! polynomial extrapolation in the square of the substep), in heliocentric coordinates. The state is the first body's
      !! position and velocity and the second body's relative to it, so that the error control resolves the encounter.
      !! Steps are limited to a quarter of the time the bodies take to cover their separation, so that a close approach is
      !! not stepped over. lbad is set if the bodies come within rcontact of each other or the integration fails.
      !!
      !! A caller that integrates one encounter in several pieces passes hguess, the step size to try first, and gets back
      !! the step size to try next, so that each piece does not start again from a small step.
      implicit none
      ! Arguments
      real(DP),                  intent(in)    :: GMcb, Gm0, Gm1
         !! G * mass of the central body and of the two bodies
      real(DP),                  intent(in)    :: rcontact
         !! Separation at which the bodies touch
      real(DP), dimension(NDIM), intent(inout) :: x0, w0, x1, w1
         !! Heliocentric positions and velocities of the two bodies
      real(DP),                  intent(in)    :: tspan
         !! Time to integrate over
      logical,                   intent(out)   :: lbad
         !! .true. if the bodies collided or the integration failed
      real(DP), optional,        intent(inout) :: hguess
         !! Step size to try first (used if positive); on return, the step size to try next
      logical,  optional,        intent(out)   :: lcontact
         !! .true. if the bodies came within rcontact of each other
      ! Internals
      real(DP), dimension(4 * NDIM) :: y, ynew
      real(DP) :: t, hstep, hmax, hnext, dmag, wmag
      integer(I4B) :: nstep
      logical :: lok

      lbad = .true.
      if (present(lcontact)) lcontact = .false.
      y(:) = [x0(:), w0(:), x1(:) - x0(:), w1(:) - w0(:)]
      dmag = norm2(y(7:9))
      wmag = norm2(y(10:12))
      if (dmag <= rcontact) then
         if (present(lcontact)) lcontact = .true.
         return
      end if
      t = 0.0_DP
      hstep = 0.05_DP * tspan
      if (wmag > 0.0_DP) hstep = min(hstep, 0.05_DP * dmag / wmag)
      if (present(hguess)) then
         if (hguess > 0.0_DP) hstep = hguess
      end if
      do nstep = 1, BS_NSTEP_MAX
         if (t >= tspan) exit
         hmax = tspan - t
         if (wmag > 0.0_DP) hmax = min(hmax, 0.25_DP * dmag / wmag)
         hstep = min(hstep, hmax)
         call bs_step(GMcb, Gm0, Gm1, y, hstep, ynew, lok, hnext)
         if (lok) then
            if (hstep >= tspan - t) then
               t = tspan
            else
               t = t + hstep
            end if
            y(:) = ynew(:)
            dmag = norm2(y(7:9))
            wmag = norm2(y(10:12))
            if (dmag <= rcontact) then
               if (present(lcontact)) lcontact = .true.
               return
            end if
         end if
         hstep = hnext
         if (hstep <= 1.0e-14_DP * tspan) return
      end do
      if (t < tspan) return
      if (present(hguess)) hguess = hstep

      x0(:) = y(1:3)
      w0(:) = y(4:6)
      x1(:) = y(1:3) + y(7:9)
      w1(:) = y(4:6) + y(10:12)
      lbad = .false.

      return
   end subroutine lipad_kernel_integrate_three_body


   pure subroutine bs_step(GMcb, Gm0, Gm1, y, hstep, ynew, lok, hnext)
      !! author: David A. Minton
      !!
      !! One Bulirsch-Stoer step of length hstep, with substep sequence 2, 4, ..., 2 * BS_KMAX. The error is measured for
      !! each of the four vectors of the state relative to its own size. Returns lok = .false. and a smaller step if the
      !! extrapolation does not converge.
      implicit none
      real(DP),                       intent(in)  :: GMcb, Gm0, Gm1
         !! G * mass of the central body and of the two bodies
      real(DP), dimension(4 * NDIM),  intent(in)  :: y
         !! State (x0, v0, d, w) at the start of the step
      real(DP),                       intent(in)  :: hstep
         !! Length of the step
      real(DP), dimension(4 * NDIM),  intent(out) :: ynew
         !! State at the end of the step (y unchanged if the step fails)
      logical,                        intent(out) :: lok
         !! .true. if the extrapolation converged
      real(DP),                       intent(out) :: hnext
         !! Step size to try next
      real(DP), dimension(4 * NDIM, BS_KMAX, BS_KMAX) :: tab
      real(DP), dimension(4) :: scale
      real(DP) :: err, ratio, omega, fac
      integer(I4B) :: k, jj, g

      ! Scales of the four vectors: positions by their size, the relative velocity by the larger of its size and the
      ! orbital frequency times the separation
      omega = sqrt(GMcb / norm2(y(1:3))**3)
      scale(1) = norm2(y(1:3))
      scale(2) = norm2(y(4:6))
      scale(3) = norm2(y(7:9))
      scale(4) = max(norm2(y(10:12)), omega * scale(3))
      err = huge(1.0_DP)

      do k = 1, BS_KMAX
         call modified_midpoint(GMcb, Gm0, Gm1, y, hstep, 2 * k, tab(:, k, 1))
         do jj = 2, k
            ratio = (real(k, DP) / real(k - jj + 1, DP))**2
            tab(:, k, jj) = tab(:, k, jj - 1) + (tab(:, k, jj - 1) - tab(:, k - 1, jj - 1)) / (ratio - 1.0_DP)
         end do
         if (k < 3) cycle
         err = 0.0_DP
         do g = 1, 4
            err = max(err, norm2(tab(3 * g - 2:3 * g, k, k) - tab(3 * g - 2:3 * g, k, k - 1)) / (BS_RTOL * scale(g)))
         end do
         if (err <= 1.0_DP) then
            ynew(:) = tab(:, k, k)
            lok = .true.
            if (err > 0.0_DP) then
               fac = 0.94_DP * (0.65_DP / err)**(1.0_DP / (2 * k - 1))
            else
               fac = 4.0_DP
            end if
            ! Converging late means the step is too long for the table
            if (k == BS_KMAX) fac = min(fac, 0.9_DP)
            hnext = hstep * min(max(fac, 0.2_DP), 4.0_DP)
            return
         end if
      end do

      ynew(:) = y(:)
      lok = .false.
      fac = 0.94_DP * (0.65_DP / err)**(1.0_DP / (2 * BS_KMAX - 1))
      hnext = hstep * min(max(fac, 0.1_DP), 0.5_DP)

      return
   end subroutine bs_step


   pure subroutine modified_midpoint(GMcb, Gm0, Gm1, y, hstep, nsub, yout)
      !! author: David A. Minton
      !!
      !! Gragg's modified midpoint method over hstep with nsub substeps
      implicit none
      real(DP),                      intent(in)  :: GMcb, Gm0, Gm1
         !! G * mass of the central body and of the two bodies
      real(DP), dimension(4 * NDIM), intent(in)  :: y
         !! State (x0, v0, d, w) at the start of the step
      real(DP),                      intent(in)  :: hstep
         !! Length of the step
      integer(I4B),                  intent(in)  :: nsub
         !! Number of substeps
      real(DP), dimension(4 * NDIM), intent(out) :: yout
         !! State at the end of the step
      real(DP), dimension(4 * NDIM) :: zm, zn, swap
      real(DP) :: h
      integer(I4B) :: m

      h = hstep / nsub
      zm(:) = y(:)
      zn(:) = y(:) + h * three_body_rates(GMcb, Gm0, Gm1, y)
      do m = 2, nsub
         swap(:) = zm(:) + 2 * h * three_body_rates(GMcb, Gm0, Gm1, zn)
         zm(:) = zn(:)
         zn(:) = swap(:)
      end do
      yout(:) = 0.5_DP * (zm(:) + zn(:) + h * three_body_rates(GMcb, Gm0, Gm1, zn))

      return
   end subroutine modified_midpoint


   pure function three_body_rates(GMcb, Gm0, Gm1, y) result(dydt)
      !! author: David A. Minton
      !!
      !! Time derivative of the state (x0, v0, d, w), with d and w the position and velocity of body 1 relative to body 0, in
      !! heliocentric coordinates:
      !! \( \ddot{x}_0 = -G(M + m_0) x_0 / |x_0|^3 + G m_1 (d / |d|^3 - x_1 / |x_1|^3) \),
      !! \( \ddot{d} = -GM (x_1 / |x_1|^3 - x_0 / |x_0|^3) - G(m_0 + m_1) d / |d|^3 \)
      implicit none
      real(DP),                      intent(in) :: GMcb, Gm0, Gm1
         !! G * mass of the central body and of the two bodies
      real(DP), dimension(4 * NDIM), intent(in) :: y
         !! State (x0, v0, d, w)
      real(DP), dimension(4 * NDIM)             :: dydt
         !! Time derivative of the state
      real(DP), dimension(NDIM) :: x0, x1, d, g0, g1, gd

      x0(:) = y(1:3)
      d(:) = y(7:9)
      x1(:) = x0(:) + d(:)
      g0(:) = x0(:) / norm2(x0)**3
      g1(:) = x1(:) / norm2(x1)**3
      gd(:) = d(:) / norm2(d)**3
      dydt(1:3) = y(4:6)
      dydt(4:6) = -(GMcb + Gm0) * g0(:) + Gm1 * (gd(:) - g1(:))
      dydt(7:9) = y(10:12)
      dydt(10:12) = -GMcb * (g1(:) - g0(:)) - (Gm0 + Gm1) * gd(:)

      return
   end function three_body_rates

end submodule s_lipad_kernels_threebody
