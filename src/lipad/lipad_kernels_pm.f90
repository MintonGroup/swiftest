! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_pm
   !! author: David A. Minton
   !!
   !! The particle-mesh (PM) method with which LIPAD adds the radial self-gravity of the tracer disk (Levison, Duncan &
   !! Thommes 2012, Section 2.2; Levison, Thommes & Duncan 2010). It is the method of Miller (1978) in the formalism of
   !! Binney & Tremaine (1987, Section 2.8): in the coordinates \( u = \ln r \) and \( \phi \), the reduced potential
   !! \( V = e^{u/2} \Phi \) is a convolution of the reduced surface density \( S = e^{3u/2} \Sigma \) with a Green's
   !! function that depends only on the differences in u and in \( \phi \). The disk is taken to be axisymmetric, so the
   !! Green's function is summed over azimuth and the convolution is one-dimensional, over annuli evenly spaced in u.
   !!
   !! The mass of a body is shared between the two annuli whose centers bracket it (LIPAD's fill_mbin_pm), and the reduced
   !! potential at the annulus centers is interpolated with a cubic Hermite (Catmull-Rom) spline (LIPAD's getpo_pm). Units
   !! are those of the caller, with masses given as G times the mass.
   !!
   !! Adapted from LIPAD routines grid_init, fill_mbin_pm, and getpo_pm (swift_lipadBC.f). LIPAD reads its Green's function
   !! from a file made by a separate program that is not among its sources; here it is computed from Equations 19 to 22 of
   !! Levison, Duncan & Thommes (2012).
   !!
   !! References:
   !!
   !!    Binney, J., Tremaine, S., 1987. Galactic Dynamics. Princeton University Press.
   !!
   !!    Levison, H.F., Thommes, E., Duncan, M.J., 2010. Modeling the formation of giant planet cores. I. Evaluating key
   !!       processes. AJ 139, 1297-1314.
   !!
   !!    Miller, R.H., 1978. On the stability of a disk galaxy. ApJ 223, 811-823.
   implicit none

contains

   pure module subroutine lipad_kernel_pm_green(du, nphi, gt)
      !! author: David A. Minton
      !!
      !! Green's function of the axisymmetric PM convolution: gt(k) is the reduced potential, per unit reduced mass, at the
      !! center of an annulus k annuli away from a ring of unit reduced mass, with G = 1. For each pair of cells of the
      !! (u, phi) grid it is \( -1 / \sqrt{2 (\cosh \Delta u - \cos \Delta\phi)} \), except for a cell on itself, where it is
      !! the mean of the point kernel over the cell, \( -2 [\sinh^{-1}(\Delta\phi/\Delta u)/\Delta\phi +
      !! \sinh^{-1}(\Delta u/\Delta\phi)/\Delta u] \); the cells of a ring are summed and weighted by \( \Delta\phi / 2\pi \)
      !! (Levison, Duncan & Thommes 2012, Equations 19 to 22).
      implicit none
      ! Arguments
      real(DP),                  intent(in)  :: du
         !! Width of the annuli in u = ln r
      integer(I4B),              intent(in)  :: nphi
         !! Number of cells around a ring
      real(DP), dimension(0:),   intent(out) :: gt
         !! Green's function at separations of 0, 1, 2, ... annuli
      ! Internals
      integer(I4B) :: k, m
      real(DP) :: dphi, ch, s

      dphi = TWOPI / nphi
      do k = 0, ubound(gt, 1)
         ch = cosh(k * du)
         s = 0.0_DP
         do m = 0, nphi - 1
            if ((k == 0) .and. (m == 0)) then
               s = s - 2 * (asinh(dphi / du) / dphi + asinh(du / dphi) / du)
            else
               s = s - 1.0_DP / sqrt(2 * (ch - cos(m * dphi)))
            end if
         end do
         gt(k) = s / nphi
      end do

      return
   end subroutine lipad_kernel_pm_green


   pure module subroutine lipad_kernel_pm_weights(u, uin, du, ucent, iul, iuu, fm, lin)
      !! author: David A. Minton
      !!
      !! How a body at u shares its mass between the annuli iul and iuu = iul + 1 whose centers bracket it: a fraction fm goes
      !! to iuu and the rest to iul. Within 40% of the way from one center to the next the body goes wholly to the nearer
      !! annulus; between, the fraction rises as a smooth step. Past the first or last center the body goes wholly to that
      !! annulus. An index outside 1..n gets no mass.
      !!
      !! Adapted from LIPAD routine fill_mbin_pm (swift_lipadBC.f).
      implicit none
      ! Arguments
      real(DP),                intent(in)  :: u
         !! ln r of the body
      real(DP),                intent(in)  :: uin, du
         !! ln r of the inner edge of the grid, and the width of the annuli in ln r
      real(DP), dimension(0:), intent(in)  :: ucent
         !! ln r of the annulus centers, 0 to n + 1 (the two outside the grid extrapolated)
      integer(I4B),            intent(out) :: iul, iuu
         !! The two annuli the mass goes to
      real(DP),                intent(out) :: fm
         !! Fraction of the mass that goes to iuu
      logical,                 intent(out) :: lin
         !! .false. if the body is off the grid and gets no annulus
      ! Internals
      integer(I4B) :: iu, n
      real(DP) :: delul, fx

      n = ubound(ucent, 1) - 1
      iul = 0
      iuu = 0
      fm = 0.0_DP
      ! As in LIPAD, int() truncates toward zero, so a body just inside the inner edge still falls in the first annulus
      iu = int((u - uin) / du) + 1
      lin = (iu > 0) .and. (iu <= n)
      if (.not. lin) return

      if (u <= ucent(iu)) then
         iul = iu - 1
         iuu = iu
         delul = (u - ucent(iu - 1)) / (ucent(iu) - ucent(iu - 1))
      else
         iul = iu
         iuu = iu + 1
         delul = (u - ucent(iu)) / (ucent(iu + 1) - ucent(iu))
      end if

      if ((delul > 0.6_DP) .or. (iul < 1)) then
         fm = 1.0_DP
      else if ((delul < 0.4_DP) .or. (iuu > n)) then
         fm = 0.0_DP
      else
         fx = (delul - 0.4_DP) / 0.2_DP
         fm = 3 * fx**2 - 2 * fx**3
      end if

      return
   end subroutine lipad_kernel_pm_weights


   pure module subroutine lipad_kernel_pm_stencil(u, uin, du, ucent, iu1, delu, lin)
      !! author: David A. Minton
      !!
      !! The four annulus centers iu1 to iu1 + 3 of the spline through the reduced potential at u, and the fraction delu of
      !! the way from center iu1 + 1 to center iu1 + 2. Indices outside 1..n stand for the nearest annulus of the grid.
      !!
      !! Adapted from LIPAD routine getpo_pm (swift_lipadBC.f).
      implicit none
      ! Arguments
      real(DP),                intent(in)  :: u
         !! ln r of the point
      real(DP),                intent(in)  :: uin, du
         !! ln r of the inner edge of the grid, and the width of the annuli in ln r
      real(DP), dimension(0:), intent(in)  :: ucent
         !! ln r of the annulus centers, 0 to n + 1
      integer(I4B),            intent(out) :: iu1
         !! First annulus of the stencil
      real(DP),                intent(out) :: delu
         !! Position between the middle two centers of the stencil, from 0 to 1
      logical,                 intent(out) :: lin
         !! .false. if the point is off the grid, where LIPAD takes the potential to be zero
      ! Internals
      integer(I4B) :: iu, n

      n = ubound(ucent, 1) - 1
      iu1 = 0
      delu = 0.0_DP
      iu = int((u - uin) / du) + 1
      lin = (iu >= 1) .and. (iu <= n)
      if (.not. lin) return

      if (u <= ucent(iu)) then
         iu1 = iu - 2
         delu = (u - ucent(iu - 1)) / (ucent(iu) - ucent(iu - 1))
      else
         iu1 = iu - 1
         delu = (u - ucent(iu)) / (ucent(iu + 1) - ucent(iu))
      end if

      return
   end subroutine lipad_kernel_pm_stencil


   pure module function lipad_kernel_pm_interp(y, delu) result(p)
      !! author: David A. Minton
      !!
      !! Cubic Hermite interpolation between y(1) and y(2), with the tangents of a Catmull-Rom spline (LIPAD's getpo_pm with
      !! zero bias and tension).
      implicit none
      ! Arguments
      real(DP), dimension(0:3), intent(in) :: y
         !! Values at four consecutive, evenly spaced points
      real(DP),                 intent(in) :: delu
         !! Position between the middle two, from 0 to 1
      ! Result
      real(DP)                             :: p
         !! Interpolated value
      ! Internals
      real(DP) :: h0, h1, d2, d3

      h0 = (y(1) - y(0)) / 2 + (y(2) - y(1)) / 2
      h1 = (y(2) - y(1)) / 2 + (y(3) - y(2)) / 2
      d2 = delu * delu
      d3 = d2 * delu
      p = (2 * d3 - 3 * d2 + 1) * y(1) + (d3 - 2 * d2 + delu) * h0 + (d3 - d2) * h1 + (-2 * d3 + 3 * d2) * y(2)

      return
   end function lipad_kernel_pm_interp


   pure module subroutine lipad_kernel_pm_grid(uin, du, ucent, po, scale, sqrpoi)
      !! author: David A. Minton
      !!
      !! The annulus centers of a PM grid of n annuli evenly spaced in u = ln r, and the factor that turns G times the mass 
      !! in an annulus into its reduced mass (Levison, Duncan & Thommes 2012, Equation 23).
      !!
      !! Adapted from LIPAD routine grid_init (swift_lipadBC.f).
      implicit none
      ! Arguments
      real(DP),                intent(in)  :: uin, du
         !! ln r of the inner edge of the grid, and the width of the annuli in ln r
      real(DP), dimension(0:), intent(out) :: ucent
         !! ln r of the annulus centers, 0 to n + 1 (the two outside the grid extrapolated)
      real(DP), dimension(:),  intent(out) :: po, scale, sqrpoi
         !! Radius of the annulus centers, reduced mass per unit G * mass, and 1 / sqrt(po)
      ! Internals
      integer(I4B) :: i, n
      real(DP) :: r1, r2

      n = size(po)
      do i = 1, n
         ucent(i) = uin + (i - 0.5_DP) * du
         po(i) = exp(ucent(i))
         sqrpoi(i) = 1.0_DP / sqrt(po(i))
         r1 = exp(uin + du * (i - 1))
         r2 = exp(uin + du * i)
         scale(i) = 2 * po(i)**1.5_DP * du / (r2**2 - r1**2)
      end do
      ucent(0) = 2 * ucent(1) - ucent(2)
      ucent(n + 1) = 2 * ucent(n) - ucent(n - 1)

      return
   end subroutine lipad_kernel_pm_grid


   pure module subroutine lipad_kernel_pm_deposit(sgn, Gm, u, uin, du, ucent, scale, mb)
      !! author: David A. Minton
      !!
      !! Adds (sgn = 1) or removes (sgn = -1) the reduced mass of a body at u to the annuli (LIPAD's fill_mbin_pm).
      implicit none
      ! Arguments
      real(DP),                intent(in)    :: sgn, Gm, u
         !! Sign, G * mass, and ln r of the body
      real(DP),                intent(in)    :: uin, du
         !! ln r of the inner edge of the grid, and the width of the annuli in ln r
      real(DP), dimension(0:), intent(in)    :: ucent
         !! ln r of the annulus centers, 0 to n + 1
      real(DP), dimension(:),  intent(in)    :: scale
         !! Reduced mass per unit G * mass of each annulus
      real(DP), dimension(:),  intent(inout) :: mb
         !! Reduced mass of each annulus
      ! Internals
      integer(I4B) :: iul, iuu, n
      real(DP) :: fm
      logical :: lin

      n = size(mb)
      call lipad_kernel_pm_weights(u, uin, du, ucent, iul, iuu, fm, lin)
      if (.not. lin) return
      if (iuu <= n) mb(iuu) = mb(iuu) + sgn * scale(iuu) * Gm * fm
      if (iul >= 1) mb(iul) = mb(iul) + sgn * scale(iul) * Gm * (1.0_DP - fm)

      return
   end subroutine lipad_kernel_pm_deposit


   pure module subroutine lipad_kernel_pm_potential(gt, sqrpoi, mb, pot)
      !! author: David A. Minton
      !!
      !! Potential at the annulus centers of the reduced masses mb: the convolution of LIPAD's getpo_pm.
      implicit none
      ! Arguments
      real(DP), dimension(0:), intent(in)  :: gt
         !! Green's function at separations of 0 to n - 1 annuli
      real(DP), dimension(:),  intent(in)  :: sqrpoi
         !! 1 / sqrt(r) at the annulus centers
      real(DP), dimension(:),  intent(in)  :: mb
         !! Reduced mass of each annulus
      real(DP), dimension(:),  intent(out) :: pot
         !! Potential at the annulus centers
      ! Internals
      integer(I4B) :: l, lp, lo, hi, n

      n = size(mb)
      pot(1:n) = 0.0_DP
      lo = n + 1
      hi = 0
      do lp = 1, n
         if (mb(lp) /= 0.0_DP) then
            lo = min(lo, lp)
            hi = max(hi, lp)
         end if
      end do
      if (hi < lo) return
      do l = 1, n
         do lp = lo, hi
            pot(l) = pot(l) + gt(abs(l - lp)) * mb(lp)
         end do
         pot(l) = pot(l) * sqrpoi(l)
      end do

      return
   end subroutine lipad_kernel_pm_potential


   pure module function lipad_kernel_pm_radial_accel(x, y, Gm, u0, uin, du, ucent, scale, sqrpoi, gt, pot) result(ar)
      !! author: David A. Minton
      !!
      !! Radial acceleration at (x, y) from the centered difference of the potential, interpolated from its values pot at the
      !! annulus centers, at r / 1.01 and 1.01 r (LIPAD's getar_pm). With Gm > 0, a body of G * mass Gm at u0 = ln r that is 
      !! in pot is first taken out of the annuli and put at each of the two radii in turn, as LIPAD's pm_kick does for a 
      !! tracer, so that its own mass enters both potentials of the difference alike. The caller checks that r lies between 
      !! the first and last annulus centers, outside which LIPAD applies no force.
      implicit none
      ! Arguments
      real(DP),                intent(in) :: x, y
         !! Position in the plane
      real(DP),                intent(in) :: Gm, u0
         !! G * mass and ln r of the body itself, if it is in pot (else Gm = 0)
      real(DP),                intent(in) :: uin, du
         !! ln r of the inner edge of the grid, and the width of the annuli in ln r
      real(DP), dimension(0:), intent(in) :: ucent
         !! ln r of the annulus centers, 0 to n + 1
      real(DP), dimension(:),  intent(in) :: scale, sqrpoi
         !! Reduced mass per unit G * mass, and 1 / sqrt(r), at the annulus centers
      real(DP), dimension(0:), intent(in) :: gt
         !! Green's function at separations of 0 to n - 1 annuli
      real(DP), dimension(:),  intent(in) :: pot
         !! Potential at the annulus centers
      ! Result
      real(DP)                            :: ar
         !! Radial acceleration (negative inward)
      ! Internals
      real(DP) :: po1, po2, pot1, pot2

      po1 = sqrt((x / PM_DELTAPO)**2 + (y / PM_DELTAPO)**2)
      pot1 = pm_shifted_potential(log(po1), Gm, u0, uin, du, ucent, scale, sqrpoi, gt, pot)
      po2 = sqrt((x * PM_DELTAPO)**2 + (y * PM_DELTAPO)**2)
      pot2 = pm_shifted_potential(log(po2), Gm, u0, uin, du, ucent, scale, sqrpoi, gt, pot)
      ar = -(pot2 - pot1) / (po2 - po1)

      return
   end function lipad_kernel_pm_radial_accel


   pure function pm_shifted_potential(u, Gm, u0, uin, du, ucent, scale, sqrpoi, gt, pot) result(p)
      !! author: David A. Minton
      !!
      !! Potential at u, interpolated from its values at the annulus centers, after a body of G * mass Gm (if Gm > 0) has
      !! been moved from u0 to u: LIPAD's getpo_pm between two calls of fill_mbin_pm
      implicit none
      real(DP),                intent(in) :: u, Gm, u0, uin, du
         !! ln r of the evaluation point; G * mass and ln r of the body (Gm = 0 for none); ln r of the inner edge of the
         !! grid and the width of the annuli in ln r
      real(DP), dimension(0:), intent(in) :: ucent
         !! ln r of the annulus centers, 0 to n + 1
      real(DP), dimension(:),  intent(in) :: scale, sqrpoi
         !! Reduced mass per unit G * mass, and 1 / sqrt(r), at the annulus centers
      real(DP), dimension(0:), intent(in) :: gt
         !! Green's function at separations of 0 to n - 1 annuli
      real(DP), dimension(:),  intent(in) :: pot
         !! Potential at the annulus centers
      real(DP)                            :: p
         !! Interpolated potential at u (0 if u is outside the grid)
      integer(I4B) :: iu1, j, l, c, nc, n
      integer(I4B), dimension(4) :: lc
      real(DP), dimension(4) :: dmc
      real(DP), dimension(0:3) :: yv
      real(DP) :: delu
      logical :: lin

      n = size(pot)
      p = 0.0_DP
      call lipad_kernel_pm_stencil(u, uin, du, ucent, iu1, delu, lin)
      if (.not. lin) return
      nc = 0
      if (Gm > 0.0_DP) then
         call pm_mass_change(-1.0_DP, Gm, u0, uin, du, ucent, scale, nc, lc, dmc)
         call pm_mass_change(1.0_DP, Gm, u, uin, du, ucent, scale, nc, lc, dmc)
      end if
      do j = 0, 3
         ! LIPAD gives a point of the stencil off the grid the value at the nearest annulus
         l = min(max(iu1 + j, 1), n)
         yv(j) = pot(l)
         do c = 1, nc
            yv(j) = yv(j) + sqrpoi(l) * gt(abs(l - lc(c))) * dmc(c)
         end do
      end do
      p = lipad_kernel_pm_interp(yv, delu)

      return
   end function pm_shifted_potential


   pure subroutine pm_mass_change(sgn, Gm, u, uin, du, ucent, scale, nc, lc, dmc)
      !! author: David A. Minton
      !!
      !! Appends to a short list the changes in the reduced masses of the annuli when a body at u is added or removed
      implicit none
      real(DP),                   intent(in)    :: sgn, Gm, u, uin, du
         !! +1 to add the body or -1 to remove it; its G * mass and ln r; ln r of the inner edge of the grid and the width
         !! of the annuli in ln r
      real(DP), dimension(0:),    intent(in)    :: ucent
         !! ln r of the annulus centers, 0 to n + 1
      real(DP), dimension(:),     intent(in)    :: scale
         !! Reduced mass per unit G * mass at the annulus centers
      integer(I4B),               intent(inout) :: nc
         !! Number of entries in the list
      integer(I4B), dimension(:), intent(inout) :: lc
         !! Annulus of each entry
      real(DP),     dimension(:), intent(inout) :: dmc
         !! Change in the reduced mass of the annulus of each entry
      integer(I4B) :: iul, iuu
      real(DP) :: fm
      logical :: lin

      call lipad_kernel_pm_weights(u, uin, du, ucent, iul, iuu, fm, lin)
      if (.not. lin) return
      if (iuu <= size(scale)) then
         nc = nc + 1
         lc(nc) = iuu
         dmc(nc) = sgn * scale(iuu) * Gm * fm
      end if
      if (iul >= 1) then
         nc = nc + 1
         lc(nc) = iul
         dmc(nc) = sgn * scale(iul) * Gm * (1.0_DP - fm)
      end if

      return
   end subroutine pm_mass_change

end submodule s_lipad_kernels_pm
