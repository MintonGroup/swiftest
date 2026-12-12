! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_migration
   !! author: David A. Minton
   !!
   !! Encounters of a sub-embryo with single planetesimals, from which LIPAD finds the planetesimal-driven migration of
   !! sub-embryos (Levison, Duncan & Thommes 2012, Section 2.2.1). The sub-embryo is on a circular orbit of radius a_pl in
   !! the reference plane, at longitude zero, and the planetesimal is on a Kepler orbit of semimajor axis a, eccentricity e,
   !! and inclination i with random phases. Units are those of the caller with G times the mass of the central body set to
   !! one, so speeds are in units of sqrt(GM / length) and times in units of sqrt(length**3 / GM).
   !!
   !! Adapted from LIPAD routines migr_ovrlap, migr_lifetime, migr_get_den, migr_get_4v_solns, and migr_encntr (swift_lipadBC.f),
   !! which descend from the Opik-type encounter codes of Levison and collaborators. The density of a planetesimal on its
   !! orbit is Equation 1 of Nesvorny et al. (2004).
   !!
   !! References:
   !!
   !!    Nesvorny, D., Bottke, W.F., Levison, H.F., Dones, L., 2004. Recent origin of the solar system dust bands.
   !!       AJ 127, 1768.
   implicit none

   integer(I4B), parameter :: NTRY_ENTRY = 20
      !! Points drawn on the encounter sphere to estimate the flux of one planetesimal into it (LIPAD's NTRY)
   real(DP),     parameter :: ALPHA_HP = 25.0_DP
      !! Coefficient of the Henon & Petit encounter radius (LIPAD's ALPHAHP)
   real(DP),     parameter :: FAC_AMAX = 1.2_DP
      !! The Henon & Petit encounter radius is at most FAC_AMAX times the sub-embryo's semimajor axis (LIPAD's FACAMAX)

contains

   pure module function lipad_kernel_migr_overlap(apl, mpl, nhill, a, e) result(loverlap)
      !! author: David A. Minton
      !!
      !! .true. if a planetesimal's orbit can bring it near the sub-embryo: its radial excursion crosses the sub-embryo's
      !! circular orbit, or misses it by less than nhill / 1.1 Hill radii.
      !!
      !! Adapted from LIPAD routine migr_ovrlap.
      implicit none
      real(DP), intent(in) :: apl
         !! Semimajor axis of the sub-embryo
      real(DP), intent(in) :: mpl
         !! Mass of the sub-embryo in units of the central body's
      real(DP), intent(in) :: nhill
         !! Encounter radius in Hill radii (LIPAD's ArnldK)
      real(DP), intent(in) :: a, e
         !! Semimajor axis and eccentricity of the planetesimal
      logical              :: loverlap
         !! .true. if the planetesimal can meet the sub-embryo
      real(DP) :: rmin, rmax, hill

      rmin = a * (1.0_DP - e)
      rmax = a * (1.0_DP + e)
      hill = apl * (mpl / 3.0_DP)**THIRD
      if ((rmin <= apl) .and. (rmax >= apl)) then
         loverlap = .true.
      else if ((a > apl) .and. ((rmin - apl) < nhill * hill / 1.1_DP)) then
         loverlap = .true.
      else if ((a < apl) .and. ((apl - rmax) < nhill * hill / 1.1_DP)) then
         loverlap = .true.
      else
         loverlap = .false.
      end if

      return
   end function lipad_kernel_migr_overlap


   pure module function lipad_kernel_migr_density(a, e, inc, po, z) result(den)
      !! author: David A. Minton
      !!
      !! Mean spatial density (per unit volume, normalized to one body) of a body on a Kepler orbit with random node,
      !! argument of pericenter, and mean anomaly, at cylindrical radius po and height z (Nesvorny et al. 2004, Eq. 1).
      !! Zero where the orbit cannot reach. A body with no eccentricity or no inclination has zero density everywhere, as in
      !! LIPAD.
      !!
      !! Adapted from LIPAD routine migr_get_den.
      implicit none
      real(DP), intent(in) :: a, e, inc
         !! Semimajor axis, eccentricity, and inclination
      real(DP), intent(in) :: po, z
         !! Cylindrical radius and height of the point
      real(DP)             :: den
         !! Density at the point
      real(DP) :: r2, r, cos2b, p1, p2, p3

      r2 = po**2 + z**2
      r = sqrt(r2)
      cos2b = po**2 / r2
      p1 = 2 * PI**3 * a**2 * r
      p2 = e * e - (r / a - 1.0_DP)**2
      p3 = cos2b - cos(inc)**2
      if ((p2 > 0.0_DP) .and. (p3 > 0.0_DP)) then
         den = 1.0_DP / (p1 * sqrt(p2 * p3))
      else
         den = 0.0_DP
      end if

      return
   end function lipad_kernel_migr_density


   pure module subroutine lipad_kernel_migr_velocities(a, e, inc, xc, yc, zc, vx, vy, vz, lbad)
      !! author: David A. Minton
      !!
      !! The four velocities with which a body on a Kepler orbit of elements (a, e, inc) can pass through the point
      !! (xc, yc, zc): the two signs of the radial velocity times the two signs of the vertical velocity. The central body's
      !! G times mass is one.
      !!
      !! Adapted from LIPAD routine migr_get_4v_solns (C. Agnor, 2005), which clips the cosine of the eccentric anomaly to
      !! [-1, 1] where the point lies just outside the orbit's radial range.
      implicit none
      real(DP),               intent(in)  :: a, e, inc
         !! Semimajor axis, eccentricity, and inclination
      real(DP),               intent(in)  :: xc, yc, zc
         !! Heliocentric position of the point
      real(DP), dimension(4), intent(out) :: vx, vy, vz
         !! The four velocities
      logical,                intent(out) :: lbad
         !! .true. if there is no solution
      real(DP) :: h2, hz2, hz, poc2, rc, v2, cosu, rv, b, c, disc, d

      vx(:) = 0.0_DP
      vy(:) = 0.0_DP
      vz(:) = 0.0_DP
      lbad = .true.

      ! Angular momentum and its z component
      h2 = a * (1.0_DP - e * e)
      hz2 = h2 * cos(inc)**2
      hz = sqrt(hz2)

      poc2 = xc**2 + yc**2
      rc = sqrt(poc2 + zc**2)
      v2 = (2 * a - rc) / (a * rc)

      if (e <= 0.0_DP) return
      cosu = max(-1.0_DP, min(1.0_DP, (1.0_DP - rc / a) / e))
      rv = e * sqrt(a * (1.0_DP - cosu * cosu))

      b = -2 * zc * rv
      c = zc * zc * v2 + hz2 - h2
      disc = b * b - 4 * c * rc * rc
      if (disc < -1.0e11_DP) then
         return
      else if (disc < 0.0_DP) then
         d = 0.0_DP
      else
         d = sqrt(disc)
      end if

      vz(1) = (-b + d) / (2 * rc * rc)
      vz(2) = (-b - d) / (2 * rc * rc)
      vz(3) = ( b + d) / (2 * rc * rc)
      vz(4) = ( b - d) / (2 * rc * rc)
      vx(1:2) = (xc * ( rv - zc * vz(1:2)) - yc * hz) / poc2
      vy(1:2) = (yc * ( rv - zc * vz(1:2)) + xc * hz) / poc2
      vx(3:4) = (xc * (-rv - zc * vz(3:4)) - yc * hz) / poc2
      vy(3:4) = (yc * (-rv - zc * vz(3:4)) + xc * hz) / poc2
      lbad = .false.

      return
   end subroutine lipad_kernel_migr_velocities


   pure module subroutine lipad_kernel_migr_entry(a, e, inc, apl, ruse, u, prob, x, v)
      !! author: David A. Minton
      !!
      !! Rate at which a planetesimal enters the sphere of radius ruse about the sub-embryo, and a state with which it enters.
      !!
      !! The part of the sphere the planetesimal's orbit can reach is bounded in heliocentric distance by its perihelion and
      !! aphelion and in height by its inclination. NTRY_ENTRY points are drawn on that part, and at each the planetesimal's
      !! density (lipad_kernel_migr_density) and its four possible velocities (lipad_kernel_migr_velocities) give the inward
      !! flux through the sphere, with each velocity counted a quarter. The mean flux times the area sampled is the rate. The
      !! entry state is then drawn among the inward velocities in proportion to their flux.
      !!
      !! Adapted from LIPAD routine migr_lifetime.
      implicit none
      real(DP),                  intent(in)  :: a, e, inc
         !! Semimajor axis, eccentricity, and inclination of the planetesimal
      real(DP),                  intent(in)  :: apl
         !! Radius of the sub-embryo's circular orbit, which is at (apl, 0, 0)
      real(DP),                  intent(in)  :: ruse
         !! Radius of the encounter sphere
      real(DP), dimension(:),    intent(in)  :: u
         !! LIPAD_MIGR_NDEV uniform deviates in (0, 1)
      real(DP),                  intent(out) :: prob
         !! Rate of entry into the sphere (zero if the planetesimal cannot enter)
      real(DP), dimension(NDIM), intent(out) :: x, v
         !! Heliocentric position and velocity of the planetesimal as it enters the sphere
      ! Internals
      integer(I4B), parameter :: NMAX = 4 * NTRY_ENTRY
      real(DP), dimension(NDIM, NMAX) :: xk, vk
      real(DP), dimension(0:NMAX) :: sumf
      real(DP), dimension(4) :: vx4, vy4, vz4
      real(DP) :: vc, tani, cosi, bpomin, bpomax, bpoave, bzmax, cphi, phimin, phimax, cthetamin, cross
      real(DP) :: phi, zh, rh, poh, cpsi, xh, yh, den, xr, yr, zr, rr, vdotr, rannum
      integer(I4B) :: itry, iv, ic, ict, i, ipick
      logical :: lbad

      prob = 0.0_DP
      x(:) = 0.0_DP
      v(:) = 0.0_DP
      vc = sqrt(1.0_DP / apl)

      ! Limits of the part of the sphere the orbit can reach, and its area
      tani = tan(inc)
      cosi = cos(inc)
      bpomin = max(a * (1.0_DP - e) * cosi - apl, -ruse)
      bpomax = min(a * (1.0_DP + e) - apl, ruse)
      bpoave = 0.5_DP * (bpomax + bpomin)
      bzmax = min(abs((bpoave + apl) * tani), ruse)
      cphi = (bpomax**2 + 2 * apl * bpomax - ruse**2) / (2 * apl * ruse)
      phimin = acos(max(-1.0_DP, min(1.0_DP, cphi)))
      cphi = (bpomin**2 + 2 * apl * bpomin - ruse**2) / (2 * apl * ruse)
      phimax = acos(max(-1.0_DP, min(1.0_DP, cphi)))
      cthetamin = bzmax / ruse
      cross = 4 * ruse**2 * cthetamin * (phimax - phimin)

      ic = 0
      ict = 0
      sumf(0) = 0.0_DP
      do itry = 1, NTRY_ENTRY
         phi = phimin + u(3 * itry - 2) * (phimax - phimin)
         if (u(3 * itry - 1) < 0.5_DP) phi = -phi
         zh = bzmax * (2 * u(3 * itry) - 1.0_DP)

         rh = sqrt(apl**2 + ruse**2 + 2 * apl * ruse * cos(phi))
         poh = sqrt(max(rh**2 - zh**2, 0.0_DP))
         if (poh <= 0.0_DP) cycle
         cpsi = max(-1.0_DP, min(1.0_DP, (poh**2 + apl**2 - ruse**2 + zh**2) / (2 * poh * apl)))
         xh = poh * cpsi
         yh = sqrt(max(poh**2 - xh**2, 0.0_DP))
         if (phi < 0.0_DP) yh = -yh

         den = lipad_kernel_migr_density(a, e, inc, poh, zh)
         if (den <= 0.0_DP) cycle
         call lipad_kernel_migr_velocities(a, e, inc, xh, yh, zh, vx4, vy4, vz4, lbad)
         if (lbad) cycle
         ic = ic + 1
         xr = xh - apl
         yr = yh
         zr = zh
         rr = sqrt(xr**2 + yr**2 + zr**2)
         do iv = 1, 4
            vdotr = xr * vx4(iv) + yr * (vy4(iv) - vc) + zr * vz4(iv)
            if (vdotr < 0.0_DP) then
               ict = ict + 1
               xk(:, ict) = [xh, yh, zh]
               vk(:, ict) = [vx4(iv), vy4(iv), vz4(iv)]
               sumf(ict) = sumf(ict - 1) - den * (vdotr / rr) / 4
            end if
         end do
      end do

      if ((ic == 0) .or. (ict == 0)) return
      if (sumf(ict) <= 0.0_DP) return
      prob = sumf(ict) / NTRY_ENTRY * cross

      ! The entry state, in proportion to the flux
      rannum = u(3 * NTRY_ENTRY + 1) * sumf(ict)
      ipick = ict
      do i = 1, ict
         if ((rannum > sumf(i - 1)) .and. (rannum <= sumf(i))) then
            ipick = i
            exit
         end if
      end do
      x(:) = xk(:, ipick)
      v(:) = vk(:, ipick)

      return
   end subroutine lipad_kernel_migr_entry


   pure module function lipad_kernel_migr_hp_radius(apl, mpl, a) result(rhp)
      !! author: David A. Minton
      !!
      !! Distance from the sub-embryo at which an encounter with a body of semimajor axis a is over, following Henon & Petit
      !! (1986): \( r_{HP} = a_{pl} \mu^{1/3} \sqrt{\eta_0^2 + h^2} \), with \( h = |a - a_{pl}| / (a_{pl} \mu^{1/3}) \) and
      !! \( \eta_0 = \alpha / h^2 \), at most FAC_AMAX a_pl. Bodies close to the sub-embryo's orbit drift past it slowly and
      !! need a larger sphere.
      !!
      !! Adapted from LIPAD routines migr_encntr and migr_integrate.
      implicit none
      real(DP), intent(in) :: apl
         !! Semimajor axis of the sub-embryo
      real(DP), intent(in) :: mpl
         !! Mass of the sub-embryo in units of the central body's
      real(DP), intent(in) :: a
         !! Semimajor axis of the planetesimal
      real(DP)             :: rhp
         !! Encounter radius
      real(DP) :: muthird, h, eta0

      muthird = mpl**THIRD
      h = abs(a - apl) / (apl * muthird)
      if (h <= 0.0_DP) then
         rhp = FAC_AMAX * apl
         return
      end if
      eta0 = ALPHA_HP / h**2
      rhp = min(apl * muthird * sqrt(eta0**2 + h**2), FAC_AMAX * apl)

      return
   end function lipad_kernel_migr_hp_radius

end submodule s_lipad_kernels_migration
