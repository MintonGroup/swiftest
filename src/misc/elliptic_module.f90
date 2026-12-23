! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module elliptic
   !! author: David A. Minton
   !!
   !! Elliptic integrals and Jacobi elliptic functions, written from the formulas of the NIST Digital Library of
   !! Mathematical Functions (DLMF): Carlson's symmetric integrals R_F, R_J and R_C by the duplication algorithm
   !! (DLMF 19.36(i); Carlson 1995, Numer. Algorithms 10, 13), Legendre's F and Pi through them (DLMF 19.25.5, 19.25.14),
   !! and the Jacobi functions by the descending Landen (arithmetic-geometric mean) scheme (DLMF 22.20(ii)).
   !!
   !! Every routine takes the parameter m = k^2 together with its complement mc = 1 - m, so that callers that know mc
   !! to full relative precision near m = 1 do not lose it to the subtraction.
   use globals
   implicit none
   private
   public :: elliptic_rf, elliptic_rj, elliptic_k, elliptic_f_reduced, elliptic_pi_reduced, elliptic_pi_complete, &
             elliptic_jacobi

   real(DP), parameter :: RTOL = epsilon(1.0_DP) !! Relative tolerance of the duplication algorithms

contains

   pure elemental function elliptic_rc1(e) result(rc)
      !! author: David A. Minton
      !!
      !! R_C(1, 1 + e) for e > -1 (DLMF 19.2.17 and 19.2.19), the only form of R_C that R_J needs.
      implicit none
      real(DP), intent(in) :: e  !! Offset e > -1 of the second argument from 1
      real(DP)             :: rc !! R_C(1, 1 + e)
      real(DP) :: s

      if (abs(e) < 1.0e-3_DP) then
         ! Series 1 - e/3 + e^2/5 - e^3/7 + ..., truncated well below the double-precision rounding level
         rc = 1.0_DP + e * (-1.0_DP / 3 + e * (1.0_DP / 5 + e * (-1.0_DP / 7 + e * (1.0_DP / 9 + e * (-1.0_DP / 11)))))
      else if (e > 0.0_DP) then
         s = sqrt(e)
         rc = atan(s) / s
      else
         s = sqrt(-e)
         rc = atanh(s) / s
      end if
   end function elliptic_rc1


   pure elemental function elliptic_rf(x, y, z) result(rf)
      !! author: David A. Minton
      !!
      !! Carlson's symmetric integral of the first kind R_F(x, y, z) for nonnegative arguments, at most one of them zero
      !! (DLMF 19.36.1).
      implicit none
      real(DP), intent(in) :: x, y, z !! Arguments x, y, z >= 0, at most one of them zero
      real(DP)             :: rf      !! R_F(x, y, z)
      real(DP) :: xm, ym, zm, am, a0, q, lam, sx, sy, sz, fac, dx, dy, dz, e2, e3
      integer(I4B) :: it

      xm = x; ym = y; zm = z
      a0 = (x + y + z) / 3
      am = a0
      q = (3 * RTOL)**(-1.0_DP / 6) * max(abs(a0 - x), abs(a0 - y), abs(a0 - z))
      fac = 1.0_DP
      do it = 1, 100
         if (fac * q < abs(am)) exit
         sx = sqrt(xm); sy = sqrt(ym); sz = sqrt(zm)
         lam = sx * sy + sy * sz + sz * sx
         xm = (xm + lam) / 4; ym = (ym + lam) / 4; zm = (zm + lam) / 4
         am = (am + lam) / 4
         fac = fac / 4
      end do
      dx = (a0 - x) * fac / am
      dy = (a0 - y) * fac / am
      dz = -dx - dy
      e2 = dx * dy - dz**2
      e3 = dx * dy * dz
      rf = (1.0_DP - e2 / 10 + e3 / 14 + e2**2 / 24 - 3 * e2 * e3 / 44) / sqrt(am)
   end function elliptic_rf


   pure elemental function elliptic_rj(x, y, z, p) result(rj)
      !! author: David A. Minton
      !!
      !! Carlson's symmetric integral of the third kind R_J(x, y, z, p) for nonnegative x, y, z (at most one zero) and
      !! p > 0 (DLMF 19.36.2 and Carlson 1995, Eqs. 2.36-2.39).
      implicit none
      real(DP), intent(in) :: x, y, z, p !! Arguments x, y, z >= 0 (at most one zero) and p > 0
      real(DP)             :: rj         !! R_J(x, y, z, p)
      real(DP) :: xm, ym, zm, pm, am, a0, q, lam, sx, sy, sz, sp, d, e, delta, fac, total, dx, dy, dz, dpp, e2, e3, e4, e5
      integer(I4B) :: it

      xm = x; ym = y; zm = z; pm = p
      a0 = (x + y + z + 2 * p) / 5
      am = a0
      delta = (p - x) * (p - y) * (p - z)
      q = (RTOL / 4)**(-1.0_DP / 6) * max(abs(a0 - x), abs(a0 - y), abs(a0 - z), abs(a0 - p))
      fac = 1.0_DP
      total = 0.0_DP
      do it = 1, 100
         if (fac * q < abs(am)) exit
         sx = sqrt(xm); sy = sqrt(ym); sz = sqrt(zm); sp = sqrt(pm)
         lam = sx * sy + sy * sz + sz * sx
         d = (sp + sx) * (sp + sy) * (sp + sz)
         e = fac**3 * delta / d**2
         total = total + fac * elliptic_rc1(e) / d
         xm = (xm + lam) / 4; ym = (ym + lam) / 4; zm = (zm + lam) / 4; pm = (pm + lam) / 4
         am = (am + lam) / 4
         fac = fac / 4
      end do
      dx = (a0 - x) * fac / am
      dy = (a0 - y) * fac / am
      dz = (a0 - z) * fac / am
      dpp = -(dx + dy + dz) / 2
      e2 = dx * dy + dx * dz + dy * dz - 3 * dpp**2
      e3 = dx * dy * dz + 2 * e2 * dpp + 4 * dpp**3
      e4 = (2 * dx * dy * dz + e2 * dpp + 3 * dpp**3) * dpp
      e5 = dx * dy * dz * dpp**2
      rj = fac / (am * sqrt(am)) * (1.0_DP - 3 * e2 / 14 + e3 / 6 + 9 * e2**2 / 88 - 3 * e4 / 22 - 9 * e2 * e3 / 52 &
                                    + 3 * e5 / 26) + 6 * total
   end function elliptic_rj


   pure elemental function elliptic_k(mc) result(k)
      !! author: David A. Minton
      !!
      !! Complete elliptic integral of the first kind K as a function of the complementary parameter mc = 1 - k^2 > 0.
      implicit none
      real(DP), intent(in) :: mc !! Complementary parameter mc = 1 - m > 0
      real(DP)             :: k  !! K(m)

      k = elliptic_rf(0.0_DP, mc, 1.0_DP)
   end function elliptic_k


   pure elemental function elliptic_f_reduced(phi, m, mc) result(f)
      !! author: David A. Minton
      !!
      !! Incomplete elliptic integral of the first kind F(phi | m) for |phi| <= pi/2 (DLMF 19.25.5).
      implicit none
      real(DP), intent(in) :: phi, m, mc !! Amplitude phi (|phi| <= pi/2), parameter m = k^2 and its complement mc = 1 - m
      real(DP)             :: f          !! F(phi | m)
      real(DP) :: s, c

      s = sin(phi); c = cos(phi)
      f = s * elliptic_rf(c**2, mc + m * c**2, 1.0_DP)
   end function elliptic_f_reduced


   pure elemental function elliptic_pi_reduced(phi, n, m, mc) result(pi3)
      !! author: David A. Minton
      !!
      !! Incomplete elliptic integral of the third kind Pi(phi, n | m) = int_0^phi dtheta / ((1 - n sin^2 theta)
      !! sqrt(1 - m sin^2 theta)) for |phi| <= pi/2 and n < 1 (DLMF 19.25.14).
      implicit none
      real(DP), intent(in) :: phi, n, m, mc !! Amplitude phi (|phi| <= pi/2), characteristic n < 1, parameter m = k^2
                                            !! and its complement mc = 1 - m
      real(DP)             :: pi3           !! Pi(phi, n | m)
      real(DP) :: s, c, s2, dsq

      s = sin(phi); c = cos(phi)
      s2 = s**2
      dsq = mc + m * c**2
      pi3 = s * elliptic_rf(c**2, dsq, 1.0_DP) + n / 3 * s * s2 * elliptic_rj(c**2, dsq, 1.0_DP, 1.0_DP - n * s2)
   end function elliptic_pi_reduced


   pure elemental function elliptic_pi_complete(n, mc) result(pi3)
      !! author: David A. Minton
      !!
      !! Complete elliptic integral of the third kind Pi(n | m) for n < 1, as a function of mc = 1 - m > 0.
      implicit none
      real(DP), intent(in) :: n, mc !! Characteristic n < 1 and complementary parameter mc = 1 - m > 0
      real(DP)             :: pi3   !! Pi(n | m)

      pi3 = elliptic_k(mc) + n / 3 * elliptic_rj(0.0_DP, mc, 1.0_DP, 1.0_DP - n)
   end function elliptic_pi_complete


   pure subroutine elliptic_jacobi(u, m, mc, kc, sn, cn, dn, j, phir)
      !! author: David A. Minton
      !!
      !! Jacobi elliptic functions sn, cn, dn of u with parameter m (complement mc > 0), and the amplitude am(u) split as
      !! am(u) = j pi + phir with integer j and |phir| <= pi/2. The argument is first reduced by the half period 2K
      !! (kc = K(m), passed in so that it matches the K the caller uses elsewhere), then evaluated by the descending Landen
      !! scheme (DLMF 22.20(ii)).
      implicit none
      real(DP),     intent(in)  :: u, m, mc, kc   !! Argument u, parameter m = k^2, its complement mc = 1 - m, and K(m)
      real(DP),     intent(out) :: sn, cn, dn, phir !! sn(u | m), cn(u | m), dn(u | m), and the reduced amplitude phir,
                                                    !! |phir| <= pi/2
      integer(I4B), intent(out) :: j                !! Number of half turns j in am(u) = j pi + phir
      integer(I4B), parameter :: NMAX = 16
      real(DP), dimension(0:NMAX) :: a, c
      real(DP) :: r, b, an, phi, phi1
      integer(I4B) :: n, nn

      j = nint(u / (2 * kc), kind=I4B)
      r = u - 2 * kc * j
      if (m == 0.0_DP) then
         phir = r
         sn = sin(r); cn = cos(r); dn = 1.0_DP
      else
         a(0) = 1.0_DP
         b = sqrt(mc)
         c(0) = sqrt(m)
         nn = 0
         do n = 1, NMAX
            if (abs(c(n - 1)) <= RTOL * a(n - 1)) exit
            an = (a(n - 1) + b) / 2
            c(n) = (a(n - 1) - b) / 2
            b = sqrt(a(n - 1) * b)
            a(n) = an
            nn = n
         end do
         phi = 2.0_DP**nn * a(nn) * r
         phi1 = phi
         do n = nn, 1, -1
            phi1 = phi
            phi = (phi + asin(c(n) * sin(phi) / a(n))) / 2
         end do
         phir = phi
         sn = sin(phi); cn = cos(phi)
         if (nn > 0) then
            dn = cn / cos(phi1 - phi)
         else
            dn = sqrt(mc + m * cn**2)
         end if
      end if
      if (modulo(j, 2_I4B) /= 0) then
         sn = -sn
         cn = -cn
      end if
   end subroutine elliptic_jacobi

end module elliptic
