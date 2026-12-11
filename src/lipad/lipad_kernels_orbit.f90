! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_orbit
   !! author: David A. Minton
   !!
   !! Orbit-averaged quantities used to build the LIPAD disk field.
   !!
   !! LIPAD estimates the local state of the disk by binning tracers at their instantaneous positions and keeping a
   !! running history of the tracers that passed through each bin. Here each tracer is instead spread over the annuli its
   !! orbit crosses, weighted by the fraction of its period spent in each one. This gives a smooth estimate from the
   !! current state alone, with no history lists to store or age out. This is a departure from LIPAD's algorithm, not a
   !! port of it.
contains

   elemental module function lipad_kernel_orbit_radial_cdf(a, e, r) result(frac)
      !! author: David A. Minton
      !!
      !! Fraction of a Keplerian orbit's period spent at heliocentric distance less than r.
      !!
      !! With \( r = a(1 - e\cos E) \) and mean anomaly \( M = E - e\sin E \), the time spent inside r, counted from
      !! pericenter in both directions, is \( (E_r - e\sin E_r) / \pi \) where \( \cos E_r = (1 - r/a) / e \). A circular
      !! orbit is a step function at r = a.
      implicit none
      ! Arguments
      real(DP), intent(in) :: a
         !! Semimajor axis
      real(DP), intent(in) :: e
         !! Eccentricity (bound orbits, 0 <= e < 1)
      real(DP), intent(in) :: r
         !! Heliocentric distance
      ! Result
      real(DP)             :: frac
         !! Fraction of the orbital period spent at heliocentric distance less than r
      ! Internals
      real(DP) :: cos_e, ecc_anom

      if (r <= a * (1.0_DP - e)) then
         frac = 0.0_DP
      else if (r >= a * (1.0_DP + e)) then
         frac = 1.0_DP
      else
         cos_e = max(-1.0_DP, min(1.0_DP, (1.0_DP - r / a) / e))
         ecc_anom = acos(cos_e)
         frac = (ecc_anom - e * sin(ecc_anom)) / PI
      end if

      return
   end function lipad_kernel_orbit_radial_cdf


   elemental module function lipad_kernel_orbit_radial_fraction(a, e, r_in, r_out) result(frac)
      !! author: David A. Minton
      !!
      !! Fraction of a Keplerian orbit's period spent in the annulus r_in <= r < r_out. Summed over a set of annuli that
      !! covers the orbit, the fractions add to one.
      implicit none
      ! Arguments
      real(DP), intent(in) :: a
         !! Semimajor axis
      real(DP), intent(in) :: e
         !! Eccentricity (bound orbits, 0 <= e < 1)
      real(DP), intent(in) :: r_in
         !! Inner edge of the annulus
      real(DP), intent(in) :: r_out
         !! Outer edge of the annulus
      ! Result
      real(DP)             :: frac
         !! Fraction of the orbital period spent in r_in <= r < r_out

      frac = lipad_kernel_orbit_radial_cdf(a, e, r_out) - lipad_kernel_orbit_radial_cdf(a, e, r_in)

      return
   end function lipad_kernel_orbit_radial_fraction

end submodule s_lipad_kernels_orbit
