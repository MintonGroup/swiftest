! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure function (declarations and statements) with result updated: the exact precession of a spin
! vector about a fixed normal at constant spin speed. Included by spin_precess (swiftest_spin) and by the small-system
! fast path (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: spin        !! Spin vector (rad / TU)
      real(DP), dimension(NDIM), intent(in) :: normal      !! Unit orbit normal
      real(DP),                  intent(in) :: coefficient !! Precession constant, $\frac{3}{2} G M J / (a^3 (1 - e^2)^{3/2})$
      real(DP),                  intent(in) :: dt          !! Time over which the spin precesses
      ! Result
      real(DP), dimension(NDIM)             :: updated     !! Precessed spin vector
      ! Internals
      real(DP)                              :: omega, phase, c, s
      real(DP), dimension(NDIM)             :: transverse

      updated(:) = spin(:)
      omega = sqrt(dot_product(spin, spin))
      if ((omega <= tiny(omega)) .or. (coefficient == 0.0_DP)) return
      phase = -coefficient * dot_product(spin / omega, normal) * dt / omega
      transverse(:) = spin(:) - dot_product(spin, normal) * normal(:)
      c = cos(phase) - 1.0_DP
      s = sin(phase)
      ! The cross product normal x transverse is written out, so that it stays inline
      updated(1) = spin(1) + c * transverse(1) + s * (normal(2) * transverse(3) - normal(3) * transverse(2))
      updated(2) = spin(2) + c * transverse(2) + s * (normal(3) * transverse(1) - normal(1) * transverse(3))
      updated(3) = spin(3) + c * transverse(3) + s * (normal(1) * transverse(2) - normal(2) * transverse(1))
      updated(:) = updated(:) * (omega / sqrt(dot_product(updated, updated)))
