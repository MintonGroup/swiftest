! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of a pure subroutine (declarations and statements): the orbit normal of a body and the constant of the
! precession of its spin by the central body's torque on its figure (see swiftest_spin_step_system). lvalid is false,
! and the body is skipped, if the orbit is not a bound ellipse with a normal. Included by swiftest_spin_step_system and
! by the small-system fast path (swiftest_fast_procs.inc), where it is inlined.
      ! Arguments
      real(DP), dimension(NDIM), intent(in)  :: r           !! Position of the body relative to the central body
      real(DP), dimension(NDIM), intent(in)  :: v           !! Velocity of the body relative to the central body
      real(DP),                  intent(in)  :: mu          !! G (M + m) of the central body and the body
      real(DP),                  intent(in)  :: gmcb        !! G M of the central body
      real(DP),                  intent(in)  :: shape       !! Figure factor 1 - (A + B) / (2 C) of the body
      real(DP), dimension(NDIM), intent(out) :: normal      !! Unit orbit normal
      real(DP),                  intent(out) :: coefficient !! Precession constant (0 for a body without a figure)
      logical,                   intent(out) :: lvalid      !! Whether the orbit gives a normal and a constant
      ! Internals
      real(DP)                               :: rn, a_inv, hn, a_eta
      real(DP), dimension(NDIM)              :: h

      lvalid = .false.
      normal(:) = 0.0_DP
      coefficient = 0.0_DP
      rn = sqrt(dot_product(r, r))
      if (rn <= 0.0_DP .or. mu <= 0.0_DP) return
      a_inv = 2.0_DP / rn - dot_product(v, v) / mu
      if (a_inv <= 0.0_DP) return
      ! The cross product r x v is written out, so that it stays inline
      h(1) = r(2) * v(3) - r(3) * v(2)
      h(2) = r(3) * v(1) - r(1) * v(3)
      h(3) = r(1) * v(2) - r(2) * v(1)
      hn = sqrt(dot_product(h, h))
      if (hn <= 0.0_DP) return
      normal(:) = h(:) / hn
      lvalid = .true.
      if (shape /= 0.0_DP) then
         ! a_eta = a sqrt(1-e^2), obtained without subtracting e^2 from 1.
         a_eta = hn / sqrt(mu * a_inv)
         coefficient = 1.5_DP * gmcb / a_eta**3 * shape
      end if
