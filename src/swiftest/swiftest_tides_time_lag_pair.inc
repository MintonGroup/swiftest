! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The body of swiftest_tides_time_lag_pair (declarations and statements), included by it and by the small-system fast
! path (swiftest_fast_procs.inc), which keeps the call inline.
      ! Arguments
      real(DP), dimension(NDIM), intent(in)    :: rsource             !! Position of the source
      real(DP), dimension(NDIM), intent(in)    :: rtarget             !! Position of the target
      real(DP),                  intent(in)    :: inv_source_mass     !! 1 / mass of the body the tide is raised on
      real(DP),                  intent(in)    :: inv_target_mass     !! 1 / mass of the body that raises the tide
      real(DP),                  intent(in)    :: target_mass2        !! Mass of the target, squared
      real(DP),                  intent(in)    :: inv_inertia         !! 1 / polar moment of inertia of the source, $1 / C$
      real(DP),                  intent(in)    :: coefficient         !! $6 G k_2 \tau R^5$ of the source
      real(DP),                  intent(in)    :: dt                  !! Time over which the tide acts
      real(DP), dimension(NDIM), intent(inout) :: vsource             !! Velocity of the source
      real(DP), dimension(NDIM), intent(inout) :: vtarget             !! Velocity of the target
      real(DP), dimension(NDIM), intent(inout) :: spin                !! Spin vector of the source (rad / TU)
      real(DP), dimension(NDIM), intent(inout) :: delta_spin_momentum !! Accumulated spin angular momentum change
      real(DP),                  intent(inout) :: heat                !! Accumulated tidal dissipation
      ! Internals
      real(DP)                                 :: r2, rinv, ir2, impulse_scale, mu_inv
      real(DP), dimension(NDIM)                :: r, normal, slip, radial, transverse, impulse, angular_impulse

      r(:) = rtarget(:) - rsource(:)
      r2 = dot_product(r, r)
      if (r2 <= 0.0_DP) return
      rinv = 1.0_DP / sqrt(r2)
      normal(:) = r(:) * rinv
      ! The cross products are written out, so that the fast path of WHM, which includes this, keeps them inline
      slip(1) = vtarget(1) - vsource(1) - (spin(2) * r(3) - spin(3) * r(2))
      slip(2) = vtarget(2) - vsource(2) - (spin(3) * r(1) - spin(1) * r(3))
      slip(3) = vtarget(3) - vsource(3) - (spin(1) * r(2) - spin(2) * r(1))
      radial(:) = dot_product(slip, normal) * normal(:)
      transverse(:) = slip(:) - radial(:)
      ir2 = rinv * rinv
      impulse_scale = dt * coefficient * target_mass2 * ((ir2 * ir2) * (ir2 * ir2))
      mu_inv = inv_source_mass + inv_target_mass

      radial(:) = radial(:) * (1.0_DP / (1.0_DP + 1.5_DP * impulse_scale * mu_inv))
      transverse(:) = transverse(:) * (1.0_DP / (1.0_DP + 0.5_DP * impulse_scale * (mu_inv + r2 * inv_inertia)))
      impulse(:) = -impulse_scale * (3.0_DP * radial(:) + transverse(:))
      vtarget(:) = vtarget(:) + impulse(:) * inv_target_mass
      vsource(:) = vsource(:) - impulse(:) * inv_source_mass
      angular_impulse(1) = -(r(2) * impulse(3) - r(3) * impulse(2))
      angular_impulse(2) = -(r(3) * impulse(1) - r(1) * impulse(3))
      angular_impulse(3) = -(r(1) * impulse(2) - r(2) * impulse(1))
      spin(:) = spin(:) + angular_impulse(:) * inv_inertia
      delta_spin_momentum(:) = delta_spin_momentum(:) + angular_impulse(:)
      heat = heat + impulse_scale * (3.0_DP * dot_product(radial, radial) + dot_product(transverse, transverse))
