! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(tu4) s_tu4_step
   implicit none
contains

   module subroutine tu4_step_orbits(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Advances the orbits of every body by one step of the fourth-order scheme of Forest & Ruth (1990) and Candy &
      !! Rozmus (1991): four drifts along straight lines with three kicks between them,
      !!
      !!    drift c1 dt, kick d1 dt, drift c2 dt, kick d2 dt, drift c2 dt, kick d1 dt, drift c1 dt,
      !!
      !! where d1 = 1 / (2 - 2^(1/3)), d2 = 1 - 2 d1, c1 = d1 / 2 and c2 = (1 - d1) / 2. The second kick and the two
      !! drifts around it go backward in time.
      !!
      !! The scheme splits the Hamiltonian into the kinetic energy of every body, the central body included, and the
      !! potential energy, in barycentric coordinates. A drift moves each body along its barycentric velocity and a kick
      !! changes that velocity by the body's barycentric acceleration. Taking the difference between a body and the
      !! central body, the same maps move the heliocentric position along the heliocentric velocity, and change that
      !! velocity by the heliocentric acceleration (see swiftest_kick_accel_total_system), which is how they are applied
      !! here.
      implicit none
      ! Arguments
      class(tu4_nbody_system),    target, intent(inout) :: self
         !! T+U nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time at the start of the step
      real(DP),                   intent(in)    :: dt
         !! Step size
      ! Internals
      real(DP), parameter :: CBRT2 = 1.2599210498948731647672106072782283505702514647015_DP
         !! The cube root of 2
      real(DP), parameter :: D1 = 1.0_DP / (2.0_DP - CBRT2)
      real(DP), parameter :: D2 = 1.0_DP - 2.0_DP * D1
      real(DP), parameter :: C1 = 0.5_DP * D1
      real(DP), parameter :: C2 = 0.5_DP * (1.0_DP - D1)
      real(DP), dimension(3), parameter :: DKICK  = [D1, D2, D1]
         !! The lengths of the kicks, in units of the step
      real(DP), dimension(3), parameter :: DDRIFT = [C1, C2, C2]
         !! The lengths of the drifts that come before each kick, in units of the step
      real(DP), dimension(3), parameter :: TKICK  = [C1, 0.5_DP, 1.0_DP - C1]
         !! The times of the kicks, from the start of the step, in units of the step
      integer(I4B) :: k
      real(DP)     :: tk

      do k = 1, 3
         call tu4_drift_all(self, DDRIFT(k) * dt)
         tk = t + TKICK(k) * dt
         call tu4_kick_system(self, param, tk, DKICK(k) * dt)
      end do
      call tu4_drift_all(self, C1 * dt)

      return
   end subroutine tu4_step_orbits


   subroutine tu4_drift_all(nbody_system, dt)
      !! author: David A. Minton
      !!
      !! Moves the massive bodies and the test particles along straight lines at their heliocentric velocities
      implicit none
      ! Arguments
      class(tu4_nbody_system), intent(inout) :: nbody_system
         !! T+U nbody system object
      real(DP),                intent(in)    :: dt
         !! Length of the drift, which may be negative
      ! Internals
      integer(I4B) :: i

      associate(pl => nbody_system%pl, tp => nbody_system%tp, npl => nbody_system%pl%nbody, ntp => nbody_system%tp%nbody)
         do i = 1, npl
            if (pl%lmask(i)) pl%rh(:, i) = pl%rh(:, i) + pl%vh(:, i) * dt
         end do
         do i = 1, ntp
            if (tp%lmask(i)) tp%rh(:, i) = tp%rh(:, i) + tp%vh(:, i) * dt
         end do
      end associate

      return
   end subroutine tu4_drift_all


   module subroutine tu4_step_pl(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The massive bodies cannot be stepped without the test particles: every body drifts and is kicked at the same time
      !! (see tu4_step_orbits)
      implicit none
      ! Arguments
      class(tu4_pl),                intent(inout) :: self
         !! T+U massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Simulation time
      real(DP),                     intent(in)    :: dt
         !! Step size

      write(param%display_unit, *) "tu4_step_pl: T+U steps every body together; call the system's step instead"
      call base_util_exit(FAILURE, param%display_unit)

      return
   end subroutine tu4_step_pl


   module subroutine tu4_step_tp(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The test particles cannot be stepped without the massive bodies: every body drifts and is kicked at the same time
      !! (see tu4_step_orbits)
      implicit none
      ! Arguments
      class(tu4_tp),                intent(inout) :: self
         !! T+U test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Simulation time
      real(DP),                     intent(in)    :: dt
         !! Step size

      write(param%display_unit, *) "tu4_step_tp: T+U steps every body together; call the system's step instead"
      call base_util_exit(FAILURE, param%display_unit)

      return
   end subroutine tu4_step_tp

end submodule s_tu4_step
