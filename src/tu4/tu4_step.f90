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
      !! The T+U family shares the same drift and force evaluation. The default PEFRL composition (Omelyan, Mryglod & Folk
      !! 2002) has four kicks and five drifts. The legacy Forest-Ruth composition has three kicks and four drifts.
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
      real(DP), parameter :: C1 = 0.5_DP * FR_D1
      real(DP), parameter :: C2 = 0.5_DP * (1.0_DP - FR_D1)
      real(DP), parameter :: FR_D(4) = [C1, C2, C2, C1], FR_K(3) = [FR_D1, FR_D2, FR_D1]
      ! Omelyan, Mryglod & Folk (2002), position extended Forest-Ruth-like scheme
      real(DP), parameter :: XI = 0.1786178958448091_DP, LAM = -0.2123418310626054_DP, CHI = -0.06626458266981849_DP
      real(DP), parameter :: PE_D(5) = [XI, CHI, 1 - 2*(XI + CHI), CHI, XI]
      real(DP), parameter :: PE_K(4) = [0.5_DP - LAM, LAM, LAM, 0.5_DP - LAM]

      select case (param%composition)
      case ("FOREST_RUTH")
         call compose(FR_D, FR_K, [C1, 0.5_DP, 1 - C1])
      case default
         call compose(PE_D, PE_K, [XI, XI + CHI, 1 - XI - CHI, 1 - XI])
      end select
   contains
      subroutine compose(drift, kick, times)
         real(DP), intent(in) :: drift(:), kick(:), times(:)
         integer(I4B) :: k

         do k = 1, size(kick)
            call tu4_drift_all(self, drift(k)*dt)
            call tu4_kick_system(self, param, t + times(k)*dt, kick(k)*dt)
         end do
         call tu4_drift_all(self, drift(size(drift))*dt)
      end subroutine compose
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
