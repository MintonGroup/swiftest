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
      !! The T+U family shares the same drift and force evaluation. The legacy Forest-Ruth composition
      !! (default) has three kicks and four drifts. PEFRL uses four kicks. Chin's 4A uses a modified middle kick.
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
      real(DP), parameter :: FR_D(4) = [C1, C2, C2, C1], FR_K(3) = [D1, D2, D1]
      ! Omelyan, Mryglod & Folk (2002), position extended Forest-Ruth-like scheme
      real(DP), parameter :: XI = 0.1786178958448091_DP, LAM = -0.2123418310626054_DP, CHI = -0.06626458266981849_DP
      real(DP), parameter :: PE_D(5) = [XI, CHI, 1 - 2*(XI + CHI), CHI, XI]
      real(DP), parameter :: PE_K(4) = [0.5_DP - LAM, LAM, LAM, 0.5_DP - LAM]

      select case (param%composition)
      case ("PEFRL")
         call compose(PE_D, PE_K, [XI, XI + CHI, 1 - XI - CHI, 1 - XI])
      case ("CHIN4")
         call tu4_kick_system(self, param, t, dt/6)
         call tu4_drift_all(self, dt/2)
         call chin_midpoint(self, param, t + dt/2, dt)
         call tu4_drift_all(self, dt/2)
         call tu4_kick_system(self, param, t + dt, dt/6)
      case default
         call compose(FR_D, FR_K, [C1, 0.5_DP, 1 - C1])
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


   subroutine chin_midpoint(self, param, t, dt)
      !! Forward fourth-order 4A (Chin; Rantala et al. 2021). At the midpoint use a + dt^2/24 (a.grad)a.
      !! All differences are heliocentric, including the gradient of the central body's reflex acceleration.
      class(tu4_nbody_system), target, intent(inout) :: self
      class(swiftest_parameters), intent(inout) :: param
      real(DP), intent(in) :: t, dt
      real(DP) :: reflex(NDIM), grad(NDIM)
      integer(I4B) :: i, j

      call self%accel_total(param, t, lvelocity=.false.)
      associate(pl => self%pl, tp => self%tp, mu => self%cb%Gmass)
         reflex = 0
         do j = 1, pl%nbody
            if (.not. pl%lmask(j)) cycle
            reflex = reflex + pl%Gmass(j)*derivative(pl%rh(:,j), pl%ah(:,j))
         end do
         ! Apply only the gradient to velocities here. Every pair must see the same unmodified accelerations.
         do i = 1, pl%nbody
            if (.not. pl%lmask(i)) cycle
            grad = -reflex - mu*derivative(pl%rh(:,i), pl%ah(:,i))
            do j = 1, pl%nbody
               if (j == i .or. .not. pl%lmask(j)) cycle
               grad = grad + pl%Gmass(j)*derivative(pl%rh(:,j) - pl%rh(:,i), pl%ah(:,j) - pl%ah(:,i))
            end do
            pl%vh(:,i) = pl%vh(:,i) + dt**3/36 * grad
         end do
         do i = 1, tp%nbody
            if (.not. tp%lmask(i)) cycle
            grad = -reflex - mu*derivative(tp%rh(:,i), tp%ah(:,i))
            do j = 1, pl%nbody
               if (.not. pl%lmask(j)) cycle
               grad = grad + pl%Gmass(j)*derivative(pl%rh(:,j) - tp%rh(:,i), pl%ah(:,j) - tp%ah(:,i))
            end do
            tp%vh(:,i) = tp%vh(:,i) + dt**3/36 * grad
         end do
         call pl%kick(self, param, t, 2*dt/3, lbeg=.false.)
         call tp%kick(self, param, t, 2*dt/3, lbeg=.false.)
      end associate
   contains
      pure function derivative(r, a) result(g)
         !! Directional derivative of r/|r|^3 along the relative acceleration.
         real(DP), intent(in) :: r(NDIM), a(NDIM)
         real(DP) :: g(NDIM), r2
         r2 = dot_product(r,r)
         g = (a - (3*dot_product(r,a)/r2)*r)/(r2*sqrt(r2))
      end function derivative
   end subroutine chin_midpoint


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
