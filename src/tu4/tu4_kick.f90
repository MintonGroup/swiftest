! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(tu4) s_tu4_kick
   implicit none
contains

   module subroutine tu4_kick_getacch_pl(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! The accelerations of the massive bodies and the test particles at time t. They are computed together, from the
      !! same positions (see swiftest_kick_accel_total_system).
      implicit none
      ! Arguments
      class(tu4_pl),                intent(inout) :: self
         !! T+U massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the accelerations

      call nbody_system%accel_total(param, t)

      return
   end subroutine tu4_kick_getacch_pl


   module subroutine tu4_kick_getacch_tp(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! The accelerations of the massive bodies and the test particles at time t. They are computed together, from the
      !! same positions (see swiftest_kick_accel_total_system).
      implicit none
      ! Arguments
      class(tu4_tp),                intent(inout) :: self
         !! T+U test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the accelerations

      call nbody_system%accel_total(param, t)

      return
   end subroutine tu4_kick_getacch_tp


   module subroutine tu4_kick_vh_pl(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kicks the heliocentric velocities of the massive bodies with the accelerations last computed for them (pl%ah). The
      !! central body's spin takes the reaction to the torque of its non-spherical field on them, and the energy ledger
      !! books the work of the non-gravitational forces.
      implicit none
      ! Arguments
      class(tu4_pl),                intent(inout) :: self
         !! T+U massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      real(DP),                     intent(in)    :: dt
         !! Length of the kick, which may be negative
      logical,                      intent(in)    :: lbeg
         !! Not used
      ! Internals
      integer(I4B) :: i

      if (self%nbody == 0) return

      associate(pl => self, npl => self%nbody)
         do i = 1, npl
            if (pl%lmask(i)) pl%vh(:, i) = pl%vh(:, i) + pl%ah(:, i) * dt
         end do
         if (param%lnon_spherical_cb) call swiftest_obl_kick_cb_spin(nbody_system, param, dt)
         if (param%lenergy .and. allocated(nbody_system%ledger_accel)) then
            call nbody_system%book_ledger_kick(pl, pl%vh, dt, lbarycentric=.false.)
         end if
      end associate

      return
   end subroutine tu4_kick_vh_pl


   module subroutine tu4_kick_vh_tp(self, nbody_system, param, t, dt, lbeg)
      !! author: David A. Minton
      !!
      !! Kicks the heliocentric velocities of the test particles with the accelerations last computed for them (tp%ah)
      implicit none
      ! Arguments
      class(tu4_tp),                intent(inout) :: self
         !! T+U test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      real(DP),                     intent(in)    :: dt
         !! Length of the kick, which may be negative
      logical,                      intent(in)    :: lbeg
         !! Not used
      ! Internals
      integer(I4B) :: i

      associate(tp => self, ntp => self%nbody)
         do i = 1, ntp
            if (tp%lmask(i)) tp%vh(:, i) = tp%vh(:, i) + tp%ah(:, i) * dt
         end do
      end associate

      return
   end subroutine tu4_kick_vh_tp

   module subroutine tu4_kick_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Kicks every body by dt with the accelerations at time t. The accelerations that do not depend on the velocities
      !! are computed once (swiftest_kick_accel_total_system). Those that do (general relativity and the Yarkovsky force)
      !! are evaluated at the velocity in the middle of the kick, which is found by iteration: the kick is the implicit
      !! midpoint rule,
      !!
      !!    v1 = v0 + dt a(r, (v0 + v1) / 2).
      !!
      !! A kick that is symmetric in time keeps the scheme of tu4_step_orbits symmetric, so it stays fourth order with
      !! these forces, although it is no longer symplectic. The velocity-dependent forces are small, so the iteration
      !! converges to round-off in a few passes. User-defined forces are evaluated once, at the velocities before the kick.
      !!
      !! The central body's spin takes the torque of the external perturbers on its figure in the same kick, at its time,
      !! so it is integrated by the same fourth-order scheme as the orbits (see swiftest_ext_pert_torque_cb).
      implicit none
      ! Arguments
      class(tu4_nbody_system),    target, intent(inout) :: self
         !! T+U nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Time of the kick
      real(DP),                   intent(in)    :: dt
         !! Length of the kick, which may be negative
      ! Internals
      integer(I4B), parameter :: MAXITER = 20
         !! Most passes of the iteration
      real(DP), parameter :: TOL = 4 * epsilon(1.0_DP)
         !! Relative change in the middle velocities that ends the iteration
      integer(I4B) :: i, iter
      real(DP) :: dvmax
      real(DP), dimension(NDIM) :: vmid, dv
      real(DP), dimension(NDIM) :: ext_torque
      logical :: lext_torque

      associate(pl => self%pl, tp => self%tp, npl => self%pl%nbody, ntp => self%tp%nbody)
         call self%accel_total(param, t, lvelocity=.false.)
         if (param%lgr .or. param%lyarkovsky .or. param%lradiation .or. param%ltp_migration .or. &
             param%ltp_damping) then
            ! The buffers are allocated again only when the number of bodies grows
            if (allocated(self%v0_pl)) then
               if (size(self%v0_pl, 2) < npl) deallocate(self%v0_pl, self%a0_pl)
            end if
            if (.not. allocated(self%v0_pl)) allocate(self%v0_pl(NDIM, npl), self%a0_pl(NDIM, npl))
            if (allocated(self%v0_tp)) then
               if (size(self%v0_tp, 2) < ntp) deallocate(self%v0_tp, self%a0_tp)
            end if
            if (.not. allocated(self%v0_tp)) allocate(self%v0_tp(NDIM, ntp), self%a0_tp(NDIM, ntp))
            associate(v0_pl => self%v0_pl, a0_pl => self%a0_pl, v0_tp => self%v0_tp, a0_tp => self%a0_tp)
               do i = 1, npl
                  v0_pl(:, i) = pl%vh(:, i)
                  a0_pl(:, i) = pl%ah(:, i)
               end do
               do i = 1, ntp
                  v0_tp(:, i) = tp%vh(:, i)
                  a0_tp(:, i) = tp%ah(:, i)
               end do
               do iter = 1, MAXITER
                  ! The forces at the current estimate of the middle velocities (the velocities before the kick, at first)
                  do i = 1, npl
                     pl%ah(:, i) = a0_pl(:, i)
                  end do
                  do i = 1, ntp
                     tp%ah(:, i) = a0_tp(:, i)
                  end do
                  call self%accel_velocity(param, t)
                  ! The new estimate of the middle velocities, and how much it moved
                  dvmax = 0.0_DP
                  do i = 1, npl
                     if (.not. pl%lmask(i)) cycle
                     vmid(:) = v0_pl(:, i) + 0.5_DP * dt * pl%ah(:, i)
                     dv(:) = vmid(:) - pl%vh(:, i)
                     dvmax = max(dvmax, sqrt(dot_product(dv, dv)) / max(sqrt(dot_product(vmid, vmid)), tiny(1.0_DP)))
                     pl%vh(:, i) = vmid(:)
                  end do
                  do i = 1, ntp
                     if (.not. tp%lmask(i)) cycle
                     vmid(:) = v0_tp(:, i) + 0.5_DP * dt * tp%ah(:, i)
                     dv(:) = vmid(:) - tp%vh(:, i)
                     dvmax = max(dvmax, sqrt(dot_product(dv, dv)) / max(sqrt(dot_product(vmid, vmid)), tiny(1.0_DP)))
                     tp%vh(:, i) = vmid(:)
                  end do
                  if (dvmax <= TOL) exit
               end do
               ! The kicks below start again from the velocities before the kick
               do i = 1, npl
                  pl%vh(:, i) = v0_pl(:, i)
               end do
               do i = 1, ntp
                  tp%vh(:, i) = v0_tp(:, i)
               end do
            end associate
         end if
         ! The perturbers' torque on the central body's spin, from the same state as the accelerations: the massive bodies'
         ! kick turns the spin under their own torque
         lext_torque = .false.
         if (allocated(self%ext_pert)) &
            call swiftest_ext_pert_torque_cb(self, param, t, self%cb%rotphase_at(t), ext_torque, lext_torque)
         call pl%kick(self, param, t, dt, lbeg=.false.)
         call tp%kick(self, param, t, dt, lbeg=.false.)
         if (lext_torque) call swiftest_ext_pert_apply_torque_cb(self, param, ext_torque, dt)
      end associate

      return
   end subroutine tu4_kick_system

end submodule s_tu4_kick
