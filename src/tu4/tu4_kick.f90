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
      !! energy ledger books the work of the non-gravitational forces. The central body's spin was turned before, in the
      !! kick of the whole system (see tu4_kick_system).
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
      !! Kicks every body by dt with the accelerations at time t. The position-dependent accelerations are evaluated once
      !! (swiftest_kick_accel_total_system). Velocity-dependent forces (general relativity, radiation, Yarkovsky recoil,
      !! migration, and damping) and the central body's precessing spin under non-spherical gravity and external perturber
      !! torques are solved with the time-symmetric implicit midpoint rule (and swiftest_obl_kick_cb_spin).
      !!
      !! For the legacy FOREST_RUTH composition, whose outer kick weights cancel the O(dt^3) midpoint error across a step
      !! (2*FR_D1**3 + FR_D2**3 = 0), one midpoint kick per stage suffices for fourth-order accuracy. For PEFRL (whose kick
      !! weights have sum(b_k^3) /= 0), kicks with velocity-dependent forces or a turning central-body spin compose three
      !! Forest-Ruth midpoint sub-kicks over the single frozen position evaluation so every force and spin stays fourth order
      !! and time-reversible. User-defined forces are evaluated once, at the start of the kick.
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
      real(DP), parameter :: SUB_W(3) = [FR_D1, FR_D2, FR_D1]
         !! Forest-Ruth sub-kick weights for promoting midpoint kicks to fourth order
      integer(I4B) :: i, k
      logical :: lvel, lspin, lsubstep

      associate(pl => self%pl, tp => self%tp, cb => self%cb, npl => self%pl%nbody, ntp => self%tp%nbody)
         call self%accel_total(param, t, lvelocity=.false.)
         lvel = param%lgr .or. param%lyarkovsky .or. param%lradiation .or. param%ltp_migration .or. &
                param%ltp_damping
         lspin = swiftest_obl_spin_turns(self, param)

         if (.not. (lvel .or. lspin)) then
            call pl%kick(self, param, t, dt, lbeg=.false.)
            call tp%kick(self, param, t, dt, lbeg=.false.)
            return
         end if

         lsubstep = (param%composition /= "FOREST_RUTH")
         call ensure_buffers(self%v0_pl, self%a0_pl, self%apos_pl, npl)
         call ensure_buffers(self%v0_tp, self%a0_tp, self%apos_tp, ntp)
         call save_base_accel()

         if (lsubstep .and. lspin .and. .not. lvel) then
            ! Position-only field: accumulate the weighted 4th-order spin field and kick Kepler/point-mass terms once
            self%apos_pl(:, 1:npl) = 0.0_DP
            self%apos_tp(:, 1:ntp) = 0.0_DP
            do k = 1, 3
               if (k > 1) call refresh_obl()
               call swiftest_obl_kick_cb_spin(self, param, t, SUB_W(k) * dt, 0, lreflex=.true., ltp=.true., &
                                              lext=allocated(self%ext_pert))
               do i = 1, npl
                  if (pl%lmask(i)) self%apos_pl(:, i) = self%apos_pl(:, i) + SUB_W(k) * (pl%aobl(:, i) - cb%aobl(:))
               end do
               do i = 1, ntp
                  if (tp%lmask(i)) self%apos_tp(:, i) = self%apos_tp(:, i) + SUB_W(k) * (tp%aobl(:, i) - cb%aobl(:))
               end do
            end do
            do i = 1, npl
               if (pl%lmask(i)) then
                  pl%ah(:, i) = self%a0_pl(:, i) + self%apos_pl(:, i)
               else
                  pl%ah(:, i) = 0.0_DP
               end if
            end do
            do i = 1, ntp
               if (tp%lmask(i)) then
                  tp%ah(:, i) = self%a0_tp(:, i) + self%apos_tp(:, i)
               else
                  tp%ah(:, i) = 0.0_DP
               end if
            end do
            call pl%kick(self, param, t, dt, lbeg=.false.)
            call tp%kick(self, param, t, dt, lbeg=.false.)
         else if (lsubstep) then
            do k = 1, 3
               call kick_midpoint(SUB_W(k) * dt, lrefresh_obl=(lspin .and. k > 1))
            end do
         else
            call kick_midpoint(dt, lrefresh_obl=.false.)
         end if
      end associate

      return

   contains

      subroutine ensure_buffers(v0, a0, apos, nbody)
         real(DP), dimension(:,:), allocatable, intent(inout) :: v0, a0, apos
         integer(I4B),                          intent(in)    :: nbody
         integer(I4B) :: nalloc

         nalloc = max(nbody, 1)
         if (allocated(v0)) then
            if (size(v0, 2) < nalloc) deallocate(v0, a0, apos)
         end if
         if (.not. allocated(v0)) allocate(v0(NDIM, nalloc), a0(NDIM, nalloc), apos(NDIM, nalloc))
      end subroutine ensure_buffers


      subroutine save_base_accel()
         associate(pl => self%pl, tp => self%tp, cb => self%cb, npl => self%pl%nbody, ntp => self%tp%nbody)
            if (lsubstep .and. lspin) then
               do i = 1, npl
                  if (pl%lmask(i)) then
                     self%a0_pl(:, i) = pl%ah(:, i) - (pl%aobl(:, i) - cb%aobl(:))
                  else
                     self%a0_pl(:, i) = 0.0_DP
                  end if
               end do
               do i = 1, ntp
                  if (tp%lmask(i)) then
                     self%a0_tp(:, i) = tp%ah(:, i) - (tp%aobl(:, i) - cb%aobl(:))
                  else
                     self%a0_tp(:, i) = 0.0_DP
                  end if
               end do
            else
               do i = 1, npl
                  self%a0_pl(:, i) = pl%ah(:, i)
               end do
               do i = 1, ntp
                  self%a0_tp(:, i) = tp%ah(:, i)
               end do
            end if
         end associate
      end subroutine save_base_accel


      subroutine refresh_obl()
         real(DP), dimension(NDIM) :: aoblcb

         associate(pl => self%pl, tp => self%tp, cb => self%cb, npl => self%pl%nbody, ntp => self%tp%nbody)
            do i = 1, npl
               pl%ah(:, i) = self%a0_pl(:, i)
            end do
            do i = 1, ntp
               tp%ah(:, i) = self%a0_tp(:, i)
            end do
            cb%aobl(:) = 0.0_DP
            if (npl > 0) call pl%accel_non_spherical_cb(self, t)
            aoblcb(:) = cb%aobl(:)
            if (ntp > 0) then
               call tp%accel_non_spherical_cb(self, t, lreflex=.false.)
               if (npl > 0) then
                  do i = 1, ntp
                     if (tp%lmask(i)) tp%ah(:, i) = tp%ah(:, i) - aoblcb(:)
                  end do
               end if
            end if
            cb%aobl(:) = aoblcb(:)
         end associate
      end subroutine refresh_obl


      subroutine kick_midpoint(dt_sub, lrefresh_obl)
         real(DP), intent(in) :: dt_sub
         logical,  intent(in) :: lrefresh_obl
         integer(I4B) :: iter
         real(DP) :: dvmax
         real(DP), dimension(NDIM) :: vmid, dv

         associate(pl => self%pl, tp => self%tp, cb => self%cb, npl => self%pl%nbody, ntp => self%tp%nbody, &
                   v0_pl => self%v0_pl, a0_pl => self%a0_pl, apos_pl => self%apos_pl, &
                   v0_tp => self%v0_tp, a0_tp => self%a0_tp, apos_tp => self%apos_tp)
            if (lrefresh_obl) then
               call refresh_obl()
            else if (.not. lspin) then
               do i = 1, npl
                  pl%ah(:, i) = a0_pl(:, i)
               end do
               do i = 1, ntp
                  tp%ah(:, i) = a0_tp(:, i)
               end do
            end if

            if (lspin) call swiftest_obl_kick_cb_spin(self, param, t, dt_sub, 0, lreflex=.true., ltp=.true., &
                                                      lext=allocated(self%ext_pert))

            if (lvel) then
               do i = 1, npl
                  v0_pl(:, i) = pl%vh(:, i)
                  apos_pl(:, i) = pl%ah(:, i)
               end do
               do i = 1, ntp
                  v0_tp(:, i) = tp%vh(:, i)
                  apos_tp(:, i) = tp%ah(:, i)
               end do
               do iter = 1, MAXITER
                  do i = 1, npl
                     pl%ah(:, i) = apos_pl(:, i)
                  end do
                  do i = 1, ntp
                     tp%ah(:, i) = apos_tp(:, i)
                  end do
                  call self%accel_velocity(param, t)
                  dvmax = 0.0_DP
                  do i = 1, npl
                     if (.not. pl%lmask(i)) cycle
                     vmid(:) = v0_pl(:, i) + 0.5_DP * dt_sub * pl%ah(:, i)
                     dv(:) = vmid(:) - pl%vh(:, i)
                     dvmax = max(dvmax, sqrt(dot_product(dv, dv)) / max(sqrt(dot_product(vmid, vmid)), tiny(1.0_DP)))
                     pl%vh(:, i) = vmid(:)
                  end do
                  do i = 1, ntp
                     if (.not. tp%lmask(i)) cycle
                     vmid(:) = v0_tp(:, i) + 0.5_DP * dt_sub * tp%ah(:, i)
                     dv(:) = vmid(:) - tp%vh(:, i)
                     dvmax = max(dvmax, sqrt(dot_product(dv, dv)) / max(sqrt(dot_product(vmid, vmid)), tiny(1.0_DP)))
                     tp%vh(:, i) = vmid(:)
                  end do
                  if (dvmax <= TOL) exit
               end do
               do i = 1, npl
                  pl%vh(:, i) = v0_pl(:, i)
               end do
               do i = 1, ntp
                  tp%vh(:, i) = v0_tp(:, i)
               end do
            end if

            call pl%kick(self, param, t, dt_sub, lbeg=.false.)
            call tp%kick(self, param, t, dt_sub, lbeg=.false.)
         end associate
      end subroutine kick_midpoint

   end subroutine tu4_kick_system

end submodule s_tu4_kick
