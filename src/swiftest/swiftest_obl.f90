! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_obl
   use shgrav
   real(DP), dimension(:,:), allocatable, save :: work_rp
      !! The external perturbers' positions relative to the central body in a kick, kept between kicks so that a kick
      !! allocates nothing (kick_rigid_cb)

contains


   module subroutine swiftest_obl_acc(n, GMcb, j2rp2, j4rp4, rh, lmask, aobl, rot, GMpl, aoblcb)
      !! author: David A. Minton, Kaustub Anand (2023)
      !!
      !! Compute the barycentric accelerations of bodies due to the oblateness of the central body
      !!      Returned values do not include monopole term or terms higher than J4
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: obl_acc.f90 and obl_acc_tp.f90
      !! Adapted from Hal Levison's Swift routine obl_acc.f and obl_acc_tp.f
      implicit none
      ! Arguments
      integer(I4B),             intent(in)            :: n      !! Number of bodies
      real(DP),                 intent(in)            :: GMcb   !! Central body G*Mass
      real(DP),                 intent(in)            :: j2rp2  !! J2 * R**2 for the central body
      real(DP),                 intent(in)            :: j4rp4  !! J4 * R**4 for the central body
      real(DP), dimension(:,:), intent(in)            :: rh     !! Heliocentric positions of bodies
      logical,  dimension(:),   intent(in)            :: lmask  !! Logical mask of bodies to compute aobl
      real(DP), dimension(NDIM, n), intent(out)       :: aobl   !! Barycentric acceleration of bodies due to central body oblateness
      real(DP), dimension(NDIM), intent(in)           :: rot    !! Central body spin vector (any units), which sets the pole
      real(DP), dimension(:),   intent(in),  optional :: GMpl   !! Masses of input bodies if they are not test particles
      real(DP), dimension(:),   intent(out), optional :: aoblcb
         !! Barycentric acceleration of central body (only needed if input bodies are massive)

      ! Internals
      integer(I4B) :: i
      real(DP), dimension(NDIM) :: spin_hat ! unit vector along the spin axis

      if (n == 0) return

      aobl(:,:) = 0.0_DP

      ! The field is symmetric about the spin axis (the z axis if the central body does not spin)
      spin_hat(:) = [0.0_DP, 0.0_DP, 1.0_DP]
      if (dot_product(rot(:), rot(:)) > 0.0_DP) spin_hat(:) = rot(:) / sqrt(dot_product(rot(:), rot(:)))
      do concurrent(i = 1:n)
         if (lmask(i)) call swiftest_obl_acc_one(GMcb, j2rp2, j4rp4, spin_hat(1), spin_hat(2), spin_hat(3), &
                                                 rh(1, i), rh(2, i), rh(3, i), aobl(1, i), aobl(2, i), aobl(3, i))
      end do

      if (present(GMpl) .and. present(aoblcb)) then
         aoblcb(:) = 0.0_DP
         do i = n, 1, -1
            if (lmask(i)) aoblcb(:) = aoblcb(:) - GMpl(i) * aobl(:, i) / GMcb
         end do
      end if

      return

   contains

      pure elemental subroutine swiftest_obl_acc_one(gmcb, j2rp2, j4rp4, shx, shy, shz, rx, ry, rz, ax, ay, az)
         !! The zonal acceleration of one body (swiftest_obl_acc_one.inc)
         implicit none
         include "swiftest_obl_acc_one.inc"
      end subroutine swiftest_obl_acc_one

   end subroutine swiftest_obl_acc


   module subroutine swiftest_non_spherical_cb_acc_pl(self, nbody_system, t, lreflex)
      !! author: David A. Minton
      !!
      !! Add the accelerations of massive bodies due to the oblateness of the central body to pl%ah. When lreflex is
      !! .true. (the default) the central body's reflex acceleration cb%aobl is subtracted, giving the acceleration
      !! relative to the central body needed to kick heliocentric velocities (WHM, RMVS). Integrators that kick
      !! barycentric velocities in democratic heliocentric coordinates (helio, SyMBA) must pass lreflex=.false.:
      !! there the oblateness potential depends only on the heliocentric positions, so the kick is aobl alone.
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: obl_acc.f90 and obl_acc_tp.f90
      !! Adapted from Hal Levison's Swift routine obl_acc.f and obl_acc_tp.f
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: self   !! Swiftest massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system !! Swiftest nbody system object
      real(DP), intent(in) :: t !! Time of the accelerations, which sets the central body's rotation phase
      logical, intent(in), optional :: lreflex !! Subtract the central body's reflex acceleration (default .true.)
      ! Internals
      integer(I4B) :: i, npl
      real(DP), dimension(NDIM) :: cbrot_rad, aoblcb, axis
      real(DP) :: phase

      if (self%nbody == 0) then
         nbody_system%cb%aobl = 0.0_DP
         return
      end if

      ! A central body whose figure responds deforms to its state now first (#291)
      if (nbody_system%figure_cb > 0) call swiftest_figure_deform_cb(nbody_system, t)
      associate(pl => self, cb => nbody_system%cb)
         npl = self%nbody
         if (allocated(cb%c_lm)) then
            call shgrav_acc(self, nbody_system, t)
         else
            call cb%field_frame(t, cb%rot, 0.0_DP, axis, phase)
            cbrot_rad = axis * DEG2RAD
            call swiftest_obl_acc(npl, cb%Gmass, cb%j2rp2, cb%j4rp4, pl%rh, pl%lmask, pl%aobl, cbrot_rad, pl%Gmass, cb%aobl)
         end if

         ! cb%aobl is always computed (the beginning/end-of-step values are kept for test particles); it is only
         ! subtracted from the kicks when lreflex is .true.
         aoblcb(:) = cb%aobl(:)
         if (present(lreflex)) then
            if (.not. lreflex) aoblcb(:) = 0.0_DP
         end if
#ifdef DOCONLOC
         do concurrent(i = 1:npl) shared(aoblcb, pl)
#else
         do concurrent(i = 1:npl)
#endif
            if (pl%lmask(i)) then
               pl%ah(:, i) = pl%ah(:, i) + pl%aobl(:, i) - aoblcb(:)
            end if
         end do
      end associate

      return
   end subroutine swiftest_non_spherical_cb_acc_pl


   pure module function swiftest_obl_spin_turns(nbody_system, param) result(lturns)
      !! author: David A. Minton
      !!
      !! Whether the central body's spin, and with it the axis of its non-spherical field, can turn during a step (see
      !! swiftest_obl_kick_cb_spin)
      implicit none
      class(swiftest_nbody_system), target, intent(in) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in) :: param
         !! Current run configuration parameters
      logical :: lturns

      lturns = param%lnon_spherical_cb .and. param%lrotation
      if (.not. lturns) return
      ! The flag first: this is called at every step, and only a run with rigid rotation can have an attitude
      if (param%lrigid_rotation .and. nbody_system%cb%is_rigid()) then
         ! The field of a central body with an attitude turns with it as it rotates, and under the torques
         lturns = (dot_product(nbody_system%cb%rot(:), nbody_system%cb%rot(:)) > 0.0_DP) .or. &
                  (nbody_system%pl%nbody > 0) .or. allocated(nbody_system%ext_pert)
      else
         ! The massive bodies turn it during the kicks, and external perturbers between steps
         lturns = (dot_product(nbody_system%cb%rot(:), nbody_system%cb%rot(:)) > 0.0_DP) .and. &
                  ((nbody_system%pl%nbody > 0) .or. allocated(nbody_system%ext_pert))
      end if

      return
   end function swiftest_obl_spin_turns


   module subroutine swiftest_obl_kick_cb_spin(nbody_system, param, t, dt, islot, lreflex, ltp, lext)
      !! author: David A. Minton
      !!
      !! Turns the central body's spin in a kick of length dt at time t under the reaction to the torque its non-spherical
      !! gravity exerts on the massive bodies (see swiftest_obl_cb_spin_torque), and with lext under the torque of the
      !! external perturbers on its figure too (see swiftest_ext_pert_torque_cb). It is called before the bodies' velocities
      !! are kicked, with their accelerations computed at the spin before the kick, and leaves those accelerations at the
      !! axis the kick is to use.
      !!
      !! The torque depends on the spin, whose axis is the field's pole, so the kick is the implicit midpoint rule
      !!
      !!    L1 = L0 + dt torque(S_mid),   S_mid the spin of (L0 + L1) / 2,
      !!
      !! and the bodies are kicked with the field of the axis of S_mid. This kick is undone exactly by the same kick with
      !! -dt, so the step of the orbits and spins is symmetric in time, as an explicit turn of the spin is not. The bodies'
      !! orbital angular momentum changes by -dt torque(S_mid) and the spin by +dt torque(S_mid), so the total is kept to
      !! round-off. The torque of an axisymmetric field is across the spin, and the midpoint rule then keeps the length of
      !! the spin exactly. S_mid is found by iteration: the turn in one kick is tiny, so it converges to round-off after one
      !! more evaluation of the field accelerations of the massive bodies (and of the test particles with ltp).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the kick
      real(DP),                     intent(in)    :: dt
         !! Length of the kick, which may be negative
      integer(I4B),                 intent(in)    :: islot
         !! Keep the axis of the kick for the test particles' kick at the same time: 1 in rotkbeg, 2 in rotkend, 0 not
      logical,                      intent(in)    :: lreflex
         !! The field accelerations are relative to the central body (see swiftest_non_spherical_cb_acc_pl)
      logical,                      intent(in)    :: ltp
         !! Recompute the test particles' field accelerations too, for a kick of theirs that follows at once
      logical,                      intent(in)    :: lext
         !! The external perturbers' torque on the figure turns the spin in the same kick
      ! Internals
      integer(I4B) :: i, iter
      real(DP) :: refl, lscale
      real(DP), dimension(NDIM) :: torque_pl, torque_ext, dL0, dLmid, dLnew, aoblcb_old, aoblcb_pl
      logical :: lactive_pl, lactive_ext

      ! A central body with an attitude takes its own kick: its field turns with its attitude, which the kick does not
      ! change, so the torques depend on the spin only through the instantaneous part of a figure that responds, which
      ! the implicit midpoint rule of that kick takes at the spin in its middle (kick_rigid_cb)
      if (nbody_system%cb%is_rigid()) then
         call kick_rigid_cb()
         return
      end if

      associate(cb => nbody_system%cb, pl => nbody_system%pl, tp => nbody_system%tp)
         ! The torques at the spin before the kick, from the accelerations computed for it
         call swiftest_obl_cb_spin_torque(nbody_system, param, torque_pl, lactive_pl)
         torque_ext(:) = 0.0_DP
         lactive_ext = .false.
         if (lext) call swiftest_ext_pert_torque_cb(nbody_system, param, t, cb%rotphase_at(t), torque_ext, lactive_ext)

         refl = merge(1.0_DP, 0.0_DP, lreflex)
         dL0(:) = cb%dL(:)
         dLmid(:) = dL0(:)
         lscale = sqrt(dot_product(cb%L0(:) + dL0(:), cb%L0(:) + dL0(:)))
         if (lactive_pl .or. lactive_ext) then
            ! Test particles kicked here take the current spin's axis, not that of an earlier kick at the same time
            if (ltp) then
               cb%lkbeg = .false.
               cb%lkend = .false.
            end if
            do iter = 1, ROUNDOFF_MAXITER
               dLnew(:) = dL0(:) + 0.5_DP * dt * (torque_pl(:) + torque_ext(:))
               ! The accelerations and torques in hand are those of the middle of the kick
               if (maxval(abs(dLnew(:) - dLmid(:))) <= ROUNDOFF_TOL * lscale) exit
               dLmid(:) = dLnew(:)
               cb%dL(:) = dLmid(:)
               call swiftest_obl_set_cb_rot(cb)
               ! The field accelerations for the new axis replace those for the old one
               aoblcb_old(:) = cb%aobl(:)
               if (pl%nbody > 0) then
                  do i = 1, pl%nbody
                     if (pl%lmask(i)) pl%ah(:, i) = pl%ah(:, i) - (pl%aobl(:, i) - refl * aoblcb_old(:))
                  end do
                  call pl%accel_non_spherical_cb(nbody_system, t, lreflex=lreflex)
               end if
               aoblcb_pl(:) = cb%aobl(:)
               if (ltp .and. (tp%nbody > 0)) then
                  do i = 1, tp%nbody
                     if (tp%lmask(i)) tp%ah(:, i) = tp%ah(:, i) - (tp%aobl(:, i) - refl * aoblcb_old(:))
                  end do
                  ! As in swiftest_kick_accel_total_system: the test particles take the massive bodies' reflex, which the
                  ! field routine for test particles would overwrite
                  call tp%accel_non_spherical_cb(nbody_system, t, lreflex=.false.)
                  cb%aobl(:) = aoblcb_pl(:)
                  do i = 1, tp%nbody
                     if (tp%lmask(i)) tp%ah(:, i) = tp%ah(:, i) - refl * aoblcb_pl(:)
                  end do
               end if
               call swiftest_obl_cb_spin_torque(nbody_system, param, torque_pl, lactive_pl)
               if (lactive_ext) call swiftest_ext_pert_torque_cb(nbody_system, param, t, cb%rotphase_at(t), torque_ext, &
                                                                lactive_ext)
            end do
         end if

         ! The axis of the kick, for the test particles' kick at the same time (see swiftest_obl_cb_rot_at)
         if (islot /= 0) then
            cb%dL(:) = dLmid(:)
            call swiftest_obl_set_cb_rot(cb)
            if (islot == 1) then
               cb%rotkbeg(:) = cb%rot(:)
               cb%tkbeg = t
               cb%lkbeg = .true.
            else
               cb%rotkend(:) = cb%rot(:)
               cb%tkend = t
               cb%lkend = .true.
            end if
            ! The central body's reflex kept for that kick is the one at this axis
            if (pl%nbody > 0) then
               if (t == pl%tbeg) cb%aoblbeg(:) = cb%aobl(:)
               if (t == pl%tend) cb%aoblend(:) = cb%aobl(:)
            end if
         end if

         ! The spin at the end of the kick. The massive bodies' part is kept as its value at the start plus the change since
         ! then, as for discards (see symba_discard_pl); the perturbers' part is booked in the ledger
         cb%dL(:) = dL0(:) + dt * torque_pl(:)
         call swiftest_obl_keep_cb_spin_length(cb, dL0)
         if (lactive_ext) call swiftest_ext_pert_apply_torque_cb(nbody_system, param, torque_ext, dt)
      end associate

      return

   contains

      subroutine kick_rigid_cb()
         !! author: David A. Minton
         !!
         !! The kick of a central body with an attitude, the kick of its Lie-Poisson splitting (#291). It first rotates
         !! freely to the time of the kick, at which the accelerations were computed with its field (see
         !! swiftest_obl_cb_attitude_at); then its spin angular momentum changes by dt times the reaction to the torque of
         !! its field on the massive bodies and, with lext, by the torque of the perturbers on its figure. The instantaneous
         !! part of a figure that responds follows the spin, so those torques and the bodies' accelerations are taken at the
         !! spin in the middle of the kick (swiftest_figure_cb_kick_midpoint).
         implicit none
         ! Internals
         real(DP) :: phase
         real(DP), dimension(NDIM) :: axis
         real(DP), dimension(3,3) :: dtensor
         real(DP), dimension(NDIM, 0) :: none
         logical :: lchange
         integer(I4B) :: np

         associate(cb => nbody_system%cb, pl => nbody_system%pl)
            call cb%drift_attitude(t)
            call swiftest_obl_cb_spin_torque(nbody_system, param, torque_pl, lactive_pl)
            torque_ext(:) = 0.0_DP
            lactive_ext = .false.
            np = 0
            if (lext) then
               np = nbody_system%ext_pert%npert
               if (allocated(work_rp)) then
                  if (size(work_rp, 2) < np) deallocate(work_rp)
               end if
               if (.not. allocated(work_rp)) allocate(work_rp(NDIM, np))
               call swiftest_ext_pert_positions_cb(nbody_system%ext_pert, t, cb%Gmass, pl%nbody, pl%Gmass, pl%rh, &
                                                   work_rp(:, 1:np))
               call cb%field_frame(t, cb%rot, cb%rotphase_at(t), axis, phase)
               call swiftest_ext_pert_torque_cb(nbody_system, param, t, phase, torque_ext, lactive_ext, work_rp(:, 1:np))
            end if
            if (lactive_ext) then
               call swiftest_figure_cb_kick_midpoint(nbody_system, param, dt, lactive_pl, work_rp(:, 1:np), torque_pl, torque_ext, dtensor, &
                                                     lchange)
            else if (lactive_pl) then
               call swiftest_figure_cb_kick_midpoint(nbody_system, param, dt, lactive_pl, none, torque_pl, torque_ext, &
                                                     dtensor, lchange)
            else
               lchange = .false.
            end if
            if (lchange .and. lactive_pl) call swiftest_figure_cb_kick_pull(nbody_system, dtensor, lreflex, ltp)
            ! The central body's reflex kept for the test particles' kick at the same time
            if ((islot /= 0) .and. (pl%nbody > 0)) then
               if (t == pl%tbeg) cb%aoblbeg(:) = cb%aobl(:)
               if (t == pl%tend) cb%aoblend(:) = cb%aobl(:)
            end if
            if (lactive_pl) call swiftest_obl_add_cb_spin(cb, dt * torque_pl(:))
            if (lactive_ext) call swiftest_ext_pert_apply_torque_cb(nbody_system, param, torque_ext, dt)
            if (cb%ldrift) call cb_instant_turn(cb, dt, islot)
         end associate

         return
      end subroutine kick_rigid_cb

   end subroutine swiftest_obl_kick_cb_spin


   pure module function swiftest_obl_cb_rot_at(self, t) result(rot)
      !! author: David A. Minton
      !!
      !! The spin whose axis is the pole of the central body's field at time t. A massive bodies' kick at t turns the spin
      !! and uses the axis of the middle of that turn (see swiftest_obl_kick_cb_spin); the test particles' kick at the same
      !! time takes that axis too, so that their step is symmetric in time as well. At other times it is the current spin.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: self
         !! Swiftest central body object
      real(DP),           intent(in) :: t
         !! Time
      real(DP), dimension(NDIM) :: rot
         !! Spin (deg / TU) whose axis the field takes at t

      if (self%lkbeg .and. (t == self%tkbeg)) then
         rot(:) = self%rotkbeg(:)
      else if (self%lkend .and. (t == self%tkend)) then
         rot(:) = self%rotkend(:)
      else
         rot(:) = self%rot(:)
      end if

      return
   end function swiftest_obl_cb_rot_at


   pure module function swiftest_obl_cb_is_rigid(self) result(lrigid)
      !! author: David A. Minton
      !!
      !! Whether the central body rotates as a rigid body: it has an attitude (#291)
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: self   !! Swiftest central body object
      ! Result
      logical                        :: lrigid !! True if the central body has an attitude

      lrigid = any(self%attitude(:) /= 0.0_DP)

      return
   end function swiftest_obl_cb_is_rigid


   pure function cb_body_spin(cb) result(w)
      !! author: David A. Minton
      !!
      !! Angular velocity in the principal frame of a central body with an attitude, from its spin angular momentum
      !! (L0 + dL) and its full inertia tensor, at attitude_t (zero without a moment of inertia). With a fluid core it is
      !! that of the mantle, whose angular momentum is the total less the core's, with the moments Ip - core_inertia.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: cb !! Swiftest central body object
      ! Result
      real(DP), dimension(NDIM)      :: w  !! Angular velocity in the principal frame (rad / TU)
      ! Internals
      real(DP), dimension(3,3)  :: pm
      real(DP), dimension(NDIM) :: L

      w(:) = 0.0_DP
      if (cb%mass * cb%radius**2 <= 0.0_DP .or. any(cb%Ip(:) <= 0.0_DP)) return
      ! Local arrays rather than expressions in matmul, which gfortran would put in temporaries on the heap
      pm = rigid_body_principal_matrix(cb%attitude, cb%principal)
      L(:) = swiftest_obl_cb_mantle_momentum(cb)
      w(:) = matmul(L, pm)
      w(:) = w(:) / (cb%Ip(:) - cb%core_inertia)

      return
   end function cb_body_spin


   subroutine cb_instant_turn(cb, h, islot)
      !! author: David A. Minton
      !!
      !! Turns a central body whose figure has an instantaneous part through the part of its rotation that its drift
      !! leaves out (figure_drift_frame). The body turns with the angular velocity of its whole tensor,
      !! instantaneous part included (cb_tisserand_spin), but it drifts in the moments of the part it carries and of the
      !! moment of the instantaneous part about its spin; the rest of that part is held by the tides, which do not turn with
      !! the body. The difference of the two angular velocities, taken after the kick that starts a step, turns it for the
      !! time h of that kick then, and for as long again at the end of the drift, before the field of the kick that ends
      !! the step is found (swiftest_figure_deform_cb), so that the step stays symmetric in time. The kick that ends a
      !! step leaves it be; a kick that is neither turns it for its own time.
      implicit none
      class(swiftest_cb), intent(inout) :: cb    !! Swiftest central body object
      real(DP),           intent(in)    :: h     !! Length of the kick
      integer(I4B),       intent(in)    :: islot !! 1 for the kick that starts a step, 2 for the one that ends it, else 0
      real(DP), dimension(NDIM) :: dw

      if (islot == 2) return
      dw(:) = swiftest_obl_cb_instant_rot(cb)
      if (islot == 1) cb%turn_dt = h
      call swiftest_obl_cb_turn(cb, dw, h)
   end subroutine cb_instant_turn


   pure module function swiftest_obl_cb_instant_rot(cb) result(w)
      !! author: David A. Minton
      !!
      !! The part of the angular velocity of a central body whose figure has an instantaneous part that its drift leaves
      !! out: that of its whole tensor (cb_tisserand_spin) less that of its drift (swiftest_obl_cb_drift_rot)
      implicit none
      class(swiftest_cb), intent(in) :: cb !! Swiftest central body object
      real(DP), dimension(NDIM)      :: w  !! Angular velocity, inertial frame (rad / TU)

      w(:) = cb_tisserand_spin(cb) - swiftest_obl_cb_drift_rot(cb)
   end function swiftest_obl_cb_instant_rot


   pure module function swiftest_obl_cb_drift_rot(cb) result(w)
      !! author: David A. Minton
      !!
      !! The angular velocity in the inertial frame with which a central body that turns in the drift frame of its figure
      !! drifts now (figure_drift_frame)
      implicit none
      class(swiftest_cb), intent(in) :: cb !! Swiftest central body object
      real(DP), dimension(NDIM)      :: w  !! Angular velocity, inertial frame (rad / TU)
      real(DP), dimension(3,3)  :: pm
      real(DP), dimension(NDIM) :: L, im

      w(:) = 0.0_DP
      if (cb%mass * cb%radius**2 <= 0.0_DP) return
      ! Local arrays rather than expressions in matmul, which gfortran would put in temporaries on the heap
      pm = rigid_body_principal_matrix(cb%attitude, cb%drift_principal)
      L(:) = swiftest_obl_cb_mantle_momentum(cb)
      L(:) = matmul(L, pm)
      im(:) = cb%drift_Ip(:) - cb%core_inertia
      im(:) = im(:) + rigid_body_spin_moment(im, L, cb%drift_mu, cb%drift_kspin)
      L(:) = L(:) / im(:)
      w(:) = matmul(pm, L)
   end function swiftest_obl_cb_drift_rot


   module subroutine swiftest_obl_cb_turn(cb, dw, h)
      !! author: David A. Minton
      !!
      !! Turns a central body with an attitude in the inertial frame with the angular velocity dw over a time h, and sets
      !! its spin at the new attitude
      implicit none
      class(swiftest_cb),        intent(inout) :: cb !! Swiftest central body object
      real(DP), dimension(NDIM), intent(in)    :: dw !! Angular velocity of the turn, inertial frame (rad / TU)
      real(DP),                  intent(in)    :: h  !! Its time
      real(DP) :: dwmag

      dwmag = norm2(dw)
      if (dwmag * abs(h) <= 0.0_DP) return
      cb%attitude(:) = rigid_body_quat_mul(rigid_body_axis_quat(dw / dwmag, dwmag * h), cb%attitude)
      cb%attitude(:) = cb%attitude(:) / norm2(cb%attitude)
      call swiftest_obl_set_cb_rot(cb)
   end subroutine swiftest_obl_cb_turn


   pure module function swiftest_obl_cb_spin_at(cb, dL) result(w)
      !! author: David A. Minton
      !!
      !! The angular velocity of a central body whose figure has an instantaneous part (cb_tisserand_spin) were the change
      !! of its spin angular momentum dL, without setting its spin: the implicit midpoint rule of its kicks takes it at a
      !! trial spin (swiftest_figure_cb_kick_midpoint)
      implicit none
      class(swiftest_cb),        intent(in) :: cb !! Swiftest central body object
      real(DP), dimension(NDIM), intent(in) :: dL !! Change of its spin angular momentum since the start
      real(DP), dimension(NDIM)             :: w  !! Angular velocity, inertial frame (rad / TU)

      w(:) = cb_tisserand_spin(cb, dL)
   end function swiftest_obl_cb_spin_at


   pure module function swiftest_obl_cb_mantle_momentum(cb, dL) result(l)
      !! author: David A. Minton
      !!
      !! The spin angular momentum of the mantle of a central body, per unit mass * radius**2 (that is, as an angular
      !! velocity times a moment of inertia in units of mass * radius**2), in the inertial frame: its whole spin angular
      !! momentum less that of its fluid core. Its mass and radius must be positive
      implicit none
      class(swiftest_cb),        intent(in)           :: cb !! Swiftest central body object
      real(DP), dimension(NDIM), intent(in), optional :: dL !! Change of its spin angular momentum since the start, in place of dL
      real(DP), dimension(NDIM)                       :: l  !! Mantle spin angular momentum / (mass * radius**2) (rad / TU)

      if (present(dL)) then
         l(:) = (cb%L0(:) + dL(:)) / (cb%mass * cb%radius**2) - cb%core_inertia * cb%core_rot(:) * DEG2RAD
      else
         l(:) = (cb%L0(:) + cb%dL(:)) / (cb%mass * cb%radius**2) - cb%core_inertia * cb%core_rot(:) * DEG2RAD
      end if
   end function swiftest_obl_cb_mantle_momentum


   pure module subroutine swiftest_obl_cb_copy_field(self, src)
      !! author: David A. Minton
      !!
      !! Copies the field of a central body and the rotation that orients it from another, as the planetocentric central
      !! body of RMVS carries the heliocentric one's for the heliocentric forces on the test particles in an encounter
      !! (rmvs_kick_getacch_tp). A central body with an attitude takes all that its free rotation through the step uses
      !! (swiftest_obl_cb_attitude_at): its mass, moments, frames, spin angular momentum and fluid core.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(inout) :: self !! Central body that takes the field
      class(swiftest_cb), intent(in)    :: src  !! Central body whose field it takes

      self%rot(:) = src%rot(:)
      self%j2rp2 = src%j2rp2
      self%j4rp4 = src%j4rp4
      self%radius = src%radius
      if (allocated(src%c_lm)) self%c_lm = src%c_lm
      if (.not. src%is_rigid()) return
      self%mass = src%mass
      self%attitude(:) = src%attitude(:)
      self%attitude_t = src%attitude_t
      self%principal(:) = src%principal(:)
      self%Ip(:) = src%Ip(:)
      self%L0(:) = src%L0(:)
      self%dL(:) = src%dL(:)
      self%ldrift = src%ldrift
      self%drift_Ip(:) = src%drift_Ip(:)
      self%drift_principal(:) = src%drift_principal(:)
      self%drift_mu = src%drift_mu
      self%drift_kspin = src%drift_kspin
      self%rest_spin(:) = src%rest_spin(:)
      self%turn_dt = src%turn_dt
      self%core_inertia = src%core_inertia
      self%core_friction = src%core_friction
      self%core_rot(:) = src%core_rot(:)
      self%lcore_rot = src%lcore_rot
   end subroutine swiftest_obl_cb_copy_field


   pure module function swiftest_obl_cb_takes_torque(cb, lrigid) result(ltakes)
      !! author: David A. Minton
      !!
      !! Whether the spin of the central body takes the torque on its field. The field of a central body with an attitude
      !! is oriented by it, spinning or not, so it needs only its moments. The pole of the field of one without is its spin
      !! axis, so one that does not spin has no axis to turn: its field keeps its pole on the z axis and takes no torque.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: cb     !! Swiftest central body object
      logical,            intent(in) :: lrigid !! It has an attitude (cb%is_rigid)
      ! Result
      logical                        :: ltakes !! Its spin takes the torque

      if (lrigid) then
         ltakes = all(cb%Ip(:) > 0.0_DP) .and. (cb%mass * cb%radius**2 > 0.0_DP)
      else
         ltakes = (dot_product(cb%rot(:), cb%rot(:)) > 0.0_DP) .and. (cb%Ip(3) * cb%mass * cb%radius**2 > 0.0_DP)
      end if
   end function swiftest_obl_cb_takes_torque


   pure function cb_tisserand_spin(cb, dL) result(w)
      !! author: David A. Minton
      !!
      !! Angular velocity in the inertial frame of a central body whose figure has an instantaneous part, from its spin
      !! angular momentum L and its full tensor in which the part that follows the spin is that of w itself:
      !! L = (I - k_s s(w_eq) + k_s s(w)) w = (I - k_s s(w_eq) + m) w, m = 2 k_s w^2 / 3, as s(w) w = 2 w^2 w / 3. In
      !! the principal frame of I, with the core taken out, the matrix is the diagonal D = I - c + k_s w_eq^2 / 3 + m less
      !! k_s w_eq w_eq, whose inverse is that of D and a term of rank one (Sherman-Morrison), so Newton's method for m
      !! takes no matrix (rigid_body_spin_moment for a figure without the term of rank one).
      implicit none
      class(swiftest_cb),        intent(in)           :: cb !! Swiftest central body object
      real(DP), dimension(NDIM), intent(in), optional :: dL !! Change of the spin angular momentum, in place of cb%dL
      real(DP), dimension(NDIM)                       :: w  !! Angular velocity, inertial frame (rad / TU)
      real(DP), dimension(3,3)  :: pm
      real(DP), dimension(NDIM) :: lp, e, d, ed, x
      real(DP)                  :: ks, m, dm, se
      integer(I4B)              :: iter

      w(:) = 0.0_DP
      if (cb%mass * cb%radius**2 <= 0.0_DP) return
      pm = rigid_body_principal_matrix(cb%attitude, cb%principal)
      lp(:) = swiftest_obl_cb_mantle_momentum(cb, dL)
      lp(:) = matmul(lp, pm)
      e(:) = cb%rest_spin(:)
      ks = 1.5_DP * cb%drift_kspin
      m = cb%drift_kspin * dot_product(e, e)
      do iter = 1, ROUNDOFF_MAXITER
         d(:) = cb%Ip(:) - cb%core_inertia + ks * dot_product(e, e) / 3 + m
         ed(:) = e(:) / d(:)
         se = ks / (1 - ks * dot_product(e, ed))
         w(:) = lp(:) / d(:) + se * dot_product(ed, lp) * ed(:)
         x(:) = w(:) / d(:) + se * dot_product(ed, w) * ed(:)
         dm = (m - cb%drift_kspin * dot_product(w, w)) / (1 + 2 * cb%drift_kspin * dot_product(w, x))
         m = m - dm
         if (abs(dm) <= ROUNDOFF_TOL * maxval(cb%Ip)) exit
      end do
      w(:) = matmul(pm, w)
   end function cb_tisserand_spin


   pure module function swiftest_obl_cb_attitude_at(self, t) result(q)
      !! author: David A. Minton
      !!
      !! The attitude of the central body at time t: it rotates freely from its attitude at attitude_t with its spin
      !! angular momentum, by the exact torque-free flow (rigid_body_free_flow). The torques change its spin only in kicks,
      !! each of which first rotates it to the time of the kick (swiftest_obl_cb_drift_attitude), so this is the drift
      !! of the Lie-Poisson splitting at whatever times an integrator kicks. A fluid core keeps its angular velocity
      !! meanwhile, and the mantle turns freely with the moments Ip - core_inertia (swiftest_spin_rigid_drift). A figure
      !! with an instantaneous part turns in its drift frame instead (figure_drift_frame), with its angular
      !! momentum.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(in) :: self !! Swiftest central body object
      real(DP),           intent(in) :: t    !! Time
      ! Result
      real(DP), dimension(4)         :: q    !! Attitude quaternion at t
      ! Internals
      real(DP), dimension(NDIM) :: w

      q(:) = self%attitude(:)
      if ((t == self%attitude_t) .or. (.not. self%is_rigid())) return
      if (self%ldrift .and. (self%mass * self%radius**2 > 0.0_DP)) then
         w(:) = swiftest_obl_cb_mantle_momentum(self)
         call rigid_body_free_flow_momentum(self%drift_Ip - self%core_inertia, self%drift_principal, q, w, &
                                            t - self%attitude_t, self%drift_mu, self%drift_kspin)
         return
      end if
      w(:) = cb_body_spin(self)
      call rigid_body_free_flow_framed(self%Ip - self%core_inertia, self%principal, q, w, t - self%attitude_t)

      return
   end function swiftest_obl_cb_attitude_at


   module subroutine swiftest_obl_cb_drift_attitude(self, t)
      !! author: David A. Minton
      !!
      !! Rotates a central body with an attitude freely to time t, so that a change of its spin there starts from its
      !! attitude at t (see swiftest_obl_cb_attitude_at), and sets its spin vector there
      implicit none
      ! Arguments
      class(swiftest_cb), intent(inout) :: self !! Swiftest central body object
      real(DP),           intent(in)    :: t    !! Time to rotate to

      if ((t == self%attitude_t) .or. (.not. self%is_rigid())) return
      self%attitude(:) = self%attitude_at(t)
      self%attitude_t = t
      call swiftest_obl_set_cb_rot(self)

      return
   end subroutine swiftest_obl_cb_drift_attitude


   pure module subroutine swiftest_obl_cb_field_frame(self, t, axis_spin, phase_spin, axis, phase)
      !! author: David A. Minton
      !!
      !! The pole and rotation phase that orient the central body's field at time t. Without an attitude they are the
      !! ones given, which each caller takes from the spin axis and the rotation phase as it always has. With one, the
      !! pole is the third principal axis and the phase is the angle of the first principal axis from the node of the
      !! equator (the frame of shgrav_body_frame), so the field routines evaluate the field in the principal frame.
      implicit none
      ! Arguments
      class(swiftest_cb),        intent(in)  :: self       !! Swiftest central body object
      real(DP),                  intent(in)  :: t          !! Time
      real(DP), dimension(NDIM), intent(in)  :: axis_spin  !! Pole without an attitude (its spin, any units)
      real(DP),                  intent(in)  :: phase_spin !! Rotation phase without an attitude (degrees)
      real(DP), dimension(NDIM), intent(out) :: axis       !! Pole of the field (any units)
      real(DP),                  intent(out) :: phase      !! Rotation phase from the node of the equator (degrees)

      if (.not. self%is_rigid()) then
         axis(:) = axis_spin(:)
         phase = phase_spin
         return
      end if
      call swiftest_figure_frame(rigid_body_quat_to_matrix(self%attitude_at(t)), axis, phase)

      return
   end subroutine swiftest_obl_cb_field_frame


   module subroutine swiftest_obl_set_cb_rot(cb)
      !! author: David A. Minton
      !!
      !! Sets the central body's spin from its angular momentum, kept as the value at the start plus the change since then
      !! (L0 + dL), and its current moment of inertia. Every place that sets the spin this way calls this one routine. This
      !! file is compiled without fast math, so the same L0, dL and moment of inertia always give the same spin to the last
      !! bit. A copy of the formula in a file compiled with fast math can round differently, and then setting the spin again
      !! with nothing changed would change the system's angular momentum by that rounding. With a SyMBA body under the J2
      !! kick, which sets the spin every step, those differences added up to a steady drift.
      implicit none
      ! Arguments
      class(swiftest_cb), intent(inout) :: cb
         !! Swiftest central body object
      ! Internals
      real(DP)                  :: Icb
      real(DP), dimension(3,3)  :: pm
      real(DP), dimension(NDIM) :: w

      ! A central body with an attitude has its full inertia tensor. The attitude is tested here rather than through
      ! is_rigid, as this runs in every kick of the small-system fast path, where a call costs. The function results go
      ! to local arrays first: passed to matmul directly, gfortran puts them in temporaries on the heap.
      if (any(cb%attitude(:) /= 0.0_DP)) then
         if (cb%ldrift) then
            cb%rot(:) = cb_tisserand_spin(cb) * RAD2DEG
            return
         else
            pm = rigid_body_principal_matrix(cb%attitude, cb%principal)
            w = cb_body_spin(cb)
         end if
         cb%rot(:) = matmul(pm, w) * RAD2DEG
         return
      end if
      Icb = cb%Ip(3) * cb%mass * cb%radius**2
      if (Icb <= 0.0_DP) return
      cb%rot(:) = cb%L0(:) * RAD2DEG / Icb + cb%dL(:) * RAD2DEG / Icb

      return
   end subroutine swiftest_obl_set_cb_rot


   module subroutine swiftest_obl_keep_cb_spin_length(cb, dLbefore)
      !! author: David A. Minton
      !!
      !! Books the change of the length of the central body's spin angular momentum made by the change of cb%dL from
      !! dLbefore, and sets the spin to that length, then sets the spin rate (swiftest_obl_set_cb_rot). Every change of
      !! cb%dL goes through here.
      !!
      !! The length changes by \( \Delta |L| = (2 L + \Delta L) \cdot \Delta L / (|L + \Delta L| + |L|) \), written in the
      !! change itself, so that it is as precise as \( \Delta L \) is. The turns of the spin under a torque across it (the
      !! implicit midpoint rule of swiftest_obl_kick_cb_spin and swiftest_ext_pert_spin_cb) keep its length exactly in exact
      !! arithmetic, and this adds no more than the rounding of the small \( \Delta L \) to the length. Correcting the vector's
      !! length to \( |L_0| + \Delta|L|_{\mathrm{total}} \) keeps its rounding from adding up: without it, the length took a random
      !! walk of about the rounding of |L| at every step, and for a planet, whose spin energy is millions of times the
      !! orbital energy of its satellites, that was the largest numerical error in the energy (issue #288). A torque along
      !! the spin (tides, or the tesseral part of a spherical harmonic field) changes the length as it should.
      implicit none
      ! Arguments
      class(swiftest_cb),        intent(inout) :: cb
         !! Swiftest central body object, with cb%dL just changed
      real(DP), dimension(NDIM), intent(in)    :: dLbefore
         !! cb%dL before the change
      ! Internals
      real(DP), dimension(NDIM) :: Lold, Lnew, inc
      real(DP) :: nold, nnew, excess

      inc(:) = cb%dL(:) - dLbefore(:)
      if (any(inc(:) /= 0.0_DP)) then
         Lold(:) = cb%L0(:) + dLbefore(:)
         Lnew(:) = cb%L0(:) + cb%dL(:)
         nold = sqrt(dot_product(Lold, Lold))
         nnew = sqrt(dot_product(Lnew, Lnew))
         if (nold + nnew > 0.0_DP) cb%dLmag = cb%dLmag + dot_product(2 * Lold(:) + inc(:), inc(:)) / (nold + nnew)
         ! The length is corrected by a small change of cb%dL along the spin, not by rescaling L0 + dL: that would round
         ! cb%dL to the precision of |L| at every step and turn the axis by as much
         excess = swiftest_obl_cb_spin_length_change(cb%L0, cb%dL) - cb%dLmag
         if (nnew > 0.0_DP) cb%dL(:) = cb%dL(:) - excess * (Lnew(:) / nnew)
      end if
      call swiftest_obl_set_cb_rot(cb)

      return
   end subroutine swiftest_obl_keep_cb_spin_length


   module subroutine swiftest_obl_add_cb_spin(cb, inc)
      !! author: David A. Minton
      !!
      !! Adds a change to the central body's spin angular momentum (cb%dL), with its length kept by
      !! swiftest_obl_keep_cb_spin_length
      implicit none
      ! Arguments
      class(swiftest_cb),        intent(inout) :: cb
         !! Swiftest central body object
      real(DP), dimension(NDIM), intent(in)    :: inc
         !! Change of its spin angular momentum
      ! Internals
      real(DP), dimension(NDIM) :: before

      before(:) = cb%dL(:)
      cb%dL(:) = cb%dL(:) + inc(:)
      call swiftest_obl_keep_cb_spin_length(cb, before)

      return
   end subroutine swiftest_obl_add_cb_spin


   pure module function swiftest_obl_cb_spin_length_change(L0, dL) result(dLmag)
      !! author: David A. Minton
      !!
      !! |L0 + dL| - |L0|, written in dL so that a small change of a large spin keeps its precision: the change of the length
      !! of the central body's spin, for a state that does not carry it (cb%dLmag)
      implicit none
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: L0
         !! Spin angular momentum at the start
      real(DP), dimension(NDIM), intent(in) :: dL
         !! Change in it since then
      ! Result
      real(DP)                              :: dLmag
         !! |L0 + dL| - |L0|
      ! Internals
      real(DP) :: n0, n1

      n0 = sqrt(dot_product(L0, L0))
      n1 = sqrt(dot_product(L0 + dL, L0 + dL))
      dLmag = 0.0_DP
      if (n0 + n1 > 0.0_DP) dLmag = dot_product(2 * L0 + dL, dL) / (n0 + n1)

      return
   end function swiftest_obl_cb_spin_length_change


   pure module subroutine swiftest_obl_cb_spin_torque(nbody_system, param, torque, lactive)
      !! author: David A. Minton
      !!
      !! The torque on the central body's spin from the reaction to its non-spherical gravity on the massive bodies, from
      !! the field accelerations last computed for them (pl%aobl). The force m_i * aobl_i on body i comes from the central
      !! body's shape, so the central body feels the opposite force at its centre and the torque -sum_i rh_i x (m_i * aobl_i)
      !! about it. Without this the bodies' orbital angular momentum changes and nothing balances it, unless the field is
      !! symmetric about the axis of total angular momentum. Test particles have no mass and exert no torque. lactive is
      !! false, and the torque zero, unless rotation is tracked and the central body spins with a moment of inertia.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(in)  :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)  :: param
         !! Current run configuration parameters
      real(DP), dimension(NDIM),    intent(out) :: torque
         !! Torque on the central body's spin
      logical,                      intent(out) :: lactive
         !! True if the central body's spin takes the torque
      ! Internals
      integer(I4B) :: i

      torque(:) = 0.0_DP
      lactive = .false.
      if (.not. (param%lnon_spherical_cb .and. param%lrotation)) return

      associate(cb => nbody_system%cb, pl => nbody_system%pl)
         if (pl%nbody == 0) return
         if (.not. allocated(pl%aobl)) return
         if (.not. swiftest_obl_cb_takes_torque(cb, cb%is_rigid())) return
         lactive = .true.
         do i = 1, pl%nbody
            if (pl%lmask(i)) torque(:) = torque(:) - pl%mass(i) * (pl%rh(:, i) .cross. pl%aobl(:, i))
         end do
      end associate

      return
   end subroutine swiftest_obl_cb_spin_torque


   module subroutine swiftest_non_spherical_cb_acc_tp(self, nbody_system, t, lreflex)
      !! author: David A. Minton
      !!
      !! Add the accelerations of test particles due to the oblateness of the central body to tp%ah. See
      !! swiftest_non_spherical_cb_acc_pl for the meaning of lreflex (default .true.).
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: obl_acc.f90 and obl_acc_tp.f90
      !! Adapted from Hal Levison's Swift routine obl_acc.f and obl_acc_tp.f
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: self   !! Swiftest test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system !! Swiftest nbody system object
      real(DP), intent(in) :: t !! Time of the accelerations, which sets the central body's rotation phase
      logical, intent(in), optional :: lreflex !! Subtract the central body's reflex acceleration (default .true.)
      ! Internals
      real(DP), dimension(NDIM)                   :: aoblcb, cbrot_rad, axis
      real(DP)                                    :: phase
      integer(I4B) :: i, ntp
      logical :: lsubtract

      if (self%nbody == 0) return

      associate(tp => self, cb => nbody_system%cb)
         ntp = self%nbody
         if (allocated(cb%c_lm)) then
            call shgrav_acc(self, nbody_system, t)
         else
            ! The axis of the massive bodies' kick at time t, if there was one (see swiftest_obl_cb_rot_at)
            call cb%field_frame(t, cb%rot_at(t), 0.0_DP, axis, phase)
            cbrot_rad = axis * DEG2RAD
            call swiftest_obl_acc(ntp, cb%Gmass, cb%j2rp2, cb%j4rp4, tp%rh, tp%lmask, tp%aobl, cbrot_rad)
         end if
         lsubtract = .true.
         if (present(lreflex)) lsubtract = lreflex
         ! The central body's reflex at time t: that kept with the massive bodies' positions at either end of the step,
         ! or else the one last computed
         if ((nbody_system%pl%nbody == 0) .or. (.not. lsubtract)) then
            aoblcb = 0.0_DP
         else if (t == nbody_system%pl%tbeg) then
            aoblcb = cb%aoblbeg
         else if (t == nbody_system%pl%tend) then
            aoblcb = cb%aoblend
         else
            aoblcb = cb%aobl
         end if

#ifdef DOCONLOC
         do concurrent(i = 1:ntp) shared(tp, aoblcb)
#else
         do concurrent(i = 1:ntp)
#endif
            if (tp%lmask(i)) then
               tp%ah(:, i) = tp%ah(:, i) + tp%aobl(:, i) - aoblcb(:)
            end if
         end do

      end associate

      return
   end subroutine swiftest_non_spherical_cb_acc_tp


   module subroutine swiftest_obl_pot_system(self)
      !! author: David A. Minton
      !!
      !! Compute the contribution to the total gravitational potential due solely to the oblateness of the central body
      !!    Returned value does not include monopole term
      !!
      !!    Reference: MacMillan, W. D. 1958. The Theory of the Potential, (Dover Publications), 363.
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: obl_pot.f90
      !! Adapted from Hal Levison's Swift routine obl_pot.f
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout)  :: self   !! Swiftest nbody system object
      ! Internals
      integer(I4B) :: i, npl
      real(DP), dimension(self%pl%nbody) :: oblpot_arr
      real(DP), dimension(NDIM) :: spin_hat, axis
      real(DP) :: phase

      associate(nbody_system => self, pl => self%pl, cb => self%cb)
         nbody_system%oblpot = 0.0_DP
         npl = self%pl%nbody
         if (npl == 0) return
         if (.not. any(pl%lmask(1:npl))) return

         if (allocated(cb%c_lm)) then
            call shgrav_pot_system(self)
            return
         end if ! else (make compatible with coarray syntax below)

         ! The pole of the field is the spin axis, as in swiftest_obl_acc (the z axis if the central body does not spin)
         call cb%field_frame(self%t, cb%rot, 0.0_DP, axis, phase)
         spin_hat(:) = [0.0_DP, 0.0_DP, 1.0_DP]
         if (dot_product(axis(:), axis(:)) > 0.0_DP) spin_hat(:) = axis(:) / sqrt(dot_product(axis(:), axis(:)))

#ifdef DOCONLOC
         do concurrent (i = 1:npl) shared(cb, pl, oblpot_arr, spin_hat)
#else
         do concurrent (i = 1:npl)
#endif
            if (pl%lmask(i)) then
               ! The field is symmetric about the spin axis, so the height above the equator is the component along it
               oblpot_arr(i) = swiftest_obl_pot_one(cb%Gmass, pl%mass(i), cb%j2rp2, cb%j4rp4, dot_product(pl%rh(:, i), spin_hat), &
                                                    1.0_DP / sqrt(dot_product(pl%rh(:, i), pl%rh(:, i))))
            end if
         end do

         ! end if (uncomment when compatible with coarray syntax above)

         nbody_system%oblpot = sum(oblpot_arr, pl%lmask(1:npl))
      end associate

      return
   end subroutine swiftest_obl_pot_system


   elemental module function swiftest_obl_pot_one(GMcb, Mpl, j2rp2, j4rp4, zh, irh) result(oblpot)
      !! author: David A. Minton
      !!
      !! Compute the contribution to the total gravitational potential due solely to the oblateness of the central body from a
      !! single massive body
      !!    Returned value does not include monopole term or terms higher than J4
      !!
      !!    Reference: MacMillan, W. D. 1958. The Theory of the Potential, (Dover Publications), 363.
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: obl_pot.f90
      !! Adapted from Hal Levison's Swift routine obl_pot.f
      implicit none
      ! Arguments
      real(DP),     intent(in)  :: GMcb   !! G*mass of the central body
      real(DP),     intent(in)  :: Mpl    !! mass of the massive body
      real(DP),     intent(in)  :: j2rp2  !! J_2 / R**2 of the central body
      real(DP),     intent(in)  :: j4rp4  !! J_2 / R**4 of the central body
      real(DP),     intent(in)  :: zh     !! Component of the heliocentric position of the massive body along the spin axis
      real(DP),     intent(in)  :: irh    !! Inverse of the heliocentric distance magnitude of the massive body
      ! Result
      real(DP)                  :: oblpot !! Gravitational potential

      ! Internals
      real(DP)                  :: rinv2, t0, t1, t2, t3, p2, p4

      rinv2 = irh**2
      t0 = GMcb * Mpl * rinv2 * irh
      t1 = j2rp2
      t2 = zh**2 * rinv2
      t3 = j4rp4 * rinv2
      p2 = 0.5_DP * (3 * t2 - 1.0_DP)
      p4 = 0.125_DP * ((35 * t2 - 30.0_DP) * t2 + 3.0_DP)
      oblpot = t0 * (t1 * p2 + t3 * p4)

      return
   end function swiftest_obl_pot_one

end submodule s_swiftest_obl
