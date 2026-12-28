! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (swiftest) s_swiftest_figure
   !! The gravity of the figures of the massive bodies that rotate as rigid bodies (#291): the degree-2 field of each
   !! one's inertia tensor pulls on every other body and torques the figure, applied as an operator that brackets the
   !! orbital step of any integrator, as the tides are.
   use rigid_body
   use swiftest_arrow_store, only: swiftest_arrow_write_figures
   use shgrav
   implicit none
   ! Work arrays of figure_forces (index 0 is the central body). They are kept between calls because gfortran puts automatic
   ! arrays on the heap.
   real(DP), dimension(:,:), allocatable, save :: figure_acc_sum, figure_rel, figure_acc, figure_sh, figure_rel_tp, figure_acc_tp, &
                                                  figure_sh_tp, figure_acc_tp_sum, figure_torque, figure_torque_ext
   logical,  dimension(:),   allocatable, save :: figure_mask, figure_mask_tp
   real(DP), dimension(:),   allocatable, save :: figure_wt
   ! Work arrays of the perturbers and the bodies that raise tides on a figure, kept between calls for the same reason
   real(DP), dimension(:,:), allocatable, save :: work_rpert, work_vpert, work_d, work_v, work_acc
   real(DP), dimension(:),   allocatable, save :: work_gsrc, work_wt
   ! Rates of the relaxation modes of a figure in swiftest_rotation_ode_rates, packed (rigid_body_tensor_six), and the positions,
   ! accelerations and harmonic accelerations of the points of swiftest_figure_acc_points, kept for the same reason
   real(DP), dimension(:,:), allocatable, save :: work_xdot, points_rel, points_acc, points_sh
   ! Turn of a body over a deformation below which the target of its modes varies linearly in its body frame (respond)
   real(DP), parameter :: SPIN_RESOLVED = 1e-2_DP

   type :: spinning_target
      !! The target of the relaxation modes of a figure that spins uniformly over a step (spinning_target_of)
      real(DP), dimension(3,3) :: basis          !! Basis with the spin axis third, body frame
      real(DP), dimension(3,3) :: axial0, axial1 !! The part m = 0 of the target at the start and the end, in the basis
      real(DP),    dimension(2) :: nu            !! Rate m * spin at which the part m turns in the body frame
      complex(DP), dimension(2) :: turn          !! e^(-i nu h)
      complex(DP), dimension(2) :: a, b          !! The part m is (a + b t) e^(-i nu t) in the body frame
   end type spinning_target

   type :: relaxing_modes
      !! The modes of a figure that relax over a time, over a deformation of length h (relaxing_modes_set). Each decays by
      !! a factor of its own and takes its share of the targets at the start and the end with coefficients of its
      !! relaxation time (relax_coefficients) and, in the parts m = 1 and 2 about the spin axis, of m times the spin
      !! (relaxing_modes_spin). respond advances the modes with them, and response_tensor sums them.
      integer(I4B)                             :: n = 0     !! Number of the figure's modes that relax over a time
      integer(I4B), dimension(:),   allocatable :: mode     !! Their indices among the figure's modes
      real(DP),     dimension(:),   allocatable :: tau      !! Their relaxation times
      real(DP),     dimension(:),   allocatable :: rate     !! 1 / tau
      real(DP),     dimension(:),   allocatable :: share    !! Their shares w = k_i / k_f of the equilibrium
      real(DP),     dimension(:),   allocatable :: decay    !! e^(-h / tau)
      real(DP),     dimension(:),   allocatable :: w0, w1   !! Coefficients of the targets at the start and the end in the
                                                            !! part m = 0, w (gain - ramp) and w ramp (relax)
      complex(DP),  dimension(:,:), allocatable :: ik       !! 1 / kappa for m = 1 and 2 (relaxing_modes_spin)
      complex(DP),  dimension(:,:), allocatable :: pull1, pull2 !! (w / tau) I_1 and (w / tau) I_2 (relaxing_modes_spin)
      real(DP)                                 :: h = 0.0_DP    !! Length of the deformation
      real(DP)                                 :: spin = -1.0_DP !! Spin rate that ik, pull1 and pull2 are for
      complex(DP),  dimension(2)               :: turn      !! e^(-i m spin h)
      real(DP)                                 :: instant   !! Sum of the shares of the modes with no relaxation time
      real(DP)                                 :: axial0, axial1 !! Sums of w0 and of w1, with instant in axial1
      real(DP),     dimension(3,3)             :: decayed   !! Sum of decay X_i over the modes that relax
      logical                                  :: lslip     !! A mode slips by friction
   end type relaxing_modes
   ! The coefficients of the modes of the figure that deforms now (relaxing_modes_set)
   type(relaxing_modes), save :: work_modes
contains

   module subroutine swiftest_figure_kick_system(self, param, dt)
      !! author: David A. Minton
      !!
      !! Kick the orbits and the spins over dt by the gravity of the figures of the massive bodies with an attitude
      !! (figure_forces). The positions and the attitudes are fixed over the kick, so it conserves the momentum and the
      !! total angular momentum, orbital and spin, exactly: it is a kick of the Lie-Poisson splitting whose drift is the free
      !! rotation, and its potential (swiftest_figure_potential) is part of the energy. The external perturbers torque the
      !! figures too, but the figures do not pull them, so the changes of the spins they make are booked to them.
      !! The instantaneous part of a figure that responds follows the spin, so its torque is that at the spin in the middle
      !! of the kick (figure_kick_midpoints), which the same kick with -dt undoes.
      !! The operator works on the heliocentric state that every integrator holds between steps.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt    !! Time over which the figures act
      ! Internals
      integer(I4B)              :: i, j, npl, id_ext, ifig
      real(DP), dimension(3,3)  :: a
      real(DP), dimension(NDIM) :: w0, w1, w2, L1, L2, Im
      real(DP)                  :: mr2, ke1, ke2
      logical                   :: lany

      ! The figures that respond first deform to their state now. The kick that ends a step deforms them, and the one that
      ! starts the next finds them deformed already, so each figure is that of the state at the kicks, without a lag
      if (param%lfacet_radiation) call swiftest_facet_radiation(self, param, self%t, dt)
      if (param%lbyorp) call swiftest_byorp(self, param, self%t, dt)
      call swiftest_figure_deform(self, param)

      ! RMVS gives the test particles theirs in each of its substeps instead (swiftest_figure_acc_points), so that they feel
      ! the figure of a planet they pass close to
      call figure_forces(self, self%t, param%integrator /= INT_RMVS, lany)
      if (.not. lany) return
      if (param%lfigure_response) call figure_kick_midpoints(self, dt, param%integrator /= INT_RMVS)

      id_ext = 0
      if (param%lenergy .and. allocated(self%ext_pert)) then
         if (self%ext_pert%npert > 0) then
            if (self%ledger_id_ext_pert == 0) self%ledger_id_ext_pert = self%get_ledger_id("external_perturbers")
            id_ext = self%ledger_id_ext_pert
         end if
      end if

      associate(pl => self%pl, tp => self%tp)
         npl = pl%nbody
         do i = 1, npl
            if (.not. figure_acts(self, i)) cycle
            ! The torques change the body-frame angular momentum of the mantle, I_m w, at the fixed attitude: the whole body
            ! unless it has a fluid core, which no torque turns
            ifig = self%figure_index(pl%id(i))
            a = rigid_body_principal_matrix(pl%attitude(:, i), self%figure_principal(pl%id(i)))
            Im(:) = pl%Ip(:, i)
            if (ifig > 0) Im(:) = Im(:) - self%figures(ifig)%core_inertia
            w0(:) = pl%rot(:, i)
            w0(:) = matmul(w0, a) * DEG2RAD ! A^T rot, in the principal frame
            ! Fixed-size copies, as matmul of a section of an allocatable makes a temporary on the heap
            L1(:) = figure_torque(:, i) * dt
            w1(:) = w0(:) + matmul(L1, a) / Im(:)
            L1(:) = figure_torque_ext(:, i) * dt
            w2(:) = w1(:) + matmul(L1, a) / Im(:)
            pl%rot(:, i) = matmul(a, w2) * RAD2DEG
            if ((id_ext > 0) .and. any(figure_torque_ext(:, i) /= 0.0_DP)) then
               mr2 = pl%mass(i) * pl%radius(i)**2
               call rigid_body_momentum_energy(a, Im, w1, L1, ke1)
               call rigid_body_momentum_energy(a, Im, w2, L2, ke2)
               call self%book_ledger(id_ext, dE=0.5_DP * mr2 * (ke2 - ke1), dL=mr2 * (L2 - L1))
            end if
         end do

         ! Apply the kicks, and restore the heliocentric frame after the central body took its share
         do j = 1, npl
            if (pulls(self, j)) pl%vh(:, j) = pl%vh(:, j) + (figure_acc_sum(:, j) - figure_acc_sum(:, 0)) * dt
         end do
         do j = 1, tp%nbody
            if (tp%status(j) == ACTIVE) tp%vh(:, j) = tp%vh(:, j) + (figure_acc_tp_sum(:, j) - figure_acc_sum(:, 0)) * dt
         end do
      end associate
      call self%mark_state_changed(param, lpositions=.false.)

      return
   end subroutine swiftest_figure_kick_system


   subroutine figure_forces(self, t, ltp, lany)
      !! author: David A. Minton
      !!
      !! The forces and torques of the figures of the massive bodies with an attitude at their present positions and
      !! attitudes, at time t. Each such body i pulls on the central body, the other massive bodies and, with ltp, the test
      !! particles with the field of its figure (figure_field), feels the reaction of the massive ones, and its figure takes
      !! their torque, -m_j d x a_j about its center. The external perturbers torque the degree-2 figure as well. Leaves
      !! the accelerations (inertial, index 0 the central body) in figure_acc_sum and figure_acc_tp_sum, and the torques per
      !! m R^2 (inertial frame) of the bodies and of the perturbers in figure_torque and figure_torque_ext. lany is false,
      !! and nothing is set, if no figure acts.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)  :: self !! Swiftest nbody system object
      real(DP),                     intent(in)  :: t    !! Time of the positions
      logical,                      intent(in)  :: ltp  !! The test particles feel the figures
      logical,                      intent(out) :: lany !! Some figure acts
      ! Internals
      integer(I4B)                          :: i, j, npl, ntp
      real(DP), dimension(3,3)              :: a, inertia
      logical                               :: ltpi

      lany = .false.
      associate(pl => self%pl, tp => self%tp)
         npl = pl%nbody
         if (npl == 0) return
         if (.not. allocated(pl%attitude)) return
         do i = 1, npl
            if (figure_acts(self, i)) then
               lany = .true.
               exit
            end if
         end do
         if (.not. lany) return

         call figure_perturbers(self, t, work_rpert)

         ntp = tp%nbody
         ltpi = ltp .and. (ntp > 0)
         if (allocated(figure_acc_sum)) then
            if ((ubound(figure_acc_sum, 2) < npl) .or. (size(figure_acc_tp, 2) < ntp)) &
               deallocate(figure_acc_sum, figure_rel, figure_acc, figure_sh, figure_rel_tp, figure_acc_tp, figure_sh_tp, &
                          figure_mask, figure_mask_tp, figure_acc_tp_sum, figure_torque, figure_torque_ext, figure_wt)
         end if
         if (.not. allocated(figure_acc_sum)) then
            allocate(figure_acc_sum(NDIM, 0:2 * npl), figure_rel(NDIM, 0:2 * npl), figure_acc(NDIM, 0:2 * npl), &
                     figure_sh(NDIM, 0:2 * npl), figure_mask(0:2 * npl), figure_rel_tp(NDIM, 2 * ntp), &
                     figure_acc_tp(NDIM, 2 * ntp), figure_sh_tp(NDIM, 2 * ntp), figure_acc_tp_sum(NDIM, 2 * ntp), &
                     figure_torque(NDIM, 2 * npl), figure_torque_ext(NDIM, 2 * npl), figure_wt(0:2 * npl), &
                     figure_mask_tp(2 * ntp))
         end if
         figure_acc_sum(:, 0:npl) = 0.0_DP
         figure_acc_tp_sum(:, 1:ntp) = 0.0_DP
         figure_torque(:, 1:npl) = 0.0_DP
         figure_torque_ext(:, 1:npl) = 0.0_DP
         figure_mask(0) = .true.
         do j = 1, npl
            figure_mask(j) = pulls(self, j)
         end do
         do j = 1, ntp
            figure_mask_tp(j) = (tp%status(j) == ACTIVE)
         end do

         do i = 1, npl
            if (.not. figure_acts(self, i)) cycle
            a = rigid_body_principal_matrix(pl%attitude(:, i), self%figure_principal(pl%id(i)))
            inertia = rigid_body_inertia(a, pl%Ip(:, i))
            call figure_body_pull(self, i, inertia, ltpi, .true.)
         end do
      end associate

      return
   end subroutine figure_forces


   subroutine figure_body_pull(self, i, inertia, ltp, lhigh)
      !! author: David A. Minton
      !!
      !! Adds to the sums of figure_forces the pull of the figure of massive body i, with the inertia tensor inertia, on the
      !! central body, the other massive bodies and, with ltp, the test particles, the reaction of the massive ones on it,
      !! and the torques of the massive bodies and the perturbers on its figure. With lhigh the field has its terms of
      !! degree 3 and up; without, it is that of the tensor alone, which is linear in it, so a change of the tensor adds the
      !! change of the pull and the torques (figure_kick_midpoints).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self    !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: i       !! Index of the massive body
      real(DP), dimension(3,3),     intent(in) :: inertia !! Its inertia tensor, or the change of it, per m R^2, inertial frame
      logical,                      intent(in) :: ltp     !! The test particles feel the figure
      logical,                      intent(in) :: lhigh   !! The field has its terms of degree 3 and up
      ! Internals
      integer(I4B)              :: j, k, npl, ntp
      real(DP), dimension(NDIM) :: d
      real(DP)                  :: gmr2

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         ntp = tp%nbody
         gmr2 = pl%Gmass(i) * pl%radius(i)**2

         ! The accelerations of the central body (at the origin), the other massive bodies and the test particles in the
         ! field of the figure
         figure_rel(:, 0) = -pl%rh(:, i)
         do j = 1, npl
            figure_rel(:, j) = pl%rh(:, j) - pl%rh(:, i)
         end do
         figure_mask(i) = .false.
         call figure_field(self, i, inertia, pl%attitude(:, i), figure_rel(:, 0:npl), figure_mask(0:npl), &
                           figure_acc(:, 0:npl), figure_sh(:, 0:npl), lhigh)
         if (ltp .and. (ntp > 0)) then
            do j = 1, ntp
               figure_rel_tp(:, j) = tp%rh(:, j) - pl%rh(:, i)
            end do
            call figure_field(self, i, inertia, pl%attitude(:, i), figure_rel_tp(:, 1:ntp), &
                              figure_mask_tp(1:ntp), figure_acc_tp(:, 1:ntp), figure_sh_tp(:, 1:ntp), lhigh)
            do j = 1, ntp
               if (figure_mask_tp(j)) figure_acc_tp_sum(:, j) = figure_acc_tp_sum(:, j) + figure_acc_tp(:, j)
            end do
         end if

         ! The reaction of the massive bodies on the body and their torque on its figure
         do j = 0, npl
            if (.not. figure_mask(j)) cycle
            figure_acc_sum(:, j) = figure_acc_sum(:, j) + figure_acc(:, j)
            if (j == 0) then
               figure_acc_sum(:, i) = figure_acc_sum(:, i) - (cb%Gmass / pl%Gmass(i)) * figure_acc(:, j)
               figure_torque(:, i) = figure_torque(:, i) - (cb%Gmass / gmr2) * (figure_rel(:, j) .cross. figure_acc(:, j))
            else
               figure_acc_sum(:, i) = figure_acc_sum(:, i) - (pl%Gmass(j) / pl%Gmass(i)) * figure_acc(:, j)
               figure_torque(:, i) = figure_torque(:, i) &
                                     - (pl%Gmass(j) / gmr2) * (figure_rel(:, j) .cross. figure_acc(:, j))
            end if
         end do
         figure_mask(i) = pulls(self, i)

         ! The external perturbers torque the degree-2 figure
         do k = 1, size(work_rpert, 2)
            d(:) = work_rpert(:, k) - pl%rh(:, i)
            figure_torque_ext(:, i) = figure_torque_ext(:, i) &
                                      - self%ext_pert%Gmass(k) * (d .cross. rigid_body_figure_field(inertia, d))
         end do
      end associate

      return
   end subroutine figure_body_pull


   subroutine figure_kick_midpoints(self, dt, ltp)
      !! author: David A. Minton
      !!
      !! The forces and torques of the figures with an instantaneous part (figure_drift_frame) at the spin in the middle of
      !! a kick of length dt, added to those that figure_forces found with each figure as it is. That part follows the spin,
      !! so its torque depends on the spin, and the kick is the implicit midpoint rule w1 = w0 + dt torque(w_mid) / I, with
      !! w_mid = (w0 + w1) / 2, as for the spin axis of a central body without an attitude (swiftest_obl_kick_cb_spin): the
      !! same kick with -dt undoes it, so the step stays symmetric in time. The change of the figure at w_mid
      !! (figure_spin_change) is of degree 2, so its pull and torques are those of the change of the tensor
      !! (figure_body_pull), found by iteration: the spin turns little in one kick, and it converges in a few passes.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      real(DP),                     intent(in) :: dt   !! Length of the kick
      logical,                      intent(in) :: ltp  !! The test particles feel the figures
      ! Internals
      integer(I4B)              :: i, k, iter
      real(DP), dimension(3,3)  :: a, ab, dtensor, dbody
      real(DP), dimension(NDIM) :: w0, w, wnew, wb, Im, torque0, dtorque, dtorque_ext

      associate(pl => self%pl)
         do i = 1, pl%nbody
            if (.not. figure_acts(self, i)) cycle
            k = self%figure_index(pl%id(i))
            if (k == 0) cycle
            associate(fig => self%figures(k))
               if (.not. (fig%lresponse .and. fig%ldrift)) cycle
               a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
               ab = rigid_body_quat_to_matrix(pl%attitude(:, i))
               Im(:) = pl%Ip(:, i) - fig%core_inertia
               w0(:) = pl%rot(:, i)
               w0(:) = matmul(w0, a) * DEG2RAD
               torque0(:) = figure_torque(:, i) + figure_torque_ext(:, i)
               dtorque(:) = 0.0_DP
               dtorque_ext(:) = 0.0_DP
               dtensor = 0.0_DP
               w(:) = w0(:)
               do iter = 1, ROUNDOFF_MAXITER
                  wnew(:) = torque0(:) + dtorque(:) + dtorque_ext(:)
                  wnew(:) = w0(:) + 0.5_DP * dt * matmul(wnew, a) / Im(:)
                  if ((iter > 1) .and. (maxval(abs(wnew(:) - w(:))) <= ROUNDOFF_TOL * maxval(abs(wnew(:))))) exit
                  w(:) = wnew(:)
                  wb(:) = matmul(a, w)
                  wb(:) = matmul(wb, ab)
                  dbody = figure_spin_change(fig, pl%Gmass(i), pl%radius(i), wb)
                  dtensor = matmul(ab, matmul(dbody, transpose(ab)))
                  call tensor_torques(i, dtensor, dtorque, dtorque_ext)
               end do
               call figure_body_pull(self, i, dtensor, ltp, .false.)
            end associate
         end do
      end associate

      return

   contains

      subroutine tensor_torques(i, tensor, torque, torque_ext)
         !! author: David A. Minton
         !!
         !! The torques per m R^2 of the massive bodies and of the perturbers on a tensor of body i, as figure_body_pull
         !! finds them
         implicit none
         integer(I4B),              intent(in)  :: i          !! Index of the massive body
         real(DP), dimension(3,3),  intent(in)  :: tensor     !! The tensor, per m R^2, inertial frame
         real(DP), dimension(NDIM), intent(out) :: torque     !! Torque of the massive bodies
         real(DP), dimension(NDIM), intent(out) :: torque_ext !! Torque of the perturbers
         integer(I4B)              :: j, k, npl
         real(DP), dimension(NDIM) :: d
         real(DP)                  :: gmr2

         associate(cb => self%cb, pl => self%pl)
            npl = pl%nbody
            gmr2 = pl%Gmass(i) * pl%radius(i)**2
            figure_rel(:, 0) = -pl%rh(:, i)
            figure_wt(0) = cb%Gmass / gmr2
            do j = 1, npl
               figure_rel(:, j) = pl%rh(:, j) - pl%rh(:, i)
               figure_wt(j) = pl%Gmass(j) / gmr2
            end do
            figure_mask(i) = .false.
            call rigid_body_tensor_pull(gmr2, tensor, figure_rel(:, 0:npl), figure_wt(0:npl), figure_acc(:, 0:npl), torque, &
                                        figure_mask(0:npl))
            figure_mask(i) = pulls(self, i)
            torque_ext(:) = 0.0_DP
            do k = 1, size(work_rpert, 2)
               d(:) = work_rpert(:, k) - pl%rh(:, i)
               torque_ext(:) = torque_ext(:) - self%ext_pert%Gmass(k) * (d .cross. rigid_body_figure_field(tensor, d))
            end do
         end associate
      end subroutine tensor_torques

   end subroutine figure_kick_midpoints


   pure real(DP) function instant_love(fig) result(k)
      !! author: David A. Minton
      !!
      !! The Love number of the part of a figure's response that follows the equilibrium at once: the elastic one and those
      !! of the modes with no relaxation time that do not slip by friction (as rot_ode_respond takes them)
      implicit none
      type(swiftest_figure), intent(in) :: fig !! The figure
      integer(I4B) :: i

      k = fig%k2_elastic
      do i = 1, size(fig%mode_love)
         if ((fig%mode_time(i) <= 0.0_DP) .and. (fig%mode_yield(i) <= 0.0_DP)) k = k + fig%mode_love(i)
      end do
   end function instant_love


   pure function lag_part(fig) result(tensor)
      !! author: David A. Minton
      !!
      !! The part of a figure's tensor that does not follow the equilibrium at once (instant_love): the frozen part and the
      !! modes that relax or slip, per M R^2, body frame
      implicit none
      type(swiftest_figure), intent(in) :: fig    !! The figure
      real(DP), dimension(3,3)          :: tensor !! Frozen part and lagging modes, per M R^2, body frame
      integer(I4B) :: i

      tensor = fig%frozen
      do i = 1, size(fig%mode_love)
         if ((fig%mode_time(i) <= 0.0_DP) .and. (fig%mode_yield(i) <= 0.0_DP)) cycle
         tensor = tensor + fig%viscous(:, :, i)
      end do
   end function lag_part


   subroutine figure_drift_frame(fig, gr3)
      !! author: David A. Minton
      !!
      !! The frame in which a body whose figure has an instantaneous part (instant_love) turns freely between its kicks
      !! (swiftest_obl_cb_attitude_at, swiftest_spin_rigid_drift). The lagging part (lag_part) is carried by the body; the
      !! instantaneous part is not, as it follows the spin and the tides, which do not turn with the body. Carried with the
      !! figure of the start of the drift, it would make the drift depend on the state it starts from, and the step would be
      !! of first order. The part that follows the spin, k_s (w w - w^2 / 3), has w as an axis, with the moment 2 k_s w^2 / 3
      !! about it; with that moment added in every direction, the body turns with w = (L - k_s w^2 w) / I_lag as the
      !! figure that follows its spin turns it, so the spin's response lengthens the free precession (the Chandler wobble)
      !! as it should. That moment is of the spin the drift starts with, which a kick has changed since the equilibrium was
      !! taken, so the drift finds it from the angular momentum (rigid_body_free_flow_momentum); taken at spin_eq, it would
      !! make the step of first order again. The moment about the spin of the tidal part is added the same way; the rest of
      !! it, which does not turn with the body, is left out. The frame is the principal frame of the lagging part, found
      !! again only when that part has changed.
      implicit none
      type(swiftest_figure), intent(inout) :: fig !! The figure
      real(DP),              intent(in)    :: gr3 !! R^3 / (3 G M) of the body
      real(DP), dimension(3,3)  :: lag
      real(DP), dimension(NDIM) :: s
      real(DP)                  :: ki, mu, spin

      ki = instant_love(fig)
      fig%ldrift = fig%lresponse
      if (.not. fig%ldrift) return
      lag = lag_part(fig)
      if (any(lag /= fig%lag_tensor) .or. all(fig%lag_moments(:) == 0.0_DP)) then
         fig%lag_tensor = lag
         call rigid_body_principal_axes(lag, fig%lag_moments, fig%drift_principal)
      end if
      fig%drift_kspin = 2 * ki * gr3 / 3
      mu = 0.0_DP
      spin = norm2(fig%spin_eq)
      if (spin > 0.0_DP) then
         s(:) = fig%spin_eq(:) / spin
         mu = (ki / fig%k2_fluid) * dot_product(s, matmul(fig%equilibrium, s))
      end if
      fig%drift_mu = mu - fig%drift_kspin * spin**2
   end subroutine figure_drift_frame


   subroutine cb_take_drift_frame(cb, fig, lorbits)
      !! author: David A. Minton
      !!
      !! The central body turns freely in the drift frame of its figure (figure_drift_frame), unless the integrator follows
      !! its rotation with the orbits (IAS15), whose equations of motion follow the instantaneous part at every sub-step.
      !! Its angular velocity (cb_tisserand_spin in swiftest_obl), which every kick finds again, takes the spin its
      !! response was found with in the principal frame of its tensor, which must be set first
      implicit none
      class(swiftest_cb),    intent(inout) :: cb      !! Swiftest central body object
      type(swiftest_figure), intent(in)    :: fig     !! Its figure
      logical,               intent(in)    :: lorbits !! The rotation is integrated with the orbits
      real(DP), dimension(3,3) :: p

      cb%ldrift = fig%ldrift .and. (.not. lorbits)
      cb%drift_Ip(:) = fig%lag_moments(:)
      cb%drift_principal(:) = fig%drift_principal(:)
      cb%drift_mu = fig%drift_mu
      cb%drift_kspin = fig%drift_kspin
      if (.not. cb%ldrift) return
      p = rigid_body_principal_matrix([1.0_DP, 0.0_DP, 0.0_DP, 0.0_DP], cb%principal)
      cb%rest_spin(:) = matmul(fig%spin_eq, p)
   end subroutine cb_take_drift_frame


   pure function figure_spin_change(fig, gm, radius, w) result(dtensor)
      !! author: David A. Minton
      !!
      !! The change of a figure's tensor, per M R^2 in the body frame, when its instantaneous part (instant_love) follows its
      !! spin from spin_eq, at which its equilibrium was taken, to w: k R^3 (s(w) - s(spin_eq)) / (3 G M), with
      !! s(w) = w w - w^2 / 3 (equilibrium_tensor)
      implicit none
      type(swiftest_figure),     intent(in) :: fig     !! The figure
      real(DP),                  intent(in) :: gm      !! G M of the body
      real(DP),                  intent(in) :: radius  !! Its radius
      real(DP), dimension(NDIM), intent(in) :: w       !! Angular velocity of the mantle (rad / TU, body frame)
      real(DP), dimension(3,3)              :: dtensor !! Change of the tensor, per M R^2, body frame

      dtensor = 0.0_DP
      if (.not. fig%lspin_eq) return
      dtensor = (instant_love(fig) * radius**3 / (3 * gm)) * (spin_part(w) - spin_part(fig%spin_eq))
   end function figure_spin_change


   module subroutine swiftest_figure_cb_kick_midpoint(self, param, dt, lbodies, rpert, torque, torque_ext, dtensor, lchange)
      !! author: David A. Minton
      !!
      !! The torques on the figure of a central body with an instantaneous part (figure_drift_frame) at the spin in the
      !! middle of a kick of length dt, from those at its figure as it is. That part follows the spin, so its torque depends
      !! on the spin, and the kick is the implicit midpoint rule L1 = L0 + dt torque(S_mid), S_mid the spin of
      !! (L0 + L1) / 2, which the same kick with -dt undoes (as swiftest_obl_kick_cb_spin turns the axis of a central body
      !! without an attitude). The change of the figure at S_mid (figure_spin_change) is of degree 2, so the
      !! change of the torques is that of the change of the tensor (rigid_body_tensor_pull), found by iteration. Gives the
      !! change of the tensor at S_mid, whose pull on the bodies swiftest_figure_cb_kick_pull adds, and leaves the spin as
      !! it was.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self       !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param      !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt         !! Length of the kick
      logical,                      intent(in)    :: lbodies    !! The massive bodies' torque turns the spin in this kick
      real(DP), dimension(:,:),     intent(in)    :: rpert      !! Positions of the perturbers that torque it (size 0: none)
      real(DP), dimension(NDIM),    intent(inout) :: torque     !! The massive bodies' torque
      real(DP), dimension(NDIM),    intent(inout) :: torque_ext !! The perturbers' torque
      real(DP), dimension(3,3),     intent(out)   :: dtensor    !! Change of the tensor, per M R^2, inertial frame
      logical,                      intent(out)   :: lchange    !! The figure has an instantaneous part
      ! Internals
      integer(I4B)              :: iter, k, npl, np
      real(DP), dimension(3,3)  :: ab, dbody
      real(DP), dimension(NDIM) :: torque0, torque_ext0, dL0, dLmid, dLnew, dtorque, w, wb
      real(DP)                  :: gmr2, lscale

      dtensor = 0.0_DP
      lchange = .false.
      if (self%figure_cb == 0) return
      np = size(rpert, 2)
      if ((.not. lbodies) .and. (np == 0)) return
      associate(cb => self%cb, pl => self%pl, fig => self%figures(self%figure_cb))
         if (.not. (fig%lresponse .and. cb%ldrift)) return
         lchange = .true.
         npl = pl%nbody
         call work_size(work_acc, max(npl, np), work_wt)
         ab = rigid_body_quat_to_matrix(cb%attitude)
         gmr2 = cb%Gmass * cb%radius**2
         torque0(:) = torque(:)
         torque_ext0(:) = torque_ext(:)
         dL0(:) = cb%dL(:)
         dLmid(:) = dL0(:)
         lscale = norm2(cb%L0(:) + dL0(:))
         do iter = 1, ROUNDOFF_MAXITER
            dLnew(:) = dL0(:) + 0.5_DP * dt * (torque(:) + torque_ext(:))
            if ((iter > 1) .and. (maxval(abs(dLnew(:) - dLmid(:))) <= ROUNDOFF_TOL * lscale)) exit
            dLmid(:) = dLnew(:)
            w(:) = swiftest_obl_cb_spin_at(cb, dLmid)
            wb(:) = matmul(w, ab)
            dbody = figure_spin_change(fig, cb%Gmass, cb%radius, wb)
            dtensor = matmul(ab, matmul(dbody, transpose(ab)))
            if (lbodies .and. (npl > 0)) then
               call rigid_body_tensor_pull(gmr2, dtensor, pl%rh(:, 1:npl), pl%mass(1:npl), work_acc(:, 1:npl), dtorque, &
                                           pl%lmask(1:npl))
               torque(:) = torque0(:) + dtorque(:)
            end if
            if (np > 0) then
               do k = 1, np
                  work_wt(k) = self%ext_pert%Gmass(k) / param%GU
               end do
               call rigid_body_tensor_pull(gmr2, dtensor, rpert, work_wt(1:np), work_acc(:, 1:np), dtorque)
               torque_ext(:) = torque_ext0(:) + dtorque(:)
            end if
         end do
      end associate

      return
   end subroutine swiftest_figure_cb_kick_midpoint


   module subroutine swiftest_figure_cb_kick_pull(self, dtensor, lreflex, ltp)
      !! author: David A. Minton
      !!
      !! Adds the pull of a change of the central body's tensor (swiftest_figure_cb_kick_midpoint) to the field accelerations
      !! of the massive bodies and, with ltp, of the test particles, and its reflex to the central body's, as
      !! swiftest_non_spherical_cb_acc_pl and swiftest_non_spherical_cb_acc_tp add them
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self    !! Swiftest nbody system object
      real(DP), dimension(3,3),     intent(in)    :: dtensor !! Change of the tensor, per M R^2, inertial frame
      logical,                      intent(in)    :: lreflex !! The accelerations are relative to the central body
      logical,                      intent(in)    :: ltp     !! The test particles' accelerations change too
      ! Internals
      integer(I4B)              :: j, npl, ntp
      real(DP), dimension(NDIM) :: dacb, dummy
      real(DP)                  :: gmr2, refl

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         ntp = tp%nbody
         if (npl == 0) return
         refl = merge(1.0_DP, 0.0_DP, lreflex)
         gmr2 = cb%Gmass * cb%radius**2
         call work_size(work_acc, max(npl, ntp), work_wt)
         work_wt(:) = 0.0_DP
         call rigid_body_tensor_pull(gmr2, dtensor, pl%rh(:, 1:npl), work_wt(1:npl), work_acc(:, 1:npl), dummy, &
                                     pl%lmask(1:npl))
         dacb(:) = 0.0_DP
         do j = 1, npl
            if (pl%lmask(j)) dacb(:) = dacb(:) - (pl%Gmass(j) / cb%Gmass) * work_acc(:, j)
         end do
         do j = 1, npl
            if (.not. pl%lmask(j)) cycle
            pl%aobl(:, j) = pl%aobl(:, j) + work_acc(:, j)
            pl%ah(:, j) = pl%ah(:, j) + work_acc(:, j) - refl * dacb(:)
         end do
         cb%aobl(:) = cb%aobl(:) + dacb(:)
         if ((.not. ltp) .or. (ntp == 0)) return
         call rigid_body_tensor_pull(gmr2, dtensor, tp%rh(:, 1:ntp), work_wt(1:ntp), work_acc(:, 1:ntp), dummy, &
                                     tp%lmask(1:ntp))
         do j = 1, ntp
            if (.not. tp%lmask(j)) cycle
            tp%aobl(:, j) = tp%aobl(:, j) + work_acc(:, j)
            tp%ah(:, j) = tp%ah(:, j) + work_acc(:, j) - refl * dacb(:)
         end do
      end associate

      return
   end subroutine swiftest_figure_cb_kick_pull


   module subroutine swiftest_figure_cb_core_friction(self, t, h)
      !! author: David A. Minton
      !!
      !! The friction over a time h at the boundary of the fluid core of a central body with an attitude, at its attitude
      !! at t (rigid_body_core_friction), as swiftest_spin_rigid_drift applies it to the massive bodies: the swiftest_step_system
      !! applies it over half the step at each end, around the free rotation of the mantle. It moves angular momentum
      !! between the core and the mantle and keeps the total, L0 + dL. The energy it takes is booked to the tides.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self !! Swiftest nbody system object
      real(DP),                     intent(in)    :: t    !! Time
      real(DP),                     intent(in)    :: h    !! Time over which the friction acts
      ! Internals
      real(DP), dimension(NDIM) :: Im, w, wc
      real(DP), dimension(3,3)  :: a
      real(DP)                  :: ke0, ke1

      associate(cb => self%cb)
         if (cb%core_inertia <= 0.0_DP) return
         call cb%drift_attitude(t)
         Im(:) = cb%Ip(:) - cb%core_inertia
         a = rigid_body_principal_matrix(cb%attitude, cb%principal)
         w = matmul(cb%rot(:), a) * DEG2RAD
         wc = matmul(cb%core_rot(:), a) * DEG2RAD
         ke0 = rigid_body_core_energy2(Im, cb%core_inertia, w, wc)
         call rigid_body_core_friction(Im, cb%core_inertia, cb%core_friction, w, wc, h)
         ke1 = rigid_body_core_energy2(Im, cb%core_inertia, w, wc)
         cb%core_rot(:) = matmul(a, wc) * RAD2DEG
         call swiftest_obl_set_cb_rot(cb)
         if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
         if (self%ledger_id_tides > 0) call self%book_ledger(self%ledger_id_tides, &
                                                             dE=0.5_DP * cb%mass * cb%radius**2 * (ke1 - ke0))
      end associate

      return
   end subroutine swiftest_figure_cb_core_friction


   module subroutine swiftest_rotation_ode_layout(self, param, t)
      !! author: David A. Minton
      !!
      !! Lays out the rotation of the bodies with an attitude as a vector of first-order quantities, for an integrator that
      !! integrates it with the orbits (IAS15). Each massive body with an attitude has, from its offset in
      !! self%rot_ode_offset, its attitude quaternion (4), the angular momentum of its mantle per m R^2 in the inertial
      !! frame (3), that of its fluid core if it has one (3), and the six components of each relaxation mode of its figure
      !! if it responds (rigid_body_tensor_six). A central body with an attitude follows them, with the change of its spin angular
      !! momentum since the start (cb%dL) in place of the mantle's. The offsets are -1 for the bodies that have none, index 0
      !! being the central body. The central body is first rotated freely to t.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters
      real(DP),                     intent(in)    :: t     !! Time of the state
      ! Internals
      integer(I4B) :: i, n, nmode

      associate(pl => self%pl, cb => self%cb)
         ! Reallocated only when the number of bodies changes, as this is called at every step
         if (allocated(self%rot_ode_offset)) then
            if (size(self%rot_ode_offset) /= pl%nbody + 1) deallocate(self%rot_ode_offset)
         end if
         if (.not. allocated(self%rot_ode_offset)) allocate(self%rot_ode_offset(0:pl%nbody))
         self%rot_ode_offset(:) = -1
         n = 0
         if (allocated(pl%attitude)) then
            do i = 1, pl%nbody
               if (pl%status(i) /= ACTIVE) cycle
               if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) cycle
               self%rot_ode_offset(i) = n
               n = n + rot_ode_slots(self, param, i)
            end do
         end if
         if (cb%is_rigid() .and. all(cb%Ip(:) > 0.0_DP) .and. (cb%mass * cb%radius**2 > 0.0_DP)) then
            call cb%drift_attitude(t)
            self%rot_ode_offset(0) = n
            n = n + rot_ode_slots(self, param, 0)
         end if
         self%rot_ode_n = n

         ! Where the relaxation modes are: counted, then placed in an array reallocated only when their number changes
         call find_modes(.false.)
         if (allocated(self%rot_ode_modes)) then
            if (size(self%rot_ode_modes) /= nmode) deallocate(self%rot_ode_modes)
         end if
         if (.not. allocated(self%rot_ode_modes)) allocate(self%rot_ode_modes(nmode))
         call find_modes(.true.)
      end associate
      call swiftest_rotation_ode_commit(self)

      return

   contains

      subroutine find_modes(lplace)
         !! author: David A. Minton
         !!
         !! Counts the relaxation modes in the state (nmode) and, with lplace, places their offsets in self%rot_ode_modes
         implicit none
         ! Arguments
         logical, intent(in) :: lplace !! Place the offsets as well as count them
         ! Internals
         integer(I4B) :: b, o, k, m

         nmode = 0
         do b = 0, self%pl%nbody
            o = self%rot_ode_offset(b)
            if (o < 0) cycle
            k = rot_ode_figure(self, b)
            if (.not. rot_ode_responds(self, param, k)) cycle
            o = o + 7
            if (rot_ode_core(self, b) > 0.0_DP) o = o + 3
            do m = 1, size(self%figures(k)%mode_time)
               if (self%figures(k)%mode_time(m) <= 0.0_DP) cycle
               nmode = nmode + 1
               if (lplace) self%rot_ode_modes(nmode) = o
               o = o + 6
            end do
         end do
      end subroutine find_modes

   end subroutine swiftest_rotation_ode_layout


   module subroutine swiftest_rotation_ode_commit(self)
      !! author: David A. Minton
      !!
      !! Takes the modes of the figures that slip by friction where they are now as where they start from in the next
      !! sub-step (swiftest_rotation_ode_put): at the start of a step, and after each sub-step that is taken
      implicit none
      class(swiftest_nbody_system), intent(inout) :: self !! Swiftest nbody system object
      integer(I4B) :: k

      if (.not. allocated(self%figures)) return
      do k = 1, size(self%figures)
         associate(fig => self%figures(k))
            if (.not. fig%lresponse) cycle
            if (.not. any(fig%mode_yield(:) > 0.0_DP)) cycle
            fig%friction_start = fig%viscous
         end associate
      end do

      return
   end subroutine swiftest_rotation_ode_commit


   integer(I4B) function rot_ode_slots(self, param, b) result(n)
      !! author: David A. Minton
      !!
      !! The number of components of the rotation of body b (0: the central body) in the layout of
      !! swiftest_rotation_ode_layout
      implicit none
      class(swiftest_nbody_system), intent(in) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in) :: param !! Current run configuration parameters
      integer(I4B),                 intent(in) :: b     !! Index of the body, 0 for the central body
      integer(I4B) :: k

      n = 7
      k = rot_ode_figure(self, b)
      if (k == 0) return
      if (rot_ode_core(self, b) > 0.0_DP) n = n + 3
      if (rot_ode_responds(self, param, k)) n = n + 6 * count(self%figures(k)%mode_time(:) > 0.0_DP)
   end function rot_ode_slots


   pure real(DP) function rot_ode_core(self, b) result(c)
      !! author: David A. Minton
      !!
      !! The moment of inertia per m R^2 of the fluid core of body b (0: the central body), zero for none
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: b    !! Index of the body, 0 for the central body
      integer(I4B) :: k

      c = 0.0_DP
      if (b == 0) then
         c = self%cb%core_inertia
      else
         k = self%figure_index(self%pl%id(b))
         if (k > 0) c = self%figures(k)%core_inertia
      end if
   end function rot_ode_core


   pure integer(I4B) function rot_ode_figure(self, b) result(k)
      !! author: David A. Minton
      !!
      !! The index in self%figures of the figure of body b (0: the central body, whose figure is indexed only if it
      !! responds), zero if none
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: b    !! Index of the body, 0 for the central body

      if (b == 0) then
         k = self%figure_cb
      else
         k = self%figure_index(self%pl%id(b))
      end if
   end function rot_ode_figure


   pure logical function rot_ode_responds(self, param, k) result(lresp)
      !! author: David A. Minton
      !!
      !! Whether figure k responds to the spin and the tides
      implicit none
      class(swiftest_nbody_system), intent(in) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in) :: param !! Current run configuration parameters
      integer(I4B),                 intent(in) :: k     !! Index of the figure, or zero

      lresp = .false.
      if (k == 0) return
      lresp = param%lfigure_response .and. self%figures(k)%lresponse
   end function rot_ode_responds


   module subroutine swiftest_rotation_ode_get(self, param, y)
      !! author: David A. Minton
      !!
      !! The rotation of the bodies with an attitude, in the layout of swiftest_rotation_ode_layout
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)  :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)  :: param !! Current run configuration parameters
      real(DP), dimension(:),       intent(out) :: y     !! The rotation
      ! Internals
      integer(I4B)              :: b, o, k, m
      real(DP), dimension(3,3)  :: a
      real(DP), dimension(NDIM) :: Im, w

      associate(pl => self%pl, cb => self%cb)
         do b = 0, pl%nbody
            o = self%rot_ode_offset(b)
            if (o < 0) cycle
            k = rot_ode_figure(self, b)
            if (b == 0) then
               y(o + 1:o + 4) = cb%attitude(:)
               y(o + 5:o + 7) = cb%dL(:)
            else
               y(o + 1:o + 4) = pl%attitude(:, b)
               a = rigid_body_principal_matrix(pl%attitude(:, b), self%figure_principal(pl%id(b)))
               Im(:) = pl%Ip(:, b)
               if (k > 0) Im(:) = Im(:) - self%figures(k)%core_inertia
               w(:) = pl%rot(:, b)
               w(:) = Im(:) * matmul(w, a)
               y(o + 5:o + 7) = matmul(a, w) * DEG2RAD
            end if
            o = o + 7
            if (rot_ode_core(self, b) > 0.0_DP) then
               if (b == 0) then
                  y(o + 1:o + 3) = cb%core_inertia * cb%core_rot(:) * DEG2RAD
               else
                  y(o + 1:o + 3) = self%figures(k)%core_inertia * self%figures(k)%core_rot(:) * DEG2RAD
               end if
               o = o + 3
            end if
            if (k == 0) cycle
            associate(fig => self%figures(k))
               if (.not. rot_ode_responds(self, param, k)) cycle
               do m = 1, size(fig%mode_time)
                  if (fig%mode_time(m) <= 0.0_DP) cycle
                  y(o + 1:o + 6) = rigid_body_tensor_six(fig%viscous(:, :, m))
                  o = o + 6
               end do
            end associate
         end do
      end associate

      return
   end subroutine swiftest_rotation_ode_get


   module subroutine swiftest_rotation_ode_put(self, param, t, y)
      !! author: David A. Minton
      !!
      !! Sets the rotation of the bodies with an attitude at time t from y, in the layout of swiftest_rotation_ode_layout,
      !! with the massive bodies where they are at t. A figure that responds takes its relaxation modes from y and its elastic
      !! part, and that of its modes that follow the equilibrium at once, from the equilibrium at t (swiftest_figure_deform);
      !! the equilibrium depends on the spin, which depends on the figure, so the two are solved together (rot_ode_respond).
      !! Each body's angular velocity is that of its angular momentum about its present figure, and the central body's
      !! field is oriented by its attitude at t, with the degree-2 terms of its present figure.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters
      real(DP),                     intent(in)    :: t     !! Time of the state
      real(DP), dimension(:),       intent(in)    :: y     !! The rotation
      ! Internals
      integer(I4B)                          :: b, o, k
      real(DP), dimension(4)                :: q, pq
      real(DP), dimension(3,3)              :: a, tensor
      real(DP), dimension(NDIM)             :: L, Im, w
      real(DP)                              :: c

      if (self%rot_ode_n == 0) return
      call figure_perturbers(self, t, work_rpert)
      associate(pl => self%pl, cb => self%cb)
         do b = 0, pl%nbody
            o = self%rot_ode_offset(b)
            if (o < 0) cycle
            k = rot_ode_figure(self, b)
            q(:) = y(o + 1:o + 4) / norm2(y(o + 1:o + 4))
            if (b == 0) then
               cb%attitude(:) = q(:)
               cb%attitude_t = t
               cb%dL(:) = y(o + 5:o + 7)
               ! The mantle has the angular momentum of the whole body less that of a fluid core
               L(:) = (cb%L0(:) + cb%dL(:)) / (cb%mass * cb%radius**2)
               c = cb%core_inertia
               o = o + 7
               if (c > 0.0_DP) then
                  cb%core_rot(:) = y(o + 1:o + 3) / c * RAD2DEG
                  L(:) = L(:) - y(o + 1:o + 3)
                  o = o + 3
               end if
               if (rot_ode_responds(self, param, k)) then
                  call figure_raisers(self, 0, work_rpert, work_d, work_gsrc)
                  call rot_ode_respond(self%figures(k), y(o + 1:), q, L, c, cb%Gmass, cb%radius, work_d, work_gsrc, t, &
                                       cb%rot, tensor)
                  call rigid_body_principal_axes(tensor, cb%Ip, cb%principal)
                  call set_degree_two(cb%c_lm, rigid_body_inertia_stokes(tensor))
               end if
               call swiftest_obl_set_cb_rot(cb)
               cycle
            end if

            pl%attitude(:, b) = q(:)
            L(:) = y(o + 5:o + 7)
            c = 0.0_DP
            if (k > 0) c = self%figures(k)%core_inertia
            o = o + 7
            if (c > 0.0_DP) then
               self%figures(k)%core_rot(:) = y(o + 1:o + 3) / c * RAD2DEG
               o = o + 3
            end if
            if (rot_ode_responds(self, param, k)) then
               call figure_raisers(self, b, work_rpert, work_d, work_gsrc)
               call rot_ode_respond(self%figures(k), y(o + 1:), q, L, c, pl%Gmass(b), pl%radius(b), work_d, work_gsrc, t, &
                                    pl%rot(:, b), tensor)
               call rigid_body_principal_axes(tensor, pl%Ip(:, b), self%figures(k)%principal)
            else
               pq = self%figure_principal(pl%id(b))
               a = rigid_body_principal_matrix(q, pq)
               Im(:) = pl%Ip(:, b) - c
               w(:) = matmul(L, a) / Im(:)
               pl%rot(:, b) = matmul(a, w) * RAD2DEG
            end if
         end do
      end associate

      return
   end subroutine swiftest_rotation_ode_put


   subroutine rot_ode_respond(fig, x, q, L, c, gm, radius, d, gsrc, t, rot, tensor)
      !! author: David A. Minton
      !!
      !! The figure of a body that responds, at time t: its relaxation modes are x, packed as rigid_body_tensor_six packs them, and
      !! its elastic part and its modes that follow the equilibrium at once are r E, with r = (k_e + their k_i) / k_f and E
      !! the equilibrium at t (equilibrium_tensor). Its modes that slip by friction have moved from where they were at the
      !! start of the sub-step (friction_start) toward their share of E (play). E depends on the angular velocity
      !! w = (I - c)^-1 L, which depends on the figure I, so the two are found together by iteration; the spin's part of
      !! r E is of the order of the body's flattening, so it converges to round-off in a few passes. Sets the figure's modes and equilibrium at t, and gives
      !! the angular velocity of the mantle (deg / TU, inertial frame) and the tensor (per M R^2, body frame).
      implicit none
      type(swiftest_figure),     intent(inout) :: fig    !! The figure
      real(DP), dimension(:),    intent(in)    :: x      !! Its relaxation modes, then anything else
      real(DP), dimension(4),    intent(in)    :: q      !! Attitude of the body
      real(DP), dimension(NDIM), intent(in)    :: L      !! Angular momentum of its mantle per M R^2, inertial frame
      real(DP),                  intent(in)    :: c      !! Moment of inertia of its core per M R^2
      real(DP),                  intent(in)    :: gm     !! Its G M
      real(DP),                  intent(in)    :: radius !! Its radius
      real(DP), dimension(:,:),  intent(in)    :: d      !! Positions of the bodies that raise tides on it, relative to it
      real(DP), dimension(:),    intent(in)    :: gsrc   !! Their G m
      real(DP),                  intent(in)    :: t      !! Time
      real(DP), dimension(NDIM), intent(inout) :: rot    !! Angular velocity of the mantle (deg / TU): the last, then the new
      real(DP), dimension(3,3),  intent(out)   :: tensor !! Inertia tensor per M R^2, body frame
      integer(I4B), parameter :: MAXITER = 50
      real(DP), dimension(3,3)  :: a, t0, etide, eq
      real(DP), dimension(NDIM) :: Lb, w, wnew
      real(DP)                  :: r
      integer(I4B)              :: m, o, iter
      logical                   :: lfriction

      a = rigid_body_quat_to_matrix(q)
      t0 = fig%frozen
      o = 0
      r = fig%k2_elastic
      lfriction = any(fig%mode_yield(:) > 0.0_DP)
      do m = 1, size(fig%mode_time)
         if (fig%mode_time(m) > 0.0_DP) then
            fig%viscous(:, :, m) = rigid_body_tensor_nine(x(o + 1:o + 6))
            t0 = t0 + fig%viscous(:, :, m)
            o = o + 6
         else if (fig%mode_yield(m) <= 0.0_DP) then
            r = r + fig%mode_love(m)
         end if
      end do
      r = r / fig%k2_fluid
      etide = equilibrium_tensor(a, [0.0_DP, 0.0_DP, 0.0_DP], gm, radius, fig%k2_fluid, d, gsrc)
      Lb(:) = matmul(L, a)
      w(:) = matmul(rot, a) * DEG2RAD
      do iter = 1, MAXITER
         call figure_at(w)
         wnew(:) = solve3(tensor - c * identity3(), Lb)
         if (all(abs(wnew(:) - w(:)) <= ROUNDOFF_TOL * maxval(abs(wnew(:))))) then
            w(:) = wnew(:)
            exit
         end if
         w(:) = wnew(:)
      end do
      call figure_at(w)
      do m = 1, size(fig%mode_time)
         if (fig%mode_time(m) > 0.0_DP) cycle
         if (fig%mode_yield(m) > 0.0_DP) then
            fig%viscous(:, :, m) = play(fig%friction_start(:, :, m), (fig%mode_love(m) / fig%k2_fluid) * eq, &
                                        fig%mode_yield(m))
         else
            fig%viscous(:, :, m) = (fig%mode_love(m) / fig%k2_fluid) * eq
         end if
      end do
      fig%equilibrium = eq
      fig%t_response = t
      fig%spin_eq(:) = w(:)
      fig%lspin_eq = .true.
      rot(:) = matmul(a, w) * RAD2DEG

   contains

      subroutine figure_at(ws)
         !! author: David A. Minton
         !!
         !! Sets the equilibrium eq and the tensor at the angular velocity ws
         implicit none
         real(DP), dimension(NDIM), intent(in) :: ws !! Angular velocity of the mantle, body frame (rad / TU)

         eq = etide + fig%k2_fluid * radius**3 * spin_part(ws) / (3 * gm)
         tensor = t0 + r * eq
         if (lfriction) tensor = tensor + friction_part(eq)
      end subroutine figure_at

      pure function friction_part(e) result(f)
         !! author: David A. Minton
         !!
         !! The sum of the modes that slip by friction, for the equilibrium e
         implicit none
         real(DP), dimension(3,3), intent(in) :: e !! Equilibrium response E, per M R^2, body frame
         real(DP), dimension(3,3)             :: f !! Sum of the friction modes, per M R^2, body frame
         integer(I4B) :: mm

         f = 0.0_DP
         do mm = 1, size(fig%mode_yield)
            if (fig%mode_yield(mm) > 0.0_DP) &
               f = f + play(fig%friction_start(:, :, mm), (fig%mode_love(mm) / fig%k2_fluid) * e, fig%mode_yield(mm))
         end do
      end function friction_part

   end subroutine rot_ode_respond


   module subroutine swiftest_rotation_ode_rates(self, param, t, dydt, rates)
      !! author: David A. Minton
      !!
      !! The rates of change of the rotation of the bodies with an attitude, set at time t by swiftest_rotation_ode_put, in
      !! the layout of swiftest_rotation_ode_layout, and the accelerations of the figures of the massive bodies, which are
      !! added to those of the bodies (pl%ah and tp%ah, heliocentric). It is called after the other accelerations, whose
      !! field of the central body gives the torque on it. The equations are those of Liouville: the attitude turns with the
      !! angular velocity, dq/dt = (0, w) q / 2, and the angular momentum changes by the torques, those of the figures
      !! (figure_forces), of the friction of a fluid core, and, on the central body, the reaction to its field on the
      !! massive bodies (swiftest_obl_cb_spin_torque) and the torque of the external perturbers (swiftest_ext_pert_torque_cb).
      !! Each relaxation mode of a figure that responds relaxes toward its share of the equilibrium, dX_i/dt =
      !! ((k_i / k_f) E - X_i) / tau_i, which is what swiftest_figure_deform integrates exactly over a step.
      !!
      !! rates gives what the energy and angular momentum ledgers book: the power that goes into the tides (the deformation
      !! of the figures and the friction of the cores, rot_ode_tide_power), then the power and the torque of the external
      !! perturbers on the figures of the massive bodies, and their torque on the central body, whose energy is not booked
      !! (see swiftest_ext_pert_apply_torque_cb).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      real(DP),                     intent(in)    :: t     !! Time of the state
      real(DP), dimension(:),       intent(out)   :: dydt  !! Its rates of change
      real(DP), dimension(ROT_ODE_NRATES), intent(out) :: rates !! Power of the tides, power and torque of the perturbers
      ! Internals
      integer(I4B)                          :: b, o, k, j, m, nh, nm
      real(DP), dimension(3,3)              :: a
      real(DP), dimension(NDIM)             :: w, wc, torque, text, tf, axis
      real(DP), dimension(4)                :: q
      real(DP)                              :: c, mr2, phase
      real(DP), allocatable :: photon(:,:)
      logical                               :: lany, lactive

      rates(:) = 0.0_DP
      if (self%rot_ode_n == 0) return
      dydt(:) = 0.0_DP
      if (param%lfacet_radiation) then
         allocate(photon(3,0:self%pl%nbody))
         call swiftest_facet_radiation(self, param, t, torques=photon)
      end if
      call figure_forces(self, t, .true., lany)
      associate(pl => self%pl, tp => self%tp, cb => self%cb)
         if (lany) then
            do j = 1, pl%nbody
               if (pulls(self, j)) pl%ah(:, j) = pl%ah(:, j) + figure_acc_sum(:, j) - figure_acc_sum(:, 0)
            end do
            do j = 1, tp%nbody
               if (tp%status(j) == ACTIVE) tp%ah(:, j) = tp%ah(:, j) + figure_acc_tp_sum(:, j) - figure_acc_sum(:, 0)
            end do
         end if
         call figure_perturbers(self, t, work_rpert)
         call perturber_velocities(self, t, work_vpert)

         do b = 0, pl%nbody
            o = self%rot_ode_offset(b)
            if (o < 0) cycle
            k = rot_ode_figure(self, b)
            if (b == 0) then
               q(:) = cb%attitude(:)
               w(:) = cb%rot(:) * DEG2RAD
               mr2 = cb%mass * cb%radius**2
               call swiftest_obl_cb_spin_torque(self, param, torque, lactive)
               if (.not. lactive) torque(:) = 0.0_DP
               text(:) = 0.0_DP
               if (allocated(self%ext_pert)) then
                  call cb%field_frame(t, cb%rot, cb%rotphase_at(t), axis, phase)
                  call swiftest_ext_pert_torque_cb(self, param, t, phase, text, lactive)
                  if (.not. lactive) text(:) = 0.0_DP
               end if
               rates(3:5) = rates(3:5) + text(:)
               dydt(o + 5:o + 7) = torque(:) + text(:)
               if (allocated(photon)) dydt(o + 5:o + 7) = dydt(o + 5:o + 7) + photon(:, b)
               ! The torque per M R^2, for the response
               torque(:) = dydt(o + 5:o + 7) / mr2
            else
               q(:) = pl%attitude(:, b)
               w(:) = pl%rot(:, b) * DEG2RAD
               mr2 = pl%mass(b) * pl%radius(b)**2
               torque(:) = 0.0_DP
               if (lany .and. figure_acts(self, b)) then
                  torque(:) = figure_torque(:, b) + figure_torque_ext(:, b)
                  rates(2) = rates(2) + mr2 * dot_product(w, figure_torque_ext(:, b))
                  rates(3:5) = rates(3:5) + mr2 * figure_torque_ext(:, b)
               end if
               if (allocated(photon)) torque = torque + photon(:, b) / mr2
               dydt(o + 5:o + 7) = torque(:)
            end if
            if (allocated(photon)) then
               rates(6) = rates(6) + dot_product(w, photon(:, b))
               rates(7:9) = rates(7:9) + photon(:, b)
            end if
            dydt(o + 1:o + 4) = 0.5_DP * rigid_body_quat_mul([0.0_DP, w(:)], q)
            o = o + 7
            if (k == 0) cycle
            associate(fig => self%figures(k))
               c = rot_ode_core(self, b)
               if (c > 0.0_DP) then
                  ! The friction at the core-mantle boundary, k_c (w - w_c) on the core and the opposite on the mantle.
                  ! The central body's slots hold the angular momentum of the whole body, which it does not change.
                  if (b == 0) then
                     wc(:) = cb%core_rot(:) * DEG2RAD
                     tf(:) = cb%core_friction * (w(:) - wc(:))
                  else
                     wc(:) = fig%core_rot(:) * DEG2RAD
                     tf(:) = fig%core_friction * (w(:) - wc(:))
                     dydt(o - 2:o) = dydt(o - 2:o) - tf(:)
                  end if
                  dydt(o + 1:o + 3) = tf(:)
                  torque(:) = torque(:) - tf(:)
                  rates(1) = rates(1) - mr2 * dot_product(tf, w(:) - wc(:))
                  o = o + 3
               end if
               if (.not. rot_ode_responds(self, param, k)) cycle
               a = rigid_body_quat_to_matrix(q)
               nm = size(fig%mode_time)
               if (allocated(work_xdot)) then
                  if (size(work_xdot, 2) < nm) deallocate(work_xdot)
               end if
               if (.not. allocated(work_xdot)) allocate(work_xdot(6, nm))
               associate(xdot => work_xdot(:, 1:nm))
                  xdot(:, :) = 0.0_DP
                  do m = 1, size(fig%mode_time)
                     if (fig%mode_time(m) <= 0.0_DP) cycle
                     xdot(:, m) = rigid_body_tensor_six(((fig%mode_love(m) / fig%k2_fluid) * fig%equilibrium &
                                                         - fig%viscous(:, :, m)) / fig%mode_time(m))
                     dydt(o + 1:o + 6) = xdot(:, m)
                     o = o + 6
                  end do
                  if (b == 0) then
                     call figure_raisers(self, 0, work_rpert, work_d, work_gsrc, work_vpert, work_v)
                     ! All of its raisers are part of the energy, the external perturbers too (swiftest_ext_pert_potential)
                     nh = size(work_gsrc)
                     rates(1) = rates(1) + rot_ode_tide_power(fig, xdot, a, w, torque, c, cb%Gmass, cb%mass, cb%radius, &
                                                              work_d, work_v, work_gsrc, nh)
                  else
                     call figure_raisers(self, b, work_rpert, work_d, work_gsrc, work_vpert, work_v)
                     nh = size(work_gsrc) - size(work_rpert, 2)
                     rates(1) = rates(1) + rot_ode_tide_power(fig, xdot, a, w, torque, c, pl%Gmass(b), pl%mass(b), &
                                                              pl%radius(b), work_d, work_v, work_gsrc, nh)
                  end if
               end associate
            end associate
         end do
      end associate

      return
   end subroutine swiftest_rotation_ode_rates


   function rot_ode_tide_power(fig, xdot, a, w, torque, c, gm, mass, radius, d, v, gsrc, nh) result(power)
      !! author: David A. Minton
      !!
      !! The rate at which the deformation of a figure that responds changes the energy, booked to the tides. The energy
      !! depends on the figure I (per M R^2, body frame) through the spin energy, at a fixed angular momentum, and through
      !! the potential energy of the figure in the field of the central body and the massive bodies, whose sum has the
      !! gradient -(3 G M^2 / (2 k_f R)) E_H, with E_H the equilibrium of the spin and the tides of the raisers that are
      !! part of the energy: the first nh, which leave out the external perturbers for a massive body, whose potential
      !! in its field is not part of it, but not for the central body (swiftest_ext_pert_potential). The power is that gradient contracted
      !! with dI/dt = sum of dX_i/dt + r dE/dt, and the rates of the modes that slip by friction (play_rate). The rate of
      !! the equilibrium follows from the motion of the bodies in the body frame and from the rate of the angular velocity,
      !! dw/dt = (I - c)^-1 (dL/dt - dI/dt w) in the body frame, which depends on dE/dt in turn, so the two are found
      !! together by iteration.
      implicit none
      type(swiftest_figure),     intent(in) :: fig       !! The figure
      real(DP), dimension(:,:),  intent(in) :: xdot      !! Rates of its relaxation modes, packed (rigid_body_tensor_six)
      real(DP), dimension(3,3),  intent(in) :: a         !! Attitude matrix, body frame to inertial frame
      real(DP), dimension(NDIM), intent(in) :: w         !! Angular velocity of the mantle, inertial frame (rad / TU)
      real(DP), dimension(NDIM), intent(in) :: torque    !! Torque on the mantle per M R^2, inertial frame
      real(DP),                  intent(in) :: c         !! Moment of inertia of the core per M R^2
      real(DP),                  intent(in) :: gm, mass, radius !! G M, M and R of the body
      real(DP), dimension(:,:),  intent(in) :: d, v      !! Positions and velocities of the raisers relative to the body
      real(DP), dimension(:),    intent(in) :: gsrc      !! Their G m
      integer(I4B),              intent(in) :: nh        !! The first nh raisers are part of the energy
      real(DP)                              :: power     !! Rate of change of the energy by the deformation, booked to the tides
      integer(I4B), parameter :: MAXITER = 50
      real(DP), dimension(3,3)  :: tensor, eh, edot_tide, edot, xsum, idot, edot_new
      real(DP), dimension(NDIM) :: wb, Lb, Lbdot, wbdot, u, udot
      real(DP)                  :: r, kr3, ratio, u2, uud
      integer(I4B)              :: j, m, iter
      logical                   :: lfriction

      kr3 = fig%k2_fluid * radius**3
      r = fig%k2_elastic
      xsum = 0.0_DP
      lfriction = any(fig%mode_yield(:) > 0.0_DP)
      do m = 1, size(fig%mode_time)
         if (fig%mode_time(m) > 0.0_DP) then
            xsum = xsum + rigid_body_tensor_nine(xdot(:, m))
         else if (fig%mode_yield(m) <= 0.0_DP) then
            r = r + fig%mode_love(m)
         end if
      end do
      r = r / fig%k2_fluid
      tensor = fig%frozen + sum(fig%viscous, dim=3) + (fig%k2_elastic / fig%k2_fluid) * fig%equilibrium

      wb(:) = matmul(w, a)
      eh = kr3 * spin_part(wb) / (3 * gm)
      edot_tide = 0.0_DP
      do j = 1, size(gsrc)
         ! Fixed-size copies, which matmul takes inline
         u(:) = d(:, j)
         u(:) = matmul(u, a)
         udot(:) = v(:, j)
         udot(:) = matmul(udot, a) - (wb .cross. u)
         ratio = gsrc(j) / gm
         if (j <= nh) eh = eh - kr3 * tide_part(u, ratio)
         u2 = dot_product(u, u)
         uud = dot_product(u, udot)
         edot_tide = edot_tide - kr3 * ratio * (sym_outer(udot, u) / (u2 * u2 * sqrt(u2)) &
                                                - 5 * uud / (u2 * u2 * u2 * sqrt(u2)) * spin_part(u))
      end do

      Lb(:) = matmul(tensor, wb) - c * wb(:)
      Lbdot(:) = matmul(torque, a) - (wb .cross. Lb)
      edot = edot_tide
      do iter = 1, MAXITER
         idot = tensor_rate(edot)
         wbdot(:) = solve3(tensor - c * identity3(), Lbdot(:) - matmul(idot, wb))
         edot_new = edot_tide + kr3 * sym_outer(wbdot, wb) / (3 * gm)
         if (all(abs(edot_new - edot) <= ROUNDOFF_TOL * maxval(abs(edot_new)))) then
            edot = edot_new
            exit
         end if
         edot = edot_new
      end do
      idot = tensor_rate(edot)
      power = -1.5_DP * gm * mass / (fig%k2_fluid * radius) * sum(eh * idot)

   contains

      pure function tensor_rate(ed) result(f)
         !! author: David A. Minton
         !!
         !! The rate of the tensor for the rate ed of the equilibrium: that of the relaxation modes, of the part that follows
         !! the equilibrium at once, and of the modes that slip by friction
         implicit none
         real(DP), dimension(3,3), intent(in) :: ed !! Rate of change of the equilibrium, per M R^2 per TU, body frame
         real(DP), dimension(3,3)             :: f  !! Rate of change of the tensor, per M R^2 per TU, body frame

         f = xsum + r * ed
         if (lfriction) f = f + friction_rate(ed)
      end function tensor_rate


      pure function friction_rate(ed) result(f)
         !! author: David A. Minton
         !!
         !! The sum of the rates of the modes that slip by friction, for the rate ed of the equilibrium
         implicit none
         real(DP), dimension(3,3), intent(in) :: ed !! Rate of change of the equilibrium, per M R^2 per TU, body frame
         real(DP), dimension(3,3)             :: f  !! Sum of the rates of the friction modes, per M R^2 per TU, body frame
         real(DP) :: wt
         integer(I4B) :: mm

         f = 0.0_DP
         do mm = 1, size(fig%mode_yield)
            if (fig%mode_yield(mm) <= 0.0_DP) cycle
            wt = fig%mode_love(mm) / fig%k2_fluid
            f = f + play_rate(fig%friction_start(:, :, mm), wt * fig%equilibrium, wt * ed, fig%mode_yield(mm))
         end do
      end function friction_rate

   end function rot_ode_tide_power


   pure function sym_outer(p, u) result(t)
      !! author: David A. Minton
      !!
      !! The traceless symmetric tensor p u + u p - (2/3) (p . u), the rate of spin_part(u) when u changes at the rate p
      implicit none
      real(DP), dimension(NDIM), intent(in) :: p, u !! Rate of change of u, and the vector u
      real(DP), dimension(NDIM, NDIM)       :: t    !! Traceless symmetric tensor p u + u p - (2/3) (p . u)
      integer(I4B) :: m

      do m = 1, NDIM
         t(:, m) = p(:) * u(m) + u(:) * p(m)
      end do
      do m = 1, NDIM
         t(m, m) = t(m, m) - 2 * dot_product(p, u) / 3
      end do
   end function sym_outer


   pure function identity3() result(t)
      !! author: David A. Minton
      !!
      !! The 3 x 3 identity
      implicit none
      real(DP), dimension(NDIM, NDIM) :: t !! Identity matrix
      integer(I4B) :: m

      t = 0.0_DP
      do m = 1, NDIM
         t(m, m) = 1.0_DP
      end do
   end function identity3


   pure function solve3(m, rhs) result(x)
      !! author: David A. Minton
      !!
      !! The solution x of m x = rhs for a 3 x 3 symmetric matrix m, by its adjugate
      implicit none
      real(DP), dimension(NDIM, NDIM), intent(in) :: m   !! Symmetric 3 x 3 matrix
      real(DP), dimension(NDIM),       intent(in) :: rhs !! Right-hand side
      real(DP), dimension(NDIM)                   :: x   !! Solution of m x = rhs
      real(DP), dimension(NDIM, NDIM) :: adj

      adj(1, 1) = m(2, 2) * m(3, 3) - m(2, 3) * m(3, 2)
      adj(1, 2) = m(1, 3) * m(3, 2) - m(1, 2) * m(3, 3)
      adj(1, 3) = m(1, 2) * m(2, 3) - m(1, 3) * m(2, 2)
      adj(2, 1) = m(2, 3) * m(3, 1) - m(2, 1) * m(3, 3)
      adj(2, 2) = m(1, 1) * m(3, 3) - m(1, 3) * m(3, 1)
      adj(2, 3) = m(1, 3) * m(2, 1) - m(1, 1) * m(2, 3)
      adj(3, 1) = m(2, 1) * m(3, 2) - m(2, 2) * m(3, 1)
      adj(3, 2) = m(1, 2) * m(3, 1) - m(1, 1) * m(3, 2)
      adj(3, 3) = m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1)
      x(:) = matmul(adj, rhs) / (m(1, 1) * adj(1, 1) + m(1, 2) * adj(2, 1) + m(1, 3) * adj(3, 1))
   end function solve3


   pure logical function pulls(self, j)
      !! author: David A. Minton
      !!
      !! Whether massive body j takes part in the interactions of the figures
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: j    !! Index of the body

      pulls = (self%pl%status(j) == ACTIVE) .and. (.not. self%pl%ldiscard(j)) .and. (self%pl%mass(j) > 0.0_DP)
   end function pulls


   pure logical function figure_acts(self, j)
      !! author: David A. Minton
      !!
      !! Whether massive body j has a figure that acts: an attitude, a radius and a mass
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: j    !! Index of the body

      figure_acts = pulls(self, j)
      if (figure_acts) figure_acts = rigid_body_has_attitude(self%pl%attitude(:, j), self%pl%Ip(:, j)) &
                                     .and. (self%pl%radius(j) > 0.0_DP)
   end function figure_acts


   integer function gravity_mesh(self, id) result(k)
      class(swiftest_nbody_system), intent(in) :: self
      integer(I4B), intent(in) :: id
      k = 0
      if (.not. allocated(self%shape_of_id)) return
      if (id < 0 .or. id > ubound(self%shape_of_id,1)) return
      k = self%shape_of_id(id)
      if (k > 0) then
         if (.not. self%shapes(k)%lgravity) k = 0
      end if
   end function gravity_mesh


   subroutine orbital_mesh_field(self, i, k, inertia, q, rel, mask, acc, pot)
      !! Use the current inertia in the mesh frame for both the tidal correction and the far field.
      class(swiftest_nbody_system), intent(in) :: self
      integer(I4B), intent(in) :: i, k
      real(DP), intent(in) :: inertia(3,3), q(4), rel(:,:)
      logical, intent(in) :: mask(:)
      real(DP), intent(inout) :: acc(:,:)
      real(DP), optional, intent(inout) :: pot(:)
      real(DP) :: a(3,3), axis(3), phase
      real(DP), allocatable :: clm(:,:,:)
      integer(I4B) :: ifig

      ifig = self%figure_index(self%pl%id(i))
      a = rigid_body_quat_to_matrix(q)
      call swiftest_figure_frame(a, axis, phase)
      associate(fig => self%figures(ifig), pl => self%pl)
         if (fig%lresponse) then
            clm = fig%c_lm
            call set_degree_two(clm, rigid_body_inertia_stokes(matmul(transpose(a),matmul(inertia,a))))
            call swiftest_shape_field(self%shapes(k), pl%Gmass(i), pl%radius(i), clm, .true., phase, axis, rel, acc, mask, pot)
         else
            call swiftest_shape_field(self%shapes(k), pl%Gmass(i), pl%radius(i), fig%c_lm, .false., phase, axis, rel, acc, mask, pot)
         end if
      end associate
   end subroutine orbital_mesh_field


   subroutine figure_field(self, i, inertia, q, rel, mask, acc, sh, lhigh)
      !! author: David A. Minton
      !!
      !! The accelerations at the points rel, relative to massive body i, in the field of its figure with the inertia tensor
      !! inertia (per m R^2, in the inertial frame) and the attitude q: the degree-2 part from the tensor
      !! (rigid_body_figure_field) and, with lhigh, the rest from its spherical harmonics. Only the points in mask are set.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)    :: self    !! Swiftest nbody system object
      integer(I4B),                 intent(in)    :: i       !! Index of the massive body
      real(DP), dimension(3,3),     intent(in)    :: inertia !! Its inertia tensor, per m R^2
      real(DP), dimension(4),       intent(in)    :: q       !! Its attitude
      real(DP), dimension(:,:),     intent(in)    :: rel     !! Points relative to the body
      logical,  dimension(:),       intent(in)    :: mask    !! Points to set
      real(DP), dimension(:,:),     intent(inout) :: acc     !! Accelerations at the points
      real(DP), dimension(:,:),     intent(inout) :: sh      !! Work space of the shape of acc
      logical,                      intent(in)    :: lhigh   !! Add the terms of degree 3 and up
      ! Internals
      integer(I4B) :: j, ifig
      real(DP)     :: gmr2, phase
      real(DP), dimension(NDIM) :: axis

      associate(pl => self%pl)
         if (lhigh) then
            ifig = gravity_mesh(self, pl%id(i))
            if (ifig > 0) then
               call orbital_mesh_field(self, i, ifig, inertia, q, rel, mask, acc)
               return
            end if
         end if
         gmr2 = pl%Gmass(i) * pl%radius(i)**2
         do j = 1, size(rel, 2)
            if (mask(j)) acc(:, j) = gmr2 * rigid_body_figure_field(inertia, rel(:, j))
         end do
         if (.not. lhigh) return
         ifig = self%figure_index(pl%id(i))
         if (ifig <= 0) return
         if (.not. allocated(self%figures(ifig)%c_lm_high)) return
         if (size(rel, 2) == 0) return
         call swiftest_figure_frame(rigid_body_quat_to_matrix(q), axis, phase)
         call shgrav_acc_points(pl%Gmass(i), pl%radius(i), phase * DEG2RAD, axis, self%figures(ifig)%c_lm_high, rel, sh, mask)
         do j = 1, size(rel, 2)
            if (mask(j)) acc(:, j) = acc(:, j) + sh(:, j)
         end do
      end associate

      return
   end subroutine figure_field


   module subroutine swiftest_figure_acc_points(self, t, rpl, n, r, lmask, acc)
      !! author: David A. Minton
      !!
      !! Adds to acc the accelerations of n points r (test particles) in the fields of the figures of the massive bodies with
      !! an attitude, the bodies being at rpl (in the frame of r) at the time t within the current step. Each figure is
      !! turned to t by its free rotation from the start of the step, as swiftest_spin_rigid_drift turns it over the step.
      !! RMVS gives its test particles these in each of its substeps, where the kicks of swiftest_figure_kick_system,
      !! which leave them out for RMVS, would miss the figure of a planet a particle passes close to.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)    :: self  !! Swiftest nbody system object
      real(DP),                     intent(in)    :: t     !! Time within the current step
      real(DP), dimension(:,:),     intent(in)    :: rpl   !! Positions of the massive bodies at t
      integer(I4B),                 intent(in)    :: n     !! Number of points
      real(DP), dimension(:,:),     intent(in)    :: r     !! Positions of the points at t
      logical,  dimension(:),       intent(in)    :: lmask !! Points to accelerate
      real(DP), dimension(:,:),     intent(inout) :: acc   !! Accelerations, to which those of the figures are added
      ! Internals
      integer(I4B) :: i, j, ifig
      real(DP), dimension(4)    :: q, pq
      real(DP), dimension(NDIM) :: w, Im, rot
      real(DP), dimension(3,3)  :: a

      if ((n == 0) .or. (self%pl%nbody == 0)) return
      if (.not. allocated(self%pl%attitude)) return
      if (allocated(points_rel)) then
         if (size(points_rel, 2) < n) deallocate(points_rel, points_acc, points_sh)
      end if
      if (.not. allocated(points_rel)) allocate(points_rel(NDIM, n), points_acc(NDIM, n), points_sh(NDIM, n))
      associate(pl => self%pl, rel => points_rel(:, 1:n), af => points_acc(:, 1:n), sh => points_sh(:, 1:n))
         do i = 1, pl%nbody
            if (.not. figure_acts(self, i)) cycle
            ! The attitude at t
            q(:) = pl%attitude(:, i)
            if (t /= self%t) then
               pq = self%figure_principal(pl%id(i))
               Im(:) = pl%Ip(:, i)
               ifig = self%figure_index(pl%id(i))
               if (ifig > 0) Im(:) = Im(:) - self%figures(ifig)%core_inertia
               a = rigid_body_principal_matrix(q, pq)
               ! A local copy, as matmul of a section of an allocatable makes a temporary on the heap
               rot(:) = pl%rot(:, i)
               w(:) = matmul(rot, a) * DEG2RAD
               call rigid_body_free_flow_framed(Im, pq, q, w, t - self%t)
            end if
            a = rigid_body_principal_matrix(q, self%figure_principal(pl%id(i)))
            do j = 1, n
               rel(:, j) = r(:, j) - rpl(:, i)
            end do
            call figure_field(self, i, rigid_body_inertia(a, pl%Ip(:, i)), q, rel, lmask(1:n), af, sh, .true.)
            do j = 1, n
               if (lmask(j)) acc(:, j) = acc(:, j) + af(:, j)
            end do
         end do
      end associate

      return
   end subroutine swiftest_figure_acc_points


   module function swiftest_figure_potential(self) result(U)
      !! author: David A. Minton
      !!
      !! The potential energy of the central body and the massive bodies in the degree-2 fields of the figures of the massive
      !! bodies with an attitude (rigid_body_figure_potential): the potential of the forces of swiftest_figure_kick_system.
      !! The figures do not interact with each other.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      ! Result
      real(DP)                                 :: U    !! Potential energy
      ! Internals
      integer(I4B)              :: i, j, ifig, imesh
      real(DP), dimension(3,3)  :: a, inertia
      real(DP), dimension(NDIM) :: axis
      real(DP)                  :: phi, phase
      logical                   :: lhigh

      U = 0.0_DP
      associate(cb => self%cb, pl => self%pl, npl => self%pl%nbody)
         if (npl == 0) return
         if (.not. allocated(pl%attitude)) return
         do i = 1, npl
            if (.not. pl%lmask(i)) cycle
            if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) cycle
            if (pl%radius(i) <= 0.0_DP) cycle
            ifig = self%figure_index(pl%id(i))
            a = rigid_body_principal_matrix(pl%attitude(:, i), self%figure_principal(pl%id(i)))
            lhigh = .false.
            if (ifig > 0) lhigh = allocated(self%figures(ifig)%c_lm_high)
            if (lhigh) call swiftest_figure_frame(rigid_body_quat_to_matrix(pl%attitude(:, i)), axis, phase)
            inertia = rigid_body_inertia(a, pl%Ip(:, i))
            imesh = gravity_mesh(self, pl%id(i))
            if (imesh > 0) then
               block
                  real(DP) :: rel(3,0:npl), acc(3,0:npl), pot(0:npl)
                  logical :: mask(0:npl)
                  rel(:,0) = -pl%rh(:,i)
                  mask(0) = .true.
                  do j = 1, npl
                     rel(:,j) = pl%rh(:,j) - pl%rh(:,i)
                     mask(j) = (j /= i) .and. pl%lmask(j)
                  end do
                  pot = 0.0_DP
                  call orbital_mesh_field(self, i, imesh, inertia, pl%attitude(:,i), rel, mask, acc, pot)
                  U = U + cb%mass * pot(0) + sum(pl%mass(:npl)*pot(1:),mask=mask(1:))
               end block
               cycle
            end if
            phi = cb%mass * rigid_body_figure_potential(inertia, -pl%rh(:, i))
            do j = 1, npl
               if ((j == i) .or. (.not. pl%lmask(j))) cycle
               phi = phi + pl%mass(j) * rigid_body_figure_potential(inertia, pl%rh(:, j) - pl%rh(:, i))
            end do
            U = U + pl%Gmass(i) * pl%radius(i)**2 * phi
            if (lhigh) then
               associate(c_lm => self%figures(ifig)%c_lm_high)
                  U = U + shgrav_pot_one(pl%Gmass(i), cb%mass, pl%radius(i), phase * DEG2RAD, -pl%rh(:, i), c_lm, axis)
                  do j = 1, npl
                     if ((j == i) .or. (.not. pl%lmask(j))) cycle
                     U = U + shgrav_pot_one(pl%Gmass(i), pl%mass(j), pl%radius(i), phase * DEG2RAD, &
                                            pl%rh(:, j) - pl%rh(:, i), c_lm, axis)
                  end do
               end associate
            end if
         end do
      end associate

      return
   end function swiftest_figure_potential

   module subroutine swiftest_figure_setup(self, param)
      !! author: David A. Minton
      !!
      !! Make the inertia tensor of each body with an attitude and a field, the central body included, the one its field
      !! gives (#291). The degree-2 terms of the field (j2rp2, or c_lm in the body frame) give the traceless part of the
      !! tensor (rigid_body_stokes_inertia); the field does not fix the mean moment, so the largest principal moment is
      !! kept as given (the polar moment C / (M R^2) of a body in principal-axis rotation). The principal moments and the
      !! principal frame within the body frame follow, and the field's terms of degree 3 and up are kept apart. A field
      !! with no off-diagonal degree-2 terms keeps the body frame as the principal frame, and the setup gives the same
      !! moments when run again, as on a restart.
      !!
      !! A central body whose figure responds to its spin and the tides carries its field as c_lm, whose degree-2 terms
      !! follow its figure. Its tensor, and the responses, start later (swiftest_figure_start), once the external
      !! perturbers that raise tides on them are set up.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, k

      if (.not. param%lrigid_rotation) return
      associate(cb => self%cb, pl => self%pl)
         ! The figure of the central body responds if it has an entry of id 0 that does, and an attitude
         self%figure_cb = 0
         if (param%lfigure_response .and. allocated(self%figures)) then
            k = findloc(self%figures(:)%id, 0, dim=1)
            if (k > 0) then
               if (self%figures(k)%lresponse) then
                  if (cb%is_rigid() .and. (cb%radius > 0.0_DP)) then
                     self%figure_cb = k
                     call zonal_to_c_lm(cb)
                  else
                     self%figures(k)%lresponse = .false.
                  end if
               end if
            end if
         end if

         if (.not. allocated(self%figures)) return
         call swiftest_figure_index_build(self)
         do i = 1, pl%nbody
            k = self%figure_index(pl%id(i))
            if (k == 0) cycle
            if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) cycle
            associate(fig => self%figures(k))
               if (.not. allocated(fig%c_lm)) cycle
               call principal_from_field(swiftest_figure_degree_two(fig%c_lm), pl%Ip(:, i), fig%principal)
               if (allocated(fig%c_lm_high)) deallocate(fig%c_lm_high)
               if (size(fig%c_lm, 2) > 3) then
                  allocate(fig%c_lm_high, source=fig%c_lm)
                  fig%c_lm_high(:, 1:3, :) = 0.0_DP
                  if (all(fig%c_lm_high(:, :, :) == 0.0_DP)) deallocate(fig%c_lm_high)
               end if
            end associate
         end do
      end associate

      return

   contains

      subroutine zonal_to_c_lm(cb)
         !! author: David A. Minton
         !!
         !! Carry the zonal field of the central body (j2rp2, j4rp4) as c_lm, of degree 2 at least, whose degree-2 terms
         !! can then follow its figure
         implicit none
         class(swiftest_cb), intent(inout) :: cb !! Swiftest central body object
         real(DP), dimension(:,:,:), allocatable :: grown
         integer(I4B) :: lmax

         lmax = 2
         if (cb%j4rp4 /= 0.0_DP) lmax = 4
         if (allocated(cb%c_lm)) lmax = max(lmax, size(cb%c_lm, 2) - 1)
         allocate(grown(lmax + 1, lmax + 1, 2))
         grown(:, :, :) = 0.0_DP
         if (allocated(cb%c_lm)) grown(1:size(cb%c_lm, 1), 1:size(cb%c_lm, 2), :) = cb%c_lm(:, :, :)
         ! The 4-pi normalized zonal coefficients: C_l0 = -J_l / sqrt(2 l + 1)
         if (cb%j2rp2 /= 0.0_DP) grown(1, 3, 1) = -cb%j2rp2 / cb%radius**2 / sqrt(5.0_DP)
         if (cb%j4rp4 /= 0.0_DP) grown(1, 5, 1) = -cb%j4rp4 / cb%radius**4 / 3
         call move_alloc(grown, cb%c_lm)
         cb%j2rp2 = 0.0_DP
         cb%j4rp4 = 0.0_DP
      end subroutine zonal_to_c_lm

   end subroutine swiftest_figure_setup


   module subroutine swiftest_figure_start(self, param)
      !! author: David A. Minton
      !!
      !! Start the figures that respond to their spin and the tides (swiftest_figure_deform), the central body's included,
      !! once the external perturbers that raise tides on them are set up: each relaxation mode starts in the steady state
      !! of the spin and the orbits the bodies have now (steady_modes), and the frozen part is the figure less that
      !! response, unless they were given or saved on a restart. The tensor of a rigid central body with a field follows (swiftest_figure_setup), with its
      !! angular momentum, and the figures that respond are written out (swiftest_arrow_write_figures).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters
      ! Internals
      integer(I4B)                          :: i, k
      real(DP), dimension(NDIM)             :: Ip0, w
      real(DP), dimension(5)                :: c2
      real(DP), dimension(3,3)              :: a, tensor
      real(DP)                              :: mr2
      real(DP), dimension(:,:), allocatable :: rpert, vpert, d, v
      real(DP), dimension(:),   allocatable :: gsrc

      if (.not. param%lrigid_rotation) return
      call figure_perturbers(self, self%t, rpert)
      call perturber_velocities(self, self%t, vpert)
      associate(cb => self%cb, pl => self%pl)
         if (cb%is_rigid() .and. (allocated(cb%c_lm) .or. (cb%j2rp2 /= 0.0_DP)) .and. (cb%radius > 0.0_DP)) then
            if (allocated(cb%c_lm)) then
               c2 = swiftest_figure_degree_two(cb%c_lm)
            else
               c2 = [-cb%j2rp2 / cb%radius**2, 0.0_DP, 0.0_DP, 0.0_DP, 0.0_DP]
            end if
            Ip0(:) = cb%Ip(:)
            call principal_from_field(c2, cb%Ip, cb%principal)
            if (self%figure_cb > 0) then
               call start_figure(0, self%figures(self%figure_cb), cb%Ip, cb%principal, tensor)
               call cb_take_drift_frame(cb, self%figures(self%figure_cb), self%lrotation_in_orbits)
               call set_degree_two(cb%c_lm, rigid_body_inertia_stokes(tensor))
            end if
            ! A fluid core starts turning with the mantle unless its spin was given
            if (cb%core_inertia > 0.0_DP) then
               if (self%figure_cb == 0) then
                  write(*, '(A)') "Error: only a central body whose figure responds can have a fluid core"
                  call base_util_exit(FAILURE, param%display_unit)
               end if
               if (cb%core_inertia >= minval(cb%Ip(:))) then
                  write(*, '(A)') "Error: the fluid core of the central body has core_inertia at least its smallest moment"
                  call base_util_exit(FAILURE, param%display_unit)
               end if
               if (.not. cb%lcore_rot) then
                  cb%core_rot(:) = cb%rot(:)
                  cb%lcore_rot = .true.
               end if
            end if
            ! The spin given is kept, with the angular momentum of the tensor in its frame (the mantle's, and the core's):
            ! from the start, and whenever the moments change
            if ((.not. param%lrestart) .or. any(cb%Ip(:) /= Ip0(:))) then
               mr2 = cb%mass * cb%radius**2
               a = rigid_body_principal_matrix(cb%attitude, cb%principal)
               w(:) = matmul(cb%rot(:), a) * DEG2RAD
               cb%L0(:) = mr2 * (matmul(a, (cb%Ip(:) - cb%core_inertia) * w(:)) + cb%core_inertia * cb%core_rot(:) * DEG2RAD) &
                          - cb%dL(:)
            end if
            ! The spin angular momentum of its mantle the first relaxation takes the turn of the kick from, unless saved
            if (self%figure_cb > 0) then
               associate(fig => self%figures(self%figure_cb))
                  if (fig%lresponse .and. (.not. fig%ll_response) .and. (.not. self%lrotation_in_orbits)) then
                     fig%l_response(:) = swiftest_obl_cb_mantle_momentum(cb)
                     fig%ll_response = .true.
                  end if
               end associate
            end if
         end if

         if (param%lfigure_response .and. allocated(self%figures)) then
            do i = 1, pl%nbody
               k = self%figure_index(pl%id(i))
               if (k == 0) cycle
               if (.not. self%figures(k)%lresponse) cycle
               if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) then
                  self%figures(k)%lresponse = .false.
                  cycle
               end if
               call start_figure(i, self%figures(k), pl%Ip(:, i), self%figures(k)%principal, tensor)
               associate(fig => self%figures(k))
                  ! A fluid core starts turning with the mantle unless its spin was given
                  if (fig%core_inertia >= minval(pl%Ip(:, i))) then
                     write(*, '(A,I0,A)') "Error: the fluid core of body ", pl%id(i), " has core_inertia at least its smallest moment"
                     call base_util_exit(FAILURE, param%display_unit)
                  end if
                  if ((fig%core_inertia > 0.0_DP) .and. (.not. fig%lcore_rot)) then
                     fig%core_rot(:) = pl%rot(:, i)
                     fig%lcore_rot = .true.
                  end if
                  ! The spin angular momentum of its mantle the first relaxation takes the turn of the kick from, unless saved
                  if ((.not. fig%ll_response) .and. (.not. self%lrotation_in_orbits)) then
                     a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
                     w(:) = matmul(pl%rot(:, i), a) * DEG2RAD
                     w(:) = (pl%Ip(:, i) - fig%core_inertia) * w(:)
                     fig%l_response(:) = matmul(a, w)
                     fig%ll_response = .true.
                  end if
               end associate
            end do
         end if
      end associate
      call swiftest_arrow_write_figures(self, param)

      return

   contains

      subroutine start_figure(b, fig, Ip, pq, tensor)
         !! author: David A. Minton
         !!
         !! Starts the figure of body b (0: the central body) in the steady state of its spin and the orbits of the bodies
         !! that raise tides on it (start_response, steady_modes), and warns if it is inside their fluid Roche limit
         implicit none
         ! Arguments
         integer(I4B),              intent(in)    :: b      !! Index of the massive body, 0 for the central body
         type(swiftest_figure),     intent(inout) :: fig    !! Its figure
         real(DP), dimension(NDIM), intent(inout) :: Ip     !! Its principal moments, per M R^2
         real(DP), dimension(4),    intent(inout) :: pq     !! Quaternion of its principal frame in its body frame
         real(DP), dimension(3,3),  intent(out)   :: tensor !! Its inertia tensor, per M R^2, body frame
         ! Internals
         real(DP), dimension(4)    :: q
         real(DP), dimension(NDIM) :: rot, wb
         real(DP), dimension(3,3)  :: a
         real(DP)                  :: gm, radius
         integer(I4B)              :: id

         if (b == 0) then
            q(:) = self%cb%attitude(:)
            rot(:) = self%cb%rot(:) * DEG2RAD
            gm = self%cb%Gmass
            radius = self%cb%radius
            id = 0
         else
            q(:) = self%pl%attitude(:, b)
            rot(:) = self%pl%rot(:, b) * DEG2RAD
            gm = self%pl%Gmass(b)
            radius = self%pl%radius(b)
            id = self%pl%id(b)
         end if
         call figure_raisers(self, b, rpert, d, gsrc, vpert, v)
         call warn_inside_roche(param, id, gm, radius, d, gsrc)
         a = rigid_body_quat_to_matrix(q)
         wb(:) = matmul(rot, a)
         call start_response(fig, swiftest_figure_equilibrium(self, b, rpert), wb, radius**3 / (3 * gm), &
                             steady_modes(fig, a, rot, gm, radius, d, v, gsrc), self%t, Ip, pq, tensor)
      end subroutine start_figure

   end subroutine swiftest_figure_start


   subroutine warn_inside_roche(param, id, gm, radius, d, gsrc)
      !! author: David A. Minton
      !!
      !! Warns if a body whose figure responds starts inside the fluid Roche limit 2.44 R (m / M)^(1/3) of a body that
      !! raises a tide on it (its density ratio written with masses and its own radius). Its response is linear, which
      !! holds only for a small tidal deformation: a strengthless body there would be pulled apart, which the figure does
      !! not model.
      implicit none
      class(swiftest_parameters), intent(in) :: param  !! Current run configuration parameters
      integer(I4B),               intent(in) :: id     !! Its identifier
      real(DP),                   intent(in) :: gm     !! Its G M
      real(DP),                   intent(in) :: radius !! Its radius
      real(DP), dimension(:,:),   intent(in) :: d      !! Positions of the bodies that raise tides on it, relative to it
      real(DP), dimension(:),     intent(in) :: gsrc   !! Their G m
      real(DP), parameter :: ROCHE_FLUID = 2.44_DP
      integer(I4B) :: j

      do j = 1, size(gsrc)
         if (norm2(d(:, j)) < ROCHE_FLUID * radius * (gsrc(j) / gm)**(1.0_DP / 3.0_DP)) then
            write(param%display_unit, '(A,I0,A)') "Warning: the figure of body ", id, " responds, but it starts inside the " &
               // "fluid Roche limit of a body that raises a tide on it. Its response is linear, and does not model tidal disruption"
            return
         end if
      end do
   end subroutine warn_inside_roche


   pure subroutine principal_from_field(c2, Ip, pq)
      !! author: David A. Minton
      !!
      !! The principal moments and frame of the tensor the degree-2 coefficients give, with the largest moment of Ip
      implicit none
      real(DP), dimension(5),    intent(in)    :: c2 !! Unnormalized degree-2 coefficients
      real(DP), dimension(NDIM), intent(inout) :: Ip !! Principal moments: the largest is kept
      real(DP), dimension(4),    intent(out)   :: pq !! Quaternion of the principal frame in the body frame, or zero
      real(DP), dimension(NDIM) :: lam
      real(DP)                  :: polar
      integer(I4B)              :: kmax

      polar = maxval(Ip(:))
      call rigid_body_principal_axes(rigid_body_stokes_inertia(c2), lam, pq)
      kmax = maxloc(lam, dim=1)
      Ip(:) = polar + (lam(:) - lam(kmax))
      Ip(kmax) = polar
   end subroutine principal_from_field


   subroutine start_response(fig, eq, wb, gr3, steady, t, Ip, pq, tensor)
      !! author: David A. Minton
      !!
      !! Start the response of a figure at time t, from its equilibrium eq and the steady state of its relaxation modes
      !! (steady_modes), unless a restart saved them, and give the principal moments and frame of the tensor it makes.
      !! A mode that slips by friction is moved from its steady state to within its yield of its share of eq (play).
      !! The frozen part, unless it was given or saved, is the observed figure less the response, so the figure starts
      !! as observed.
      implicit none
      type(swiftest_figure),      intent(inout) :: fig    !! The figure
      real(DP), dimension(3,3),   intent(in)    :: eq     !! Its equilibrium response now
      real(DP), dimension(NDIM),  intent(in)    :: wb     !! The angular velocity it is taken at (rad / TU, body frame)
      real(DP),                   intent(in)    :: gr3    !! R^3 / (3 G M) of the body
      real(DP), dimension(:,:,:), intent(in)    :: steady !! Steady state of each of its relaxation modes now
      real(DP),                   intent(in)    :: t      !! Time now
      real(DP), dimension(NDIM),  intent(inout) :: Ip     !! Principal moments
      real(DP), dimension(4),     intent(inout) :: pq     !! Quaternion of the principal frame in the body frame
      real(DP), dimension(3,3),   intent(out)   :: tensor !! The inertia tensor, per M R^2 in the body frame

      integer(I4B) :: i

      if (.not. fig%lviscous) then
         fig%viscous = steady
         ! A mode that slips by friction starts within its yield of the tide now, as far from its steady state as that
         do i = 1, size(fig%mode_yield)
            if (fig%mode_yield(i) > 0.0_DP) fig%viscous(:, :, i) = play(steady(:, :, i), &
                                                                        (fig%mode_love(i) / fig%k2_fluid) * eq, &
                                                                        fig%mode_yield(i))
         end do
         fig%lviscous = .true.
      end if
      if (.not. fig%lfrozen) then
         fig%frozen = 0.0_DP
         ! The tensor of the body in its body frame: its principal frame in it, from the identity attitude
         fig%frozen = rigid_body_inertia(rigid_body_principal_matrix([1.0_DP, 0.0_DP, 0.0_DP, 0.0_DP], pq), Ip) &
                      - figure_tensor(fig, eq)
         fig%lfrozen = .true.
      end if
      ! A restart continues from the saved equilibrium, so that it gives the same tensor as the run it continues
      if (.not. fig%lequilibrium) then
         fig%equilibrium = eq
         fig%lequilibrium = .true.
      end if
      ! The spin of the saved equilibrium, unless the frames it was read from did not keep it
      if (.not. fig%lspin_eq) then
         fig%spin_eq(:) = wb(:)
         fig%lspin_eq = .true.
      end if
      fig%t_response = t
      call figure_drift_frame(fig, gr3)
      tensor = figure_tensor(fig, fig%equilibrium)
      call rigid_body_principal_axes(tensor, Ip, pq)
   end subroutine start_response


   subroutine figure_perturbers(self, t, rpert)
      !! author: David A. Minton
      !!
      !! The positions of the external perturbers relative to the central body at time t (none without them)
      implicit none
      class(swiftest_nbody_system),          intent(in)    :: self  !! Swiftest nbody system object
      real(DP),                              intent(in)    :: t     !! Time
      real(DP), dimension(:,:), allocatable, intent(inout) :: rpert !! The positions, reallocated if their number changed
      integer(I4B) :: npert

      npert = 0
      if (allocated(self%ext_pert)) npert = self%ext_pert%npert
      call work_size(rpert, npert)
      if (npert == 0) return
      call swiftest_ext_pert_positions_cb(self%ext_pert, t, self%cb%Gmass, self%pl%nbody, self%pl%Gmass, self%pl%rh, rpert)
   end subroutine figure_perturbers


   pure subroutine work_size(a, n, gsrc)
      !! author: David A. Minton
      !!
      !! Give a work array (NDIM, n), and optionally a second one (n), reallocating only if its size is not that
      implicit none
      real(DP), dimension(:,:), allocatable, intent(inout)           :: a    !! The array (NDIM, n)
      integer(I4B),                          intent(in)              :: n    !! Its number of columns
      real(DP), dimension(:),   allocatable, intent(inout), optional :: gsrc !! The array (n)

      if (allocated(a)) then
         if (size(a, 2) /= n) deallocate(a)
      end if
      if (.not. allocated(a)) allocate(a(NDIM, n))
      if (.not. present(gsrc)) return
      if (allocated(gsrc)) then
         if (size(gsrc) /= n) deallocate(gsrc)
      end if
      if (.not. allocated(gsrc)) allocate(gsrc(n))
   end subroutine work_size


   module subroutine swiftest_figure_deform(self, param)
      !! author: David A. Minton
      !!
      !! Deform the figures of the massive bodies that respond to their spin and the tides to the present time (#291).
      !! Each one's inertia tensor is I = F + (k_e / k_f) E + sum of X_i in its body frame: F is frozen, E is the equilibrium
      !! response to the body's spin and to the tides of the other bodies (equilibrium_tensor), and the elastic part
      !! (k_e / k_f) E follows it at once, while each relaxation mode X_i relaxes to (k_i / k_f) E over its time tau_i,
      !! with k_f = k_e + sum of k_i. That is the Love number k(s) = k_e + sum of k_i / (1 + s tau_i) of any linear
      !! viscoelastic body without deformation inertia, written for the whole tensor (respond): a layered Maxwell interior
      !! has this form exactly (Gevorgyan, Matsuyama & Ragazzo 2023, MNRAS 523, 1822), the general rheologies of Ragazzo &
      !! Ruiz (2017, CeMDA 128, 19) reduce to it, and one mode is the Maxwell body of Correia, Boue, Laskar & Rodriguez
      !! (2014, A&A 571, A50), with tau_e / tau = k_e / k_f. The modes relax toward the equilibrium of the spin the body
      !! has with its new figure, in the middle of the kicks at the end of the step (respond_at_spin). The deformation
      !! happens at a fixed attitude and spin angular momentum, so it keeps the total angular momentum, while the energy
      !! it takes from the spin and the orbits is the work done on the body's interior, booked to the tides
      !! (work_on_figure). The central body's figure deforms where its field acts (swiftest_figure_deform_cb).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B)                          :: i, k, id_tides, nh
      real(DP), dimension(3,3)              :: eq, eq0, a, tensor, tensor0, eout
      real(DP), dimension(NDIM)             :: L, w0, w1, wb
      real(DP)                              :: dE, work

      if (.not. param%lfigure_response) return
      if (.not. allocated(self%figures)) return
      ! An integrator that integrates the response with the orbits deforms the figures itself (swiftest_rotation_ode_put)
      if (self%lrotation_in_orbits) return
      id_tides = 0
      if (param%lenergy) then
         if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
         id_tides = self%ledger_id_tides
      end if
      call figure_perturbers(self, self%t, work_rpert)

      associate(pl => self%pl)
         do i = 1, pl%nbody
            if ((pl%status(i) /= ACTIVE) .or. pl%ldiscard(i)) cycle
            k = self%figure_index(pl%id(i))
            if (k == 0) cycle
            associate(fig => self%figures(k))
               if (.not. fig%lresponse) cycle
               if (fig%t_response == self%t) cycle
               eq0 = fig%equilibrium
               ! The spin angular momentum of the mantle per M R^2 (the whole body unless it has a fluid core, which keeps
               ! its own)
               a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
               w0(:) = pl%rot(:, i)
               w0(:) = matmul(w0, a) * DEG2RAD
               w0(:) = (pl%Ip(:, i) - fig%core_inertia) * w0(:)
               L(:) = matmul(a, w0)
               eq = swiftest_figure_equilibrium(self, i, work_rpert, lspin=.false.)
               a = rigid_body_quat_to_matrix(pl%attitude(:, i))
               call respond_at_spin(fig, eq, self%t, L, a, fig%core_inertia, pl%radius(i)**3 / (3 * pl%Gmass(i)), wb, &
                                    tensor0, tensor, work)
               eq = fig%equilibrium

               ! The new tensor at the same attitude and spin angular momentum of the mantle
               call rigid_body_principal_axes(tensor, pl%Ip(:, i), fig%principal)
               a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
               w1(:) = matmul(L, a)
               w1(:) = w1(:) / (pl%Ip(:, i) - fig%core_inertia)
               pl%rot(:, i) = matmul(a, w1) * RAD2DEG

               if (id_tides > 0) then
                  ! The work done on it. Its potential in the field of the external perturbers is not part of the
                  ! energy (swiftest_ext_pert_potential), so their share of its equilibrium, the last of its raisers
                  ! (figure_raisers, as swiftest_figure_equilibrium left them), is taken out
                  nh = size(work_gsrc) - size(work_rpert, 2)
                  if (nh < size(work_gsrc)) then
                     eout = equilibrium_tensor(rigid_body_quat_to_matrix(pl%attitude(:, i)), [0.0_DP, 0.0_DP, 0.0_DP], &
                                               pl%Gmass(i), pl%radius(i), fig%k2_fluid, work_d(:, nh + 1:), &
                                               work_gsrc(nh + 1:))
                     dE = work_on_figure(pl%Gmass(i), pl%mass(i), pl%radius(i), fig%k2_fluid, fig%k2_elastic, eq0, eq, &
                                         work, eout, tensor - tensor0)
                  else
                     dE = work_on_figure(pl%Gmass(i), pl%mass(i), pl%radius(i), fig%k2_fluid, fig%k2_elastic, eq0, eq, &
                                         work)
                  end if
                  call self%book_ledger(id_tides, dE=dE)
               end if
            end associate
         end do
      end associate

      return
   end subroutine swiftest_figure_deform


   module subroutine swiftest_figure_deform_cb(self, t)
      !! author: David A. Minton
      !!
      !! Deform the figure of a central body that responds to its spin and the tides to time t (#291), as
      !! swiftest_figure_deform does for the massive bodies. Its field acts within the orbital step of each integrator, so
      !! it deforms where the field's accelerations are found: at the end of a step that is before the kick that ends it,
      !! so each kick sees the figure of the state at its time, without a lag. It first rotates freely to t with the
      !! figure it had, then takes the new one at that attitude and spin angular momentum (respond_at_spin), and its
      !! degree-2 terms follow the new tensor. The work done on its interior is booked to the tides (work_on_figure).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self !! Swiftest nbody system object
      real(DP),                     intent(in)    :: t    !! Time of the accelerations
      ! Internals
      real(DP), dimension(3,3)  :: eq, eq0, tensor, tensor0, ab
      real(DP), dimension(NDIM) :: wdrift, wb
      real(DP)                  :: work, h
      logical                   :: lturn

      if (self%figure_cb == 0) return
      if (self%lrotation_in_orbits) return
      associate(cb => self%cb, fig => self%figures(self%figure_cb))
         ! It deforms even when no time has passed since the last time: the democratic heliocentric integrators (HELIO,
         ! SyMBA) move the bodies by the central body's drift between the kick that ends a step and the kick that starts
         ! the next, at the same time, and the equilibrium must follow, or the figure would lag by a fraction of a step.
         ! With no time passed, the relaxing part stays as it was, and only the elastic part follows.
         call cb%drift_attitude(t)
         ! The angular velocity it drifted with to now, in the drift frame of the figure it had (see below)
         lturn = cb%ldrift
         if (lturn) wdrift(:) = swiftest_obl_cb_drift_rot(cb)
         h = t - fig%t_response
         eq0 = fig%equilibrium
         call figure_perturbers(self, t, work_rpert)
         ab = rigid_body_quat_to_matrix(cb%attitude)
         if (h /= 0.0_DP) then
            eq = swiftest_figure_equilibrium(self, 0, work_rpert, lspin=.false.)
            call respond_at_spin(fig, eq, t, swiftest_obl_cb_mantle_momentum(cb), ab, cb%core_inertia, &
                                 cb%radius**3 / (3 * cb%Gmass), wb, tensor0, tensor, work)
            eq = fig%equilibrium
         else
            eq = swiftest_figure_equilibrium(self, 0, work_rpert)
            wb(:) = matmul(cb%rot, ab) * DEG2RAD
            call respond(fig, eq, t, wb, cb%radius**3 / (3 * cb%Gmass), tensor0, tensor, work)
         end if
         call rigid_body_principal_axes(tensor, cb%Ip, cb%principal)
         call cb_take_drift_frame(cb, fig, self%lrotation_in_orbits)
         call set_degree_two(cb%c_lm, rigid_body_inertia_stokes(tensor))
         call swiftest_obl_set_cb_rot(cb)

         if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
         ! The work done on it, all of whose tides are part of the energy, the external perturbers' too
         ! (swiftest_ext_pert_potential)
         if (self%ledger_id_tides > 0) call self%book_ledger(self%ledger_id_tides, &
            dE=work_on_figure(cb%Gmass, cb%mass, cb%radius, fig%k2_fluid, fig%k2_elastic, eq0, eq, work))

         ! The drift since the last deformation took the angular velocity of the figure it had then all along. The
         ! trapezoidal rule takes the mean of that at its two ends, so the body turns by half the change of that angular
         ! velocity here, which the new drift frame makes, times the time since (swiftest_obl_cb_drift_rot). The kicks at
         ! either end of a drift turn it by the rest of its angular velocity, which its drift leaves out
         ! (swiftest_obl_kick_cb_spin).
         if (lturn .and. cb%ldrift .and. (h /= 0.0_DP)) then
            call swiftest_obl_cb_turn(cb, swiftest_obl_cb_drift_rot(cb) - wdrift(:), 0.5_DP * h)
         end if
         ! At the end of a step, the turn that its drift leaves out, at the tides now, for as long as the kick that started
         ! the step turned it, before its field for the kick that ends the step is found (swiftest_obl_kick_cb_spin)
         if ((cb%turn_dt /= 0.0_DP) .and. (h /= 0.0_DP)) then
            if (cb%ldrift) call swiftest_obl_cb_turn(cb, swiftest_obl_cb_instant_rot(cb), cb%turn_dt)
            cb%turn_dt = 0.0_DP
         end if
      end associate

      return
   end subroutine swiftest_figure_deform_cb


   subroutine respond(fig, eq, t, wb, gr3, tensor0, tensor, work, lset)
      !! author: David A. Minton
      !!
      !! Advance the response of a figure to time t, where its equilibrium is eq, and give the work W = int E : dX done on
      !! its relaxation modes since the last deformation (work_on_figure). Each mode X_i is advanced exactly over that time:
      !! a mode that slips by friction follows its share of eq as far as its yield lets it (play), and a mode that relaxes
      !! does so toward a target that varies linearly between its values then and now (relax), with the work by the
      !! trapezoidal rule. When the body turns by more than SPIN_RESOLVED radians in that time, the target of a relaxing
      !! mode varies linearly in the frame that keeps the body's spin axis and does not turn with it, and the mode is
      !! advanced exactly for a body that spins uniformly (relax_spinning), so the step need not resolve the spin of a
      !! fast rotator such as the young Earth. Gives the inertia tensor before and after, per M R^2 in the body frame.
      implicit none
      type(swiftest_figure),     intent(inout) :: fig     !! The figure
      real(DP), dimension(3,3),  intent(in)    :: eq      !! Its equilibrium response at t
      real(DP),                  intent(in)    :: t       !! Time now
      real(DP), dimension(NDIM), intent(in)    :: wb      !! Its angular velocity in its body frame (rad / TU)
      real(DP),                  intent(in)    :: gr3     !! R^3 / (3 G M) of the body
      real(DP), dimension(3,3),  intent(out)   :: tensor0 !! The tensor before
      real(DP), dimension(3,3),  intent(out)   :: tensor  !! The tensor after
      real(DP),                  intent(out)   :: work    !! Work done on the relaxation modes, per M R^2 (E : X)
      logical,                   intent(in), optional :: lset !! work_modes holds this figure's coefficients over this
                                                              !! deformation already (response_tensor)
      real(DP), dimension(3,3) :: x0
      type(spinning_target)    :: target
      integer(I4B) :: i, j
      real(DP)     :: weight, h, spin, wk
      logical      :: lspinning, lready

      tensor0 = figure_tensor(fig, fig%equilibrium)
      h = t - fig%t_response
      lready = .false.
      if (present(lset)) lready = lset
      if (.not. lready) call relaxing_modes_set(work_modes, fig, h)
      spin = norm2(wb)
      lspinning = spin * abs(h) > SPIN_RESOLVED
      if (lspinning) then
         call relaxing_modes_spin(work_modes, spin)
         target = spinning_target_of(fig%equilibrium, eq, wb / spin, spin, h, work_modes%turn)
      end if
      work = 0.0_DP
      j = 0
      do i = 1, size(fig%mode_love)
         weight = fig%mode_love(i) / fig%k2_fluid
         x0 = fig%viscous(:, :, i)
         if (fig%mode_yield(i) > 0.0_DP) then
            fig%viscous(:, :, i) = play(x0, weight * eq, fig%mode_yield(i))
         else if (fig%mode_time(i) <= 0.0_DP) then
            fig%viscous(:, :, i) = weight * eq
         else
            j = j + 1
            if (lspinning) then
               call relax_spinning(x0, target, work_modes, j, fig%viscous(:, :, i), wk)
               work = work + wk
               cycle
            end if
            fig%viscous(:, :, i) = work_modes%decay(j) * x0 + work_modes%w0(j) * fig%equilibrium + work_modes%w1(j) * eq
         end if
         work = work + sum((fig%equilibrium + eq) * (fig%viscous(:, :, i) - x0)) / 2
      end do
      fig%equilibrium = eq
      fig%t_response = t
      fig%spin_eq(:) = wb(:)
      fig%lspin_eq = .true.
      call figure_drift_frame(fig, gr3)
      tensor = figure_tensor(fig, eq)
   end subroutine respond


   subroutine respond_at_spin(fig, etide, t, l, a, c, gr3, wb, tensor0, tensor, work)
      !! author: David A. Minton
      !!
      !! Advance the response of a figure to time t (respond) toward the equilibrium of the spin it has then with the figure
      !! it takes, not the one it had. The equilibrium E depends on the spin w = (I - c)^-1 L through its part w w - w^2 / 3,
      !! and the new tensor I on E, so the two are found together by iteration, as rot_ode_respond finds them when the
      !! response is integrated with the orbits. The passes take the tensor that respond would give in closed form
      !! (response_tensor), without advancing the modes, and the modes are advanced once, at the spin found. A figure whose
      !! modes follow the spin within a step changes its tilt to the spin by much of its tilt each step, and the spin of the
      !! figure it had then lags by as much: with it, the step was of first order. The spin is that in the middle of the
      !! kicks at t, those that end this step and start the next (kicks of the Lie-Poisson splitting at either end of a
      !! drift), which the equilibrium of the start of the next step takes: the kick that ends this step turns L by about
      !! half of what the two since the last relaxation did. The angular momentum of the mantle then is kept for the next
      !! step, and the equilibrium is set at that spin. The first pass takes the spin of that angular momentum with the
      !! figure the body had.
      implicit none
      ! Arguments
      type(swiftest_figure),     intent(inout) :: fig     !! The figure
      real(DP), dimension(3,3),  intent(in)    :: etide   !! Its equilibrium response to the tides alone at t, body frame
      real(DP),                  intent(in)    :: t       !! Time now
      real(DP), dimension(NDIM), intent(in)    :: l       !! Spin angular momentum of its mantle per M R^2 now, inertial frame
      real(DP), dimension(3,3),  intent(in)    :: a       !! Attitude matrix, body frame to inertial frame
      real(DP),                  intent(in)    :: c       !! Moment of inertia of its core per M R^2
      real(DP),                  intent(in)    :: gr3     !! R^3 / (3 G M) of the body
      real(DP), dimension(NDIM), intent(out)   :: wb      !! The spin found, body frame (rad / TU)
      real(DP), dimension(3,3),  intent(out)   :: tensor0 !! The tensor before
      real(DP), dimension(3,3),  intent(out)   :: tensor  !! The tensor after
      real(DP),                  intent(out)   :: work    !! Work done on the relaxation modes, per M R^2 (E : X)
      ! Internals
      real(DP), dimension(3,3)  :: eq0, eq
      real(DP), dimension(NDIM) :: lb, wnew, dw, dw0
      real(DP)                  :: ratio
      integer(I4B)              :: iter

      lb(:) = l(:)
      if (fig%ll_response) lb(:) = lb(:) + 0.5_DP * (l(:) - fig%l_response(:))
      fig%l_response(:) = l(:)
      fig%ll_response = .true.
      lb(:) = matmul(lb, a)
      eq0 = fig%equilibrium
      call relaxing_modes_set(work_modes, fig, t - fig%t_response)
      wb(:) = solve3(figure_tensor(fig, eq0) - c * identity3(), lb)
      dw0(:) = 0.0_DP
      do iter = 1, ROUNDOFF_MAXITER
         eq = etide + (fig%k2_fluid * gr3) * spin_part(wb)
         call response_tensor(fig, work_modes, eq0, eq, wb, tensor)
         wnew(:) = solve3(tensor - c * identity3(), lb)
         dw(:) = wnew(:) - wb(:)
         if (all(abs(dw(:)) <= ROUNDOFF_TOL * maxval(abs(wnew(:))))) exit
         ! Each pass shrinks the change by about the same ratio, so the next starts where that leads (Aitken)
         wb(:) = wnew(:)
         if (iter > 1) then
            ratio = dot_product(dw, dw0) / dot_product(dw0, dw0)
            if (abs(ratio) < 0.5_DP) wb(:) = wb(:) + ratio / (1 - ratio) * dw(:)
         end if
         dw0(:) = dw(:)
      end do
      call respond(fig, eq, t, wb, gr3, tensor0, tensor, work, lset=.true.)
   end subroutine respond_at_spin


   subroutine response_tensor(fig, modes, eq0, eq, wb, tensor)
      !! author: David A. Minton
      !!
      !! The inertia tensor that respond gives a figure toward the equilibrium eq at the spin wb, from its equilibrium eq0
      !! and its modes now, without advancing them. A mode that relaxes is linear in its state and its targets
      !! (relaxing_modes), so the sums of its coefficients over the modes take the targets once. A mode that slips by
      !! friction is moved (play).
      implicit none
      ! Arguments
      type(swiftest_figure),     intent(in)    :: fig    !! The figure
      type(relaxing_modes),      intent(inout) :: modes  !! The coefficients of its modes over the deformation
      real(DP), dimension(3,3),  intent(in)    :: eq0    !! Its equilibrium response at the start
      real(DP), dimension(3,3),  intent(in)    :: eq     !! Its equilibrium response at the end
      real(DP), dimension(NDIM), intent(in)    :: wb     !! Its angular velocity in its body frame (rad / TU)
      real(DP), dimension(3,3),  intent(out)   :: tensor !! Inertia tensor I, per M R^2, body frame
      ! Internals
      real(DP), dimension(3,3)  :: basis, gs0, gs1, xs
      complex(DP), dimension(2) :: first, last
      complex(DP)               :: sum1, sum2
      real(DP)                  :: spin
      integer(I4B)              :: i, m

      tensor = fig%frozen + (fig%k2_elastic / fig%k2_fluid) * eq + modes%decayed
      if (modes%lslip) then
         do i = 1, size(fig%mode_love)
            if (fig%mode_yield(i) > 0.0_DP) tensor = tensor + play(fig%viscous(:, :, i), &
                                                                   (fig%mode_love(i) / fig%k2_fluid) * eq, fig%mode_yield(i))
         end do
      end if
      spin = norm2(wb)
      if (spin * abs(modes%h) <= SPIN_RESOLVED) then
         tensor = tensor + modes%axial0 * eq0 + modes%axial1 * eq
         return
      end if
      call relaxing_modes_spin(modes, spin)
      do m = 1, 2
         sum1 = sum(modes%pull1(1:modes%n, m))
         sum2 = sum(modes%pull2(1:modes%n, m))
         first(m) = sum1 - sum2 / modes%h
         last(m) = modes%instant + sum2 / (modes%turn(m) * modes%h)
      end do
      basis = spin_basis(wb / spin)
      gs0 = matmul(transpose(basis), matmul(eq0, basis))
      gs1 = matmul(transpose(basis), matmul(eq, basis))
      xs = modes%axial0 * axial_part(gs0) + modes%axial1 * axial_part(gs1)
      do m = 1, 2
         call add_harmonic(xs, m, first(m) * harmonic(gs0, m) + last(m) * harmonic(gs1, m))
      end do
      tensor = tensor + matmul(basis, matmul(xs, transpose(basis)))
   end subroutine response_tensor


   subroutine relaxing_modes_set(modes, fig, h)
      !! author: David A. Minton
      !!
      !! The coefficients of the modes of a figure that do not depend on its spin, over a deformation of length h
      !! (relaxing_modes)
      implicit none
      type(relaxing_modes),  intent(inout) :: modes !! The coefficients
      type(swiftest_figure), intent(in)    :: fig   !! The figure
      real(DP),              intent(in)    :: h     !! Length of the deformation
      integer(I4B) :: i, j, nmode
      real(DP)     :: weight, gain, ramp

      nmode = size(fig%mode_love)
      if (allocated(modes%mode)) then
         if (size(modes%mode) < nmode) deallocate(modes%mode, modes%tau, modes%rate, modes%share, modes%decay, modes%w0, &
                                                  modes%w1, modes%ik, modes%pull1, modes%pull2)
      end if
      if (.not. allocated(modes%mode)) allocate(modes%mode(nmode), modes%tau(nmode), modes%rate(nmode), modes%share(nmode), &
                                                modes%decay(nmode), modes%w0(nmode), modes%w1(nmode), &
                                                modes%ik(nmode, 2), modes%pull1(nmode, 2), modes%pull2(nmode, 2))
      modes%h = h
      modes%spin = -1.0_DP
      modes%instant = 0.0_DP
      modes%decayed = 0.0_DP
      modes%lslip = .false.
      j = 0
      do i = 1, nmode
         weight = fig%mode_love(i) / fig%k2_fluid
         if (fig%mode_yield(i) > 0.0_DP) then
            modes%lslip = .true.
         else if (fig%mode_time(i) <= 0.0_DP) then
            modes%instant = modes%instant + weight
         else
            j = j + 1
            modes%mode(j) = i
            modes%tau(j) = fig%mode_time(i)
            modes%rate(j) = 1 / modes%tau(j)
            modes%share(j) = weight
            call relax_coefficients(h, modes%tau(j), modes%decay(j), gain, ramp)
            modes%w0(j) = weight * (gain - ramp)
            modes%w1(j) = weight * ramp
            modes%decayed = modes%decayed + modes%decay(j) * fig%viscous(:, :, i)
         end if
      end do
      modes%n = j
      modes%axial0 = sum(modes%w0(1:j))
      modes%axial1 = modes%instant + sum(modes%w1(1:j))
   end subroutine relaxing_modes_set


   pure subroutine relaxing_modes_spin(modes, spin)
      !! author: David A. Minton
      !!
      !! The coefficients of the modes of a figure in the parts m = 1 and 2 about its spin axis, at the spin rate spin
      !! (relaxing_modes), unless they are for that rate already: with nu = m spin and kappa = 1/tau - i nu, the integrals
      !! of spin_mode \( I_1 = (e^{-i\nu h} - e^{-h/\tau}) / \kappa \) and \( I_2 = (h e^{-i\nu h} - I_1) / \kappa \), and
      !! \( 1 / \kappa \), for all the modes at once
      implicit none
      type(relaxing_modes), intent(inout) :: modes !! The coefficients
      real(DP),             intent(in)    :: spin  !! Spin rate (rad / TU)
      complex(DP)  :: ik, i1, i2
      real(DP)     :: nu
      integer(I4B) :: j, m

      if (spin == modes%spin) return
      modes%spin = spin
      modes%turn(1) = exp(cmplx(0.0_DP, -spin * modes%h, kind=DP))
      modes%turn(2) = modes%turn(1)**2
      do m = 1, 2
         nu = m * spin
         !$omp simd private(ik, i1, i2)
         do j = 1, modes%n
            ! The reciprocal 1/kappa = conj(kappa)/|kappa|^2 in place of a complex division
            ik = cmplx(modes%rate(j), nu, kind=DP) / (modes%rate(j)**2 + nu**2)
            i1 = (modes%turn(m) - modes%decay(j)) * ik
            i2 = (modes%h * modes%turn(m) - i1) * ik
            modes%ik(j, m) = ik
            modes%pull1(j, m) = (modes%share(j) * modes%rate(j)) * i1
            modes%pull2(j, m) = (modes%share(j) * modes%rate(j)) * i2
         end do
      end do
   end subroutine relaxing_modes_spin


   pure function spin_basis(s) result(p)
      !! author: David A. Minton
      !!
      !! An orthonormal basis whose third vector is the unit vector s, as the columns of p
      implicit none
      real(DP), dimension(NDIM), intent(in) :: s !! Unit vector
      real(DP), dimension(3,3)              :: p !! Orthonormal basis, its third column s
      real(DP), dimension(NDIM) :: e

      e = 0.0_DP
      e(minloc(abs(s), dim=1)) = 1.0_DP
      e = e - dot_product(e, s) * s
      p(:, 1) = e / norm2(e)
      p(:, 2) = s .cross. p(:, 1)
      p(:, 3) = s
   end function spin_basis


   pure function spinning_target_of(g0, g1, s, spin, h, turn) result(target)
      !! author: David A. Minton
      !!
      !! The target of the relaxation modes of a figure over a time h in which it spins uniformly at the rate spin about
      !! the unit vector s of its body frame (relax_spinning), from the equilibrium g0 at the start and g1 at the end. In a
      !! basis with s third, a symmetric tensor has parts of order m = 0, 1 and 2 about the spin axis: the real T11 + T22
      !! and T33, and the complex c1 = T13 + i T23 and c2 = (T11 - T22) / 2 + i T12, which a turn of the frame by an
      !! angle phi takes to c_m e^(-i m phi). The target varies linearly between g0 and g1 in the frame that keeps the
      !! spin axis but does not turn with the body, so in the body frame its part m is (a + b t) e^(-i m spin t).
      implicit none
      real(DP), dimension(3,3),  intent(in) :: g0, g1 !! Equilibrium at the start and the end, body frame
      real(DP), dimension(NDIM), intent(in) :: s      !! Spin axis, body frame
      real(DP),                  intent(in) :: spin   !! Spin rate (rad / TU)
      real(DP),                  intent(in) :: h      !! Time step
      complex(DP), dimension(2), intent(in) :: turn   !! e^(-i m spin h) for m = 1 and 2
      type(spinning_target)                 :: target !! Target of the relaxation modes over the step
      real(DP), dimension(3,3) :: gs0, gs1
      integer(I4B) :: m

      target%basis = spin_basis(s)
      gs0 = matmul(transpose(target%basis), matmul(g0, target%basis))
      gs1 = matmul(transpose(target%basis), matmul(g1, target%basis))
      target%axial0 = axial_part(gs0)
      target%axial1 = axial_part(gs1)
      do m = 1, 2
         target%nu(m) = m * spin
         target%turn(m) = turn(m)
         target%a(m) = harmonic(gs0, m)
         target%b(m) = (harmonic(gs1, m) / target%turn(m) - target%a(m)) / h
      end do
   end function spinning_target_of


   pure function axial_part(t) result(a)
      !! author: David A. Minton
      !!
      !! The part m = 0 about the third basis vector of a symmetric tensor written in that basis (spinning_target_of)
      implicit none
      real(DP), dimension(3,3), intent(in) :: t !! Symmetric tensor in the basis
      real(DP), dimension(3,3)             :: a !! Its part m = 0: diag((t11 + t22) / 2, (t11 + t22) / 2, t33)

      a = 0.0_DP
      a(1, 1) = (t(1, 1) + t(2, 2)) / 2
      a(2, 2) = a(1, 1)
      a(3, 3) = t(3, 3)
   end function axial_part


   pure complex(DP) function harmonic(t, m) result(c)
      !! author: David A. Minton
      !!
      !! The part m (1 or 2) about the third basis vector of a symmetric tensor written in that basis (spinning_target_of)
      implicit none
      real(DP), dimension(3,3), intent(in) :: t !! Symmetric tensor in the basis
      integer(I4B),             intent(in) :: m !! Order m about the third basis vector, 1 or 2

      if (m == 1) then
         c = cmplx(t(1, 3), t(2, 3), kind=DP)
      else
         c = cmplx((t(1, 1) - t(2, 2)) / 2, t(1, 2), kind=DP)
      end if
   end function harmonic


   pure subroutine add_harmonic(t, m, c)
      !! author: David A. Minton
      !!
      !! Add to a symmetric tensor written in a basis the part m (1 or 2) about the third basis vector whose complex
      !! amplitude is c (harmonic)
      implicit none
      real(DP), dimension(3,3), intent(inout) :: t !! Symmetric tensor in the basis
      integer(I4B),             intent(in)    :: m !! Order m about the third basis vector, 1 or 2
      complex(DP),              intent(in)    :: c !! Its complex amplitude

      if (m == 1) then
         t(1, 3) = t(1, 3) + real(c, kind=DP)
         t(2, 3) = t(2, 3) + aimag(c)
         t(3, 1) = t(1, 3)
         t(3, 2) = t(2, 3)
      else
         t(1, 1) = t(1, 1) + real(c, kind=DP)
         t(2, 2) = t(2, 2) - real(c, kind=DP)
         t(1, 2) = t(1, 2) + aimag(c)
         t(2, 1) = t(1, 2)
      end if
   end subroutine add_harmonic


   pure subroutine relax_spinning(x, target, modes, j, x1, work)
      !! author: David A. Minton
      !!
      !! Relax the mode j of the coefficients modes (relaxing_modes), dX/dt = (w G(t) - X) / tau in the body frame, toward
      !! the target of a figure that spins uniformly over the deformation (spinning_target_of), and give the work
      !! int G : dX. The part m = 0 relaxes as in relax, with the work by the trapezoidal rule, and each of the parts 1
      !! and 2 exactly (spin_mode). The work is G : X = (1/2)(G11 + G22)(X11 + X22) + G33 X33 + 2 Re(sum of
      !! c_m(G) conj(c_m(X))).
      implicit none
      real(DP), dimension(3,3), intent(in)  :: x         !! The mode at the start, body frame
      type(spinning_target),    intent(in)  :: target    !! The target
      type(relaxing_modes),     intent(in)  :: modes     !! The coefficients of the modes, at the spin of the target
      integer(I4B),             intent(in)  :: j         !! The mode among them
      real(DP), dimension(3,3), intent(out) :: x1        !! The mode at the end, body frame
      real(DP),                 intent(out) :: work      !! The work int G : dX
      real(DP), dimension(3,3) :: xs, x0m
      complex(DP) :: y1, wk
      integer(I4B) :: m

      xs = matmul(transpose(target%basis), matmul(x, target%basis))
      x0m = axial_part(xs)
      x1 = modes%decay(j) * x0m + modes%w0(j) * target%axial0 + modes%w1(j) * target%axial1
      work = sum((target%axial0 + target%axial1) * (x1 - x0m)) / 2
      do m = 1, 2
         call spin_mode(harmonic(xs, m), target%a(m), target%b(m), modes, j, m, y1, wk)
         work = work + 2 * real(wk, kind=DP)
         call add_harmonic(x1, m, y1)
      end do
      x1 = matmul(target%basis, matmul(x1, transpose(target%basis)))
   end subroutine relax_spinning


   pure subroutine spin_mode(y0, a, b, modes, j, m, y1, work)
      !! author: David A. Minton
      !!
      !! The exact solution at time h of dy/dt = (w g(t) - y) / tau, with g(t) = (a + b t) e^(-i nu t), and the work
      !! int g conj(dy/dt) dt. With kappa = 1/tau - i nu, the solution is
      !! \( y(h) = e^{-h/\tau} y_0 + \frac{w}{\tau}\left[a I_1 + b I_2\right] \), where
      !! \( I_1 = (e^{-i\nu h} - e^{-h/\tau}) / \kappa \) and \( I_2 = (h e^{-i\nu h} - I_1) / \kappa \). For the work,
      !! y = alpha e^(-t/tau) + (p + q t) e^(-i nu t), with q = w b / (tau kappa), p = (w a / tau - q) / kappa and
      !! alpha = y0 - p, so that the exponentials cancel in all but one term, integrated with mu = 1/tau + i nu. The
      !! caller takes nu h above the turn where the target is linear in the body frame, so that kappa h is not small.
      !! The coefficients w I_1 / tau, w I_2 / tau and 1 / kappa are those of the mode j and the part m in modes
      !! (relaxing_modes_spin).
      implicit none
      complex(DP),          intent(in)  :: y0, a, b !! The state at the start, and the target's value and rate there
      type(relaxing_modes), intent(in)  :: modes    !! The coefficients of the modes
      integer(I4B),         intent(in)  :: j, m     !! The mode among them, and the part m about the spin axis
      complex(DP),          intent(out) :: y1       !! The state at the end
      complex(DP),          intent(out) :: work     !! int g conj(dy/dt) dt
      complex(DP), parameter :: I = (0.0_DP, 1.0_DP)
      complex(DP) :: mu, ik, imu, p, q, alpha, z, m0, m1, c0, c1, ez, turn
      real(DP)    :: wt, nu, h, tau, decay

      tau = modes%tau(j)
      decay = modes%decay(j)
      h = modes%h
      nu = m * modes%spin
      turn = modes%turn(m)
      wt = modes%share(j) * modes%rate(j)
      ik = modes%ik(j, m)
      ! Multiplications by the reciprocal 1/mu = kappa/|kappa|^2 in place of a complex division
      mu = cmplx(modes%rate(j), nu, kind=DP)
      imu = conjg(ik)
      y1 = decay * y0 + a * modes%pull1(j, m) + b * modes%pull2(j, m)

      q = wt * b * ik
      p = (wt * a - q) * ik
      alpha = y0 - p
      z = mu * h
      if (abs(z) < 1e-3_DP) then
         m0 = h * (1 - z / 2 * (1 - z / 3 * (1 - z / 4)))
         m1 = h**2 * (0.5_DP - z / 3 + z**2 / 8 - z**3 / 30)
      else
         ez = decay * turn  ! e^(-z)
         m0 = (1 - ez) * imu
         m1 = (1 - ez * (1 + z)) * imu**2
      end if
      c0 = conjg(q) + I * nu * conjg(p)
      c1 = I * nu * conjg(q)
      work = -conjg(alpha) / tau * (a * m0 + b * m1) + a * c0 * h + (a * c1 + b * c0) * h**2 / 2 + b * c1 * h**3 / 3
   end subroutine spin_mode


   pure function figure_tensor(fig, eq) result(tensor)
      !! author: David A. Minton
      !!
      !! The inertia tensor of a figure that responds, I = F + (k_e / k_f) E + sum of X_i, per M R^2 in the body frame
      implicit none
      type(swiftest_figure),    intent(in) :: fig    !! The figure
      real(DP), dimension(3,3), intent(in) :: eq     !! Its equilibrium response E
      real(DP), dimension(3,3)             :: tensor !! Inertia tensor I, per M R^2, body frame

      tensor = fig%frozen + sum(fig%viscous, dim=3) + (fig%k2_elastic / fig%k2_fluid) * eq
   end function figure_tensor


   pure function work_on_figure(gm, mass, radius, k2_fluid, k2_elastic, eq0, eq, work, eout, dtensor) result(dE)
      !! author: David A. Minton
      !!
      !! The change of the energy by the deformation of a figure since its last one, booked to the tides: the work
      !! -C int E : dI, with dH/dI = -C E, C = 3 G M M / (2 k_f R) per M R^2, for a change that keeps the trace. With
      !! I = F + (k_e / k_f) E + sum of X_i, int E : dI = (k_e / k_f) (E : E - E0 : E0) / 2 + W, where W = int E : dX is
      !! the work on the relaxation modes that respond gives by the trapezoidal rule, so this is the trapezoidal rule for
      !! the whole tensor, second order in the time between deformations as the orbits are. The change of the energy at
      !! the state now, from the tensor before to the one after, is not it: that takes E at the end of the interval, and
      !! its spin part is not linear in I, so it is wrong at first order. When a part eout of E is raised by bodies whose
      !! potential in the figure's field is not part of the energy, they do the work of their share, which is taken out
      !! with eout at the end of the interval and the change dtensor of the tensor.
      implicit none
      real(DP),                 intent(in)           :: gm, mass, radius     !! G M, M and R of the body
      real(DP),                 intent(in)           :: k2_fluid, k2_elastic !! Its k_f and k_e
      real(DP), dimension(3,3), intent(in)           :: eq0, eq              !! Equilibrium at the last deformation and now
      real(DP),                 intent(in)           :: work                 !! Work on the relaxation modes, int E : dX
      real(DP), dimension(3,3), intent(in), optional :: eout                 !! The part of eq outside the energy
      real(DP), dimension(3,3), intent(in), optional :: dtensor              !! Change of the tensor, per M R^2
      real(DP)                                       :: dE                   !! Change of the energy booked to the tides
      real(DP) :: w

      w = (k2_elastic / k2_fluid) * (sum(eq * eq) - sum(eq0 * eq0)) / 2 + work
      if (present(eout) .and. present(dtensor)) w = w - sum(eout * dtensor)
      dE = -3 * gm * mass / (2 * k2_fluid * radius) * w
   end function work_on_figure


   function swiftest_figure_equilibrium(self, b, rpert, lspin) result(eq)
      !! author: David A. Minton
      !!
      !! The equilibrium response of the figure of body b (0: the central body) to its spin and to the tides of the bodies
      !! that raise them (equilibrium_tensor, figure_raisers), at the time of its attitude, or to the tides alone
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)           :: self  !! Swiftest nbody system object
      integer(I4B),                 intent(in)           :: b     !! Index of the massive body, 0 for the central body
      real(DP), dimension(:,:),     intent(in)           :: rpert !! Positions of the external perturbers relative to the central body
      logical,                      intent(in), optional :: lspin !! The response to its spin is included (default true)
      ! Result
      real(DP), dimension(NDIM, NDIM)                    :: eq    !! Equilibrium response E, per M R^2, body frame
      ! Internals
      real(DP), dimension(NDIM) :: w
      real(DP)                  :: spin

      spin = 1.0_DP
      if (present(lspin)) then
         if (.not. lspin) spin = 0.0_DP
      end if
      call figure_raisers(self, b, rpert, work_d, work_gsrc)
      associate(cb => self%cb, pl => self%pl)
         if (b == 0) then
            w(:) = spin * cb%rot(:) * DEG2RAD
            eq = equilibrium_tensor(rigid_body_quat_to_matrix(cb%attitude), w, cb%Gmass, cb%radius, &
                                    self%figures(self%figure_cb)%k2_fluid, work_d, work_gsrc)
         else
            w(:) = spin * pl%rot(:, b) * DEG2RAD
            eq = equilibrium_tensor(rigid_body_quat_to_matrix(pl%attitude(:, b)), w, pl%Gmass(b), pl%radius(b), &
                                    self%figures(self%figure_index(pl%id(b)))%k2_fluid, work_d, work_gsrc)
         end if
      end associate
   end function swiftest_figure_equilibrium


   subroutine figure_raisers(self, b, rpert, d, gsrc, vpert, v)
      !! author: David A. Minton
      !!
      !! The bodies that raise tides on body b (0: the central body): the central body, the massive bodies other than b and
      !! the external perturbers, in that order, with their positions relative to it and their G m, and their velocities
      !! if those of the perturbers are given
      implicit none
      ! Arguments
      class(swiftest_nbody_system),                    intent(in)    :: self  !! Swiftest nbody system object
      integer(I4B),                                    intent(in)    :: b     !! Index of the body, 0 for the central body
      real(DP), dimension(:,:),                        intent(in)    :: rpert
         !! Positions of the external perturbers, central body frame
      real(DP), dimension(:,:), allocatable,           intent(inout) :: d     !! Positions of the raisers relative to body b
      real(DP), dimension(:),   allocatable,           intent(inout) :: gsrc  !! Their G m
      real(DP), dimension(:,:),              optional, intent(in)    :: vpert
         !! Velocities of the external perturbers, central body frame
      real(DP), dimension(:,:), allocatable, optional, intent(inout) :: v     !! Velocities of the raisers relative to body b
      ! Internals
      real(DP), dimension(NDIM) :: r0, v0
      integer(I4B)              :: j, k, n

      associate(pl => self%pl)
         r0(:) = 0.0_DP
         v0(:) = 0.0_DP
         n = count(pl%lmask(1:pl%nbody)) + size(rpert, 2)
         if (b > 0) then
            r0(:) = pl%rh(:, b)
            v0(:) = pl%vh(:, b)
            n = n + 1 - merge(1, 0, pl%lmask(b))
         end if
         call work_size(d, n, gsrc)
         if (present(v)) call work_size(v, n)
         n = 0
         if (b > 0) then
            n = 1
            d(:, 1) = -r0(:)
            gsrc(1) = self%cb%Gmass
            if (present(v)) v(:, 1) = -v0(:)
         end if
         do j = 1, pl%nbody
            if ((j == b) .or. (.not. pl%lmask(j))) cycle
            n = n + 1
            d(:, n) = pl%rh(:, j) - r0(:)
            gsrc(n) = pl%Gmass(j)
            if (present(v)) v(:, n) = pl%vh(:, j) - v0(:)
         end do
         do k = 1, size(rpert, 2)
            n = n + 1
            d(:, n) = rpert(:, k) - r0(:)
            gsrc(n) = self%ext_pert%Gmass(k)
            if (present(v)) v(:, n) = vpert(:, k) - v0(:)
         end do
      end associate
   end subroutine figure_raisers


   subroutine perturber_velocities(self, t, vpert)
      !! author: David A. Minton
      !!
      !! The velocities of the external perturbers relative to the central body at time t (none without them), as
      !! swiftest_ext_pert_positions_cb gives their positions
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      real(DP),                     intent(in) :: t    !! Time
      real(DP), dimension(:,:), allocatable, intent(inout) :: vpert !! The velocities, reallocated if their number changed
      real(DP), dimension(NDIM) :: offset
      integer(I4B) :: k

      k = 0
      if (allocated(self%ext_pert)) k = self%ext_pert%npert
      call work_size(vpert, k)
      if (k == 0) return
      call swiftest_ext_pert_velocity(self%ext_pert, t, vpert)
      associate(pl => self%pl, npl => self%pl%nbody)
         offset(:) = matmul(pl%vh(:, 1:npl), pl%Gmass(1:npl)) / (self%cb%Gmass + sum(pl%Gmass(1:npl)))
      end associate
      do k = 1, self%ext_pert%npert
         vpert(:, k) = vpert(:, k) + offset(:)
      end do
   end subroutine perturber_velocities


   pure function equilibrium_tensor(a, w, gm, radius, k2_fluid, d, gsrc) result(eq)
      !! author: David A. Minton
      !!
      !! The equilibrium response of a figure, per M R^2 in its body frame: the tensor whose degree-2 field is k_f times
      !! the degree-2 part of the potential that deforms the body, the centrifugal potential of its spin and the tidal
      !! potentials of the other bodies,
      !! \( E = k_f R^3 \left[ \frac{\omega\omega - \omega^2 / 3}{3 G M} - \sum_j \frac{m_j}{M}
      !! \frac{\hat d_j \hat d_j - 1/3}{d_j^3} \right] \). Its spin alone gives the fluid flattening
      !! \( J_2 = k_f \omega^2 R^3 / (3 G M) \), and a body j alone the tidal \( C_{22} = k_f m_j R^3 / (4 M d_j^3) \)
      !! with the long axis toward it (Correia et al. 2014, Eqs. 20-22).
      implicit none
      real(DP), dimension(3,3), intent(in) :: a        !! Attitude matrix, body frame to inertial frame
      real(DP), dimension(NDIM), intent(in) :: w       !! Angular velocity in the inertial frame (rad / TU)
      real(DP),                 intent(in) :: gm       !! G M of the body
      real(DP),                 intent(in) :: radius   !! Radius of the body
      real(DP),                 intent(in) :: k2_fluid !! Fluid Love number k_f
      real(DP), dimension(:,:), intent(in) :: d        !! Positions of the other bodies relative to it, inertial frame
      real(DP), dimension(:),   intent(in) :: gsrc     !! Their G m
      real(DP), dimension(NDIM, NDIM)      :: eq       !! Equilibrium response E, per M R^2, body frame
      real(DP), dimension(NDIM) :: dj
      integer(I4B)              :: j

      eq = spin_part(matmul(w, a)) / (3 * gm)
      do j = 1, size(gsrc)
         ! A fixed-size copy, which matmul takes inline
         dj(:) = d(:, j)
         dj(:) = matmul(dj, a)
         eq = eq - tide_part(dj, gsrc(j) / gm)
      end do
      eq = k2_fluid * radius**3 * eq

      return
   end function equilibrium_tensor


   pure function spin_part(w) result(t)
      !! author: David A. Minton
      !!
      !! The traceless tensor ww - w^2 / 3
      implicit none
      real(DP), dimension(NDIM), intent(in) :: w !! Vector w (an angular velocity, or a position)
      real(DP), dimension(NDIM, NDIM)       :: t !! Traceless tensor ww - w^2 / 3
      integer(I4B) :: m

      do m = 1, NDIM
         t(:, m) = w(:) * w(m)
      end do
      do m = 1, NDIM
         t(m, m) = t(m, m) - dot_product(w, w) / 3
      end do
   end function spin_part


   pure function tide_part(d, ratio) result(t)
      !! author: David A. Minton
      !!
      !! The traceless tensor (ratio / d^3) (d^ d^ - 1/3) of a body at d in the body frame
      implicit none
      real(DP), dimension(NDIM), intent(in) :: d     !! Position of the body in the body frame
      real(DP),                  intent(in) :: ratio !! Mass of the body over that of the figure
      real(DP), dimension(NDIM, NDIM)       :: t     !! Traceless tensor (ratio / d^3) (d^ d^ - 1/3)
      real(DP) :: d2

      d2 = dot_product(d, d)
      t = spin_part(d) * (ratio / (d2 * d2 * sqrt(d2)))
   end function tide_part


   function steady_modes(fig, a, w, gm, radius, d, v, gsrc) result(x)
      !! author: David A. Minton
      !!
      !! The relaxation modes X_i of a figure in the steady state of the motion it has now, from which its response starts:
      !! its spin is kept, and each body that raises a tide on it is on the Kepler orbit it has now (steady_tide). A mode
      !! that relaxes much faster than the tides change is in their equilibrium now, while a slow one holds their mean,
      !! which for the Moon is the mean tide of the Earth in its frame and not the tide of the moment, so the frozen part
      !! the start works out is its fossil figure (Keane & Matsuyama 2014, GRL 41, 6610; Matsuyama 2013, Icarus 222, 411).
      !! A mode that slips by friction holds the mean tide too, from which a tide that sweeps less than its yield does not
      !! move it.
      implicit none
      type(swiftest_figure),     intent(in) :: fig    !! The figure
      real(DP), dimension(3,3),  intent(in) :: a      !! Its attitude matrix, body frame to inertial frame
      real(DP), dimension(NDIM), intent(in) :: w      !! Its angular velocity in the inertial frame (rad / TU)
      real(DP),                  intent(in) :: gm     !! Its G M
      real(DP),                  intent(in) :: radius !! Its radius
      real(DP), dimension(:,:),  intent(in) :: d, v   !! Positions and velocities of the raisers relative to it
      real(DP), dimension(:),    intent(in) :: gsrc   !! Their G m
      real(DP), dimension(NDIM, NDIM, size(fig%mode_love)) :: x !! Relaxation modes X_i in the steady state, per M R^2, body frame
      real(DP), parameter :: FRICTION_MEMORY = 1e60_DP
         !! The relaxation time that stands for a mode that slips by friction, which starts at the mean tide, the middle of
         !! the range the tide sweeps
      real(DP), dimension(size(fig%mode_love)) :: tau
      integer(I4B) :: i, j

      do i = 1, size(fig%mode_love)
         x(:, :, i) = spin_part(matmul(w, a)) / (3 * gm)
      end do
      tau = merge(FRICTION_MEMORY, fig%mode_time, fig%mode_yield > 0.0_DP)
      do j = 1, size(gsrc)
         x = x - steady_tide(tau, a, w, gm + gsrc(j), d(:, j), v(:, j), gsrc(j) / gm)
      end do
      do i = 1, size(fig%mode_love)
         x(:, :, i) = fig%mode_love(i) * radius**3 * x(:, :, i)
      end do
   end function steady_modes


   function steady_tide(tau, a, w, mu, d0, v0, ratio) result(x)
      !! author: David A. Minton
      !!
      !! The tide (tide_part) of one body, filtered by a relaxation over each time tau_i, in the steady state of the motion
      !! now: the body is on the Kepler orbit it has now relative to the figure, which turns at a fixed rate about its spin
      !! axis. The relaxation (relax) runs over a history of the tide sampled back in time, so each mode holds what a
      !! long run would have given it. In a spin-orbit resonance p:q (1:1 or 3:2) the figure turns at exactly p/q of the
      !! mean motion with its present attitude, and the tide repeats every q orbits: a mode is then the fixed point of a
      !! relaxation over one such period. Otherwise the figure turns at its spin rate, and a mode starts long ago at the
      !! mean tide, ratio X0 / a^3 (1/2)(1/3 - h h) for an orbit of normal h, averaged about the spin axis s to
      !! ratio X0 / a^3 (1/2) P2(h.s)(1/3 - s s) with X0 = (1 - e^2)^(-3/2) (the Hansen coefficient X0^{-3,0}). A mode
      !! with no relaxation time, or the tide of a body not bound to the figure, is the tide now.
      implicit none
      real(DP), dimension(:),    intent(in) :: tau    !! Relaxation time of each mode
      real(DP), dimension(3,3),  intent(in) :: a      !! Attitude matrix of the figure, body frame to inertial frame
      real(DP), dimension(NDIM), intent(in) :: w      !! Its angular velocity in the inertial frame (rad / TU)
      real(DP),                  intent(in) :: mu     !! G (M + m) of the figure and the body
      real(DP), dimension(NDIM), intent(in) :: d0, v0 !! Position and velocity of the body relative to the figure
      real(DP),                  intent(in) :: ratio  !! Mass of the body over that of the figure
      real(DP), dimension(NDIM, NDIM, size(tau)) :: x !! Tide filtered by each relaxation time, in the steady state, body frame
      integer(I4B), parameter :: PER_TURN = 64      !! Samples per cycle of the fastest frequency of the tide
      integer(I4B), parameter :: MAX_STEP = 2**18   !! Most samples of a history
      real(DP),     parameter :: RESONANCE = 1e-2_DP !! Relative width of a spin-orbit resonance in spin rate
      real(DP),     parameter :: MEMORY = 30.0_DP    !! Length of a history, in relaxation times
      real(DP), dimension(2), parameter :: PQ_RATIO = [1.0_DP, 1.5_DP]
      integer(I4B), dimension(2), parameter :: PQ_ORBITS = [1, 2]
      real(DP), dimension(:,:,:), allocatable :: hist
      real(DP), dimension(NDIM, NDIM) :: mean, xm
      real(DP), dimension(NDIM) :: h, s, r, vel
      real(DP) :: energy, sma, nmot, ecc2, spin, rate, span, step, slow, gain, total
      integer(I4B) :: i, k, nstep, iflag
      logical :: lres

      tide_now: block
         energy = dot_product(v0, v0) / 2 - mu / norm2(d0)
         if ((energy < 0.0_DP) .and. any(tau(:) > 0.0_DP)) exit tide_now
         do i = 1, size(tau)
            x(:, :, i) = tide_part(matmul(d0, a), ratio)
         end do
         return
      end block tide_now

      sma = -mu / (2 * energy)
      nmot = sqrt(mu / sma**3)
      h = d0 .cross. v0
      ecc2 = max(1 - dot_product(h, h) / (mu * sma), 0.0_DP)
      h = h / norm2(h)
      spin = norm2(w)
      s = h
      if (spin > 0.0_DP) s = w / spin

      ! The rate at which the figure turns, and the span of the history
      lres = .false.
      rate = spin
      do k = 1, size(PQ_RATIO)
         if (abs(spin / nmot - PQ_RATIO(k)) < RESONANCE * PQ_RATIO(k)) then
            lres = .true.
            rate = PQ_RATIO(k) * nmot
            span = PQ_ORBITS(k) * TWOPI / nmot
            exit
         end if
      end do
      if (.not. lres) then
         ! The mean tide, and a history long enough to hold the memory of each mode or several cycles of the slowest
         ! frequency of the tide in the frame of the figure
         xm = spin_part(matmul(h, a))
         if (spin > 0.0_DP) xm = (3 * dot_product(h, s)**2 - 1) / 2 * spin_part(matmul(s, a))
         mean = -ratio / (2 * sma**3 * (1 - ecc2)**1.5_DP) * xm
         slow = max(nmot, VSMALL)
         if (spin > 0.0_DP) slow = min(slow, spin, max(abs(spin - nmot), VSMALL))
         span = min(MEMORY * maxval(tau), 10 * TWOPI / slow)
      end if
      nstep = min(max(ceiling(span * PER_TURN * (2 * abs(rate) + 3 * nmot) / TWOPI), 4 * PER_TURN), MAX_STEP)
      step = span / nstep

      ! The tide back in time, in the frame of the figure as it was then
      allocate(hist(NDIM, NDIM, 0:nstep))
      r = d0
      vel = v0
      hist(:, :, 0) = tide_part(matmul(d0, a), ratio)
      do k = 1, nstep
         call swiftest_drift_one(mu, r(1), r(2), r(3), vel(1), vel(2), vel(3), -step, iflag)
         if (iflag /= 0) then
            do i = 1, size(tau)
               x(:, :, i) = hist(:, :, 0)
            end do
            return
         end if
         hist(:, :, k) = tide_part(matmul(turn(r, s, rate * k * step), a), ratio)
      end do

      do i = 1, size(tau)
         if (tau(i) <= 0.0_DP) then
            x(:, :, i) = hist(:, :, 0)
            cycle
         end if
         if (lres) then
            ! The fixed point of a relaxation over one period: X = X_p / (1 - e^(-span / tau)), with X_p the relaxation
            ! from zero
            xm = 0.0_DP
            total = 0.0_DP
            gain = relax_gain(step / tau(i))
            do k = nstep, 1, -1
               xm = relax(xm, hist(:, :, k), hist(:, :, k - 1), step, tau(i))
               total = gain + (1 - gain) * total
            end do
            x(:, :, i) = xm / total
         else
            xm = mean
            do k = nstep, 1, -1
               xm = relax(xm, hist(:, :, k), hist(:, :, k - 1), step, tau(i))
            end do
            x(:, :, i) = xm
         end if
      end do
   end function steady_tide


   pure function turn(r, s, angle) result(rt)
      !! author: David A. Minton
      !!
      !! The vector r turned by an angle about the unit vector s (Rodrigues)
      implicit none
      real(DP), dimension(NDIM), intent(in) :: r, s  !! Vector and axis
      real(DP),                  intent(in) :: angle !! Angle (rad)
      real(DP), dimension(NDIM)             :: rt    !! Turned vector

      rt = r * cos(angle) + (s .cross. r) * sin(angle) + s * dot_product(s, r) * (1 - cos(angle))
   end function turn


   pure function swiftest_figure_degree_two(c_lm) result(c2)
      !! author: David A. Minton
      !!
      !! The unnormalized degree-2 coefficients C20, C21, S21, C22, S22 of a 4-pi normalized set
      implicit none
      real(DP), dimension(:,:,:), intent(in) :: c_lm !! Coefficients, (m+1, l+1, cosine/sine)
      real(DP), dimension(5)                 :: c2   !! C20, C21, S21, C22, S22, unnormalized

      c2(:) = 0.0_DP
      if (size(c_lm, 2) < 3) return
      c2(1) = sqrt(5.0_DP) * c_lm(1, 3, 1)
      c2(2) = sqrt(5.0_DP / 3) * c_lm(2, 3, 1)
      c2(3) = sqrt(5.0_DP / 3) * c_lm(2, 3, 2)
      c2(4) = sqrt(5.0_DP / 12) * c_lm(3, 3, 1)
      c2(5) = sqrt(5.0_DP / 12) * c_lm(3, 3, 2)
   end function swiftest_figure_degree_two


   pure subroutine set_degree_two(c_lm, c2)
      !! author: David A. Minton
      !!
      !! Set the degree-2 terms of a 4-pi normalized set (of degree 2 at least) to the unnormalized C20, C21, S21, C22, S22,
      !! the inverse of swiftest_figure_degree_two
      implicit none
      real(DP), dimension(:,:,:), intent(inout) :: c_lm !! Coefficients, (m+1, l+1, cosine/sine)
      real(DP), dimension(5),     intent(in)    :: c2   !! Unnormalized degree-2 coefficients

      c_lm(1, 3, 1) = c2(1) / sqrt(5.0_DP)
      c_lm(1, 3, 2) = 0.0_DP
      c_lm(2, 3, 1) = c2(2) / sqrt(5.0_DP / 3)
      c_lm(2, 3, 2) = c2(3) / sqrt(5.0_DP / 3)
      c_lm(3, 3, 1) = c2(4) / sqrt(5.0_DP / 12)
      c_lm(3, 3, 2) = c2(5) / sqrt(5.0_DP / 12)
   end subroutine set_degree_two


   pure function relax(x, y0, y1, h, tau) result(x1)
      !! author: David A. Minton
      !!
      !! The solution at time h of dx/dt = (y(t) - x) / tau with y varying linearly from y0 to y1:
      !! \( x(h) = e^{-h/\tau} x + (1 - e^{-h/\tau}) y_0 + \left[1 - \frac{\tau}{h}(1 - e^{-h/\tau})\right] (y_1 - y_0) \),
      !! exact for any h / tau. With tau zero it is y1.
      implicit none
      ! Arguments
      real(DP), dimension(NDIM, NDIM), intent(in) :: x, y0, y1 !! The state, and its target at the start and the end
      real(DP),                        intent(in) :: h, tau    !! Time step and relaxation time
      ! Result
      real(DP), dimension(NDIM, NDIM)             :: x1        !! State at time h
      ! Internals
      real(DP) :: decay, gain, ramp

      if (tau <= 0.0_DP) then
         x1 = y1
         return
      end if
      call relax_coefficients(h, tau, decay, gain, ramp)
      x1 = decay * x + gain * y0 + ramp * (y1 - y0)
   end function relax


   pure subroutine relax_coefficients(h, tau, decay, gain, ramp)
      !! author: David A. Minton
      !!
      !! The coefficients of relax, x(h) = decay x + gain y0 + ramp (y1 - y0), for a positive relaxation time
      implicit none
      real(DP), intent(in)  :: h, tau            !! Time step and relaxation time
      real(DP), intent(out) :: decay, gain, ramp !! e^(-h/tau), 1 - e^(-h/tau), and 1 - (tau/h)(1 - e^(-h/tau))
      real(DP) :: z

      z = h / tau
      gain = relax_gain(z)
      if (abs(z) < 1e-3_DP) then
         ramp = z / 2 * (1 - z / 3 * (1 - z / 4))
      else
         ramp = 1 - gain / z
      end if
      decay = 1 - gain
   end subroutine relax_coefficients


   pure function relax_gain(z) result(gain)
      !! author: David A. Minton
      !!
      !! The fraction 1 - e^(-z) of its target that a relaxing state takes in a time z tau (relax), without cancellation
      !! for small z
      implicit none
      real(DP), intent(in) :: z     !! Time over the relaxation time
      real(DP)             :: gain  !! 1 - e^(-z)

      if (abs(z) < 1e-3_DP) then
         gain = z * (1 - z / 2 * (1 - z / 3 * (1 - z / 4)))
      else
         gain = 1 - exp(-z)
      end if
   end function relax_gain


   pure function play(x, target, yield) result(x1)
      !! author: David A. Minton
      !!
      !! A mode that slips by friction (a Jenkins element: a spring in series with a Coulomb slider), moved toward its
      !! target: it holds while the target is within its yield of it, measured by the Frobenius norm, and otherwise slides
      !! to the edge of that ball, X = Y - y (Y - X) / |Y - X|. This is the play operator of a von Mises plasticity, which
      !! is exact for a target that moves along a straight line from where it was. The work it absorbs is y |dX| whatever
      !! the frequency, so a set of such modes with a spread of yields (an Iwan model) gives the amplitude-dependent and
      !! frequency-independent dissipation of granular friction (Nimmo & Matsuyama 2019, Icarus 321, 715).
      implicit none
      real(DP), dimension(NDIM, NDIM), intent(in) :: x      !! The mode
      real(DP), dimension(NDIM, NDIM), intent(in) :: target !! Its target
      real(DP),                        intent(in) :: yield  !! Its yield
      real(DP), dimension(NDIM, NDIM)             :: x1     !! The mode after the move
      real(DP) :: gap

      gap = norm2(target - x)
      if (gap > yield) then
         x1 = target - (yield / gap) * (target - x)
      else
         x1 = x
      end if
   end function play


   pure function play_rate(x0, target, tdot, yield) result(xdot)
      !! author: David A. Minton
      !!
      !! The rate of change of a mode that slips by friction, play(x0, target, yield), as its target changes at tdot
      implicit none
      real(DP), dimension(NDIM, NDIM), intent(in) :: x0     !! The mode where it started
      real(DP), dimension(NDIM, NDIM), intent(in) :: target !! Its target
      real(DP), dimension(NDIM, NDIM), intent(in) :: tdot   !! The rate of change of its target
      real(DP),                        intent(in) :: yield  !! Its yield
      real(DP), dimension(NDIM, NDIM)             :: xdot   !! Rate of change of the mode
      real(DP), dimension(NDIM, NDIM) :: gap
      real(DP) :: g

      gap = target - x0
      g = norm2(gap)
      if (g > yield) then
         xdot = tdot - (yield / g) * (tdot - (sum(gap * tdot) / g**2) * gap)
      else
         xdot = 0.0_DP
      end if
   end function play_rate


   module subroutine swiftest_figure_index_build(self)
      !! author: David A. Minton
      !!
      !! Index the figures by the ids of their bodies (swiftest_figure_index)
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self !! Swiftest nbody system object
      ! Internals
      integer(I4B) :: k, nid

      if (allocated(self%figure_of_id)) deallocate(self%figure_of_id)
      if (.not. allocated(self%figures)) return
      if (size(self%figures) == 0) return
      nid = maxval(self%figures(:)%id)
      if (self%pl%nbody > 0) nid = max(nid, maxval(self%pl%id(1:self%pl%nbody)))
      allocate(self%figure_of_id(max(nid, 1)))
      self%figure_of_id(:) = 0
      do k = 1, size(self%figures)
         if (self%figures(k)%id > 0) self%figure_of_id(self%figures(k)%id) = k
      end do

      return
   end subroutine swiftest_figure_index_build



   pure module function swiftest_figure_index(self, id) result(k)
      !! author: David A. Minton
      !!
      !! The index in self%figures of the field of the body with identifier id, zero if it has none
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: id   !! Identifier of a massive body
      ! Result
      integer(I4B)                             :: k    !! Index in self%figures, zero if none

      k = 0
      if (.not. allocated(self%figure_of_id)) return
      if ((id < 1) .or. (id > size(self%figure_of_id))) return
      k = self%figure_of_id(id)

      return
   end function swiftest_figure_index


   pure module function swiftest_figure_principal(self, id) result(pq)
      !! author: David A. Minton
      !!
      !! The quaternion of the principal frame in the body frame of the body with identifier id, zero if they are the same
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: id   !! Identifier of a massive body
      ! Result
      real(DP), dimension(4)                   :: pq   !! Quaternion of the principal frame in the body frame, zero if the same
      ! Internals
      integer(I4B) :: k

      pq(:) = 0.0_DP
      k = self%figure_index(id)
      if (k > 0) pq(:) = self%figures(k)%principal(:)

      return
   end function swiftest_figure_principal


   pure module subroutine swiftest_figure_frame(a, axis, phase)
      !! author: David A. Minton
      !!
      !! The pole and rotation phase of a body frame in the form the spherical harmonic routines take (shgrav_body_frame):
      !! the pole is the frame's third axis and the phase is the angle of its first axis from the node of its equator
      implicit none
      ! Arguments
      real(DP), dimension(NDIM, NDIM), intent(in)  :: a     !! Rotation matrix from the body frame to the inertial frame
      real(DP), dimension(NDIM),       intent(out) :: axis  !! Pole of the frame
      real(DP),                        intent(out) :: phase !! Rotation phase from the node of the equator (degrees)
      ! Internals
      real(DP), dimension(NDIM) :: node

      axis(:) = a(:, 3)
      node(:) = swiftest_drift_equator_node(axis)
      phase = modulo(atan2(dot_product(axis .cross. node, a(:, 1)), dot_product(node, a(:, 1))) * RAD2DEG, 360.0_DP)

      return
   end subroutine swiftest_figure_frame

end submodule s_swiftest_figure
