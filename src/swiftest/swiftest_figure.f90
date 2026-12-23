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
   ! Work arrays of swiftest_figure_kick_system (index 0 is the central body). They are kept between calls because gfortran
   ! puts automatic arrays on the heap.
   real(DP), dimension(:,:), allocatable, save :: figure_dv, figure_rel, figure_acc, figure_sh, figure_rel_tp, figure_acc_tp, &
                                                  figure_sh_tp
   logical,  dimension(:),   allocatable, save :: figure_mask
contains

   module subroutine swiftest_figure_kick_system(self, param, dt)
      !! author: David A. Minton
      !!
      !! Kick the orbits and the spins over dt by the gravity of the figures of the massive bodies with an attitude. Each such
      !! body i pulls on the central body, the other massive bodies and the test particles with the degree-2 field of its
      !! inertia tensor (rigid_body_figure_field), feels the reaction of the massive ones, and its spin takes their torque on
      !! the figure. The positions and the attitudes are fixed over the kick, so it conserves the momentum and the total
      !! angular momentum, orbital and spin, exactly: it is a kick of the Lie-Poisson splitting whose drift is the free
      !! rotation, and its potential (swiftest_figure_potential) is part of the energy. The external perturbers torque the
      !! figures too, but the figures do not pull them, so the changes of the spins they make are booked to them.
      !! The operator works on the heliocentric state that every integrator holds between steps.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt    !! Time over which the figures act
      ! Internals
      integer(I4B)                          :: i, j, k, npl, ntp, id_ext, ifig
      real(DP), dimension(3,3)              :: a, inertia
      real(DP), dimension(NDIM)             :: d, f, dL, dLext, w0, w1, w2, L1, L2, Im
      real(DP)                              :: gmr2, r2, mr2, ke1, ke2
      real(DP), dimension(:,:), allocatable :: rpert
      logical                               :: lany, ltp

      ! The figures that respond first deform to their state now. The kick that ends a step deforms them, and the one that
      ! starts the next finds them deformed already, so each figure is that of the state at the kicks, without a lag
      call swiftest_figure_deform(self, param)

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         if (npl == 0) return
         if (.not. allocated(pl%attitude)) return
         lany = .false.
         do i = 1, npl
            if (figure_acts(self, i)) then
               lany = .true.
               exit
            end if
         end do
         if (.not. lany) return

         id_ext = 0
         if (allocated(self%ext_pert)) then
            if (self%ext_pert%npert > 0) then
               allocate(rpert(NDIM, self%ext_pert%npert))
               call swiftest_ext_pert_positions_cb(self%ext_pert, self%t, cb%Gmass, npl, pl%Gmass, pl%rh, rpert)
               if (param%lenergy) then
                  if (self%ledger_id_ext_pert == 0) self%ledger_id_ext_pert = self%get_ledger_id("external_perturbers")
                  id_ext = self%ledger_id_ext_pert
               end if
            end if
         end if

         ntp = tp%nbody
         ltp = (ntp > 0) .and. (param%integrator /= INT_RMVS)
         if (allocated(figure_dv)) then
            if ((ubound(figure_dv, 2) < npl) .or. (size(figure_acc_tp, 2) < ntp)) &
               deallocate(figure_dv, figure_rel, figure_acc, figure_sh, figure_rel_tp, figure_acc_tp, figure_sh_tp, &
                          figure_mask)
         end if
         if (.not. allocated(figure_dv)) then
            allocate(figure_dv(NDIM, 0:2 * npl), figure_rel(NDIM, 0:2 * npl), figure_acc(NDIM, 0:2 * npl), &
                     figure_sh(NDIM, 0:2 * npl), figure_mask(0:2 * npl), figure_rel_tp(NDIM, 2 * ntp), &
                     figure_acc_tp(NDIM, 2 * ntp), figure_sh_tp(NDIM, 2 * ntp))
         end if
         figure_dv(:, 0:npl) = 0.0_DP
         figure_mask(0) = .true.
         do j = 1, npl
            figure_mask(j) = pulls(self, j)
         end do

         do i = 1, npl
            if (.not. figure_acts(self, i)) cycle
            ifig = self%figure_index(pl%id(i))
            if (ifig > 0) then
               a = rigid_body_principal_matrix(pl%attitude(:, i), self%figures(ifig)%principal)
            else
               a = rigid_body_quat_to_matrix(pl%attitude(:, i))
            end if
            inertia = rigid_body_inertia(a, pl%Ip(:, i))
            r2 = pl%radius(i)**2
            gmr2 = pl%Gmass(i) * r2

            ! The accelerations of the central body (at the origin), the other massive bodies and the test particles in the
            ! field of the figure. RMVS gives the test particles theirs in each of its substeps instead
            ! (swiftest_figure_acc_points), so that they feel the figure of a planet they pass close to.
            figure_rel(:, 0) = -pl%rh(:, i)
            do j = 1, npl
               figure_rel(:, j) = pl%rh(:, j) - pl%rh(:, i)
            end do
            figure_mask(i) = .false.
            call figure_field(self, i, inertia, pl%attitude(:, i), figure_rel(:, 0:npl), figure_mask(0:npl), &
                              figure_acc(:, 0:npl), figure_sh(:, 0:npl))
            if (ltp) then
               do j = 1, ntp
                  figure_rel_tp(:, j) = tp%rh(:, j) - pl%rh(:, i)
               end do
               call figure_field(self, i, inertia, pl%attitude(:, i), figure_rel_tp(:, 1:ntp), &
                                 tp%status(1:ntp) == ACTIVE, figure_acc_tp(:, 1:ntp), figure_sh_tp(:, 1:ntp))
            end if

            ! The kicks, with the reaction of the massive bodies on the body and their torque on its figure, which is
            ! -m_j d x a_j about its center
            dL(:) = 0.0_DP
            do j = 0, npl
               if (.not. figure_mask(j)) cycle
               f(:) = figure_acc(:, j) * dt
               figure_dv(:, j) = figure_dv(:, j) + f(:)
               if (j == 0) then
                  figure_dv(:, i) = figure_dv(:, i) - (cb%Gmass / pl%Gmass(i)) * f(:)
                  dL(:) = dL(:) - (cb%Gmass / gmr2) * (figure_rel(:, j) .cross. f)
               else
                  figure_dv(:, i) = figure_dv(:, i) - (pl%Gmass(j) / pl%Gmass(i)) * f(:)
                  dL(:) = dL(:) - (pl%Gmass(j) / gmr2) * (figure_rel(:, j) .cross. f)
               end if
            end do
            figure_mask(i) = pulls(self, i)
            if (ltp) then
               do j = 1, ntp
                  if (tp%status(j) == ACTIVE) tp%vh(:, j) = tp%vh(:, j) + figure_acc_tp(:, j) * dt
               end do
            end if

            ! The external perturbers torque the degree-2 figure
            dLext(:) = 0.0_DP
            if (allocated(rpert)) then
               do k = 1, self%ext_pert%npert
                  d(:) = rpert(:, k) - pl%rh(:, i)
                  dLext(:) = dLext(:) - self%ext_pert%Gmass(k) * (d .cross. rigid_body_figure_field(inertia, d)) * dt
               end do
            end if

            ! The torques change the body-frame angular momentum of the mantle, I_m w, at the fixed attitude: the whole body
            ! unless it has a fluid core, which no torque turns
            Im(:) = pl%Ip(:, i)
            if (ifig > 0) Im(:) = Im(:) - self%figures(ifig)%core_inertia
            w0(:) = matmul(pl%rot(:, i), a) * DEG2RAD ! A^T rot, in the principal frame
            w1(:) = w0(:) + matmul(dL, a) / Im(:)
            w2(:) = w1(:) + matmul(dLext, a) / Im(:)
            pl%rot(:, i) = matmul(a, w2) * RAD2DEG
            if ((id_ext > 0) .and. any(dLext(:) /= 0.0_DP)) then
               mr2 = pl%mass(i) * r2
               call rigid_body_momentum_energy(a, Im, w1, L1, ke1)
               call rigid_body_momentum_energy(a, Im, w2, L2, ke2)
               call self%book_ledger(id_ext, dE=0.5_DP * mr2 * (ke2 - ke1), dL=mr2 * (L2 - L1))
            end if
         end do

         ! Apply the kicks, and restore the heliocentric frame after the central body took its share
         do j = 1, npl
            if (pulls(self, j)) pl%vh(:, j) = pl%vh(:, j) + figure_dv(:, j) - figure_dv(:, 0)
         end do
         do j = 1, tp%nbody
            if (tp%status(j) == ACTIVE) tp%vh(:, j) = tp%vh(:, j) - figure_dv(:, 0)
         end do
      end associate
      call self%mark_state_changed(param, lpositions=.false.)


      return
   end subroutine swiftest_figure_kick_system


   pure logical function pulls(self, j)
      !! Whether massive body j takes part in the interactions of the figures
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: j    !! Index of the body

      pulls = (self%pl%status(j) == ACTIVE) .and. (.not. self%pl%ldiscard(j)) .and. (self%pl%mass(j) > 0.0_DP)
   end function pulls


   pure logical function figure_acts(self, j)
      !! Whether massive body j has a figure that acts: an attitude, a radius and a mass
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: j    !! Index of the body

      figure_acts = pulls(self, j)
      if (figure_acts) figure_acts = rigid_body_has_attitude(self%pl%attitude(:, j), self%pl%Ip(:, j)) &
                                     .and. (self%pl%radius(j) > 0.0_DP)
   end function figure_acts


   subroutine figure_field(self, i, inertia, q, rel, mask, acc, sh)
      !! author: David A. Minton
      !!
      !! The accelerations at the points rel, relative to massive body i, in the field of its figure with the inertia tensor
      !! inertia (per m R^2, in the inertial frame) and the attitude q: the degree-2 part from the tensor
      !! (rigid_body_figure_field) and the rest from its spherical harmonics. Only the points in mask are set.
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
      ! Internals
      integer(I4B) :: j, ifig
      real(DP)     :: gmr2, phase
      real(DP), dimension(NDIM) :: axis

      associate(pl => self%pl)
         gmr2 = pl%Gmass(i) * pl%radius(i)**2
         do j = 1, size(rel, 2)
            if (mask(j)) acc(:, j) = gmr2 * rigid_body_figure_field(inertia, rel(:, j))
         end do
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
      real(DP), dimension(NDIM) :: w, Im
      real(DP), dimension(3,3)  :: a
      real(DP), dimension(:,:), allocatable :: rel, af, sh

      if ((n == 0) .or. (self%pl%nbody == 0)) return
      if (.not. allocated(self%pl%attitude)) return
      associate(pl => self%pl)
         do i = 1, pl%nbody
            if (.not. figure_acts(self, i)) cycle
            if (.not. allocated(rel)) allocate(rel(NDIM, n), af(NDIM, n), sh(NDIM, n))
            ! The attitude at t
            q(:) = pl%attitude(:, i)
            if (t /= self%t) then
               pq = self%figure_principal(pl%id(i))
               Im(:) = pl%Ip(:, i)
               ifig = self%figure_index(pl%id(i))
               if (ifig > 0) Im(:) = Im(:) - self%figures(ifig)%core_inertia
               a = rigid_body_principal_matrix(q, pq)
               w = matmul(pl%rot(:, i), a) * DEG2RAD
               call rigid_body_free_flow_framed(Im, pq, q, w, t - self%t)
            end if
            a = rigid_body_principal_matrix(q, self%figure_principal(pl%id(i)))
            do j = 1, n
               rel(:, j) = r(:, j) - rpl(:, i)
            end do
            call figure_field(self, i, rigid_body_inertia(a, pl%Ip(:, i)), q, rel, lmask(1:n), af, sh)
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
      integer(I4B)              :: i, j, ifig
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
            lhigh = .false.
            if (ifig > 0) then
               a = rigid_body_principal_matrix(pl%attitude(:, i), self%figures(ifig)%principal)
               lhigh = allocated(self%figures(ifig)%c_lm_high)
               if (lhigh) call swiftest_figure_frame(rigid_body_quat_to_matrix(pl%attitude(:, i)), axis, phase)
            else
               a = rigid_body_quat_to_matrix(pl%attitude(:, i))
            end if
            inertia = rigid_body_inertia(a, pl%Ip(:, i))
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
      rpert = swiftest_figure_perturbers(self, self%t)
      vpert = perturber_velocities(self, self%t)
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
               call cb_raisers(self, rpert, d, gsrc, vpert, v)
               a = rigid_body_quat_to_matrix(cb%attitude)
               associate(fig => self%figures(self%figure_cb))
                  call start_response(fig, cb_equilibrium(self, rpert), &
                                      steady_modes(fig, a, cb%rot(:) * DEG2RAD, cb%Gmass, cb%radius, d, v, gsrc), self%t, &
                                      cb%Ip, cb%principal, tensor)
               end associate
               call set_degree_two(cb%c_lm, rigid_body_inertia_stokes(tensor))
            end if
            ! The spin given is kept, with the angular momentum of the tensor in its frame: from the start, and whenever
            ! the moments change
            if ((.not. param%lrestart) .or. any(cb%Ip(:) /= Ip0(:))) then
               mr2 = cb%mass * cb%radius**2
               a = rigid_body_principal_matrix(cb%attitude, cb%principal)
               w(:) = matmul(cb%rot(:), a) * DEG2RAD
               cb%L0(:) = mr2 * matmul(a, cb%Ip(:) * w(:)) - cb%dL(:)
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
               call pl_raisers(self, i, rpert, d, gsrc, vpert, v)
               a = rigid_body_quat_to_matrix(pl%attitude(:, i))
               associate(fig => self%figures(k))
                  call start_response(fig, swiftest_figure_equilibrium(self, i, rpert), &
                                      steady_modes(fig, a, pl%rot(:, i) * DEG2RAD, pl%Gmass(i), pl%radius(i), d, v, gsrc), &
                                      self%t, pl%Ip(:, i), fig%principal, tensor)
                  ! A fluid core starts turning with the mantle unless its spin was given
                  if (fig%core_inertia >= minval(pl%Ip(:, i))) then
                     write(*,*) "Error: the fluid core of body ", pl%id(i), " has core_inertia at least its smallest moment"
                     call base_util_exit(FAILURE, param%display_unit)
                  end if
                  if ((fig%core_inertia > 0.0_DP) .and. (.not. fig%lcore_rot)) then
                     fig%core_rot(:) = pl%rot(:, i)
                     fig%lcore_rot = .true.
                  end if
               end associate
            end do
         end if
      end associate
      call swiftest_arrow_write_figures(self, param)

      return
   end subroutine swiftest_figure_start


   pure subroutine principal_from_field(c2, Ip, pq)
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


   subroutine start_response(fig, eq, steady, t, Ip, pq, tensor)
      !! Start the response of a figure at time t, from its equilibrium eq and the steady state of its relaxation modes
      !! (steady_modes), unless a restart saved them, and give the principal moments and frame of the tensor it makes.
      !! The frozen part, unless it was given or saved, is the observed figure less the response, so the figure starts
      !! as observed.
      implicit none
      type(swiftest_figure),      intent(inout) :: fig    !! The figure
      real(DP), dimension(3,3),   intent(in)    :: eq     !! Its equilibrium response now
      real(DP), dimension(:,:,:), intent(in)    :: steady !! Steady state of each of its relaxation modes now
      real(DP),                   intent(in)    :: t      !! Time now
      real(DP), dimension(NDIM),  intent(inout) :: Ip     !! Principal moments
      real(DP), dimension(4),     intent(inout) :: pq     !! Quaternion of the principal frame in the body frame
      real(DP), dimension(3,3),   intent(out)   :: tensor !! The inertia tensor, per M R^2 in the body frame

      if (.not. fig%lviscous) then
         fig%viscous = steady
         fig%lviscous = .true.
      end if
      if (.not. fig%lfrozen) then
         fig%frozen = 0.0_DP
         fig%frozen = body_tensor(Ip, pq) - figure_tensor(fig, eq)
         fig%lfrozen = .true.
      end if
      ! A restart continues from the saved equilibrium, so that it gives the same tensor as the run it continues
      if (.not. fig%lequilibrium) then
         fig%equilibrium = eq
         fig%lequilibrium = .true.
      end if
      fig%t_response = t
      tensor = figure_tensor(fig, fig%equilibrium)
      call rigid_body_principal_axes(tensor, Ip, pq)
   end subroutine start_response


   function swiftest_figure_perturbers(self, t) result(rpert)
      !! author: David A. Minton
      !!
      !! The positions of the external perturbers relative to the central body at time t (none without them)
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      real(DP),                     intent(in) :: t    !! Time
      real(DP), dimension(:,:), allocatable    :: rpert

      allocate(rpert(NDIM, 0))
      if (.not. allocated(self%ext_pert)) return
      if (self%ext_pert%npert == 0) return
      deallocate(rpert)
      allocate(rpert(NDIM, self%ext_pert%npert))
      call swiftest_ext_pert_positions_cb(self%ext_pert, t, self%cb%Gmass, self%pl%nbody, self%pl%Gmass, self%pl%rh, rpert)
   end function swiftest_figure_perturbers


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
      !! (2014, A&A 571, A50), with tau_e / tau = k_e / k_f. The deformation happens at a fixed attitude and
      !! spin angular momentum, so it keeps the total angular momentum, while the energy it takes from the spin and the
      !! orbits is the work done on the body's interior, booked to the tides (work_on_figure). The central body's figure
      !! deforms where its field acts (swiftest_figure_deform_cb).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      ! Internals
      integer(I4B)                          :: i, j, k, id_tides
      real(DP), dimension(3,3)              :: eq, eq0, a, inertia0, inertia1, tensor, tensor0
      real(DP), dimension(NDIM)             :: L, w0, w1, d, om0
      real(DP)                              :: dE, mr2
      real(DP), dimension(:,:), allocatable :: rpert

      if (.not. param%lfigure_response) return
      if (.not. allocated(self%figures)) return
      id_tides = 0
      if (param%lenergy) then
         if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
         id_tides = self%ledger_id_tides
      end if
      rpert = swiftest_figure_perturbers(self, self%t)

      associate(cb => self%cb, pl => self%pl)
         do i = 1, pl%nbody
            if ((pl%status(i) /= ACTIVE) .or. pl%ldiscard(i)) cycle
            k = self%figure_index(pl%id(i))
            if (k == 0) cycle
            associate(fig => self%figures(k))
               if (.not. fig%lresponse) cycle
               if (fig%t_response == self%t) cycle
               eq0 = fig%equilibrium
               eq = swiftest_figure_equilibrium(self, i, rpert)
               call respond(fig, eq, self%t, tensor0, tensor)

               ! The new tensor at the same attitude and spin angular momentum of the mantle (the whole body unless it has a
               ! fluid core, which keeps its own)
               om0(:) = pl%rot(:, i) * DEG2RAD
               a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
               inertia0 = rigid_body_inertia(a, pl%Ip(:, i))
               w0(:) = matmul(pl%rot(:, i), a) * DEG2RAD
               L(:) = matmul(a, (pl%Ip(:, i) - fig%core_inertia) * w0(:))
               call rigid_body_principal_axes(tensor, pl%Ip(:, i), fig%principal)
               a = rigid_body_principal_matrix(pl%attitude(:, i), fig%principal)
               inertia1 = rigid_body_inertia(a, pl%Ip(:, i))
               w1(:) = matmul(L, a) / (pl%Ip(:, i) - fig%core_inertia)
               pl%rot(:, i) = matmul(a, w1) * RAD2DEG

               if (id_tides > 0) then
                  ! The change of the spin energy, and of the potential energy of the figure in the field of the others
                  mr2 = pl%mass(i) * pl%radius(i)**2
                  dE = 0.5_DP * mr2 * dot_product(L, matmul(a, w1) - om0)
                  d(:) = -pl%rh(:, i)
                  dE = dE + pl%Gmass(i) * pl%radius(i)**2 * cb%mass * (rigid_body_figure_potential(inertia1, d) &
                                                                       - rigid_body_figure_potential(inertia0, d))
                  do j = 1, pl%nbody
                     if ((j == i) .or. (.not. pl%lmask(j))) cycle
                     d(:) = pl%rh(:, j) - pl%rh(:, i)
                     dE = dE + pl%Gmass(i) * pl%radius(i)**2 * pl%mass(j) * (rigid_body_figure_potential(inertia1, d) &
                                                                             - rigid_body_figure_potential(inertia0, d))
                  end do
                  dE = dE + work_on_figure(pl%Gmass(i), pl%mass(i), pl%radius(i), fig%k2_fluid, eq0, eq, tensor0, tensor)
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
      !! figure it had, then takes the new one at that attitude and spin angular momentum, and its degree-2 terms follow
      !! the new tensor. The change of the energy is booked to the tides.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self !! Swiftest nbody system object
      real(DP),                     intent(in)    :: t    !! Time of the accelerations
      ! Internals
      integer(I4B)              :: j
      real(DP), dimension(3,3)  :: eq, eq0, inertia0, inertia1, tensor, tensor0
      real(DP), dimension(NDIM) :: L, om0
      real(DP)                  :: dE

      if (self%figure_cb == 0) return
      associate(cb => self%cb, pl => self%pl, fig => self%figures(self%figure_cb))
         ! It deforms even when no time has passed since the last time: the democratic heliocentric integrators (HELIO,
         ! SyMBA) move the bodies by the central body's drift between the kick that ends a step and the kick that starts
         ! the next, at the same time, and the equilibrium must follow, or the figure would lag by a fraction of a step.
         ! With no time passed, the relaxing part stays as it was, and only the elastic part follows.
         call cb%drift_attitude(t)
         eq0 = fig%equilibrium
         eq = cb_equilibrium(self, swiftest_figure_perturbers(self, t))
         call respond(fig, eq, t, tensor0, tensor)

         om0(:) = cb%rot(:) * DEG2RAD
         inertia0 = rigid_body_inertia(rigid_body_principal_matrix(cb%attitude, cb%principal), cb%Ip)
         call rigid_body_principal_axes(tensor, cb%Ip, cb%principal)
         call set_degree_two(cb%c_lm, rigid_body_inertia_stokes(tensor))
         call swiftest_obl_set_cb_rot(cb)

         if (self%lfigure_cb_trial) return
         if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
         if (self%ledger_id_tides > 0) then
            ! The change of the spin energy, and of the potential energy of the massive bodies in the field
            L(:) = cb%L0(:) + cb%dL(:)
            dE = 0.5_DP * dot_product(L, cb%rot(:) * DEG2RAD - om0)
            inertia1 = rigid_body_inertia(rigid_body_principal_matrix(cb%attitude, cb%principal), cb%Ip)
            do j = 1, pl%nbody
               if (.not. pl%lmask(j)) cycle
               dE = dE + cb%Gmass * cb%radius**2 * pl%mass(j) * (rigid_body_figure_potential(inertia1, pl%rh(:, j)) &
                                                                - rigid_body_figure_potential(inertia0, pl%rh(:, j)))
            end do
            dE = dE + work_on_figure(cb%Gmass, cb%mass, cb%radius, fig%k2_fluid, eq0, eq, tensor0, tensor)
            call self%book_ledger(self%ledger_id_tides, dE=dE)
         end if
      end associate

      return
   end subroutine swiftest_figure_deform_cb


   subroutine respond(fig, eq, t, tensor0, tensor)
      !! author: David A. Minton
      !!
      !! Advance the response of a figure to time t, where its equilibrium is eq: each mode X_i is advanced exactly over the
      !! time since the last deformation for a target that varies linearly between its values then and now (relax). Gives
      !! the inertia tensor before and after, per M R^2 in the body frame.
      implicit none
      type(swiftest_figure),    intent(inout) :: fig     !! The figure
      real(DP), dimension(3,3), intent(in)    :: eq      !! Its equilibrium response at t
      real(DP),                 intent(in)    :: t       !! Time now
      real(DP), dimension(3,3), intent(out)   :: tensor0 !! The tensor before
      real(DP), dimension(3,3), intent(out)   :: tensor  !! The tensor after
      integer(I4B) :: i
      real(DP)     :: weight

      tensor0 = figure_tensor(fig, fig%equilibrium)
      do i = 1, size(fig%mode_love)
         weight = fig%mode_love(i) / fig%k2_fluid
         fig%viscous(:, :, i) = relax(fig%viscous(:, :, i), weight * fig%equilibrium, weight * eq, t - fig%t_response, &
                                      fig%mode_time(i))
      end do
      fig%equilibrium = eq
      fig%t_response = t
      tensor = figure_tensor(fig, eq)
   end subroutine respond


   pure function figure_tensor(fig, eq) result(tensor)
      !! author: David A. Minton
      !!
      !! The inertia tensor of a figure that responds, I = F + (k_e / k_f) E + sum of X_i, per M R^2 in the body frame
      implicit none
      type(swiftest_figure),    intent(in) :: fig    !! The figure
      real(DP), dimension(3,3), intent(in) :: eq     !! Its equilibrium response E
      real(DP), dimension(3,3)             :: tensor

      tensor = fig%frozen + sum(fig%viscous, dim=3) + (fig%k2_elastic / fig%k2_fluid) * eq
   end function figure_tensor


   pure function work_on_figure(gm, mass, radius, k2_fluid, eq0, eq, tensor0, tensor) result(dE)
      !! author: David A. Minton
      !!
      !! The correction that takes the work done on a figure in a deformation to second order. The change of the energy
      !! at the state now is the work at the end of the interval, while the work over it is the integral of (dH/dI) : dI,
      !! and dH/dI = -(3 G M / (2 k_f R^3)) M R^2 E for a change that keeps the trace, so the trapezoidal rule takes it to
      !! second order with the equilibrium of the last deformation.
      implicit none
      real(DP),                 intent(in) :: gm, mass, radius, k2_fluid !! G M, M and R of the body, and its k_f
      real(DP), dimension(3,3), intent(in) :: eq0, eq                    !! Equilibrium at the last deformation and now
      real(DP), dimension(3,3), intent(in) :: tensor0, tensor            !! Tensor before and after, per M R^2
      real(DP)                             :: dE

      dE = 3 * gm * mass / (4 * k2_fluid * radius) * sum((eq - eq0) * (tensor - tensor0))
   end function work_on_figure


   function swiftest_figure_equilibrium(self, i, rpert) result(eq)
      !! author: David A. Minton
      !!
      !! The equilibrium response of the figure of massive body i (equilibrium_tensor) to its spin and to the tides of the
      !! central body, the other massive bodies and the external perturbers
      implicit none
      class(swiftest_nbody_system), intent(in) :: self  !! Swiftest nbody system object
      integer(I4B),                 intent(in) :: i     !! Index of the massive body
      real(DP), dimension(:,:),     intent(in) :: rpert !! Positions of the external perturbers relative to the central body
      real(DP), dimension(NDIM, NDIM)          :: eq
      real(DP), dimension(:,:), allocatable :: d
      real(DP), dimension(:),   allocatable :: gsrc

      call pl_raisers(self, i, rpert, d, gsrc)
      associate(pl => self%pl, fig => self%figures(self%figure_index(self%pl%id(i))))
         eq = equilibrium_tensor(rigid_body_quat_to_matrix(pl%attitude(:, i)), pl%rot(:, i) * DEG2RAD, pl%Gmass(i), &
                                 pl%radius(i), fig%k2_fluid, d, gsrc)
      end associate
   end function swiftest_figure_equilibrium


   function cb_equilibrium(self, rpert) result(eq)
      !! author: David A. Minton
      !!
      !! The equilibrium response of the figure of the central body (equilibrium_tensor) to its spin and to the tides of
      !! the massive bodies and the external perturbers, at the time of its attitude
      implicit none
      class(swiftest_nbody_system), intent(in) :: self  !! Swiftest nbody system object
      real(DP), dimension(:,:),     intent(in) :: rpert !! Positions of the external perturbers relative to the central body
      real(DP), dimension(NDIM, NDIM)          :: eq
      real(DP), dimension(:,:), allocatable :: d
      real(DP), dimension(:),   allocatable :: gsrc

      call cb_raisers(self, rpert, d, gsrc)
      associate(cb => self%cb)
         eq = equilibrium_tensor(rigid_body_quat_to_matrix(cb%attitude), cb%rot(:) * DEG2RAD, cb%Gmass, &
                                 cb%radius, self%figures(self%figure_cb)%k2_fluid, d, gsrc)
      end associate
   end function cb_equilibrium


   subroutine pl_raisers(self, i, rpert, d, gsrc, vpert, v)
      !! author: David A. Minton
      !!
      !! The bodies that raise tides on massive body i: the central body, the other massive bodies and the external
      !! perturbers, with their positions relative to it and their G m, and their velocities if those of the perturbers
      !! are given
      implicit none
      class(swiftest_nbody_system),       intent(in)  :: self  !! Swiftest nbody system object
      integer(I4B),                       intent(in)  :: i     !! Index of the massive body
      real(DP), dimension(:,:),           intent(in)  :: rpert !! Positions of the external perturbers, central body frame
      real(DP), dimension(:,:), allocatable, intent(out) :: d  !! Positions of the raisers relative to body i
      real(DP), dimension(:),   allocatable, intent(out) :: gsrc !! Their G m
      real(DP), dimension(:,:), optional, intent(in)  :: vpert !! Velocities of the external perturbers, central body frame
      real(DP), dimension(:,:), allocatable, optional, intent(out) :: v !! Velocities of the raisers relative to body i
      integer(I4B) :: j, k, n

      associate(pl => self%pl)
         n = 1 + count(pl%lmask(1:pl%nbody)) - merge(1, 0, pl%lmask(i)) + size(rpert, 2)
         allocate(d(NDIM, n), gsrc(n))
         if (present(v)) allocate(v(NDIM, n))
         n = 1
         d(:, 1) = -pl%rh(:, i)
         gsrc(1) = self%cb%Gmass
         if (present(v)) v(:, 1) = -pl%vh(:, i)
         do j = 1, pl%nbody
            if ((j == i) .or. (.not. pl%lmask(j))) cycle
            n = n + 1
            d(:, n) = pl%rh(:, j) - pl%rh(:, i)
            gsrc(n) = pl%Gmass(j)
            if (present(v)) v(:, n) = pl%vh(:, j) - pl%vh(:, i)
         end do
         do k = 1, size(rpert, 2)
            n = n + 1
            d(:, n) = rpert(:, k) - pl%rh(:, i)
            gsrc(n) = self%ext_pert%Gmass(k)
            if (present(v)) v(:, n) = vpert(:, k) - pl%vh(:, i)
         end do
      end associate
   end subroutine pl_raisers


   subroutine cb_raisers(self, rpert, d, gsrc, vpert, v)
      !! author: David A. Minton
      !!
      !! The bodies that raise tides on the central body, the massive bodies and the external perturbers, as pl_raisers
      implicit none
      class(swiftest_nbody_system),       intent(in)  :: self  !! Swiftest nbody system object
      real(DP), dimension(:,:),           intent(in)  :: rpert !! Positions of the external perturbers, central body frame
      real(DP), dimension(:,:), allocatable, intent(out) :: d  !! Positions of the raisers relative to the central body
      real(DP), dimension(:),   allocatable, intent(out) :: gsrc !! Their G m
      real(DP), dimension(:,:), optional, intent(in)  :: vpert !! Velocities of the external perturbers, central body frame
      real(DP), dimension(:,:), allocatable, optional, intent(out) :: v !! Velocities of the raisers
      integer(I4B) :: j, k, n

      associate(pl => self%pl)
         n = count(pl%lmask(1:pl%nbody)) + size(rpert, 2)
         allocate(d(NDIM, n), gsrc(n))
         if (present(v)) allocate(v(NDIM, n))
         n = 0
         do j = 1, pl%nbody
            if (.not. pl%lmask(j)) cycle
            n = n + 1
            d(:, n) = pl%rh(:, j)
            gsrc(n) = pl%Gmass(j)
            if (present(v)) v(:, n) = pl%vh(:, j)
         end do
         do k = 1, size(rpert, 2)
            n = n + 1
            d(:, n) = rpert(:, k)
            gsrc(n) = self%ext_pert%Gmass(k)
            if (present(v)) v(:, n) = vpert(:, k)
         end do
      end associate
   end subroutine cb_raisers


   function perturber_velocities(self, t) result(vpert)
      !! author: David A. Minton
      !!
      !! The velocities of the external perturbers relative to the central body at time t (none without them), as
      !! swiftest_ext_pert_positions_cb gives their positions
      implicit none
      class(swiftest_nbody_system), intent(in) :: self !! Swiftest nbody system object
      real(DP),                     intent(in) :: t    !! Time
      real(DP), dimension(:,:), allocatable    :: vpert
      real(DP), dimension(NDIM) :: offset
      integer(I4B) :: k

      allocate(vpert(NDIM, 0))
      if (.not. allocated(self%ext_pert)) return
      if (self%ext_pert%npert == 0) return
      deallocate(vpert)
      allocate(vpert(NDIM, self%ext_pert%npert))
      call swiftest_ext_pert_velocity(self%ext_pert, t, vpert)
      associate(pl => self%pl, npl => self%pl%nbody)
         offset(:) = matmul(pl%vh(:, 1:npl), pl%Gmass(1:npl)) / (self%cb%Gmass + sum(pl%Gmass(1:npl)))
      end associate
      do k = 1, self%ext_pert%npert
         vpert(:, k) = vpert(:, k) + offset(:)
      end do
   end function perturber_velocities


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
      real(DP), dimension(NDIM, NDIM)      :: eq
      integer(I4B) :: j

      eq = spin_part(matmul(w, a)) / (3 * gm)
      do j = 1, size(gsrc)
         eq = eq - tide_part(matmul(d(:, j), a), gsrc(j) / gm)
      end do
      eq = k2_fluid * radius**3 * eq

      return
   end function equilibrium_tensor


   pure function spin_part(w) result(t)
      !! author: David A. Minton
      !!
      !! The traceless tensor ww - w^2 / 3
      implicit none
      real(DP), dimension(NDIM), intent(in) :: w
      real(DP), dimension(NDIM, NDIM)       :: t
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
      real(DP), dimension(NDIM), intent(in) :: d
      real(DP),                  intent(in) :: ratio
      real(DP), dimension(NDIM, NDIM)       :: t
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
      implicit none
      type(swiftest_figure),     intent(in) :: fig    !! The figure
      real(DP), dimension(3,3),  intent(in) :: a      !! Its attitude matrix, body frame to inertial frame
      real(DP), dimension(NDIM), intent(in) :: w      !! Its angular velocity in the inertial frame (rad / TU)
      real(DP),                  intent(in) :: gm     !! Its G M
      real(DP),                  intent(in) :: radius !! Its radius
      real(DP), dimension(:,:),  intent(in) :: d, v   !! Positions and velocities of the raisers relative to it
      real(DP), dimension(:),    intent(in) :: gsrc   !! Their G m
      real(DP), dimension(NDIM, NDIM, size(fig%mode_love)) :: x
      integer(I4B) :: i, j

      do i = 1, size(fig%mode_love)
         x(:, :, i) = spin_part(matmul(w, a)) / (3 * gm)
      end do
      do j = 1, size(gsrc)
         x = x - steady_tide(fig%mode_time, a, w, gm + gsrc(j), d(:, j), v(:, j), gsrc(j) / gm)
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
      real(DP), dimension(NDIM, NDIM, size(tau)) :: x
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
      real(DP), dimension(NDIM)             :: rt

      rt = r * cos(angle) + (s .cross. r) * sin(angle) + s * dot_product(s, r) * (1 - cos(angle))
   end function turn


   pure function swiftest_figure_degree_two(c_lm) result(c2)
      !! author: David A. Minton
      !!
      !! The unnormalized degree-2 coefficients C20, C21, S21, C22, S22 of a 4-pi normalized set
      implicit none
      real(DP), dimension(:,:,:), intent(in) :: c_lm !! Coefficients, (m+1, l+1, cosine/sine)
      real(DP), dimension(5)                 :: c2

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
      real(DP), dimension(NDIM, NDIM)             :: x1
      ! Internals
      real(DP) :: z, decay, gain, ramp

      if (tau <= 0.0_DP) then
         x1 = y1
         return
      end if
      z = h / tau
      gain = relax_gain(z)
      if (abs(z) < 1e-3_DP) then
         ramp = z / 2 * (1 - z / 3 * (1 - z / 4))
      else
         ramp = 1 - gain / z
      end if
      decay = 1 - gain
      x1 = decay * x + gain * y0 + ramp * (y1 - y0)

      return
   end function relax


   pure function relax_gain(z) result(gain)
      !! author: David A. Minton
      !!
      !! The fraction 1 - e^(-z) of its target that a relaxing state takes in a time z tau (relax), without cancellation
      !! for small z
      implicit none
      real(DP), intent(in) :: z     !! Time over the relaxation time
      real(DP)             :: gain

      if (abs(z) < 1e-3_DP) then
         gain = z * (1 - z / 2 * (1 - z / 3 * (1 - z / 4)))
      else
         gain = 1 - exp(-z)
      end if
   end function relax_gain


   pure function body_tensor(Ip, pq) result(t)
      !! author: David A. Minton
      !!
      !! The inertia tensor in the body frame of a body with principal moments Ip and principal frame pq in it
      implicit none
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: Ip !! Principal moments
      real(DP), dimension(4),    intent(in) :: pq !! Quaternion of the principal frame in the body frame, or zero
      ! Result
      real(DP), dimension(NDIM, NDIM)       :: t

      if (all(pq(:) == 0.0_DP)) then
         t = 0.0_DP
         t(1, 1) = Ip(1)
         t(2, 2) = Ip(2)
         t(3, 3) = Ip(3)
      else
         t = rigid_body_inertia(rigid_body_quat_to_matrix(pq), Ip)
      end if

      return
   end function body_tensor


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
      integer(I4B)                             :: k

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
      real(DP), dimension(4)                   :: pq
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
