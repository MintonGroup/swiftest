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
      real(DP), dimension(NDIM)             :: d, f, dL, dLext, w0, w1, w2, L1, L2, axis
      real(DP)                              :: gmr2, r2, mr2, ke1, ke2, phase
      real(DP), dimension(:,:), allocatable :: rpert
      logical                               :: lany

      associate(cb => self%cb, pl => self%pl, tp => self%tp)
         npl = pl%nbody
         if (npl == 0) return
         if (.not. allocated(pl%attitude)) return
         lany = .false.
         do i = 1, npl
            if (figure_acts(i)) then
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
            figure_mask(j) = pulls(j)
         end do

         do i = 1, npl
            if (.not. figure_acts(i)) cycle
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
            ! field of the figure, the degree-2 part from the inertia tensor and the rest from the spherical harmonics
            figure_rel(:, 0) = -pl%rh(:, i)
            do j = 1, npl
               figure_rel(:, j) = pl%rh(:, j) - pl%rh(:, i)
            end do
            figure_mask(i) = .false.
            do j = 0, npl
               if (figure_mask(j)) figure_acc(:, j) = gmr2 * rigid_body_figure_field(inertia, figure_rel(:, j))
            end do
            do j = 1, ntp
               figure_rel_tp(:, j) = tp%rh(:, j) - pl%rh(:, i)
               if (tp%status(j) == ACTIVE) figure_acc_tp(:, j) = gmr2 * rigid_body_figure_field(inertia, figure_rel_tp(:, j))
            end do
            if (ifig > 0) then
               if (allocated(self%figures(ifig)%c_lm_high)) then
                  call swiftest_figure_frame(rigid_body_quat_to_matrix(pl%attitude(:, i)), axis, phase)
                  call shgrav_acc_points(pl%Gmass(i), pl%radius(i), phase * DEG2RAD, axis, self%figures(ifig)%c_lm_high, &
                                         figure_rel(:, 0:npl), figure_sh(:, 0:npl), figure_mask(0:npl))
                  do j = 0, npl
                     if (figure_mask(j)) figure_acc(:, j) = figure_acc(:, j) + figure_sh(:, j)
                  end do
                  if (ntp > 0) then
                     call shgrav_acc_points(pl%Gmass(i), pl%radius(i), phase * DEG2RAD, axis, &
                                            self%figures(ifig)%c_lm_high, figure_rel_tp(:, 1:ntp), figure_sh_tp(:, 1:ntp), &
                                            tp%status(1:ntp) == ACTIVE)
                     do j = 1, ntp
                        if (tp%status(j) == ACTIVE) figure_acc_tp(:, j) = figure_acc_tp(:, j) + figure_sh_tp(:, j)
                     end do
                  end if
               end if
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
            figure_mask(i) = pulls(i)
            do j = 1, ntp
               if (tp%status(j) == ACTIVE) tp%vh(:, j) = tp%vh(:, j) + figure_acc_tp(:, j) * dt
            end do

            ! The external perturbers torque the degree-2 figure
            dLext(:) = 0.0_DP
            if (allocated(rpert)) then
               do k = 1, self%ext_pert%npert
                  d(:) = rpert(:, k) - pl%rh(:, i)
                  dLext(:) = dLext(:) - self%ext_pert%Gmass(k) * (d .cross. rigid_body_figure_field(inertia, d)) * dt
               end do
            end if

            ! The torques change the body-frame angular momentum, I_p w, at the fixed attitude
            w0(:) = matmul(pl%rot(:, i), a) * DEG2RAD ! A^T rot, in the principal frame
            w1(:) = w0(:) + matmul(dL, a) / pl%Ip(:, i)
            w2(:) = w1(:) + matmul(dLext, a) / pl%Ip(:, i)
            pl%rot(:, i) = matmul(a, w2) * RAD2DEG
            if ((id_ext > 0) .and. any(dLext(:) /= 0.0_DP)) then
               mr2 = pl%mass(i) * r2
               call rigid_body_momentum_energy(a, pl%Ip(:, i), w1, L1, ke1)
               call rigid_body_momentum_energy(a, pl%Ip(:, i), w2, L2, ke2)
               call self%book_ledger(id_ext, dE=0.5_DP * mr2 * (ke2 - ke1), dL=mr2 * (L2 - L1))
            end if
         end do

         ! Apply the kicks, and restore the heliocentric frame after the central body took its share
         do j = 1, npl
            if (pulls(j)) pl%vh(:, j) = pl%vh(:, j) + figure_dv(:, j) - figure_dv(:, 0)
         end do
         do j = 1, tp%nbody
            if (tp%status(j) == ACTIVE) tp%vh(:, j) = tp%vh(:, j) - figure_dv(:, 0)
         end do
      end associate
      call self%mark_state_changed(param, lpositions=.false.)

      return

   contains

      pure logical function pulls(j)
         !! Whether massive body j takes part in the interactions
         implicit none
         integer(I4B), intent(in) :: j !! Index of the body

         pulls = (self%pl%status(j) == ACTIVE) .and. (.not. self%pl%ldiscard(j)) .and. (self%pl%mass(j) > 0.0_DP)
      end function pulls

      pure logical function figure_acts(j)
         !! Whether massive body j has a figure that acts: an attitude, a radius and a mass
         implicit none
         integer(I4B), intent(in) :: j !! Index of the body

         figure_acts = pulls(j)
         if (figure_acts) figure_acts = rigid_body_has_attitude(self%pl%attitude(:, j), self%pl%Ip(:, j)) &
                                        .and. (self%pl%radius(j) > 0.0_DP)
      end function figure_acts

   end subroutine swiftest_figure_kick_system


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
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self  !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param !! Current run configuration parameters
      ! Internals
      integer(I4B)              :: i, k, nid
      real(DP), dimension(NDIM) :: Ip0, w
      real(DP), dimension(5)    :: c2
      real(DP), dimension(3,3)  :: a
      real(DP)                  :: mr2

      if (.not. param%lrigid_rotation) return
      associate(cb => self%cb, pl => self%pl)
         if (cb%is_rigid() .and. (allocated(cb%c_lm) .or. (cb%j2rp2 /= 0.0_DP)) .and. (cb%radius > 0.0_DP)) then
            if (allocated(cb%c_lm)) then
               c2 = degree_two(cb%c_lm)
            else
               c2 = [-cb%j2rp2 / cb%radius**2, 0.0_DP, 0.0_DP, 0.0_DP, 0.0_DP]
            end if
            Ip0(:) = cb%Ip(:)
            call principal_from_field(c2, cb%Ip, cb%principal)
            ! The spin given is kept, with the angular momentum of the tensor in its frame: from the start, and whenever
            ! the moments change
            if ((.not. param%lrestart) .or. any(cb%Ip(:) /= Ip0(:))) then
               mr2 = cb%mass * cb%radius**2
               a = rigid_body_principal_matrix(cb%attitude, cb%principal)
               w(:) = matmul(cb%rot(:), a) * DEG2RAD
               cb%L0(:) = mr2 * matmul(a, cb%Ip(:) * w(:)) - cb%dL(:)
            end if
         end if

         if (.not. allocated(self%figures)) return
         nid = maxval(self%figures(:)%id)
         if (pl%nbody > 0) nid = max(nid, maxval(pl%id(1:pl%nbody)))
         if (allocated(self%figure_of_id)) deallocate(self%figure_of_id)
         allocate(self%figure_of_id(nid))
         self%figure_of_id(:) = 0
         do k = 1, size(self%figures)
            if (self%figures(k)%id > 0) self%figure_of_id(self%figures(k)%id) = k
         end do
         do i = 1, pl%nbody
            k = self%figure_index(pl%id(i))
            if (k == 0) cycle
            if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) cycle
            associate(fig => self%figures(k))
               call principal_from_field(degree_two(fig%c_lm), pl%Ip(:, i), fig%principal)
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

      pure function degree_two(c_lm) result(c2)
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
      end function degree_two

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

   end subroutine swiftest_figure_setup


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
