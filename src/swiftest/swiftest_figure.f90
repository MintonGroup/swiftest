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
   implicit none
   ! Velocity changes of swiftest_figure_kick_system (index 0 is the central body). They are kept between calls because
   ! gfortran puts automatic arrays on the heap.
   real(DP), dimension(:,:), allocatable, save :: figure_dv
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
      integer(I4B)                          :: i, j, k, npl, id_ext
      real(DP), dimension(3,3)              :: a, inertia
      real(DP), dimension(NDIM)             :: d, f, dL, dLext, w0, w1, w2, L0, L1, L2
      real(DP)                              :: gmr2, r2, mr2, ke0, ke1, ke2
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

         if (allocated(figure_dv)) then
            if (ubound(figure_dv, 2) < npl) deallocate(figure_dv)
         end if
         if (.not. allocated(figure_dv)) allocate(figure_dv(NDIM, 0:2 * npl))
         figure_dv(:, 0:npl) = 0.0_DP

         do i = 1, npl
            if (.not. figure_acts(i)) cycle
            a = rigid_body_quat_to_matrix(pl%attitude(:, i))
            inertia = rigid_body_inertia(a, pl%Ip(:, i))
            r2 = pl%radius(i)**2
            gmr2 = pl%Gmass(i) * r2
            dL(:) = 0.0_DP

            ! The central body, at the origin
            d(:) = -pl%rh(:, i)
            f(:) = rigid_body_figure_field(inertia, d) * dt
            figure_dv(:, 0) = figure_dv(:, 0) + gmr2 * f(:)
            figure_dv(:, i) = figure_dv(:, i) - cb%Gmass * r2 * f(:)
            dL(:) = dL(:) - cb%Gmass * (d .cross. f)

            do j = 1, npl
               if ((j == i) .or. (.not. pulls(j))) cycle
               d(:) = pl%rh(:, j) - pl%rh(:, i)
               f(:) = rigid_body_figure_field(inertia, d) * dt
               figure_dv(:, j) = figure_dv(:, j) + gmr2 * f(:)
               figure_dv(:, i) = figure_dv(:, i) - pl%Gmass(j) * r2 * f(:)
               dL(:) = dL(:) - pl%Gmass(j) * (d .cross. f)
            end do

            do j = 1, tp%nbody
               if (tp%status(j) /= ACTIVE) cycle
               tp%vh(:, j) = tp%vh(:, j) + gmr2 * rigid_body_figure_field(inertia, tp%rh(:, j) - pl%rh(:, i)) * dt
            end do

            dLext(:) = 0.0_DP
            if (allocated(rpert)) then
               do k = 1, self%ext_pert%npert
                  d(:) = rpert(:, k) - pl%rh(:, i)
                  dLext(:) = dLext(:) - self%ext_pert%Gmass(k) * (d .cross. rigid_body_figure_field(inertia, d)) * dt
               end do
            end if

            ! The torques change the body-frame angular momentum, I_p w, at the fixed attitude
            w0(:) = matmul(pl%rot(:, i), a) * DEG2RAD ! A^T rot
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
      integer(I4B)             :: i, j
      real(DP), dimension(3,3) :: inertia
      real(DP)                 :: phi

      U = 0.0_DP
      associate(cb => self%cb, pl => self%pl, npl => self%pl%nbody)
         if (npl == 0) return
         if (.not. allocated(pl%attitude)) return
         do i = 1, npl
            if (.not. pl%lmask(i)) cycle
            if (.not. rigid_body_has_attitude(pl%attitude(:, i), pl%Ip(:, i))) cycle
            if (pl%radius(i) <= 0.0_DP) cycle
            inertia = rigid_body_inertia(rigid_body_quat_to_matrix(pl%attitude(:, i)), pl%Ip(:, i))
            phi = cb%mass * rigid_body_figure_potential(inertia, -pl%rh(:, i))
            do j = 1, npl
               if ((j == i) .or. (.not. pl%lmask(j))) cycle
               phi = phi + pl%mass(j) * rigid_body_figure_potential(inertia, pl%rh(:, j) - pl%rh(:, i))
            end do
            U = U + pl%Gmass(i) * pl%radius(i)**2 * phi
         end do
      end associate

      return
   end function swiftest_figure_potential

end submodule s_swiftest_figure
