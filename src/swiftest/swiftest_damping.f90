!! Copyright 2026 - The Minton Group at Purdue University
!! This file is part of Swiftest.
!! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!! You should have received a copy of the GNU General Public License along with Swiftest.
!! If not, see: https://www.gnu.org/licenses.


!! Swiftest submodule for the damping of the test particles' orbits toward circular orbits in the mean plane of their
!! annulus, an approximation of the collisional damping of a ring's random velocities.
!!
!! The test particles are binned into annuli of equal width by their distance from the central body. Each annulus's mean
!! plane is normal to the summed specific angular momenta of its test particles (over every Coarray image), so it follows
!! whatever plane the particles share: the equator, the Laplace plane, or a plane forced by a resonance. A test particle
!! then feels the drags of Papaloizou & Larwood (2000),
!!
!!    a = -2 (v . rhat) rhat / tau_e - 2 (v . n) n / tau_i,
!!
!! which damp its eccentricity and its inclination to the plane of normal n as exp(-t / tau_e) and exp(-t / tau_i). The
!! eccentricity is damped toward zero, the forced part included. The drag is linear in the velocity, so the integrators
!! take it with the other velocity drags in swiftest_radiation_velocity_step_tp.

submodule (swiftest) s_swiftest_damping

contains

   pure function damping_bin(param, r) result(k)
      !! Annulus of a test particle at distance r from the central body, or 0 outside the annuli
      implicit none
      class(swiftest_parameters), intent(in) :: param
      real(DP),                   intent(in) :: r
      integer(I4B)                           :: k
      real(DP) :: x

      k = 0
      if (r < param%tp_damping_rmin) return
      if (param%tp_damping_rmax <= 0.0_DP) then
         k = 1
         return
      end if
      if (r >= param%tp_damping_rmax) return
      x = (r - param%tp_damping_rmin) / (param%tp_damping_rmax - param%tp_damping_rmin)
      k = min(int(x * param%tp_damping_nbin, kind=I4B) + 1, param%tp_damping_nbin)
   end function damping_bin


   module subroutine swiftest_damping_update_planes(nbody_system, param, lforce)
      !! author: David A. Minton
      !!
      !! Updates the mean plane of each annulus every param%tp_damping_plane_steps steps, or now when lforce is set. Call it
      !! before each step. The driver forces an update at the start of a run and after every output frame, so a run
      !! restarted from a frame finds the planes it had. The planes are needed only for the inclination damping.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      logical,                      intent(in)    :: lforce
         !! Update the planes whatever the number of steps since the last update
      ! Internals
      integer(I4B) :: i, k, nbin
      real(DP), dimension(:,:), allocatable :: hsum
      real(DP), dimension(NDIM) :: h
      real(DP) :: hmag

      if (.not. param%ltp_damping .or. (param%tp_damping_tau_i <= 0.0_DP)) return
      nbin = param%tp_damping_nbin
      associate(damp => nbody_system%tp_damping)
         if (lforce .or. (.not. allocated(damp%normal)) .or. (damp%nsince >= param%tp_damping_plane_steps)) then
            allocate(hsum(NDIM, nbin))
            hsum(:, :) = 0.0_DP
            if (allocated(nbody_system%tp)) then
               associate(tp => nbody_system%tp)
                  do i = 1, tp%nbody
                     if (.not. tp%lmask(i)) cycle
                     k = damping_bin(param, norm2(tp%rh(:, i)))
                     if (k == 0) cycle
                     h(1) = tp%rh(2, i) * tp%vh(3, i) - tp%rh(3, i) * tp%vh(2, i)
                     h(2) = tp%rh(3, i) * tp%vh(1, i) - tp%rh(1, i) * tp%vh(3, i)
                     h(3) = tp%rh(1, i) * tp%vh(2, i) - tp%rh(2, i) * tp%vh(1, i)
                     hsum(:, k) = hsum(:, k) + h(:)
                  end do
               end associate
            end if
#ifdef COARRAY
            if (param%lcoarray) call co_sum(hsum)
#endif
            if (allocated(damp%normal)) deallocate(damp%normal)
            allocate(damp%normal(NDIM, nbin))
            do k = 1, nbin
               hmag = norm2(hsum(:, k))
               if (hmag > 0.0_DP) then
                  damp%normal(:, k) = hsum(:, k) / hmag
               else
                  damp%normal(:, k) = 0.0_DP
               end if
            end do
            damp%nsince = 0
         end if
         damp%nsince = damp%nsince + 1
      end associate

      return
   end subroutine swiftest_damping_update_planes


   module subroutine swiftest_damping_matrix(nbody_system, param, n, lmask, rh, dmat, ldamped)
      !! author: David A. Minton
      !!
      !! Adds the damping drag of each test particle in an annulus to its drag matrix, for the acceleration -dmat v:
      !! 2 rhat rhat^T / tau_e for the eccentricity and 2 n n^T / tau_i for the inclination to the annulus's mean plane.
      !! An annulus without a plane (no test particles when it was last updated) damps only the eccentricity.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)    :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      integer(I4B),                 intent(in)    :: n
         !! Number of test particles
      logical,  dimension(:),       intent(in)    :: lmask
         !! Active test particles
      real(DP), dimension(:,:),     intent(in)    :: rh
         !! Positions of the test particles relative to the central body
      real(DP), dimension(:,:,:),   intent(inout) :: dmat
         !! (NDIM, NDIM, n) Drag matrices, to which the damping is added: the acceleration is -dmat v
      logical,  dimension(:),       intent(out)   :: ldamped
         !! Test particles that are damped
      ! Internals
      integer(I4B) :: i, j, k
      real(DP) :: r, ce, ci
      real(DP), dimension(NDIM) :: rhat, nhat
      logical :: lplanes

      ldamped(1:n) = .false.
      if (.not. param%ltp_damping) return
      ce = 0.0_DP
      if (param%tp_damping_tau_e > 0.0_DP) ce = 2.0_DP / param%tp_damping_tau_e
      ci = 0.0_DP
      if (param%tp_damping_tau_i > 0.0_DP) ci = 2.0_DP / param%tp_damping_tau_i
      lplanes = (ci > 0.0_DP) .and. allocated(nbody_system%tp_damping%normal)
      do i = 1, n
         if (.not. lmask(i)) cycle
         r = norm2(rh(:, i))
         if (r <= 0.0_DP) cycle
         k = damping_bin(param, r)
         if (k == 0) cycle
         ldamped(i) = .true.
         rhat(:) = rh(:, i) / r
         do j = 1, NDIM
            dmat(:, j, i) = dmat(:, j, i) + ce * rhat(:) * rhat(j)
         end do
         if (lplanes) then
            nhat(:) = nbody_system%tp_damping%normal(:, k)
            do j = 1, NDIM
               dmat(:, j, i) = dmat(:, j, i) + ci * nhat(:) * nhat(j)
            end do
         end if
      end do

      return
   end subroutine swiftest_damping_matrix

end submodule s_swiftest_damping
