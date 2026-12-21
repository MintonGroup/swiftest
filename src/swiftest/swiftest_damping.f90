!! Copyright 2026 - The Minton Group at Purdue University
!! This file is part of Swiftest.
!! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!! You should have received a copy of the GNU General Public License along with Swiftest.
!! If not, see: https://www.gnu.org/licenses.


!! Swiftest submodule for the damping of the random part of the test particles' orbits, an approximation of the
!! collisional damping of a ring's random velocities.
!!
!! The test particles are binned into annuli of equal width by their distance from the central body. Each annulus has a
!! mean plane, normal to the summed specific angular momenta of its test particles, and a mean eccentricity vector (both
!! over every Coarray image), so they follow whatever orbit the particles share: the equator or the Laplace plane, and
!! an eccentricity forced by a resonance. A test particle then feels the drags (after Papaloizou & Larwood 2000)
!!
!!    a = -2 (v_r - v_f) rhat / tau_e - 2 (v . n) n / tau_i,
!!
!! where v_r = v . rhat is its radial velocity, n the plane's normal, and v_f = (mu / h) (e_m x rhat) . hhat the radial
!! velocity it would have at its position on an orbit of its angular momentum h with the annulus's mean eccentricity
!! vector e_m. Over an orbit they damp the difference between its eccentricity vector and e_m as exp(-t / tau_e), and
!! its inclination to the plane as exp(-t / tau_i); the forced eccentricity and the shared plane are left alone. The drag
!! is linear in the velocity (with a constant part), so the integrators take it with the other velocity drags in
!! swiftest_radiation_velocity_step_tp.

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
      !! Updates the mean plane and the mean eccentricity vector of each annulus every param%tp_damping_plane_steps steps,
      !! or now when lforce is set. Call it before each step. The driver forces an update at the start of a run and after
      !! every output frame, so a run restarted from a frame finds the means it had.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      logical,                      intent(in)    :: lforce
         !! Update the means whatever the number of steps since the last update
      ! Internals
      integer(I4B) :: i, k, nbin
      real(DP), dimension(:,:), allocatable :: sums
         !! (7, nbin) Per annulus: summed angular momentum (1:3), summed eccentricity vector (4:6), count (7)
      real(DP), dimension(NDIM) :: h, evec
      real(DP) :: hmag, mu, r

      if (.not. param%ltp_damping) return
      nbin = param%tp_damping_nbin
      associate(damp => nbody_system%tp_damping)
         if (lforce .or. (.not. allocated(damp%normal)) .or. (damp%nsince >= param%tp_damping_plane_steps)) then
            allocate(sums(7, nbin))
            sums(:, :) = 0.0_DP
            mu = nbody_system%cb%Gmass
            if (allocated(nbody_system%tp)) then
               associate(tp => nbody_system%tp)
                  do i = 1, tp%nbody
                     if (.not. tp%lmask(i)) cycle
                     r = sqrt(dot_product(tp%rh(:, i), tp%rh(:, i)))
                     k = damping_bin(param, r)
                     if (k == 0) cycle
                     h(:) = cross(tp%rh(:, i), tp%vh(:, i))
                     evec(:) = cross(tp%vh(:, i), h(:)) / mu - tp%rh(:, i) / r
                     sums(1:3, k) = sums(1:3, k) + h(:)
                     sums(4:6, k) = sums(4:6, k) + evec(:)
                     sums(7, k) = sums(7, k) + 1.0_DP
                  end do
               end associate
            end if
#ifdef COARRAY
            if (param%lcoarray) call co_sum(sums)
#endif
            if (allocated(damp%normal)) deallocate(damp%normal)
            if (allocated(damp%emean)) deallocate(damp%emean)
            allocate(damp%normal(NDIM, nbin), damp%emean(NDIM, nbin))
            do k = 1, nbin
               hmag = sqrt(dot_product(sums(1:3, k), sums(1:3, k)))
               if (hmag > 0.0_DP) then
                  damp%normal(:, k) = sums(1:3, k) / hmag
               else
                  damp%normal(:, k) = 0.0_DP
               end if
               if (sums(7, k) > 0.0_DP) then
                  damp%emean(:, k) = sums(4:6, k) / sums(7, k)
               else
                  damp%emean(:, k) = 0.0_DP
               end if
            end do
            damp%nsince = 0
         end if
         damp%nsince = damp%nsince + 1
      end associate

      return

   contains

      pure function cross(a, b) result(c)
         real(DP), dimension(NDIM), intent(in) :: a, b
         real(DP), dimension(NDIM) :: c
         c(1) = a(2) * b(3) - a(3) * b(2)
         c(2) = a(3) * b(1) - a(1) * b(3)
         c(3) = a(1) * b(2) - a(2) * b(1)
      end function cross

   end subroutine swiftest_damping_update_planes


   module subroutine swiftest_damping_matrix(nbody_system, param, n, lmask, rh, vh, dmat, dvec, ldamped)
      !! author: David A. Minton
      !!
      !! Adds the damping drag of each test particle in an annulus to its drag, for the acceleration -dmat v + dvec:
      !! 2 rhat rhat^T / tau_e and 2 n n^T / tau_i to dmat, and 2 v_f rhat / tau_e to dvec, where v_f is the radial velocity
      !! of the orbit with the particle's angular momentum and the annulus's mean eccentricity vector (see the top of this
      !! submodule). vh gives the angular momentum, which the drag barely changes over a step. An annulus without test
      !! particles when the means were last updated has no plane to damp the inclination toward.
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
      real(DP), dimension(:,:),     intent(in)    :: vh
         !! Velocities of the test particles relative to the central body
      real(DP), dimension(:,:,:),   intent(inout) :: dmat
         !! (NDIM, NDIM, n) Drag matrices, to which the damping is added
      real(DP), dimension(:,:),     intent(inout) :: dvec
         !! (NDIM, n) Constant parts of the drag, to which the damping is added
      logical,  dimension(:),       intent(out)   :: ldamped
         !! Test particles that are damped
      ! Internals
      integer(I4B) :: i, j, k
      real(DP) :: r, ce, ci, hmag, vf, mu
      real(DP), dimension(NDIM) :: rhat, nhat, h, em
      logical :: lmeans

      ldamped(1:n) = .false.
      if (.not. param%ltp_damping) return
      ce = 0.0_DP
      if (param%tp_damping_tau_e > 0.0_DP) ce = 2.0_DP / param%tp_damping_tau_e
      ci = 0.0_DP
      if (param%tp_damping_tau_i > 0.0_DP) ci = 2.0_DP / param%tp_damping_tau_i
      lmeans = allocated(nbody_system%tp_damping%normal)
      mu = nbody_system%cb%Gmass
      do i = 1, n
         if (.not. lmask(i)) cycle
         r = sqrt(dot_product(rh(:, i), rh(:, i)))
         if (r <= 0.0_DP) cycle
         k = damping_bin(param, r)
         if (k == 0) cycle
         ldamped(i) = .true.
         rhat(:) = rh(:, i) / r
         if (ce > 0.0_DP) then
            do j = 1, NDIM
               dmat(:, j, i) = dmat(:, j, i) + ce * rhat(:) * rhat(j)
            end do
            if (lmeans) then
               em(:) = nbody_system%tp_damping%emean(:, k)
               h(1) = rh(2, i) * vh(3, i) - rh(3, i) * vh(2, i)
               h(2) = rh(3, i) * vh(1, i) - rh(1, i) * vh(3, i)
               h(3) = rh(1, i) * vh(2, i) - rh(2, i) * vh(1, i)
               hmag = sqrt(dot_product(h, h))
               if (hmag > 0.0_DP) then
                  ! (e_m x rhat) . hhat
                  vf = mu / hmag * ((em(2) * rhat(3) - em(3) * rhat(2)) * h(1) &
                                  + (em(3) * rhat(1) - em(1) * rhat(3)) * h(2) &
                                  + (em(1) * rhat(2) - em(2) * rhat(1)) * h(3)) / hmag
                  dvec(:, i) = dvec(:, i) + ce * vf * rhat(:)
               end if
            end if
         end if
         if ((ci > 0.0_DP) .and. lmeans) then
            nhat(:) = nbody_system%tp_damping%normal(:, k)
            do j = 1, NDIM
               dmat(:, j, i) = dmat(:, j, i) + ci * nhat(:) * nhat(j)
            end do
         end if
      end do

      return
   end subroutine swiftest_damping_matrix

end submodule s_swiftest_damping
