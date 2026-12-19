!! Copyright 2026 - The Minton Group at Purdue University
!! This file is part of Swiftest.
!! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!! You should have received a copy of the GNU General Public License along with Swiftest.
!! If not, see: https://www.gnu.org/licenses.


!! Swiftest submodule to calculate radiation effects on massive bodies
!! Effects include:
!!  - PR drag + Radiation Pressure
!!  - Yarkovsky effect
!!  - Planetary Yarkovsky + Yarkovsky-Schach effects

submodule (swiftest) s_swiftest_radiation

contains

   module subroutine swiftest_yarkovsky_getacch_pl_one(lag_angle_constants, mu, mass, radius, r_vec, v_vec, rot, emissivity, &
                                                       gamma, albedo, rot_k, L_SUN_sys, inv_c2, a_yark)
      !! author: Kaustub P. Anand and David A. Minton
      !! Calculate the Yarkovsky effect on one body
      !! Based on Ferich, et al, 2022 (https://doi.org/10.3847/1538-4365/ac8d60) and Veras, et al, 2015 &
      !! (https://doi.org/10.1093/mnras/stv1047)
      !!
      implicit none
      ! Arguments
      real(DP), intent(in)                        :: lag_angle_constants, L_SUN_sys, inv_c2
         !! constants and parameters needed for Yarkovsky calculations
      real(DP), intent(in)                        :: emissivity, gamma, albedo, rot_k
         !! particle characteristics for Yarkovsky calculations
      real(DP), intent(in)                        :: mass, radius, mu
         !! mass, radius, and mu (G times the mass of the Sun and the particle) of the particle
      real(DP), dimension(:), intent(in)       :: r_vec, v_vec
         !! heliocentric position and velocity vectors of the particle
      real(DP), dimension(:), intent(in)       :: rot
         !! rotation vector of the particle
      real(DP), dimension(NDIM), intent(out)      :: a_yark
         !! Yarkovsky acceleration vector

      ! Internals
      integer(I4B)                    :: j, k
         !! looping index
      real(DP)                        :: phi, zeta
         !! thermal lag angles in the rotational plane and orbital plane respectively
      real(DP)                        :: rmag, vmag, h_mag, s_mag, a_yark_mag
         !! magnitude values for respective vectors
      real(DP)                        :: T_orbit, T_rot
         !! orbital and rotation periods
      real(DP)                        :: a, e, q
         !! osculating semi-major axis, eccentricity and pericenter distance
      real(DP), dimension(NDIM)       :: h
         !! Specific angular momentum vector
      real(DP), dimension(NDIM)       :: i_rad
         !! radiation direction vector
      real(DP), dimension(NDIM, NDIM) :: UM, R_s, R1_s, R2_s, R_h, R1_h, R2_h, Y_dir
         !! rotation matrices

      a_yark(:) = 0.0_DP
      UM(:, :) = 0.0_DP
      UM(1, 1) = 1.0_DP
      UM(2, 2) = 1.0_DP
      UM(3, 3) = 1.0_DP

      rmag = .mag. r_vec(:)
      vmag = .mag. v_vec(:)

      h(:) = r_vec(:) .cross. v_vec(:)
      h_mag = .mag. h(:)
      s_mag = .mag. rot(:)
      if (h_mag == 0.0_DP .or. s_mag == 0.0_DP) return
      T_rot = 2 * PI / s_mag ! TU
      ! The orbital period sets the seasonal thermal lag. It comes from the osculating semi-major axis of the current state,
      ! so it follows the orbit as it evolves
      call swiftest_orbel_xv2aeq(mu, r_vec(1), r_vec(2), r_vec(3), v_vec(1), v_vec(2), v_vec(3), a, e, q)

      ! calculate thermal lag angles from eqn. 19 and 20 in Veras, et. al. (2022)
      phi  = atan2(1.0_DP, 1.0_DP + lag_angle_constants * emissivity**(0.25_DP) * T_rot**(0.5_DP) / gamma &
                                                        * (1 - albedo)**(0.75_DP) / rmag**(1.5_DP))
      if (e < 1.0_DP .and. a > 0.0_DP) then
         T_orbit = 2 * PI * a**(1.5_DP) / sqrt(mu) ! orbital period
         zeta = atan2(1.0_DP, 1.0_DP + lag_angle_constants * emissivity**(0.25_DP) * T_orbit**(0.5_DP) / gamma &
                                                           * (1 - albedo)**(0.75_DP) / rmag**(1.5_DP))
      else ! A body on an unbound orbit has no seasons: the limit of the seasonal lag as the orbital period grows without bound
         zeta = 0.0_DP
      end if

      ! rotation matrices using MATMUL; left for potential future restructuring
      ! R2_s(:, :) = matmul(rot(:), rot(:)) / s_mag**2! rot(:) .cross. rot(:) / s_mag**2
      ! R2_h(:, :) = matmul(h(:), h(:)) / h_mag**2 !h(:) .cross. h(:) / h_mag**2

      ! Calculate R_1 matrices from eqn. 15 and 17 in Veras, et. al. (2022)
      R1_s(1, :) = [0.0_DP, -rot(3), rot(2)] / s_mag
      R1_s(2, :) = [rot(3), 0.0_DP, -rot(1)] / s_mag
      R1_s(3, :) = [-rot(2), rot(1), 0.0_DP] / s_mag

      R1_h(1, :) = [0.0_DP, -h(3), h(2)] / h_mag
      R1_h(2, :) = [h(3), 0.0_DP, -h(1)] / h_mag
      R1_h(3, :) = [-h(2), h(1), 0.0_DP] / h_mag

      ! Calculate R_2 matrices from eqn. 16 and 18 in Veras, et. al. (2022)
      R2_s(1, :) = [rot(1)**2, rot(1)*rot(2), rot(1)*rot(3)] / s_mag**2
      R2_s(2, :) = [rot(1)*rot(2), rot(2)**2, rot(2)*rot(3)] / s_mag**2
      R2_s(3, :) = [rot(1)*rot(3), rot(2)*rot(3), rot(3)**2] / s_mag**2

      R2_h(1, :) = [h(1)**2, h(1)*h(2), h(1)*h(3)] / h_mag**2
      R2_h(2, :) = [h(1)*h(2), h(2)**2, h(2)*h(3)] / h_mag**2
      R2_h(3, :) = [h(1)*h(3), h(2)*h(3), h(3)**2] / h_mag**2

      ! check for and remove very small numbers to 0 to avoid floating underflow errors in rotation matrix calculations
      do j=1, NDIM
         do k=1, NDIM
            if (abs(R1_s(j, k)) <= EPSILON(0.0_DP)) then
               R1_s(j, k) = 0.0_DP
            end if
            if (abs(R1_h(j, k)) <= EPSILON(0.0_DP)) then
               R1_h(j, k) = 0.0_DP
            end if
            if (abs(R2_s(j, k)) <= EPSILON(0.0_DP)) then
               R2_s(j, k) = 0.0_DP
            end if
            if (abs(R2_h(j, k)) <= EPSILON(0.0_DP)) then
               R2_h(j, k) = 0.0_DP
            end if
         end do
      end do

      ! Combined rotation matrices
      R_s(:, :) = cos(phi) * UM(:, :) + sin(phi) * R1_s(:, :) + (1.0_DP - cos(phi)) * R2_s(:, :)
      R_h(:, :) = cos(zeta) * UM(:, :) - sin(zeta) * R1_h(:, :) + (1.0_DP - cos(zeta)) * R2_h(:, :)

      i_rad(:) = .unit. r_vec(:)! radiation direction vector

      ! yark acceleration magnitude from eqn. 1 in Ferich, et al (2022) / eqn. 26 in Veras, et al (2015)
      a_yark_mag = rot_k * radius**2 * (1.0_DP - albedo) * L_SUN_sys * sqrt(inv_c2) / (4.0_DP * mass * rmag**2)

      ! calculate yarkovsky direction matrix
      Y_dir = matmul(R_s(:, :), R_h(:, :))

      ! Multiply yarkovsky direction matrix with radiation direction vector
      do j = 1, NDIM
         a_yark(j) = Y_dir(j, 1) * i_rad(1) + Y_dir(j, 2) * i_rad(2) + Y_dir(j, 3) * i_rad(3)
      end do

      a_yark(:) = a_yark_mag * a_yark(:)

      return

   end subroutine swiftest_yarkovsky_getacch_pl_one

   pure function sphere_response(scaled_radius, lambda) result(response)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Linear l=1 thermal response of a conducting sphere (Vokrouhlický 1998, 1999).
      !! scaled_radius = radius / skin depth. The log derivative is z j1'(z) / j1(z).
      implicit none
      real(DP), intent(in) :: scaled_radius, lambda
         !! Radius in units of the thermal skin depth, and thermal parameter
      complex(DP) :: response, z, z2, derivative, cot_z, w
      complex(DP), parameter :: eye = (0.0_DP, 1.0_DP)

      z = (1.0_DP - eye) * (scaled_radius / sqrt(2.0_DP))
      z2 = z * z
      if (scaled_radius < 0.05_DP) then
         ! The direct denominator 1 - z cot(z) loses precision for small bodies.
         derivative = 1.0_DP - z2 * (0.2_DP + z2 * (1.0_DP / 175 + z2 * (2.0_DP / 7875)))
      else
         ! Im(z) < 0. Scale out the growing exponential for large bodies.
         cot_z = eye
         if (scaled_radius < 30.0_DP) then
            w = exp(-2.0_DP * eye * z)
            cot_z = eye * (1.0_DP + w) / (1.0_DP - w)
         end if
         derivative = z2 / (1.0_DP - z * cot_z) - 2.0_DP
      end if
      response = 1.0_DP / (1.0_DP + lambda * derivative)
   end function sphere_response

   subroutine yarkovsky_vokrouhlicky(mu, mass, radius, r, v, rot, emissivity, gamma, albedo, rho_cp, lum, inv_c2, sigma, acc)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Linear finite-sphere diurnal and seasonal recoil, following the conventions of
      !! Brož's swift_rmvs3_fp_ye_yorp. See Vokrouhlický (1998, A&A 335, 1093)
      !! and Vokrouhlický & Farinella (1999, AJ 118, 3049).
      !! All inputs in simulation units, spin in radians/TU.
      implicit none
      real(DP), intent(in) :: mu, mass, radius, r(NDIM), v(NDIM), rot(NDIM)
         !! G*(central mass + body mass), mass, radius, heliocentric position and velocity, and spin vector (rad/TU)
      real(DP), intent(in) :: emissivity, gamma, albedo, rho_cp, lum, inv_c2, sigma
         !! Emissivity, thermal inertia, albedo, volumetric heat capacity, solar luminosity, $1/c^2$, and Stefan-Boltzmann constant
      real(DP), intent(out) :: acc(NDIM)
         !! Yarkovsky acceleration
      integer, parameter :: harmonics = 7
      integer :: k
      real(DP) :: distance, omega, flux, scale, lambda, size_factor, projection
      real(DP) :: rhat(NDIM), spin(NDIM), h(NDIM), p(NDIM), q(NDIM)
      real(DP) :: a_inv, n, eta, ecc, esin_e, mean, sp, sq, jm, jp, seasonal, v2, rv
      complex(DP) :: g, phase, step, forcing

      distance = norm2(r)
      omega = norm2(rot)
      rhat = r / distance
      spin = rot / omega
      projection = dot_product(spin, rhat)
      flux = (1.0_DP - albedo) * lum / (4.0_DP * PI * distance**2)
      scale = (4.0_DP / 9.0_DP) * PI * radius**2 * flux * sqrt(inv_c2) / mass
      ! K = gamma^2 / rho_cp, emissivity * sigma * T_star^4 = flux.
      size_factor = radius * rho_cp / gamma
      lambda = gamma / (sqrt(2.0_DP) * size_factor * (emissivity * sigma)**0.25_DP * flux**0.75_DP)
      g = sphere_response(size_factor * sqrt(omega), lambda)
      acc = scale * (real(g, DP) * (rhat - projection * spin) - aimag(g) * (spin .cross. rhat) &
                     + projection * spin / (1.0_DP + lambda))

      ! Only bound orbits have a seasonal cycle. Construct the perihelion basis
      ! directly from the heliocentric state, including equatorial orbits.
      v2 = dot_product(v, v)
      rv = dot_product(r, v)
      a_inv = 2.0_DP / distance - v2 / mu
      if (a_inv <= 0.0_DP) return
      h = r .cross. v
      if (norm2(h) == 0.0_DP) return
      p = ((v2 - mu / distance) * r - rv * v) / mu
      ecc = norm2(p)
      if (ecc >= 1.0_DP) return
      if (ecc < 32.0_DP * epsilon(1.0_DP)) then
         p = rhat
         mean = 0.0_DP
         ecc = 0.0_DP
      else
         p = p / ecc
         esin_e = rv * sqrt(a_inv / mu)
         mean = atan2(esin_e, 1.0_DP - distance * a_inv) - esin_e
      end if
      q = (h / norm2(h)) .cross. p
      sp = dot_product(spin, p)
      sq = dot_product(spin, q)
      eta = sqrt(1.0_DP - ecc**2)
      n = sqrt(mu * a_inv**3)
      if (abs(sp) + abs(sq) < epsilon(1.0_DP)) return
      ! Seasonal temperature uses the orbit-averaged flux, amplitude uses flux at a.
      lambda = lambda * (eta / (distance * a_inv)**2)**0.75_DP
      scale = scale * (distance * a_inv)**2
      step = cmplx(cos(mean), sin(mean), kind=DP)
      phase = (1.0_DP, 0.0_DP)
      seasonal = 0.0_DP
      do k = 1, harmonics
         ! Fourier coefficients of (a/r)^2 rhat in the orbital plane.
         jm = bessel_jn(k - 1, k * ecc)
         jp = bessel_jn(k + 1, k * ecc)
         forcing = k * cmplx(sp * (jm - jp), -sq * eta * (jm + jp), kind=DP)
         g = sphere_response(size_factor * sqrt(k * n), lambda)
         phase = phase * step
         seasonal = seasonal + real(g * forcing * phase, DP)
         if (ecc == 0.0_DP) exit
      end do
      acc = acc + scale * seasonal * spin
   end subroutine yarkovsky_vokrouhlicky

   module subroutine swiftest_yarkovsky_getacch_pl_all(nbody, lmask, mu, mass, radius, r_vec, v_vec, acc, rot, emissivity, &
                                                       gamma, albedo, rot_k, L_SUN_sys, inv_c2, sigma_sys, &
                                                       yark_radius_threshold_sys, model, rho_cp)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Apply the selected recoil law to active massive bodies below the radius cutoff.
      implicit none
      ! Arguments
      integer(I4B), intent(in)                        :: nbody
         !! number of bodies in the system)
      logical, dimension(:), intent(in)               :: lmask
         !! logical mask for active bodies in the system
      real(DP), intent(in)                            :: L_SUN_sys, inv_c2, sigma_sys, yark_radius_threshold_sys
         !! Solar luminosity, $1/c^2$, Stefan-Boltzmann constant, and largest radius to apply the force to (system units)
      integer(I4B), intent(in)                        :: model
         !! Yarkovsky model code: YARKOVSKY_MODEL_VOKROUHLICKY or YARKOVSKY_MODEL_VERAS
      real(DP), intent(in)                            :: rho_cp
         !! constants and parameters needed for Yarkovsky calculations
      real(DP), dimension(:), intent(in)              :: emissivity, gamma, albedo, rot_k
         !! particle characteristics for Yarkovsky calculations
      real(DP), dimension(:), intent(in)              :: mass, radius, mu
         !! mass, radius, and mu (G times the mass of the Sun and the particle) of the particle
      real(DP), dimension(:, :), intent(in)           :: r_vec, v_vec
         !! heliocentric position and velocity vectors of the particle
      real(DP), dimension(:, :), intent(in)           :: rot
         !! rotation vector of the particle
      real(DP), dimension(:, :), intent(inout)        :: acc
         !! Acceleration vector for all bodies

      ! Internals
      integer(I4B)                     :: i
         !! looping index
      real(DP) :: lag_angle_constants, a_yark(NDIM), spin(NDIM)

      if (model == YARKOVSKY_MODEL_VERAS) lag_angle_constants = 0.5_DP * (sigma_sys / PI**5)**0.25_DP * L_SUN_sys**0.75_DP
      do i = 1, nbody
         if (.not. lmask(i) .or. radius(i) > yark_radius_threshold_sys) cycle
         if (radius(i) <= 0.0_DP .or. mass(i) <= 0.0_DP .or. mu(i) <= 0.0_DP) cycle
         if (gamma(i) <= 0.0_DP .or. emissivity(i) <= 0.0_DP .or. albedo(i) >= 1.0_DP) cycle
         if (all(rot(:, i) == 0.0_DP) .or. all(r_vec(:, i) == 0.0_DP)) cycle
         spin(:) = rot(:, i) * DEG2RAD
         if (model == YARKOVSKY_MODEL_VOKROUHLICKY) then
            call yarkovsky_vokrouhlicky(mu(i), mass(i), radius(i), r_vec(:, i), v_vec(:, i), spin, &
                emissivity(i), gamma(i), albedo(i), rho_cp, L_SUN_sys, inv_c2, sigma_sys, a_yark)
         else
            call swiftest_yarkovsky_getacch_pl_one(lag_angle_constants, mu(i), mass(i), radius(i), r_vec(:, i), &
                v_vec(:, i), spin, emissivity(i), gamma(i), albedo(i), rot_k(i), L_SUN_sys, inv_c2, a_yark)
         end if
         acc(:, i) = acc(:, i) + a_yark
      end do
   end subroutine swiftest_yarkovsky_getacch_pl_all

   ! module subroutine swiftest_yarkovsky_schach_getacch_pl(self, nbody_system, param)
   !     !! author: Kaustub P. Anand and David A. Minton
   !     !!
   !     !! Calculate the Yarkovsky-Schach + Planetary Yarkovsky effect on massive bodies.
   !     !! Based on << >>
   !     implicit none
   !     ! Arguments
   !     class(swiftest_pl),         intent(inout) :: self
   !         !! Swiftest body object
   !     class(swiftest_nbody_system), target, intent(inout) :: nbody_system
   !         !! Swiftest nbody system object
   !     class(swiftest_parameters),   intent(in)    :: param
   !         !! Current run configuration parameters
   !     ! Internals


   !     associate(pl => self)

   !     end associate

   !     return
   ! end subroutine swiftest_yarkovsky_schach_getacch_pl

   module subroutine swiftest_radiation_getacch_pl(self, nbody_system, param)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Calculate radiation effects (PR-drag + radiation pressure) on massive bodies.
      implicit none
      ! Arguments
      class(swiftest_pl),         intent(inout) :: self
         !! Swiftest body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! ! Internals
      ! integer(I4B)    :: i
      !     !! looping index
      ! real(DP)        :: Q_pr
      !     !! Radiation pressure efficiency factor
      !     !! assumed to be 1.0; Krivov, et al, 1996. http://dx.doi.org/10.1007/BF00692293 gives a good reasoning
      ! real(DP)        :: rmag, vmag
      !     !! magnitude of position and velocity vectors
      ! real(DP), dimension(NDIM) :: S_vec
      !     !! Solar radiation flux vector
      ! real(DP)        :: fac1
      !     !! combined SA/mc factor for acceleration calculation

      ! Q_pr = 1.0_DP ! placeholder in case this needs to changed in the future

      ! associate(pl => self)
      !     do i=1, pl%nbody
      !         if (pl%lmask(i)) then
      !             rmag = sqrt(dot_product(pl%rh(:, i), pl%rh(:, i)))
      !             vmag = sqrt(dot_product(pl%vh(:, i), pl%vh(:, i)))
      !             S_vec(:) = - pl%rh(:, i) / rmag * param%L_SUN_sys / (4.0_DP * PI * rmag**2) ! S_hat = - pl%rh(:, i)

      !             ! SA/mc = L_sun * radius^2 / (4 * c * distance^2 * pl_mass)
      !             fac1 = param%L_SUN_sys * (param%TU2S)**3 / (param%MU2KG * param%DU2M**2) * sqrt(param%inv_c2) &
      !                    * pl%radius(i)**2 / (4.0_DP * pl%mass(i) * rmag**2)

      !             ! eqn. 5 in Burns, et al, 1979. https://doi.org/10.1016/0019-1035(79)90050-2; ICARUS 40, 1 - 48 (1979)
      !             pl%ah(:, i) = pl%ah(:, i) + fac1 * Q_pr * ((vmag * param%inv_c - 1.0_DP) * pl%rh(:, i) / rmag &
      !                           - pl%vh(:, i) * param%inv_c)

      !         end if
      !     end do
      ! end associate


      return
   end subroutine swiftest_radiation_getacch_pl

   module subroutine swiftest_radiation_sources(nbody_system, t, lexclude_cb, nsrc, rsrc, lum, radius)
      !! author: David A. Minton
      !!
      !! The light sources of a system at time t, with their positions relative to the central body: the central body and
      !! the massive bodies that have a positive luminosity, and the luminous bodies of the external perturber simulation,
      !! at their interpolated positions. Only the luminosity is given by the user; where each source is, and how large,
      !! comes from the simulation.
      implicit none
      ! Arguments
      class(swiftest_nbody_system),          intent(in)  :: nbody_system
         !! Swiftest nbody system object
      real(DP),                              intent(in)  :: t
         !! Time
      logical,                               intent(in)  :: lexclude_cb
         !! Leave out the central body
      integer(I4B),                          intent(out) :: nsrc
         !! Number of light sources
      real(DP), dimension(:,:), allocatable, intent(out) :: rsrc
         !! Position of each source relative to the central body
      real(DP), dimension(:),   allocatable, intent(out) :: lum, radius
         !! Luminosity and radius of each source
      ! Internals
      integer(I4B) :: i, k, nmax, npl
      real(DP), dimension(:,:), allocatable :: rp

      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      nmax = 1 + npl
      if (allocated(nbody_system%ext_pert)) nmax = nmax + nbody_system%ext_pert%npert
      allocate(rsrc(NDIM, nmax), lum(nmax), radius(nmax))
      nsrc = 0

      associate(cb => nbody_system%cb)
         if (.not. lexclude_cb .and. cb%luminosity > 0.0_DP) then
            nsrc = nsrc + 1
            rsrc(:, nsrc) = 0.0_DP
            lum(nsrc) = cb%luminosity
            radius(nsrc) = cb%radius
         end if
      end associate

      if (npl > 0) then
         associate(pl => nbody_system%pl)
            if (allocated(pl%luminosity)) then
               do i = 1, npl
                  if (pl%luminosity(i) <= 0.0_DP) cycle
                  nsrc = nsrc + 1
                  rsrc(:, nsrc) = pl%rh(:, i)
                  lum(nsrc) = pl%luminosity(i)
                  radius(nsrc) = pl%radius(i)
               end do
            end if
         end associate
      end if

      if (allocated(nbody_system%ext_pert)) then
         associate(ext_pert => nbody_system%ext_pert)
            if (ext_pert%npert > 0 .and. allocated(ext_pert%luminosity)) then
               if (any(ext_pert%luminosity(1:ext_pert%npert) > 0.0_DP)) then
                  allocate(rp(NDIM, ext_pert%npert))
                  if (npl > 0) then
                     call swiftest_ext_pert_positions_cb(ext_pert, t, nbody_system%cb%Gmass, npl, nbody_system%pl%Gmass, &
                                                         nbody_system%pl%rh, rp)
                  else
                     call swiftest_ext_pert_positions_cb(ext_pert, t, nbody_system%cb%Gmass, 0, [0.0_DP], &
                                                         reshape([0.0_DP], [NDIM, 0]), rp)
                  end if
                  do k = 1, ext_pert%npert
                     if (ext_pert%luminosity(k) <= 0.0_DP) cycle
                     nsrc = nsrc + 1
                     rsrc(:, nsrc) = rp(:, k)
                     lum(nsrc) = ext_pert%luminosity(k)
                     radius(nsrc) = ext_pert%radius(k)
                  end do
               end if
            end if
         end associate
      end if

      return
   end subroutine swiftest_radiation_sources


   module subroutine swiftest_radiation_check_eclipse_sources(nbody_system, param)
      !! author: David A. Minton
      !!
      !! The Yarkovsky-Schach (eclipse) torque comes from the central body's shadow, so it needs a light source other than the
      !! central body: a luminous massive body, or, as for a planet lit by its star, a luminous body of an external perturber
      !! simulation. Without one the run stops here rather than run without the torque it asked for.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: nsrc
      real(DP), dimension(:,:), allocatable :: rsrc
      real(DP), dimension(:),   allocatable :: lum, radius

      call swiftest_radiation_sources(nbody_system, nbody_system%t, .true., nsrc, rsrc, lum, radius)
      if (nsrc == 0) then
         write(param%display_unit, *) "Yarkovsky-Schach needs a light source other than the central body: give a body a " &
                                      // "luminosity, for example the Sun in an external perturber simulation"
         call base_util_exit(FAILURE, param%display_unit)
      end if

      return
   end subroutine swiftest_radiation_check_eclipse_sources


   pure elemental module function swiftest_radiation_occulted_fraction(alpha_occ, alpha_src, theta) result(frac)
      !! author: David A. Minton
      !!
      !! Fraction of a uniform source disk of angular radius alpha_src hidden by an occulting disk of angular radius
      !! alpha_occ, their centres theta apart, from the area of overlap of two circles on a flat sky. The flat sky is good
      !! while the source is small on the sky; a spherical-cap overlap for sources that are close and large is a planned
      !! follow-up (notes/luminous_bodies_plan.md).
      implicit none
      ! Arguments
      real(DP), intent(in) :: alpha_occ
         !! Angular radius of the occulting body (radians)
      real(DP), intent(in) :: alpha_src
         !! Angular radius of the source (radians)
      real(DP), intent(in) :: theta
         !! Angular separation of their centres (radians)
      ! Result
      real(DP)             :: frac
         !! Fraction of the source hidden, between 0 and 1
      ! Internals
      real(DP) :: a, b, d, area, ca, cb, k

      a = alpha_occ
      b = alpha_src
      d = abs(theta)
      if (b <= 0.0_DP) then
         frac = merge(1.0_DP, 0.0_DP, d < a)
         return
      end if
      if (d >= a + b) then
         frac = 0.0_DP
      else if (d <= abs(a - b)) then
         frac = min(1.0_DP, (min(a, b) / b)**2)
      else
         ca = max(-1.0_DP, min(1.0_DP, (d**2 + a**2 - b**2) / (2 * d * a)))
         cb = max(-1.0_DP, min(1.0_DP, (d**2 + b**2 - a**2) / (2 * d * b)))
         k = max(0.0_DP, (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b))
         area = a**2 * acos(ca) + b**2 * acos(cb) - 0.5_DP * sqrt(k)
         frac = max(0.0_DP, min(1.0_DP, area / (PI * b**2)))
      end if

      return
   end function swiftest_radiation_occulted_fraction


   pure elemental module function swiftest_radiation_shadow_coefficient(rho, sin_beta, sin_alpha_src) result(c1)
      !! author: David A. Minton
      !!
      !! First Fourier coefficient of the shadow seen by a body on a circular orbit of radius r in the equatorial plane of an
      !! occulting body of radius R, lit by a source at declination beta over that plane (Vokrouhlicky et al. 2007, Eq. 50):
      !!
      !! \[ c_1 = \frac{1}{\pi} \int_0^\pi S(\phi) \cos\phi \, d\phi, \]
      !!
      !! where \( \phi \) is the body's orbital phase from the anti-source point and \( S \) is the fraction of the source
      !! hidden by the occulter. Seen from the body, the occulter's disk has angular radius \( \alpha_p = \arcsin\rho \),
      !! \( \rho = R/r \), and its centre is \( \theta \) from the source's, with \( \cos\theta = \cos\phi\cos\beta \).
      !! For a point source \( S \) is 1 for \( \theta < \alpha_p \) and 0 otherwise, so
      !! \( c_1 = \sin(\delta/2)/\pi \) with \( \sin(\delta/2) = \sqrt{(\rho^2 - \sin^2\beta)/\cos^2\beta} \).
      !! For a source disk of angular radius \( \alpha_s \) the shadow has a penumbra: the umbra, where the source is hidden
      !! entirely, is integrated exactly, and the penumbral ramp by composite Simpson's rule, with \( S \) from
      !! swiftest_radiation_occulted_fraction. As \( \alpha_s \to 0 \) this reduces to the point-source value exactly.
      implicit none
      ! Arguments
      real(DP), intent(in) :: rho
         !! Occulter radius divided by orbital radius
      real(DP), intent(in) :: sin_beta
         !! Sine of the source's declination over the orbital plane
      real(DP), intent(in) :: sin_alpha_src
         !! Sine of the source's angular radius (0 for a point source)
      ! Result
      real(DP)             :: c1
         !! The coefficient
      ! Internals
      integer(I4B), parameter :: NSIMP = 64 ! Simpson intervals across the penumbra (even)
      integer(I4B) :: j
      real(DP) :: q, cos_b, sin_ap, cos_ap, sin_as, cos_as, alpha_p, alpha_s, c_in, c_out, phi_in, phi_out, h, phi, w, theta
      real(DP) :: sum_s

      c1 = 0.0_DP
      q = min(max(rho, 0.0_DP), 1.0_DP)
      cos_b = sqrt(max(0.0_DP, 1.0_DP - sin_beta**2))
      if (cos_b <= 0.0_DP) return ! Source over the pole: the orbit is never in shadow
      sin_ap = q
      cos_ap = sqrt(1.0_DP - q**2)
      sin_as = min(max(sin_alpha_src, 0.0_DP), 1.0_DP)
      cos_as = sqrt(1.0_DP - sin_as**2)

      ! Umbra: theta < alpha_p - alpha_s, i.e. cos(phi) > cos(alpha_p - alpha_s) / cos(beta)
      phi_in = 0.0_DP
      if (sin_as <= sin_ap) then
         c_in = (cos_ap * cos_as + sin_ap * sin_as) / cos_b
         if (c_in < 1.0_DP) then
            c1 = sqrt(max(0.0_DP, 1.0_DP - max(c_in, -1.0_DP)**2)) / PI
            phi_in = acos(max(c_in, -1.0_DP))
         end if
      end if
      if (sin_as <= 0.0_DP) return

      ! Penumbra: out to theta = alpha_p + alpha_s
      c_out = (cos_ap * cos_as - sin_ap * sin_as) / cos_b
      if (c_out >= 1.0_DP) return
      phi_out = acos(max(c_out, -1.0_DP))
      if (phi_out <= phi_in) return

      alpha_p = asin(sin_ap)
      alpha_s = asin(sin_as)
      h = (phi_out - phi_in) / NSIMP
      sum_s = 0.0_DP
      do j = 0, NSIMP
         phi = phi_in + j * h
         if (j == 0 .or. j == NSIMP) then
            w = 1.0_DP
         else if (mod(j, 2) == 1) then
            w = 4.0_DP
         else
            w = 2.0_DP
         end if
         theta = acos(max(-1.0_DP, min(1.0_DP, cos(phi) * cos_b)))
         sum_s = sum_s + w * swiftest_radiation_occulted_fraction(alpha_p, alpha_s, theta) * cos(phi)
      end do
      c1 = c1 + sum_s * h / 3.0_DP / PI

      return
   end function swiftest_radiation_shadow_coefficient


   pure elemental module function swiftest_radiation_eclipse_factor(rho, sin_beta, sin_alpha_src) result(f)
      !! author: David A. Minton
      !!
      !! The factor of the Yarkovsky-Schach (eclipse) torque on a circular orbit in an occulter's equatorial plane that the
      !! geometry sets: the shadow's first Fourier coefficient \( c_1 \) (swiftest_radiation_shadow_coefficient) times
      !! \( \sin\theta_0 = \cos\beta \), the projection of the direction to the source onto the orbital plane, where
      !! \( \theta_0 \) is the source's angle from the plane's normal. For a point source the two combine into
      !!
      !! \[ f = c_1 \cos\beta = \frac{1}{\pi} \sqrt{\max(\rho^2 - \sin^2\beta, 0)}. \]
      !!
      !! Where the factor comes from, and which of Vokrouhlicky et al. (2007) it follows. The paper averages the torque
      !! three times: over one orbit around the planet (Eq. 51), over the planet's year (Eq. 53) and over randomly
      !! oriented spin axes (Eq. 54). This factor is the one of Eq. 51, the average over one orbit only, which already
      !! holds \( c_1 \) times \( \sin\theta_0 \): the thermal recoil follows the incoming light, and only its part in
      !! the orbital plane, \( \cos\beta \) of it, pushes along the orbit. It is not a product of the later averages,
      !! and Swiftest makes neither of them: the steps follow the actual direction of the source over the planet's year in
      !! place of Eq. 53 (whose average only removes a term that changes sign between solstices), and ring particles do not
      !! spin (Ferich et al. 2022) in place of Eq. 54. Only the orbit average is done analytically, because an orbit around
      !! the planet takes hours, much less than a step, and the ring has no orbital phases to follow in and out of the
      !! shadow.
      implicit none
      ! Arguments
      real(DP), intent(in) :: rho
         !! Occulter radius divided by orbital radius
      real(DP), intent(in) :: sin_beta
         !! Sine of the source's declination over the orbital plane
      real(DP), intent(in) :: sin_alpha_src
         !! Sine of the source's angular radius (0 for a point source)
      ! Result
      real(DP)             :: f
         !! The factor

      f = swiftest_radiation_shadow_coefficient(rho, sin_beta, sin_alpha_src) * sqrt(max(0.0_DP, 1.0_DP - sin_beta**2))

      return
   end function swiftest_radiation_eclipse_factor


   pure elemental module function swiftest_radiation_shadow_orbit_average(rho, sin_eps) result(avg)
      !! author: David A. Minton
      !!
      !! The average of \( \sin(\delta/2) = \sqrt{\max(\rho^2 - \sin^2\beta, 0) / (1 - \sin^2\beta)} \) over a circular orbit
      !! of the occulter around a point source, with \( \sin\beta = \sin\epsilon \sin\lambda \) at the source's longitude
      !! \( \lambda \). Used to check and plot the eclipse geometry; the runs themselves take the shadow at each step.
      !!
      !! By symmetry the average over \( \lambda \in [0, \pi/2] \) is the average over the orbit. Where the body is
      !! shadowed all orbit (\( \rho \ge \sin\epsilon \)) the integrand is smooth there. Otherwise the shadow ends at
      !! \( \sin\lambda = \rho/\sin\epsilon \), where the integrand has a square-root edge, and the substitution
      !! \( \sin\lambda = (\rho/\sin\epsilon)\sin\theta \) makes it smooth. Either way composite Simpson's rule converges
      !! fast.
      implicit none
      ! Arguments
      real(DP), intent(in) :: rho
         !! Occulter radius divided by orbital radius
      real(DP), intent(in) :: sin_eps
         !! Sine of the occulter's obliquity
      ! Result
      real(DP)             :: avg
         !! The average
      ! Internals
      integer(I4B), parameter :: NSIMP = 4096 ! a diagnostic: accuracy over speed, near the threshold sin(eps) = rho too
      integer(I4B) :: j
      real(DP) :: q, se, h, x, w, s2, sl, f, total

      q = min(max(rho, 0.0_DP), 1.0_DP)
      se = min(abs(sin_eps), 1.0_DP)
      h = 0.5_DP * PI / NSIMP
      total = 0.0_DP
      do j = 0, NSIMP
         x = j * h
         if (j == 0 .or. j == NSIMP) then
            w = 1.0_DP
         else if (mod(j, 2) == 1) then
            w = 4.0_DP
         else
            w = 2.0_DP
         end if
         if (q >= se) then
            s2 = (se * sin(x))**2
            if (s2 >= 1.0_DP) then
               f = 1.0_DP ! rho = sin(eps) = 1: the limit of the integrand
            else
               f = sqrt(max(q**2 - s2, 0.0_DP) / (1.0_DP - s2))
            end if
         else
            sl = q / se * sin(x)
            s2 = (q * sin(x))**2
            if (sl >= 1.0_DP) then
               f = 0.0_DP
            else
               f = q * cos(x) / sqrt(1.0_DP - s2) * (q / se) * cos(x) / sqrt(1.0_DP - sl**2)
            end if
         end if
         total = total + w * f
      end do
      avg = total * h / 3.0_DP / (0.5_DP * PI)

      return
   end function swiftest_radiation_shadow_orbit_average


   pure elemental module function swiftest_radiation_seasonal_lag(lag_angle_constants, emissivity, gamma, albedo, period, &
                                                                 distance) result(zeta)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Thermal lag angle of a body heated with a given period at a distance from a source (Veras et al. 2015, Eqs. 19-20;
      !! Ferich et al. 2022), as in swiftest_yarkovsky_getacch_pl_one:
      !!
      !! \[ \zeta = \arctan\frac{1}{1 + C \epsilon^{1/4} P^{1/2} (1 - A)^{3/4} / (\Gamma d^{3/2})}, \]
      !!
      !! with \( C = \frac{1}{2} (\sigma/\pi^5)^{1/4} L^{3/4} \) for the source's luminosity L.
      implicit none
      ! Arguments
      real(DP), intent(in) :: lag_angle_constants
         !! The constant C for the source
      real(DP), intent(in) :: emissivity, gamma, albedo
         !! Emissivity, thermal inertia, and Bond albedo of the body
      real(DP), intent(in) :: period
         !! Period of the heating cycle
      real(DP), intent(in) :: distance
         !! Distance from the source
      ! Result
      real(DP)             :: zeta
         !! Lag angle (radians)

      zeta = 0.0_DP
      if (gamma <= 0.0_DP .or. distance <= 0.0_DP .or. period <= 0.0_DP) return
      zeta = atan2(1.0_DP, 1.0_DP + lag_angle_constants * emissivity**(0.25_DP) * period**(0.5_DP) / gamma &
                                    * (1.0_DP - albedo)**(0.75_DP) / distance**(1.5_DP))

      return
   end function swiftest_radiation_seasonal_lag

end submodule s_swiftest_radiation
