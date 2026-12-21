!! Copyright 2026 - The Minton Group at Purdue University
!! This file is part of Swiftest.
!! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
!! You should have received a copy of the GNU General Public License along with Swiftest.
!! If not, see: https://www.gnu.org/licenses.


!! Swiftest submodule to calculate radiation effects on massive bodies and test particles
!! Effects include:
!!  - PR drag + Radiation Pressure, from every luminous body, with shadowing
!!  - Yarkovsky effect
!!  - Planetary Yarkovsky + Yarkovsky-Schach effects

submodule (swiftest) s_swiftest_radiation

contains

   subroutine yarkovsky_veras(lag_angle_constants, mass, radius, r_vec, rot, emissivity, gamma, albedo, rot_k, lum, inv_c2, &
                              r_sea, v_sea, mu, a_yark)
      !! author: Kaustub P. Anand and David A. Minton
      !! Calculate the Yarkovsky effect on one body from one light source
      !! Based on Ferich, et al, 2022 (https://doi.org/10.3847/1538-4365/ac8d60) and Veras, et al, 2015 &
      !! (https://doi.org/10.1093/mnras/stv1047)
      !!
      !! The light comes along r_vec, the body's position relative to the source. The seasonal lag follows the orbit along
      !! which the source's direction turns, given by r_sea, v_sea and mu (see swiftest_yarkovsky_accel).
      implicit none
      ! Arguments
      real(DP), intent(in)                        :: lag_angle_constants, lum, inv_c2
         !! constants and parameters needed for Yarkovsky calculations, and the luminosity of the source
      real(DP), intent(in)                        :: emissivity, gamma, albedo, rot_k
         !! particle characteristics for Yarkovsky calculations
      real(DP), intent(in)                        :: mass, radius, mu
         !! mass and radius of the particle, and G times the mass of the seasonal orbit
      real(DP), dimension(:), intent(in)       :: r_vec
         !! position of the particle relative to the source
      real(DP), dimension(:), intent(in)       :: r_sea, v_sea
         !! position and velocity of the seasonal orbit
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
      vmag = .mag. v_sea(:)

      h(:) = r_sea(:) .cross. v_sea(:)
      h_mag = .mag. h(:)
      s_mag = .mag. rot(:)
      if (h_mag == 0.0_DP .or. s_mag == 0.0_DP) return
      T_rot = 2 * PI / s_mag ! TU
      ! The orbital period sets the seasonal thermal lag. It comes from the osculating semi-major axis of the current state,
      ! so it follows the orbit as it evolves
      call swiftest_orbel_xv2aeq(mu, r_sea(1), r_sea(2), r_sea(3), v_sea(1), v_sea(2), v_sea(3), a, e, q)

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
      a_yark_mag = rot_k * radius**2 * (1.0_DP - albedo) * lum * sqrt(inv_c2) / (4.0_DP * mass * rmag**2)

      ! calculate yarkovsky direction matrix
      Y_dir = matmul(R_s(:, :), R_h(:, :))

      ! Multiply yarkovsky direction matrix with radiation direction vector
      do j = 1, NDIM
         a_yark(j) = Y_dir(j, 1) * i_rad(1) + Y_dir(j, 2) * i_rad(2) + Y_dir(j, 3) * i_rad(3)
      end do

      a_yark(:) = a_yark_mag * a_yark(:)

      return

   end subroutine yarkovsky_veras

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

   subroutine yarkovsky_vokrouhlicky(mass, radius, r, rot, emissivity, gamma, albedo, rho_cp, lum, inv_c2, sigma, r_sea, v_sea, &
                                     mu, acc)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Linear finite-sphere diurnal and seasonal recoil, following the conventions of
      !! Brož's swift_rmvs3_fp_ye_yorp. See Vokrouhlický (1998, A&A 335, 1093)
      !! and Vokrouhlický & Farinella (1999, AJ 118, 3049).
      !! All inputs in simulation units, spin in radians/TU.
      !!
      !! The light comes along r, the body's position relative to the source. The seasonal term follows the orbit along which
      !! the source's direction turns, given by r_sea, v_sea and mu (see swiftest_yarkovsky_accel); for a body lit by the
      !! central body it is the body's own orbit.
      implicit none
      real(DP), intent(in) :: mass, radius, r(NDIM), rot(NDIM)
         !! Mass, radius, position relative to the source, and spin vector (rad/TU)
      real(DP), intent(in) :: emissivity, gamma, albedo, rho_cp, lum, inv_c2, sigma
         !! Emissivity, thermal inertia, albedo, volumetric heat capacity, luminosity of the source, $1/c^2$, and
         !! Stefan-Boltzmann constant
      real(DP), intent(in) :: r_sea(NDIM), v_sea(NDIM), mu
         !! Position and velocity of the seasonal orbit, and G times the mass it orbits under
      real(DP), intent(out) :: acc(NDIM)
         !! Yarkovsky acceleration
      integer, parameter :: harmonics = 7
      integer :: k
      real(DP) :: distance, dsea, omega, flux, scale, lambda, size_factor, projection
      real(DP) :: rhat(NDIM), spin(NDIM), h(NDIM), p(NDIM), q(NDIM)
      real(DP) :: a_inv, n, eta, ecc, esin_e, mean, sp, sq, jm, jp, seasonal, v2, rv
      complex(DP) :: g, phase, step, forcing

      distance = sqrt(dot_product(r, r))
      omega = sqrt(dot_product(rot, rot))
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

      ! Only bound orbits have a seasonal cycle. Construct the pericentre basis
      ! directly from the state of the seasonal orbit, including equatorial orbits.
      dsea = sqrt(dot_product(r_sea, r_sea))
      v2 = dot_product(v_sea, v_sea)
      rv = dot_product(r_sea, v_sea)
      a_inv = 2.0_DP / dsea - v2 / mu
      if (a_inv <= 0.0_DP) return
      h = r_sea .cross. v_sea
      if (sqrt(dot_product(h, h)) == 0.0_DP) return
      p = ((v2 - mu / dsea) * r_sea - rv * v_sea) / mu
      ecc = sqrt(dot_product(p, p))
      if (ecc >= 1.0_DP) return
      if (ecc < 32.0_DP * epsilon(1.0_DP)) then
         p = r_sea / dsea
         mean = 0.0_DP
         ecc = 0.0_DP
      else
         p = p / ecc
         esin_e = rv * sqrt(a_inv / mu)
         mean = atan2(esin_e, 1.0_DP - dsea * a_inv) - esin_e
      end if
      q = (h / sqrt(dot_product(h, h))) .cross. p
      sp = dot_product(spin, p)
      sq = dot_product(spin, q)
      eta = sqrt(1.0_DP - ecc**2)
      n = sqrt(mu * a_inv**3)
      if (abs(sp) + abs(sq) < epsilon(1.0_DP)) return
      ! Seasonal temperature uses the orbit-averaged flux, amplitude uses flux at a.
      lambda = lambda * (eta / (dsea * a_inv)**2)**0.75_DP
      scale = scale * (dsea * a_inv)**2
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

   module subroutine swiftest_yarkovsky_accel(nbody_system, param, t, n, lmask, mass, radius, r, v, rot, emissivity, gamma, &
                                              albedo, rot_k, rpl, vpl, acc)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Adds the Yarkovsky acceleration of each body from every light source, with the selected model. The light from a
      !! source comes along the body's position relative to it, and its luminosity sets the flux. The seasonal term follows
      !! the orbit along which the source's direction turns: for the central body, the body's own orbit; for any other
      !! source (a luminous massive body, or a luminous body of an external perturber simulation), the orbit of the central
      !! body about it, as the planet's year sets the seasons of a satellite lit by the Sun. Shadows are left out: the
      !! thermal emission lags the light, so dimming the force with the lit fraction at each moment would not be right.
      !! Bodies larger than the radius cutoff, or without a spin, thermal inertia or emissivity, are skipped.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(in)    :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the positions
      integer(I4B),                 intent(in)    :: n
         !! Number of bodies
      logical,  dimension(:),       intent(in)    :: lmask
         !! Bodies to include
      real(DP), dimension(:),       intent(in)    :: mass, radius, emissivity, gamma, albedo, rot_k
         !! Physical and thermal properties of each body
      real(DP), dimension(:,:),     intent(in)    :: r, v, rot
         !! Positions and velocities relative to the central body, and spin vectors (degrees per TU)
      real(DP), dimension(:,:),     intent(in)    :: rpl, vpl
         !! Positions and velocities of the massive bodies relative to the central body
      real(DP), dimension(:,:),     intent(inout) :: acc
         !! Accelerations, to which the Yarkovsky accelerations are added
      ! Internals
      integer(I4B) :: i, s, nsrc, npl
      real(DP) :: lag_angle_constants, mu, GMhost
      real(DP), dimension(NDIM) :: a_yark, spin, d
      real(DP), dimension(:,:), allocatable :: rsrc, vsrc
      real(DP), dimension(:),   allocatable :: lum, rad_src, gm_src
      integer(I4B), dimension(:), allocatable :: src_id

      call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, rpl=rpl, vpl=vpl, vsrc=vsrc, &
                                      src_id=src_id, gm_src=gm_src)
      if (nsrc == 0) return
      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      GMhost = nbody_system%cb%Gmass
      if (npl > 0) GMhost = GMhost + sum(nbody_system%pl%Gmass(1:npl), mask=nbody_system%pl%lmask(1:npl))

      do i = 1, n
         if (.not. lmask(i) .or. radius(i) > param%yark_radius_threshold_sys) cycle
         if (radius(i) <= 0.0_DP .or. mass(i) <= 0.0_DP) cycle
         if (gamma(i) <= 0.0_DP .or. emissivity(i) <= 0.0_DP .or. albedo(i) >= 1.0_DP) cycle
         if (all(rot(:, i) == 0.0_DP)) cycle
         spin(:) = rot(:, i) * DEG2RAD
         do s = 1, nsrc
            d(:) = r(:, i) - rsrc(:, s)
            if (sqrt(dot_product(d, d)) <= rad_src(s)) cycle ! The body is the source
            if (param%iyarkovsky_model == YARKOVSKY_MODEL_VERAS) &
               lag_angle_constants = 0.5_DP * (param%sigma_sys / PI**5)**0.25_DP * lum(s)**0.75_DP
            if (src_id(s) == 0) then
               ! Lit by the central body: the seasons follow the body's own orbit about it
               mu = nbody_system%cb%Gmass + param%GU * mass(i)
               if (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY) then
                  call yarkovsky_vokrouhlicky(mass(i), radius(i), d, spin, emissivity(i), gamma(i), albedo(i), &
                                              param%yark_rho_cp_sys, lum(s), param%inv_c2, param%sigma_sys, r(:, i), &
                                              v(:, i), mu, a_yark)
               else
                  call yarkovsky_veras(lag_angle_constants, mass(i), radius(i), d, spin, emissivity(i), gamma(i), &
                                       albedo(i), rot_k(i), lum(s), param%inv_c2, r(:, i), v(:, i), mu, a_yark)
               end if
            else
               ! Lit by another source: the seasons follow the orbit of the central body (with its massive bodies, for
               ! an external perturber) about the source
               if (src_id(s) > 0) then
                  mu = nbody_system%cb%Gmass + gm_src(s)
               else
                  mu = GMhost + gm_src(s)
               end if
               if (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY) then
                  call yarkovsky_vokrouhlicky(mass(i), radius(i), d, spin, emissivity(i), gamma(i), albedo(i), &
                                              param%yark_rho_cp_sys, lum(s), param%inv_c2, param%sigma_sys, -rsrc(:, s), &
                                              -vsrc(:, s), mu, a_yark)
               else
                  call yarkovsky_veras(lag_angle_constants, mass(i), radius(i), d, spin, emissivity(i), gamma(i), &
                                       albedo(i), rot_k(i), lum(s), param%inv_c2, -rsrc(:, s), -vsrc(:, s), mu, a_yark)
               end if
            end if
            acc(:, i) = acc(:, i) + a_yark(:)
         end do
      end do

      return
   end subroutine swiftest_yarkovsky_accel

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

   pure module function swiftest_radiation_accel_one(lum, mass, radius, albedo, d, vrel, inv_c, ldrag) result(acc)
      !! author: David A. Minton
      !!
      !! Radiation pressure and Poynting-Robertson drag on a sphere lit by one source (Burns, Lamy & Soter 1979, Eq. 5):
      !!
      !! \[ \mathbf{a} = \frac{L Q_{pr} R^2}{4 d^2 m c} \left[ \left( 1 - \frac{\dot d}{c} \right) \hat{\mathbf{d}}
      !!    - \frac{\mathbf{v}}{c} \right], \]
      !!
      !! the flux \( L / 4\pi d^2 \) on the cross-section \( \pi R^2 \), divided by mc, where \( \mathbf{d} \) and
      !! \( \mathbf{v} \) are the body's position and velocity relative to the source and \( \dot d = \mathbf{v} \cdot
      !! \hat{\mathbf{d}} \). The efficiency is that of a Lambertian sphere in geometric optics, \( Q_{pr} = 1 + 4A/9 \) for
      !! a Bond albedo A (Burns et al. 1979, Sec. II.B): absorbed light pushes the body away from the source, and light
      !! scattered back toward it adds to the push. Geometric optics needs the body to be much larger than the wavelength,
      !! a few micrometres for sunlight; smaller grains need Mie theory.
      !!
      !! The first term, the radiation pressure, depends only on position. The terms in 1/c, the Doppler shift and the
      !! aberration of the light, make up the Poynting-Robertson drag. Without ldrag only the radiation pressure is returned:
      !! the symplectic integrators kick with it like any other force of position, and apply the drag on its own
      !! (swiftest_radiation_velocity_step_pl).
      implicit none
      ! Arguments
      real(DP),                  intent(in) :: lum
         !! Luminosity of the source
      real(DP),                  intent(in) :: mass, radius, albedo
         !! Mass, radius and Bond albedo of the body
      real(DP), dimension(NDIM), intent(in) :: d, vrel
         !! Position and velocity of the body relative to the source
      real(DP),                  intent(in) :: inv_c
         !! 1/c in system units
      logical,                   intent(in) :: ldrag
         !! Include the Poynting-Robertson drag
      ! Result
      real(DP), dimension(NDIM)             :: acc
         !! Acceleration, unshadowed
      ! Internals
      real(DP) :: d2, dmag, fac
      real(DP), dimension(NDIM) :: u

      d2 = dot_product(d, d)
      dmag = sqrt(d2)
      u(:) = d(:) / dmag
      fac = lum * (1.0_DP + 4 * albedo / 9) * radius**2 / (4 * d2 * mass) * inv_c
      if (ldrag) then
         acc(:) = fac * ((1.0_DP - dot_product(vrel, u) * inv_c) * u(:) - vrel(:) * inv_c)
      else
         acc(:) = fac * u(:)
      end if

      return
   end function swiftest_radiation_accel_one


   pure module function swiftest_radiation_lit_fraction(rbody, rsrc, rad_src, nocc, rocc, rad_occ) result(f)
      !! author: David A. Minton
      !!
      !! Fraction of a source's light that reaches a body past the bodies that may block it. Each blocker that is nearer to
      !! the body than the source, and whose disk overlaps the source's on the body's sky, hides the fraction given by
      !! swiftest_radiation_occulted_fraction, so that a body in a penumbra sees part of the source. Where several overlap
      !! the source, the visible fractions multiply, which treats them as covering independent parts of it.
      !!
      !! A blocker the body is inside of is passed over. That leaves out the body itself and, as it is no nearer than the
      !! source, the source, so neither needs to be taken out of the list.
      implicit none
      ! Arguments
      real(DP), dimension(NDIM),   intent(in) :: rbody, rsrc
         !! Positions of the lit body and of the source
      real(DP),                    intent(in) :: rad_src
         !! Radius of the source
      integer(I4B),                intent(in) :: nocc
         !! Number of bodies that may block the light
      real(DP), dimension(:,:),    intent(in) :: rocc
         !! Positions of those bodies
      real(DP), dimension(:),      intent(in) :: rad_occ
         !! Radii of those bodies
      ! Result
      real(DP)                                :: f
         !! Fraction of the source's light that reaches the body, between 0 and 1
      ! Internals
      integer(I4B) :: k
      real(DP) :: dist, odist, along, alpha_src, alpha_occ, theta
      real(DP), dimension(NDIM) :: w, o

      f = 1.0_DP
      w(:) = rsrc(:) - rbody(:)
      dist = sqrt(dot_product(w, w))
      if (dist <= 0.0_DP) return
      w(:) = w(:) / dist
      alpha_src = asin(min(1.0_DP, rad_src / dist))
      do k = 1, nocc
         o(:) = rocc(:, k) - rbody(:)
         along = dot_product(o, w)
         if (along <= 0.0_DP) cycle ! Behind the body
         odist = sqrt(dot_product(o, o))
         if ((odist <= rad_occ(k)) .or. (odist >= dist)) cycle
         alpha_occ = asin(rad_occ(k) / odist)
         theta = acos(min(1.0_DP, along / odist))
         if (theta >= alpha_occ + alpha_src) cycle
         f = f * (1.0_DP - swiftest_radiation_occulted_fraction(alpha_occ, alpha_src, theta))
         if (f <= 0.0_DP) then
            f = 0.0_DP
            return
         end if
      end do

      return
   end function swiftest_radiation_lit_fraction


   subroutine radiation_occulters(nbody_system, param, rpl, nocc, rocc, rad_occ)
      !! author: David A. Minton
      !!
      !! The bodies that may block the light of the sources: the central body and the active massive bodies with a radius of
      !! at least RADIATION_SHADOW_MIN_RADIUS (all of them when it is 0), which keeps the search short in a run with many
      !! small massive bodies.
      implicit none
      ! Arguments
      class(swiftest_nbody_system),          intent(in)  :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),            intent(in)  :: param
         !! Current run configuration parameters
      real(DP), dimension(:,:),              intent(in)  :: rpl
         !! Positions of the massive bodies relative to the central body
      integer(I4B),                          intent(out) :: nocc
         !! Number of bodies that may block the light
      real(DP), dimension(:,:), allocatable, intent(out) :: rocc
         !! Their positions relative to the central body
      real(DP), dimension(:),   allocatable, intent(out) :: rad_occ
         !! Their radii
      ! Internals
      integer(I4B) :: i, npl

      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      allocate(rocc(NDIM, npl + 1), rad_occ(npl + 1))
      nocc = 0
      if (nbody_system%cb%radius > 0.0_DP) then
         nocc = 1
         rocc(:, 1) = 0.0_DP
         rad_occ(1) = nbody_system%cb%radius
      end if
      if (npl > 0) then
         associate(pl => nbody_system%pl)
            do i = 1, npl
               if (.not. pl%lmask(i)) cycle
               if ((pl%radius(i) <= 0.0_DP) .or. (pl%radius(i) < param%radiation_shadow_rmin)) cycle
               nocc = nocc + 1
               rocc(:, nocc) = rpl(:, i)
               rad_occ(nocc) = pl%radius(i)
            end do
         end associate
      end if

      return
   end subroutine radiation_occulters


   function radiation_cb_velocity(pl, lbary) result(vbcb)
      !! author: David A. Minton
      !!
      !! The barycentric velocity of the central body, \( -\sum_i m_i v_i / M_0 \), from the barycentric velocities of the
      !! massive bodies, for integrators that carry those; zero otherwise.
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(in) :: pl
         !! Swiftest massive body object
      logical,                      intent(in) :: lbary
         !! The integrator carries barycentric velocities
      ! Result
      real(DP), dimension(NDIM)                :: vbcb
         !! Barycentric velocity of the central body times its G*mass
      ! Internals
      integer(I4B) :: i

      vbcb(:) = 0.0_DP
      if (.not. lbary) return
      do i = 1, pl%nbody
         if (pl%lmask(i)) vbcb(:) = vbcb(:) - pl%Gmass(i) * pl%vb(:, i)
      end do

      return
   end function radiation_cb_velocity


   module subroutine swiftest_radiation_getacch_pl(pl, nbody_system, param, t, lbary, ldrag)
      !! author: David A. Minton
      !!
      !! Adds to pl%ah the radiation pressure and Poynting-Robertson drag on the massive bodies from every light source, each
      !! dimmed by the bodies in its way (swiftest_radiation_accel_one, swiftest_radiation_lit_fraction). A body that is
      !! itself a source is not pushed by its own light. Without ldrag only the radiation pressure is added.
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: pl
         !! Swiftest massive body object (nbody_system%pl)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      logical,                      intent(in)    :: lbary
         !! The integrator carries barycentric velocities (pl%vb), not heliocentric ones
      logical,                      intent(in)    :: ldrag
         !! Include the Poynting-Robertson drag
      ! Internals
      integer(I4B) :: i, s, npl, nsrc, nocc
      real(DP) :: inv_c, alb, f
      real(DP), dimension(NDIM) :: vbcb, d
      real(DP), dimension(:,:), allocatable :: vh, rsrc, vsrc, rocc
      real(DP), dimension(:),   allocatable :: lum, rad_src, rad_occ

      npl = pl%nbody
      if (npl == 0) return
      inv_c = sqrt(param%inv_c2)

      allocate(vh(NDIM, npl))
      if (lbary) then
         vbcb(:) = radiation_cb_velocity(pl, lbary) / nbody_system%cb%Gmass
         do i = 1, npl
            vh(:, i) = pl%vb(:, i) - vbcb(:)
         end do
      else
         vh(:, :) = pl%vh(:, 1:npl)
      end if

      call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, rpl=pl%rh, vpl=vh, vsrc=vsrc)
      if (nsrc == 0) return
      call radiation_occulters(nbody_system, param, pl%rh, nocc, rocc, rad_occ)

      do i = 1, npl
         if (.not. pl%lmask(i)) cycle
         if ((pl%mass(i) <= 0.0_DP) .or. (pl%radius(i) <= 0.0_DP)) cycle
         alb = 0.0_DP
         if (allocated(pl%albedo)) alb = pl%albedo(i)
         do s = 1, nsrc
            d(:) = pl%rh(:, i) - rsrc(:, s)
            if (sqrt(dot_product(d, d)) <= rad_src(s)) cycle ! The body is the source
            f = swiftest_radiation_lit_fraction(pl%rh(:, i), rsrc(:, s), rad_src(s), nocc, rocc, rad_occ)
            if (f <= 0.0_DP) cycle
            pl%ah(:, i) = pl%ah(:, i) + f * swiftest_radiation_accel_one(lum(s), pl%mass(i), pl%radius(i), alb, d, &
                                                                         vh(:, i) - vsrc(:, s), inv_c, ldrag)
         end do
      end do

      return
   end subroutine swiftest_radiation_getacch_pl


   module subroutine swiftest_radiation_getacch_tp(tp, nbody_system, param, t, lbary, ldrag)
      !! author: David A. Minton
      !!
      !! Adds to tp%ah the radiation pressure and Poynting-Robertson drag on the test particles that have a size (see
      !! param%ltp_physical), from every light source, each dimmed by the bodies in its way. A test particle's mass, which
      !! the force needs, is its volume times its density. Without ldrag only the radiation pressure is added.
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: tp
         !! Swiftest test particle object (nbody_system%tp)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current time
      logical,                      intent(in)    :: lbary
         !! The integrator carries barycentric velocities (tp%vb, pl%vb), not heliocentric ones
      logical,                      intent(in)    :: ldrag
         !! Include the Poynting-Robertson drag
      ! Internals
      integer(I4B) :: i, s, npl, ntp, nsrc, nocc
      real(DP) :: inv_c, mass, f
      real(DP), dimension(NDIM) :: vbcb, d, v
      real(DP), dimension(:,:), allocatable :: vhpl, rsrc, vsrc, rocc
      real(DP), dimension(:,:), pointer :: rpl
      real(DP), dimension(:),   allocatable :: lum, rad_src, rad_occ
      real(DP), dimension(NDIM, 0), target :: rnone

      ntp = tp%nbody
      if ((ntp == 0) .or. (.not. param%ltp_physical)) return
      if (.not. allocated(tp%radius)) return
      inv_c = sqrt(param%inv_c2)

      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      vbcb(:) = 0.0_DP
      if (npl > 0) then
         associate(pl => nbody_system%pl)
            rpl => pl%r_at(t)
            allocate(vhpl(NDIM, npl))
            if (lbary) then
               vbcb(:) = radiation_cb_velocity(pl, lbary) / nbody_system%cb%Gmass
               do i = 1, npl
                  vhpl(:, i) = pl%vb(:, i) - vbcb(:)
               end do
            else
               vhpl(:, :) = pl%vh(:, 1:npl)
            end if
         end associate
         call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, rpl=rpl, vpl=vhpl, vsrc=vsrc)
      else
         rpl => rnone
         call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, vsrc=vsrc)
      end if
      if (nsrc == 0) return
      call radiation_occulters(nbody_system, param, rpl, nocc, rocc, rad_occ)

      do i = 1, ntp
         if (.not. tp%lmask(i)) cycle
         if ((tp%radius(i) <= 0.0_DP) .or. (tp%density(i) <= 0.0_DP)) cycle
         mass = tp%density(i) * 4 * PI / 3 * tp%radius(i)**3
         if (lbary) then
            v(:) = tp%vb(:, i) - vbcb(:)
         else
            v(:) = tp%vh(:, i)
         end if
         do s = 1, nsrc
            d(:) = tp%rh(:, i) - rsrc(:, s)
            f = swiftest_radiation_lit_fraction(tp%rh(:, i), rsrc(:, s), rad_src(s), nocc, rocc, rad_occ)
            if (f <= 0.0_DP) cycle
            tp%ah(:, i) = tp%ah(:, i) + f * swiftest_radiation_accel_one(lum(s), mass, tp%radius(i), tp%albedo(i), d, &
                                                                         v(:) - vsrc(:, s), inv_c, ldrag)
         end do
      end do

      return
   end subroutine swiftest_radiation_getacch_tp


   pure function radiation_solve3(a, b) result(x)
      !! author: David A. Minton
      !!
      !! Solution of the 3x3 linear system a x = b, by Cramer's rule
      implicit none
      ! Arguments
      real(DP), dimension(NDIM, NDIM), intent(in) :: a
         !! The matrix
      real(DP), dimension(NDIM),       intent(in) :: b
         !! The right-hand side
      ! Result
      real(DP), dimension(NDIM)                   :: x
         !! The solution
      ! Internals
      real(DP), dimension(NDIM, NDIM) :: inv
      real(DP) :: det

      inv(1, 1) = a(2, 2) * a(3, 3) - a(2, 3) * a(3, 2)
      inv(1, 2) = a(1, 3) * a(3, 2) - a(1, 2) * a(3, 3)
      inv(1, 3) = a(1, 2) * a(2, 3) - a(1, 3) * a(2, 2)
      inv(2, 1) = a(2, 3) * a(3, 1) - a(2, 1) * a(3, 3)
      inv(2, 2) = a(1, 1) * a(3, 3) - a(1, 3) * a(3, 1)
      inv(2, 3) = a(1, 3) * a(2, 1) - a(1, 1) * a(2, 3)
      inv(3, 1) = a(2, 1) * a(3, 2) - a(2, 2) * a(3, 1)
      inv(3, 2) = a(1, 2) * a(3, 1) - a(1, 1) * a(3, 2)
      inv(3, 3) = a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)
      det = a(1, 1) * inv(1, 1) + a(1, 2) * inv(2, 1) + a(1, 3) * inv(3, 1)
      x(:) = matmul(inv, b) / det

      return
   end function radiation_solve3


   subroutine radiation_drag_matrix(nbody_system, param, t, n, lmask, mass, radius, albedo, r, rpl, vpl, dmat, dvec)
      !! author: David A. Minton
      !!
      !! The Poynting-Robertson drag on each body as a linear function of its velocity v relative to the central body,
      !! \( a = d_{vec} - D v \). Each source s at velocity \( v_s \), seen along \( \hat u \) and lit fraction f, adds
      !! \( D_s = k_s (I + \hat u \hat u^T) \) to D and \( D_s v_s \) to \( d_{vec} \), with \( k_s = f L Q_{pr} R^2 /
      !! (4 d^2 m c^2) \) (swiftest_radiation_accel_one). D is symmetric and positive definite.
      implicit none
      ! Arguments
      class(swiftest_nbody_system),       intent(in)  :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),         intent(in)  :: param
         !! Current run configuration parameters
      real(DP),                           intent(in)  :: t
         !! Time of the positions
      integer(I4B),                       intent(in)  :: n
         !! Number of bodies
      logical,  dimension(:),             intent(in)  :: lmask
         !! Bodies to include
      real(DP), dimension(:),             intent(in)  :: mass, radius, albedo
         !! Mass, radius and Bond albedo of each body (a body without a positive mass and radius feels no drag)
      real(DP), dimension(:,:),           intent(in)  :: r
         !! Positions of the bodies relative to the central body
      real(DP), dimension(:,:),           intent(in)  :: rpl, vpl
         !! Positions and velocities of the massive bodies relative to the central body
      real(DP), dimension(:,:,:),         intent(out) :: dmat
         !! D for each body
      real(DP), dimension(:,:),           intent(out) :: dvec
         !! d_vec for each body
      ! Internals
      integer(I4B) :: i, s, j, nsrc, nocc
      real(DP) :: inv_c, f, d2, k
      real(DP), dimension(NDIM) :: d, u
      real(DP), dimension(NDIM, NDIM) :: ds
      real(DP), dimension(:,:), allocatable :: rsrc, vsrc, rocc
      real(DP), dimension(:),   allocatable :: lum, rad_src, rad_occ

      dmat(:, :, 1:n) = 0.0_DP
      dvec(:, 1:n) = 0.0_DP
      inv_c = sqrt(param%inv_c2)
      call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, rpl=rpl, vpl=vpl, vsrc=vsrc)
      if (nsrc == 0) return
      call radiation_occulters(nbody_system, param, rpl, nocc, rocc, rad_occ)
      do i = 1, n
         if (.not. lmask(i)) cycle
         if ((mass(i) <= 0.0_DP) .or. (radius(i) <= 0.0_DP)) cycle
         do s = 1, nsrc
            d(:) = r(:, i) - rsrc(:, s)
            d2 = dot_product(d, d)
            if (sqrt(d2) <= rad_src(s)) cycle ! The body is the source
            f = swiftest_radiation_lit_fraction(r(:, i), rsrc(:, s), rad_src(s), nocc, rocc, rad_occ)
            if (f <= 0.0_DP) cycle
            u(:) = d(:) / sqrt(d2)
            k = f * lum(s) * (1.0_DP + 4 * albedo(i) / 9) * radius(i)**2 / (4 * d2 * mass(i)) * param%inv_c2
            do j = 1, NDIM
               ds(:, j) = k * u(:) * u(j)
               ds(j, j) = ds(j, j) + k
            end do
            dmat(:, :, i) = dmat(:, :, i) + ds(:, :)
            dvec(:, i) = dvec(:, i) + matmul(ds, vsrc(:, s))
         end do
      end do

      return
   end subroutine radiation_drag_matrix


   module subroutine swiftest_radiation_velocity_step_pl(pl, nbody_system, param, t, h, lbary)
      !! author: David A. Minton
      !!
      !! Advances the velocities of the massive bodies by h under the forces that depend on their velocities, the
      !! Poynting-Robertson drag and the Yarkovsky force, with the positions held fixed. The symplectic integrators apply
      !! this for half a step at each end of a step, around their kicks and drifts, so that the step stays time-symmetric
      !! and second order while its gravitational part stays symplectic: a velocity-dependent force cannot go in a kick,
      !! which must depend on the positions alone.
      !!
      !! The step is the implicit midpoint rule, \( v' = v + h\, a((v + v')/2) \), which is time-symmetric. The drag is linear
      !! in the velocity, \( a = d_{vec} - D v \) (radiation_drag_matrix), so for it the rule is solved exactly,
      !!
      !! \[ (I + hD/2)\, v' = (I - hD/2)\, v + h\,(d_{vec} + a_Y), \]
      !!
      !! and the Yarkovsky acceleration \( a_Y \) is taken at the midpoint velocity by a second pass. Both forces change the
      !! velocity over a step by a tiny fraction of it, so the second pass leaves an error far below rounding.
      !!
      !! The work each force does is booked into the energy ledger exactly, from the velocities halfway through the step
      !! (see swiftest_util_book_ledger_kick_system).
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: pl
         !! Swiftest massive body object (nbody_system%pl)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the positions
      real(DP),                     intent(in)    :: h
         !! Length of the step
      logical,                      intent(in)    :: lbary
         !! The integrator carries barycentric velocities (pl%vb), not heliocentric ones (pl%vh)
      ! Internals
      integer(I4B) :: i, j, iter, npl, niter, id
      real(DP), dimension(NDIM) :: vbcb
      real(DP), dimension(NDIM, NDIM) :: amat, bmat
      real(DP), dimension(:,:),   allocatable :: v0, vnew, vmid, dvec, ay, albedo_tmp
      real(DP), dimension(:,:,:), allocatable :: dmat
      real(DP), dimension(:),     allocatable :: alb

      npl = pl%nbody
      if (npl == 0) return
      if (.not. (param%lradiation .or. param%lyarkovsky)) return

      ! Velocities relative to the central body
      allocate(v0(NDIM, npl), vnew(NDIM, npl), vmid(NDIM, npl), dvec(NDIM, npl), ay(NDIM, npl), dmat(NDIM, NDIM, npl))
      if (lbary) then
         vbcb(:) = radiation_cb_velocity(pl, lbary) / nbody_system%cb%Gmass
         do i = 1, npl
            v0(:, i) = pl%vb(:, i) - vbcb(:)
         end do
      else
         v0(:, :) = pl%vh(:, 1:npl)
      end if

      if (param%lradiation) then
         allocate(alb(npl))
         alb(:) = 0.0_DP
         if (allocated(pl%albedo)) alb(:) = pl%albedo(1:npl)
         call radiation_drag_matrix(nbody_system, param, t, npl, pl%lmask, pl%mass, pl%radius, alb, pl%rh, pl%rh, v0, &
                                    dmat, dvec)
      else
         dmat(:, :, :) = 0.0_DP
         dvec(:, :) = 0.0_DP
      end if

      niter = 1
      if (param%lyarkovsky) niter = 2
      vmid(:, :) = v0(:, :)
      ay(:, :) = 0.0_DP
      do iter = 1, niter
         if (param%lyarkovsky) then
            ay(:, :) = 0.0_DP
            call swiftest_yarkovsky_accel(nbody_system, param, t, npl, pl%lmask, pl%mass, pl%radius, pl%rh, vmid, pl%rot, &
                                          pl%emissivity, pl%gamma, pl%albedo, pl%rot_k, pl%rh, v0, ay)
         end if
         do i = 1, npl
            if (.not. pl%lmask(i)) then
               vnew(:, i) = v0(:, i)
               cycle
            end if
            amat(:, :) = 0.5_DP * h * dmat(:, :, i)
            bmat(:, :) = -amat(:, :)
            do j = 1, NDIM
               amat(j, j) = amat(j, j) + 1.0_DP
               bmat(j, j) = bmat(j, j) + 1.0_DP
            end do
            vnew(:, i) = radiation_solve3(amat, matmul(bmat, v0(:, i)) + h * (dvec(:, i) + ay(:, i)))
            vmid(:, i) = 0.5_DP * (v0(:, i) + vnew(:, i))
         end do
      end do

      ! Book the work of each force from the velocities halfway through, before the velocities change
      if (param%lenergy) then
         if (param%lyarkovsky) then
            if (nbody_system%ledger_id_yarkovsky == 0) &
               nbody_system%ledger_id_yarkovsky = nbody_system%get_ledger_id("yarkovsky")
            call radiation_book(nbody_system, pl, lbary, h * ay, vnew - v0, nbody_system%ledger_id_yarkovsky)
         end if
         if (param%lradiation) then
            if (nbody_system%ledger_id_radiation == 0) &
               nbody_system%ledger_id_radiation = nbody_system%get_ledger_id("radiation")
            call radiation_book(nbody_system, pl, lbary, vnew - v0 - h * ay, vnew - v0, nbody_system%ledger_id_radiation)
         end if
      end if

      do i = 1, npl
         if (.not. pl%lmask(i)) cycle
         if (lbary) then
            pl%vb(:, i) = pl%vb(:, i) + (vnew(:, i) - v0(:, i))
         else
            pl%vh(:, i) = vnew(:, i)
         end if
      end do

      return
   end subroutine swiftest_radiation_velocity_step_pl


   subroutine radiation_book(nbody_system, pl, lbary, dvpart, dvtot, id)
      !! author: David A. Minton
      !!
      !! Books the work done and torque applied by one force over a velocity step of the massive bodies, which changes
      !! their velocities by dvtot, dvpart of it from this force. The kinetic energy is quadratic in the velocities, so its
      !! change is exactly \( \sum_i m_i (v_{i,mid} - w_{mid}) \cdot \Delta v_i \), with the offset w of
      !! swiftest_util_book_ledger_kick_system. Call it before the velocities are changed.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_pl),           intent(in)    :: pl
         !! Massive bodies, with their velocities from before the step
      logical,                      intent(in)    :: lbary
         !! The integrator carries barycentric velocities (pl%vb), not heliocentric ones (pl%vh)
      real(DP), dimension(:,:),     intent(in)    :: dvpart, dvtot
         !! Change of each velocity from this force, and from all of them
      integer(I4B),                 intent(in)    :: id
         !! Ledger entry of the force
      ! Internals
      integer(I4B) :: i, npl
      real(DP) :: GMsum, dE
      real(DP), dimension(NDIM) :: wsum, csum, w, c, dL
      real(DP), dimension(:,:), allocatable :: vmid

      npl = pl%nbody
      allocate(vmid(NDIM, npl))
      GMsum = 0.0_DP
      wsum(:) = 0.0_DP
      csum(:) = 0.0_DP
      do i = 1, npl
         if (.not. pl%lmask(i)) cycle
         if (lbary) then
            vmid(:, i) = pl%vb(:, i) + 0.5_DP * dvtot(:, i)
         else
            vmid(:, i) = pl%vh(:, i) + 0.5_DP * dvtot(:, i)
         end if
         GMsum = GMsum + pl%Gmass(i)
         wsum(:) = wsum(:) + pl%Gmass(i) * vmid(:, i)
         csum(:) = csum(:) + pl%Gmass(i) * pl%rh(:, i)
      end do
      if (lbary) then
         w(:) = -wsum(:) / nbody_system%cb%Gmass
         c(:) = 0.0_DP
      else
         w(:) = wsum(:) / (nbody_system%cb%Gmass + GMsum)
         c(:) = csum(:) / (nbody_system%cb%Gmass + GMsum)
      end if
      dE = 0.0_DP
      dL(:) = 0.0_DP
      do i = 1, npl
         if (.not. pl%lmask(i)) cycle
         dE = dE + pl%mass(i) * dot_product(vmid(:, i) - w(:), dvpart(:, i))
         dL(:) = dL(:) + pl%mass(i) * ((pl%rh(:, i) - c(:)) .cross. dvpart(:, i))
      end do
      call nbody_system%book_ledger(id, dE=dE, dL=dL)

      return
   end subroutine radiation_book


   module subroutine swiftest_radiation_velocity_step_tp(tp, nbody_system, param, t, h, lbary, vbcb)
      !! author: David A. Minton
      !!
      !! Advances the velocities of the test particles by h under the Poynting-Robertson drag, the Yarkovsky force and the
      !! migration drag -v / (2 tau_a), with the positions held fixed, as swiftest_radiation_velocity_step_pl does for the
      !! massive bodies. The migration drag needs no physical properties: it shrinks the semimajor axis as exp(-t / tau_a)
      !! and, averaged over an orbit, leaves the eccentricity unchanged; it lies in the orbit plane, so it never tilts it.
      !! The damping of the random part of the orbits (swiftest_damping_matrix) is a drag of the same kind. The massive bodies are where they were at time t (pl%r_at); a luminous massive body moves the drag with its
      !! velocity, taken as it is now.
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: tp
         !! Swiftest test particle object (nbody_system%tp)
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time of the positions
      real(DP),                     intent(in)    :: h
         !! Length of the step
      logical,                      intent(in)    :: lbary
         !! The integrator carries barycentric velocities (tp%vb), not heliocentric ones (tp%vh)
      real(DP), dimension(:),       intent(in), optional :: vbcb
         !! Barycentric velocity of the central body, with lbary
      ! Internals
      integer(I4B) :: i, j, iter, niter, npl, ntp
      logical :: lphys, lmig, ldamp
      real(DP), dimension(NDIM) :: vcb
      real(DP), dimension(NDIM, NDIM) :: amat, bmat
      real(DP), dimension(:,:),   allocatable :: v0, vnew, vmid, dvec, ay, vhpl
      real(DP), dimension(:,:,:), allocatable :: dmat
      real(DP), dimension(:),     allocatable :: mass
      logical,  dimension(:),     allocatable :: ldamped
      real(DP), dimension(:,:), pointer :: rpl
      real(DP), dimension(NDIM, 0), target :: rnone

      ntp = tp%nbody
      if (ntp == 0) return
      lphys = (param%lradiation .or. param%lyarkovsky) .and. param%ltp_physical .and. allocated(tp%radius)
      lmig = param%ltp_migration .and. allocated(tp%tau_a)
      ldamp = param%ltp_damping
      if (.not. (lphys .or. lmig .or. ldamp)) return

      vcb(:) = 0.0_DP
      if (lbary .and. present(vbcb)) vcb(:) = vbcb(:)
      allocate(v0(NDIM, ntp), vnew(NDIM, ntp), vmid(NDIM, ntp), dvec(NDIM, ntp), ay(NDIM, ntp), &
               dmat(NDIM, NDIM, ntp), mass(ntp), ldamped(ntp))
      do i = 1, ntp
         if (lbary) then
            v0(:, i) = tp%vb(:, i) - vcb(:)
         else
            v0(:, i) = tp%vh(:, i)
         end if
         mass(i) = 0.0_DP
         if (lphys) then
            if (tp%density(i) > 0.0_DP) mass(i) = tp%density(i) * 4 * PI / 3 * tp%radius(i)**3
         end if
      end do

      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      if (npl > 0) then
         rpl => nbody_system%pl%r_at(t)
         allocate(vhpl(NDIM, npl))
         vhpl(:, :) = nbody_system%pl%vh(:, 1:npl)
      else
         rpl => rnone
         allocate(vhpl(NDIM, 0))
      end if

      if (param%lradiation .and. lphys) then
         call radiation_drag_matrix(nbody_system, param, t, ntp, tp%lmask, mass, tp%radius, tp%albedo, tp%rh, rpl, vhpl, &
                                    dmat, dvec)
      else
         dmat(:, :, :) = 0.0_DP
         dvec(:, :) = 0.0_DP
      end if

      ! The migration drag -v / (2 tau_a) adds I / (2 tau_a) to the drag matrix
      if (lmig) then
         do i = 1, ntp
            if (tp%tau_a(i) == 0.0_DP) cycle
            do j = 1, NDIM
               dmat(j, j, i) = dmat(j, j, i) + 0.5_DP / tp%tau_a(i)
            end do
         end do
      end if

      ! The damping of the random part of each test particle's orbit, relative to the mean orbit of its annulus
      if (ldamp) then
         call swiftest_damping_matrix(nbody_system, param, ntp, tp%lmask, tp%rh, v0, dmat, dvec, ldamped)
      else
         ldamped(:) = .false.
      end if

      ! The Yarkovsky force depends on the velocity through the seasons, so it is taken halfway through, as for the
      ! massive bodies
      niter = 1
      if (param%lyarkovsky .and. lphys) niter = 2
      vmid(:, :) = v0(:, :)
      ay(:, :) = 0.0_DP
      do iter = 1, niter
         if (param%lyarkovsky .and. lphys) then
            ay(:, :) = 0.0_DP
            call swiftest_yarkovsky_accel(nbody_system, param, t, ntp, tp%lmask, mass, tp%radius, tp%rh, vmid, tp%rot, &
                                          tp%emissivity, tp%gamma, tp%albedo, tp%rot_k, rpl, vhpl, ay)
         end if
         do i = 1, ntp
            if (.not. radiation_tp_forced(i)) then
               vnew(:, i) = v0(:, i)
               cycle
            end if
            amat(:, :) = 0.5_DP * h * dmat(:, :, i)
            bmat(:, :) = -amat(:, :)
            do j = 1, NDIM
               amat(j, j) = amat(j, j) + 1.0_DP
               bmat(j, j) = bmat(j, j) + 1.0_DP
            end do
            vnew(:, i) = radiation_solve3(amat, matmul(bmat, v0(:, i)) + h * (dvec(:, i) + ay(:, i)))
            vmid(:, i) = 0.5_DP * (v0(:, i) + vnew(:, i))
         end do
      end do

      do i = 1, ntp
         if (.not. radiation_tp_forced(i)) cycle
         if (lbary) then
            tp%vb(:, i) = tp%vb(:, i) + (vnew(:, i) - v0(:, i))
         else
            tp%vh(:, i) = vnew(:, i)
         end if
      end do

      return

   contains

      logical function radiation_tp_forced(k)
         !! Whether test particle k feels any of the forces: it is active, and has a mass, a migration timescale or damping
         integer(I4B), intent(in) :: k
         radiation_tp_forced = tp%lmask(k) .and. (mass(k) > 0.0_DP)
         if (lmig .and. tp%lmask(k)) radiation_tp_forced = radiation_tp_forced .or. (tp%tau_a(k) /= 0.0_DP)
         radiation_tp_forced = radiation_tp_forced .or. ldamped(k)
      end function radiation_tp_forced

   end subroutine swiftest_radiation_velocity_step_tp


   module subroutine swiftest_radiation_sources(nbody_system, t, lexclude_cb, nsrc, rsrc, lum, radius, rpl, vpl, vsrc, &
                                                src_id, gm_src)
      !! author: David A. Minton
      !!
      !! The light sources of a system at time t, with their positions relative to the central body: the central body and
      !! the massive bodies that have a positive luminosity, and the luminous bodies of the external perturber simulation,
      !! at their interpolated positions. Only the luminosity is given by the user; where each source is, and how large,
      !! comes from the simulation. The velocities, which Poynting-Robertson drag needs, come the same way: those of the
      !! external perturbers from the derivative of their spline (swiftest_ext_pert_velocity).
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
      real(DP), dimension(:,:), optional,    intent(in)  :: rpl, vpl
         !! Positions and velocities of the massive bodies relative to the central body at time t (default pl%rh, pl%vh)
      real(DP), dimension(:,:), allocatable, optional, intent(out) :: vsrc
         !! Velocity of each source relative to the central body
      integer(I4B), dimension(:), allocatable, optional, intent(out) :: src_id
         !! Which body each source is: 0 for the central body, i for massive body i, -k for external perturber k
      real(DP), dimension(:), allocatable, optional, intent(out) :: gm_src
         !! G*mass of each source
      ! Internals
      integer(I4B) :: i, k, nmax, npl
      real(DP) :: GMtot
      real(DP), dimension(NDIM) :: voffset
      real(DP), dimension(:,:), allocatable :: rp, vp, rpl_t, vpl_t
      logical :: lvel

      lvel = present(vsrc)
      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      allocate(rpl_t(NDIM, npl), vpl_t(NDIM, npl))
      if (npl > 0) then
         if (present(rpl)) then
            rpl_t(:, :) = rpl(:, 1:npl)
         else
            rpl_t(:, :) = nbody_system%pl%rh(:, 1:npl)
         end if
         if (present(vpl)) then
            vpl_t(:, :) = vpl(:, 1:npl)
         else if (lvel) then
            vpl_t(:, :) = nbody_system%pl%vh(:, 1:npl)
         end if
      end if
      nmax = 1 + npl
      if (allocated(nbody_system%ext_pert)) nmax = nmax + nbody_system%ext_pert%npert
      allocate(rsrc(NDIM, nmax), lum(nmax), radius(nmax))
      if (lvel) allocate(vsrc(NDIM, nmax))
      if (present(src_id)) allocate(src_id(nmax))
      if (present(gm_src)) allocate(gm_src(nmax))
      nsrc = 0

      associate(cb => nbody_system%cb)
         if (.not. lexclude_cb .and. cb%luminosity > 0.0_DP) then
            nsrc = nsrc + 1
            rsrc(:, nsrc) = 0.0_DP
            lum(nsrc) = cb%luminosity
            radius(nsrc) = cb%radius
            if (lvel) vsrc(:, nsrc) = 0.0_DP
            if (present(src_id)) src_id(nsrc) = 0
            if (present(gm_src)) gm_src(nsrc) = cb%Gmass
         end if
      end associate

      if (npl > 0) then
         associate(pl => nbody_system%pl)
            if (allocated(pl%luminosity)) then
               do i = 1, npl
                  if (pl%luminosity(i) <= 0.0_DP) cycle
                  nsrc = nsrc + 1
                  rsrc(:, nsrc) = rpl_t(:, i)
                  lum(nsrc) = pl%luminosity(i)
                  radius(nsrc) = pl%radius(i)
                  if (lvel) vsrc(:, nsrc) = vpl_t(:, i)
                  if (present(src_id)) src_id(nsrc) = i
                  if (present(gm_src)) gm_src(nsrc) = pl%Gmass(i)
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
                                                         rpl_t, rp)
                  else
                     call swiftest_ext_pert_positions_cb(ext_pert, t, nbody_system%cb%Gmass, 0, [0.0_DP], &
                                                         reshape([0.0_DP], [NDIM, 0]), rp)
                  end if
                  if (lvel) then
                     ! The perturbers move with the host, the barycenter of this system; the central body moves about it at
                     ! -sum(m_j v_j) / M
                     allocate(vp(NDIM, ext_pert%npert))
                     call swiftest_ext_pert_velocity(ext_pert, t, vp)
                     GMtot = nbody_system%cb%Gmass
                     voffset(:) = 0.0_DP
                     do i = 1, npl
                        GMtot = GMtot + nbody_system%pl%Gmass(i)
                        voffset(:) = voffset(:) + nbody_system%pl%Gmass(i) * vpl_t(:, i)
                     end do
                     voffset(:) = voffset(:) / GMtot
                  end if
                  do k = 1, ext_pert%npert
                     if (ext_pert%luminosity(k) <= 0.0_DP) cycle
                     nsrc = nsrc + 1
                     rsrc(:, nsrc) = rp(:, k)
                     lum(nsrc) = ext_pert%luminosity(k)
                     radius(nsrc) = ext_pert%radius(k)
                     if (lvel) vsrc(:, nsrc) = vp(:, k) + voffset(:)
                     if (present(src_id)) src_id(nsrc) = -k
                     if (present(gm_src)) gm_src(nsrc) = ext_pert%Gmass(k)
                  end do
               end if
            end if
         end associate
      end if

      return
   end subroutine swiftest_radiation_sources


   module subroutine swiftest_radiation_check_sources(nbody_system, param)
      !! author: David A. Minton
      !!
      !! Radiation pressure and the Yarkovsky force need a light source: a luminous central body or massive body, or a
      !! luminous body of an external perturber simulation. And a test particle with a size needs a density, which gives it
      !! the mass the force divides by. Without either the run stops here rather than run without the force it asked for.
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
      character(len=:), allocatable :: force

      if (param%lradiation .and. param%lyarkovsky) then
         force = "Radiation pressure and the Yarkovsky force need"
      else if (param%lradiation) then
         force = "Radiation pressure needs"
      else
         force = "The Yarkovsky force needs"
      end if

      call swiftest_radiation_sources(nbody_system, nbody_system%t, .false., nsrc, rsrc, lum, radius)
      if (nsrc == 0) then
         write(param%display_unit, *) force // " a light source: give a body a luminosity, for example the Sun as the " &
                                      // "central body or in an external perturber simulation"
         call base_util_exit(FAILURE, param%display_unit)
      end if
      if (param%ltp_physical .and. allocated(nbody_system%tp)) then
         associate(tp => nbody_system%tp, ntp => nbody_system%tp%nbody)
            if (ntp > 0 .and. allocated(tp%radius) .and. allocated(tp%density)) then
               if (any((tp%radius(1:ntp) > 0.0_DP) .and. .not. (tp%density(1:ntp) > 0.0_DP))) then
                  write(param%display_unit, *) force // " a density for every test particle with a radius, to give it " &
                                               // "a mass"
                  call base_util_exit(FAILURE, param%display_unit)
               end if
            end if
         end associate
      end if

      return
   end subroutine swiftest_radiation_check_sources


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
