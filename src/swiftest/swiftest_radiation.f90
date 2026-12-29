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
!!  - Yarkovsky effect, with a thermal state along the spin axis that brings in the seasonal, planetary Yarkovsky and
!!    Yarkovsky-Schach (eclipse) effects

submodule (swiftest) s_swiftest_radiation

   integer(I4B), parameter :: FACET_PARALLEL_MIN = 1024
      !! Fewest facets worth a team of threads for their shadow rays

   integer(I4B), parameter :: FACET_BLOCK = 64
      !! Facets worked on together by the vectorized loops
   integer(I4B), parameter :: MAX_BEAMS = 16
      !! Most beams kept for a mesh. Sources beyond this share them, and are worked out again each time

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

   pure function radiation_monopole_factor(rad_src, distance) result(psi)
      !! author: David A. Minton
      !!
      !! Ratio of the mean flux through a small sphere at a distance d from a uniformly bright spherical source of radius
      !! \( R_s \) to that of a point source of the same luminosity (Vokrouhlicky et al. 2007, Eq. 6 and Appendix A):
      !!
      !! \[ \frac{\psi}{x^2} = \frac{2 (1 - \sqrt{1 - x^2})}{x^2} = \frac{2}{1 + \sqrt{1 - x^2}}, \quad x = R_s / d. \]
      !!
      !! A near source lights more than half of the sphere, so it heats it more than a point source would. Only the mean
      !! temperature feels this: the flux vector of a uniformly bright sphere is that of a point source at its centre, so
      !! the force does not.
      implicit none
      real(DP), intent(in) :: rad_src, distance
         !! Radius of the source and distance from its centre
      real(DP) :: psi
         !! The ratio, between 1 (far) and 2 (at the surface)
      real(DP) :: x2

      x2 = min(1.0_DP, (rad_src / distance)**2)
      psi = 2.0_DP / (1.0_DP + sqrt(1.0_DP - x2))
   end function radiation_monopole_factor


   pure subroutine thermal_layers(radius, d1, ratio, ro, ri, rc)
      !! author: David A. Minton
      !!
      !! Radial layers of a body's thermal state, from the surface inward: the first is d1 thick, and each is ratio times as
      !! thick as the one above it. They reach the centre unless the body is so much larger than d1 that ratio was capped, in
      !! which case the deepest layer ends where the temperature wave of the slowest heating has long died out.
      implicit none
      real(DP), intent(in) :: radius, d1, ratio
         !! Radius of the body, thickness of the surface layer, and ratio of the thickness of each layer to the next
      real(DP), dimension(:), intent(out) :: ro, ri, rc
         !! Outer, inner and middle radius of each layer, one element per layer
      integer(I4B) :: k, nlayer
      real(DP) :: d

      nlayer = size(ro)
      d = d1
      ro(1) = radius
      do k = 1, nlayer
         if (k > 1) ro(k) = ri(k - 1)
         ri(k) = max(0.0_DP, ro(k) - d)
         rc(k) = 0.5_DP * (ro(k) + ri(k))
         d = d * ratio
      end do
      ri(nlayer) = max(0.0_DP, ri(nlayer))
      if (ri(nlayer) < 1e-9_DP * radius) ri(nlayer) = 0.0_DP
   end subroutine thermal_layers


   pure subroutine thermal_operator(radius, conductivity, rho_cp, h, d1, ratio, cap, adiag, aoff, b1, ws, wq)
      !! author: David A. Minton
      !!
      !! Finite-volume form of the heat equation for the part of a sphere's temperature that varies as the cosine of the
      !! angle from its spin axis, \( T(r, \theta) = u(r) \cos\theta \) (the degree-1 term along the axis), per steradian:
      !!
      !! \[ \rho C \frac{\partial u}{\partial t} = \frac{K}{r^2} \frac{\partial}{\partial r}\left(r^2
      !!    \frac{\partial u}{\partial r}\right) - \frac{2 K u}{r^2}, \qquad K \frac{\partial u}{\partial r}\Big|_R = q - h u_s, \]
      !!
      !! where q is the degree-1 term of the absorbed flux and \( h = 4\epsilon\sigma T^3 \) linearizes the thermal emission
      !! about the mean temperature T (Vokrouhlicky 1998, 1999). In matrix form, \( C \dot{u} = -A u + b\, q \), with C =
      !! cap diagonal and A tridiagonal (adiag on the diagonal, aoff between each layer and the next). The surface
      !! temperature is \( u_s = w_s u_1 + w_q q \), from the flux through the half layer above the first layer's middle.
      implicit none
      real(DP), intent(in) :: radius, conductivity, rho_cp, h, d1, ratio
         !! Radius, thermal conductivity, volumetric heat capacity, emission coefficient, surface layer, and layer ratio
      real(DP), dimension(:), intent(out) :: cap, adiag, aoff
         !! Heat capacity of each layer, and the diagonal and off-diagonal of the operator, one element per layer
      real(DP), intent(out) :: b1, ws, wq
         !! Weight of the heating in the first layer, and weights of the first layer and of the heating in the surface
         !! temperature
      real(DP), dimension(size(cap)) :: ro, ri, rc
      real(DP) :: g, delta, cw
      integer(I4B) :: k, nlayer

      nlayer = size(cap)
      call thermal_layers(radius, d1, ratio, ro, ri, rc)
      do k = 1, nlayer
         cap(k) = rho_cp * (ro(k)**3 - ri(k)**3) / 3
         adiag(k) = 2 * conductivity * (ro(k) - ri(k))
         aoff(k) = 0.0_DP
      end do
      do k = 1, nlayer - 1
         g = conductivity * ri(k)**2 / (rc(k) - rc(k + 1))
         adiag(k) = adiag(k) + g
         adiag(k + 1) = adiag(k + 1) + g
         aoff(k) = -g
      end do
      delta = radius - rc(1)
      cw = 1.0_DP / (1.0_DP + h * delta / conductivity)
      adiag(1) = adiag(1) + radius**2 * h * cw
      b1 = radius**2 * cw
      ws = (conductivity / delta) / (h + conductivity / delta)
      wq = 1.0_DP / (h + conductivity / delta)
   end subroutine thermal_operator


   pure subroutine thermal_solve(cap, adiag, aoff, alpha, rhs, x)
      !! author: David A. Minton
      !!
      !! Solves the tridiagonal system \( (C + \alpha A) x = rhs \) (Thomas algorithm; the matrix is diagonally dominant).
      implicit none
      real(DP), dimension(:), intent(in) :: cap, adiag, aoff, rhs
      real(DP), intent(in) :: alpha
      real(DP), dimension(:), intent(out) :: x
      real(DP), dimension(size(cap)) :: c, d
      real(DP) :: m
      integer(I4B) :: k, nlayer

      nlayer = size(cap)
      m = cap(1) + alpha * adiag(1)
      c(1) = alpha * aoff(1) / m
      d(1) = rhs(1) / m
      do k = 2, nlayer
         m = cap(k) + alpha * adiag(k) - alpha * aoff(k - 1) * c(k - 1)
         c(k) = alpha * aoff(k) / m
         d(k) = (rhs(k) - alpha * aoff(k - 1) * d(k - 1)) / m
      end do
      x(nlayer) = d(nlayer)
      do k = nlayer - 1, 1, -1
         x(k) = d(k) - c(k) * x(k + 1)
      end do
   end subroutine thermal_solve


   pure subroutine thermal_advance(radius, conductivity, rho_cp, h, d1, ratio, u0, q0, q1, dt, u1, us)
      !! author: David A. Minton
      !!
      !! Advances the layer temperatures u0 over dt, with the heating changing linearly from q0 to q1, by TR-BDF2 (Bank et al.
      !! 1985): a trapezoidal stage to \( \gamma\,dt \), \( \gamma = 2 - \sqrt{2} \), then a second-order backward
      !! difference. It is second order, also in the stiff thin layers near the surface (its stages are second order, so a
      !! changing boundary heating does not reduce it), and L-stable, so those layers, which relax much faster than a step,
      !! follow the heating without ringing. Returns the new temperatures and the surface temperature.
      implicit none
      real(DP), intent(in) :: radius, conductivity, rho_cp, h, d1, ratio
         !! Body and layer properties (see thermal_operator)
      real(DP), dimension(:), intent(in) :: u0
         !! Temperatures of the layers at the start
      real(DP), intent(in) :: q0, q1, dt
         !! Heating at the start and at the end, and the time to advance
      real(DP), dimension(:), intent(out) :: u1
         !! Temperatures of the layers at the end
      real(DP), intent(out) :: us
         !! Surface temperature at the end
      real(DP), parameter :: gam = 2.0_DP - sqrt(2.0_DP)
      real(DP), parameter :: g2 = (1.0_DP - gam) / (2.0_DP - gam)
      real(DP), parameter :: w1 = 1.0_DP / (gam * (2.0_DP - gam)), w0 = (1.0_DP - gam)**2 / (gam * (2.0_DP - gam))
      real(DP), dimension(size(u0)) :: cap, adiag, aoff, rhs, au, ug
      real(DP) :: b1, ws, wq, alpha, qg
      integer(I4B) :: k

      call thermal_operator(radius, conductivity, rho_cp, h, d1, ratio, cap, adiag, aoff, b1, ws, wq)
      if (dt <= 0.0_DP) then
         u1(:) = u0(:)
         us = ws * u1(1) + wq * q1
         return
      end if

      ! Trapezoidal stage
      alpha = 0.5_DP * gam * dt
      qg = q0 + gam * (q1 - q0)
      au(:) = adiag(:) * u0(:)
      do k = 1, size(u0) - 1
         au(k) = au(k) + aoff(k) * u0(k + 1)
         au(k + 1) = au(k + 1) + aoff(k) * u0(k)
      end do
      rhs(:) = cap(:) * u0(:) - alpha * au(:)
      rhs(1) = rhs(1) + alpha * b1 * (q0 + qg)
      call thermal_solve(cap, adiag, aoff, alpha, rhs, ug)

      ! Backward difference stage
      alpha = g2 * dt
      rhs(:) = cap(:) * (w1 * ug(:) - w0 * u0(:))
      rhs(1) = rhs(1) + alpha * b1 * q1
      call thermal_solve(cap, adiag, aoff, alpha, rhs, u1)
      us = ws * u1(1) + wq * q1
   end subroutine thermal_advance


   pure function volumetric_heat_capacity(heat_capacity, mass, radius, rho_cp_default) result(rho_cp)
      !! author: David A. Minton
      !!
      !! The volumetric heat capacity rho C of a body for its thermal state: its specific heat capacity times its bulk
      !! density, mass / (4/3 pi radius**3), or the run's YARKOVSKY_RHO_CP when the body has no heat capacity of its own.
      implicit none
      real(DP), intent(in) :: heat_capacity
         !! Specific heat capacity of the body (DU**2 / TU**2 per kelvin), or 0
      real(DP), intent(in) :: mass, radius
         !! Mass and radius of the body
      real(DP), intent(in) :: rho_cp_default
         !! Volumetric heat capacity of the run, in system units
      real(DP) :: rho_cp

      rho_cp = rho_cp_default
      if (heat_capacity > 0.0_DP .and. radius > 0.0_DP) rho_cp = heat_capacity * mass / (4 * PI / 3 * radius**3)

      return
   end function volumetric_heat_capacity


   pure subroutine thermal_init_layers(radius, conductivity, rho_cp, dt, nlayer, d1, ratio)
      !! author: David A. Minton
      !!
      !! Chooses the layers of a new thermal state. The surface layer is half the depth to which heat diffuses in a step,
      !! \( \sqrt{\kappa\,dt/\pi} \), \( \kappa = K/\rho C \), so the fastest heating a step can follow is resolved; the layers
      !! then thicken geometrically to the centre, which the default 32 layers reach for any body of interest. A body
      !! thinner than that has equal layers.
      implicit none
      real(DP), intent(in) :: radius, conductivity, rho_cp, dt
         !! Radius, thermal conductivity, volumetric heat capacity, and step
      integer(I4B), intent(in) :: nlayer
         !! Number of layers
      real(DP), intent(out) :: d1, ratio
         !! Thickness of the surface layer, and ratio of the thickness of each layer to the next
      real(DP), parameter :: RATIO_MAX = 1.4_DP
      real(DP) :: lo, hi, mid
      integer(I4B) :: it

      d1 = 0.5_DP * sqrt(conductivity / rho_cp * abs(dt) / PI)
      if ((nlayer * d1 >= radius) .or. (d1 <= 0.0_DP)) then
         d1 = radius / nlayer
         ratio = 1.0_DP
         return
      end if
      if (d1 * (RATIO_MAX**nlayer - 1.0_DP) / (RATIO_MAX - 1.0_DP) <= radius) then
         ratio = RATIO_MAX
         return
      end if
      lo = 1.0_DP
      hi = RATIO_MAX
      do it = 1, 100
         mid = 0.5_DP * (lo + hi)
         if (d1 * (mid**nlayer - 1.0_DP) / (mid - 1.0_DP) < radius) then
            lo = mid
         else
            hi = mid
         end if
      end do
      ratio = hi
   end subroutine thermal_init_layers


   subroutine yarkovsky_heating(r, spin, albedo, nsrc, rsrc, lum, rad_src, nocc, rocc, rad_occ, q, flux)
      !! author: David A. Minton
      !!
      !! The heating of a body by all the light sources at one moment. Each source's flux \( F = (1 - A) L / 4\pi d^2 \) is
      !! dimmed by the fraction of it that the occulters let through (swiftest_radiation_lit_fraction), which brings in the
      !! eclipses. For a Lambertian sphere lit along \( \hat{\mathbf{d}} \) the absorbed flux per unit area is
      !! \( F \max(0, -\hat{\mathbf{n}}\cdot\hat{\mathbf{d}}) \), whose degree-1 term is \( -(F/2)\,\hat{\mathbf{n}}\cdot
      !! \hat{\mathbf{d}} \): q is its part along the spin axis. flux is the absorbed flux over the cross-section, which sets
      !! the mean temperature, \( \epsilon\sigma T^4 = \mathrm{flux}/4 \), with near sources weighted by
      !! radiation_monopole_factor.
      implicit none
      real(DP), dimension(NDIM), intent(in) :: r, spin
         !! Position of the body relative to the central body, and unit spin axis
      real(DP), intent(in) :: albedo
         !! Bond albedo
      integer(I4B), intent(in) :: nsrc, nocc
         !! Numbers of sources and occulters
      real(DP), dimension(:,:), intent(in) :: rsrc, rocc
         !! Positions of the sources and of the occulters relative to the central body
      real(DP), dimension(:), intent(in) :: lum, rad_src, rad_occ
         !! Luminosities and radii of the sources, and radii of the occulters
      real(DP), intent(out) :: q, flux
         !! Heating along the spin axis, and absorbed flux over the cross-section
      integer(I4B) :: s
      real(DP) :: dist, f
      real(DP), dimension(NDIM) :: d

      q = 0.0_DP
      flux = 0.0_DP
      do s = 1, nsrc
         d(:) = r(:) - rsrc(:, s)
         dist = sqrt(dot_product(d, d))
         if (dist <= rad_src(s)) cycle ! The body is the source
         f = (1.0_DP - albedo) * lum(s) / (4 * PI * dist**2) &
             * swiftest_radiation_lit_fraction(r, rsrc(:, s), rad_src(s), nocc, rocc, rad_occ)
         if (f <= 0.0_DP) cycle
         q = q - 0.5_DP * f * dot_product(d, spin) / dist
         flux = flux + f * radiation_monopole_factor(rad_src(s), dist)
      end do
   end subroutine yarkovsky_heating


   module subroutine swiftest_yarkovsky_accel(nbody_system, param, t, n, lmask, mass, radius, r, v, rot, emissivity, gamma, &
                                              heat_capacity, albedo, rot_k, rpl, vpl, thermal, acc)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! Adds the Yarkovsky acceleration of each body from every light source, with the selected model. Bodies larger than
      !! the radius cutoff, or without a spin, thermal inertia or emissivity, are skipped.
      !!
      !! VOKROUHLICKY: the linear theory of the thermal recoil of a spinning sphere (Vokrouhlicky 1998, 1999), split along the
      !! spin axis. Across it the surface temperature follows the light with the lag of the spin (the diurnal effect): the
      !! spin is far faster than any change of the light, so this part answers each source at the spin frequency, dimmed by
      !! the fraction of the source the occulters let through. Along the axis the temperature changes only as the light
      !! does, over the orbit and in and out of eclipses, which is slow enough to follow in time: each body carries the
      !! temperature profile of its interior (the thermal state, advanced by swiftest_yarkovsky_thermal_step), and the force
      !! comes from its surface temperature. The seasonal effect, the planetary Yarkovsky effect of a body heated by the
      !! planet it orbits and the Yarkovsky-Schach effect of eclipses (Vokrouhlicky et al. 2007) all come from it, for any
      !! orbit and any geometry of the sources and occulters. Within a step the state is advanced from the start of the step
      !! to the time of the positions without being kept. The mean temperature about which the emission is linearized is
      !! that of the total absorbed flux, at the moment for the diurnal part and averaged over the orbit for the part along
      !! the axis.
      !!
      !! VERAS: the lag-angle model of Veras et al. (2015). The seasonal term follows the orbit along which the source's
      !! direction turns: for the central body, the body's own orbit; for any other source, the orbit of the central body
      !! about it. Both models dim each source by the common eclipse/shadow kernel (swiftest_radiation_lit_fraction_one.inc),
      !! though VERAS responds instantaneously without storing heat across an eclipse.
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
      real(DP), dimension(:),       intent(in)    :: mass, radius, emissivity, gamma, heat_capacity, albedo, rot_k
         !! Physical and thermal properties of each body; a heat capacity of 0 takes the run's YARKOVSKY_RHO_CP
      real(DP), dimension(:,:),     intent(in)    :: r, v, rot
         !! Positions and velocities relative to the central body, and spin vectors (degrees per TU)
      real(DP), dimension(:,:),     intent(in)    :: rpl, vpl
         !! Positions and velocities of the massive bodies relative to the central body
      real(DP), dimension(:,:), allocatable, intent(in) :: thermal
         !! Thermal states of the bodies (not allocated for the VERAS model)
      real(DP), dimension(:,:),     intent(inout) :: acc
         !! Accelerations, to which the Yarkovsky accelerations are added
      ! Internals
      integer(I4B) :: i, s, nsrc, npl, nocc
      real(DP) :: lag_angle_constants, mu, GMhost, omega, conductivity, size_factor, lambda, scale, proj, dist, dt_state
      real(DP) :: q, flux, h, us, c_light, rho_cp, lit, lum_eff
      real(DP), dimension(NDIM) :: a_yark, spin, d
      real(DP), dimension(:), allocatable :: u1
      real(DP), dimension(:,:), allocatable :: rsrc, vsrc, rocc
      real(DP), dimension(:),   allocatable :: lum, rad_src, gm_src, rad_occ, f_src
      integer(I4B), dimension(:), allocatable :: src_id
      complex(DP) :: g
      logical :: lstate

      call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, rpl=rpl, vpl=vpl, vsrc=vsrc, &
                                      src_id=src_id, gm_src=gm_src)
      if (nsrc == 0) return
      call radiation_occulters(nbody_system, param, rpl, nocc, rocc, rad_occ)
      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody

      if (param%iyarkovsky_model == YARKOVSKY_MODEL_VOKROUHLICKY) then
         allocate(f_src(nsrc), u1(param%yarkovsky_nlayer))
         c_light = 1.0_DP / sqrt(param%inv_c2)
         lstate = allocated(thermal)
         dt_state = 0.0_DP
         if (nbody_system%thermal_t > -huge(1.0_DP)) dt_state = max(0.0_DP, t - nbody_system%thermal_t)
         do i = 1, n
            if (.not. lmask(i) .or. radius(i) > param%yark_radius_threshold_sys) cycle
            if (radius(i) <= 0.0_DP .or. mass(i) <= 0.0_DP) cycle
            if (gamma(i) <= 0.0_DP .or. emissivity(i) <= 0.0_DP .or. albedo(i) >= 1.0_DP) cycle
            if (all(rot(:, i) == 0.0_DP)) cycle
            spin(:) = rot(:, i) / sqrt(dot_product(rot(:, i), rot(:, i)))
            omega = sqrt(dot_product(rot(:, i), rot(:, i))) * DEG2RAD
            rho_cp = volumetric_heat_capacity(heat_capacity(i), mass(i), radius(i), param%yark_rho_cp_sys)
            conductivity = gamma(i)**2 / rho_cp
            size_factor = radius(i) * rho_cp / gamma(i) ! radius / sqrt(diffusivity)

            ! Across the spin axis: each source's light at the moment, answered at the spin frequency
            q = 0.0_DP
            flux = 0.0_DP
            do s = 1, nsrc
               f_src(s) = 0.0_DP
               d(:) = r(:, i) - rsrc(:, s)
               dist = sqrt(dot_product(d, d))
               if (dist <= rad_src(s)) cycle ! The body is the source
               call radiation_lit_fraction_one(r(:, i), rsrc(:, s), rad_src(s), nocc, rocc, rad_occ, lit)
               f_src(s) = (1.0_DP - albedo(i)) * lum(s) / (4 * PI * dist**2) * lit
               q = q - 0.5_DP * f_src(s) * dot_product(d, spin) / dist
               flux = flux + f_src(s) * radiation_monopole_factor(rad_src(s), dist)
            end do
            if (flux > 0.0_DP) then
               h = (4 * emissivity(i) * param%sigma_sys)**0.25_DP * flux**0.75_DP
               lambda = conductivity / (h * radius(i))
               g = sphere_response(size_factor * sqrt(omega), lambda)
               do s = 1, nsrc
                  if (f_src(s) <= 0.0_DP) cycle
                  d(:) = r(:, i) - rsrc(:, s)
                  d(:) = d(:) / sqrt(dot_product(d, d))
                  proj = dot_product(spin, d)
                  scale = (4.0_DP / 9.0_DP) * PI * radius(i)**2 * f_src(s) / (mass(i) * c_light)
                  acc(:, i) = acc(:, i) + scale * (real(g, DP) * (d(:) - proj * spin(:)) - aimag(g) * (spin .cross. d))
               end do
            end if

            ! Along the spin axis: the surface temperature of the thermal state, advanced to the time of the positions
            if (.not. lstate) cycle
            if (thermal(THERMAL_D1, i) <= 0.0_DP .or. thermal(THERMAL_FLUX, i) <= 0.0_DP) cycle
            h = (4 * emissivity(i) * param%sigma_sys)**0.25_DP * thermal(THERMAL_FLUX, i)**0.75_DP
            call thermal_advance(radius(i), conductivity, rho_cp, h, thermal(THERMAL_D1, i), &
                                 thermal(THERMAL_RATIO, i), thermal(THERMAL_U:, i), thermal(THERMAL_Q, i), q, dt_state, &
                                 u1, us)
            ! The recoil of the emission 4 eps sigma T^3 us cos(theta) over the sphere (Vokrouhlicky 1998, Eq. 24)
            acc(:, i) = acc(:, i) - (8.0_DP * PI / 9.0_DP) * radius(i)**2 * h * us / (mass(i) * c_light) * spin(:)
         end do
         return
      end if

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
            call radiation_lit_fraction_one(r(:, i), rsrc(:, s), rad_src(s), nocc, rocc, rad_occ, lit)
            if (lit <= 0.0_DP) cycle
            lum_eff = lit * lum(s)
            lag_angle_constants = 0.5_DP * (param%sigma_sys / PI**5)**0.25_DP * lum_eff**0.75_DP
            if (src_id(s) == 0) then
               ! Lit by the central body: the seasons follow the body's own orbit about it
               mu = nbody_system%cb%Gmass + param%GU * mass(i)
               call yarkovsky_veras(lag_angle_constants, mass(i), radius(i), d, spin, emissivity(i), gamma(i), &
                                    albedo(i), rot_k(i), lum_eff, param%inv_c2, r(:, i), v(:, i), mu, a_yark)
            else
               ! Lit by another source: the seasons follow the orbit of the central body (with its massive bodies, for
               ! an external perturber) about the source
               if (src_id(s) > 0) then
                  mu = nbody_system%cb%Gmass + gm_src(s)
               else
                  mu = GMhost + gm_src(s)
               end if
               call yarkovsky_veras(lag_angle_constants, mass(i), radius(i), d, spin, emissivity(i), gamma(i), &
                                    albedo(i), rot_k(i), lum_eff, param%inv_c2, -rsrc(:, s), -vsrc(:, s), mu, a_yark)
            end if
            acc(:, i) = acc(:, i) + a_yark(:)
         end do
      end do

      return
   end subroutine swiftest_yarkovsky_accel


   module subroutine swiftest_yarkovsky_thermal_step(nbody_system, param)
      !! author: David A. Minton
      !!
      !! Advances the thermal states of the massive bodies and test particles to the time of the system, once at the end of
      !! each step (swiftest_step_system), with the heating at the positions there (yarkovsky_heating). A body whose state
      !! is not set yet (a new body, or the first step of a run whose initial conditions have none) starts from a uniform
      !! interior, with its layers chosen for the step (thermal_init_layers) and its mean flux that of the moment. The mean
      !! flux then relaxes toward the absorbed flux of each moment over YARKOVSKY_FLUX_ORBITS orbital periods about the
      !! central body (of a circular orbit at the body's distance), which averages over the orbit and its eclipses but
      !! follows the slow changes of the seasons over a planet's year. It does so in two stages of half that time each: a
      !! single stage would leave a ripple at the orbital frequency (the eclipses), which, multiplying the large steady
      !! temperature along the spin axis, would bias the seasonal force by a few percent; two stages shrink it tenfold.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      real(DP), dimension(:,:), allocatable :: rsrc, rocc, rpl
      real(DP), dimension(:),   allocatable :: lum, rad_src, rad_occ, mass
      integer(I4B) :: nsrc, nocc, npl, ntp, i
      real(DP) :: t, dt

      if (.not. param%lyarkovsky .or. (param%iyarkovsky_model /= YARKOVSKY_MODEL_VOKROUHLICKY)) return
      t = nbody_system%t
      dt = 0.0_DP
      if (nbody_system%thermal_t > -huge(1.0_DP)) dt = t - nbody_system%thermal_t
      npl = 0
      if (allocated(nbody_system%pl)) npl = nbody_system%pl%nbody
      allocate(rpl(NDIM, npl))
      if (npl > 0) rpl(:, :) = nbody_system%pl%rh(:, 1:npl)
      call swiftest_radiation_sources(nbody_system, t, .false., nsrc, rsrc, lum, rad_src, rpl=rpl)
      call radiation_occulters(nbody_system, param, rpl, nocc, rocc, rad_occ)

      if (npl > 0 .and. allocated(nbody_system%pl%thermal)) then
         associate(pl => nbody_system%pl)
            call thermal_step_bodies(npl, swiftest_spherical_mask(nbody_system, param), pl%mass, pl%radius, pl%rh, &
                                     pl%rot, pl%emissivity, pl%gamma, &
                                     pl%heat_capacity, pl%albedo, pl%thermal)
         end associate
      end if

      ntp = 0
      if (allocated(nbody_system%tp)) ntp = nbody_system%tp%nbody
      if (ntp > 0 .and. param%ltp_physical) then
         if (allocated(nbody_system%tp%thermal) .and. allocated(nbody_system%tp%radius)) then
            associate(tp => nbody_system%tp)
               allocate(mass(ntp))
               do i = 1, ntp
                  mass(i) = 0.0_DP
                  if (tp%density(i) > 0.0_DP) mass(i) = tp%density(i) * 4 * PI / 3 * tp%radius(i)**3
               end do
               call thermal_step_bodies(ntp, tp%lmask, mass, tp%radius, tp%rh, tp%rot, tp%emissivity, tp%gamma, &
                                        tp%heat_capacity, tp%albedo, tp%thermal)
            end associate
         end if
      end if
      nbody_system%thermal_t = t

      return

   contains

      subroutine thermal_step_bodies(n, lmask, mass, radius, r, rot, emissivity, gamma, heat_capacity, albedo, thermal)
         integer(I4B), intent(in) :: n
         logical,  dimension(:), intent(in) :: lmask
         real(DP), dimension(:), intent(in) :: mass, radius, emissivity, gamma, heat_capacity, albedo
         real(DP), dimension(:,:), intent(in) :: r, rot
         real(DP), dimension(:,:), intent(inout) :: thermal
         integer(I4B) :: j
         real(DP) :: conductivity, rho_cp, q, flux, h, us, mu, period, w
         real(DP), dimension(NDIM) :: spin
         real(DP), dimension(:), allocatable :: u1

         allocate(u1(param%yarkovsky_nlayer))
         do j = 1, n
            if (.not. lmask(j) .or. radius(j) > param%yark_radius_threshold_sys) cycle
            if (radius(j) <= 0.0_DP .or. mass(j) <= 0.0_DP) cycle
            if (gamma(j) <= 0.0_DP .or. emissivity(j) <= 0.0_DP .or. albedo(j) >= 1.0_DP) cycle
            if (all(rot(:, j) == 0.0_DP)) cycle
            spin(:) = rot(:, j) / sqrt(dot_product(rot(:, j), rot(:, j)))
            rho_cp = volumetric_heat_capacity(heat_capacity(j), mass(j), radius(j), param%yark_rho_cp_sys)
            conductivity = gamma(j)**2 / rho_cp
            call yarkovsky_heating(r(:, j), spin, albedo(j), nsrc, rsrc, lum, rad_src, nocc, rocc, rad_occ, q, flux)
            if (thermal(THERMAL_D1, j) <= 0.0_DP) then
               call thermal_init_layers(radius(j), conductivity, rho_cp, param%dt, param%yarkovsky_nlayer, &
                                        thermal(THERMAL_D1, j), thermal(THERMAL_RATIO, j))
               thermal(THERMAL_FLUX, j) = flux
               thermal(THERMAL_FLUX1, j) = flux
               thermal(THERMAL_Q, j) = q
               thermal(THERMAL_U:, j) = 0.0_DP
               cycle
            end if
            if (dt <= 0.0_DP) cycle
            h = 0.0_DP
            if (thermal(THERMAL_FLUX, j) > 0.0_DP) &
               h = (4 * emissivity(j) * param%sigma_sys)**0.25_DP * thermal(THERMAL_FLUX, j)**0.75_DP
            call thermal_advance(radius(j), conductivity, rho_cp, h, thermal(THERMAL_D1, j), &
                                 thermal(THERMAL_RATIO, j), thermal(THERMAL_U:, j), thermal(THERMAL_Q, j), q, dt, u1, us)
            thermal(THERMAL_U:, j) = u1(:)
            thermal(THERMAL_Q, j) = q
            ! Relax the mean flux toward the flux of the moment, through two stages
            mu = nbody_system%cb%Gmass + param%GU * mass(j)
            period = 2 * PI * sqrt(dot_product(r(:, j), r(:, j))**1.5_DP / mu)
            w = 1.0_DP - exp(-2 * dt / (YARKOVSKY_FLUX_ORBITS * period))
            thermal(THERMAL_FLUX1, j) = thermal(THERMAL_FLUX1, j) + w * (flux - thermal(THERMAL_FLUX1, j))
            thermal(THERMAL_FLUX, j) = thermal(THERMAL_FLUX, j) + w * (thermal(THERMAL_FLUX1, j) - thermal(THERMAL_FLUX, j))
         end do
      end subroutine thermal_step_bodies

   end subroutine swiftest_yarkovsky_thermal_step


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

      call radiation_lit_fraction_one(rbody, rsrc, rad_src, nocc, rocc, rad_occ, f)

      return
   end function swiftest_radiation_lit_fraction


   pure subroutine radiation_lit_fraction_one(rbody, rsrc, rad_src, nocc, rocc, rad_occ, f)
      !! author: David A. Minton
      !!
      !! Common eclipse/shadow visibility kernel (swiftest_radiation_lit_fraction_one.inc).
      implicit none
      include "swiftest_radiation_lit_fraction_one.inc"
   end subroutine radiation_lit_fraction_one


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
      logical, allocatable :: mask(:)
      real(DP) :: inv_c, alb, f
      real(DP), dimension(NDIM) :: vbcb, d
      real(DP), dimension(:,:), allocatable :: vh, rsrc, vsrc, rocc
      real(DP), dimension(:),   allocatable :: lum, rad_src, rad_occ

      npl = pl%nbody
      if (npl == 0) return
      inv_c = sqrt(param%inv_c2)

      allocate(mask(npl))
      mask = swiftest_spherical_mask(nbody_system, param)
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
         if (.not. mask(i)) cycle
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
      logical, allocatable :: mask(:)
      integer(I4B) :: i, j, iter, npl, niter, id
      real(DP), dimension(NDIM) :: vbcb
      real(DP), dimension(NDIM, NDIM) :: amat, bmat
      real(DP), dimension(:,:),   allocatable :: v0, vnew, vmid, dvec, ay, albedo_tmp
      real(DP), dimension(:,:,:), allocatable :: dmat
      real(DP), dimension(:),     allocatable :: alb

      npl = pl%nbody
      if (npl == 0) return
      if (.not. (param%lradiation .or. param%lyarkovsky)) return

      mask = swiftest_spherical_mask(nbody_system, param)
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
         call radiation_drag_matrix(nbody_system, param, t, npl, mask, pl%mass, pl%radius, alb, pl%rh, pl%rh, v0, &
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
            call swiftest_yarkovsky_accel(nbody_system, param, t, npl, mask, pl%mass, pl%radius, pl%rh, vmid, pl%rot, &
                                          pl%emissivity, pl%gamma, pl%heat_capacity, pl%albedo, pl%rot_k, pl%rh, v0, &
                                          pl%thermal, ay)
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


   module procedure swiftest_source_mean_flux
      !! Average over the source orbit using h a^(3/2) / sqrt(mu) = a^2 sqrt(1-e^2).
      implicit none
      real(DP) :: rn, ainv, h(3), hn
      flux = 0.0_DP
      normal = 0.0_DP
      rn = sqrt(dot_product(r,r))
      if (rn <= 0.0_DP .or. mu <= 0.0_DP) return
      ainv = 2.0_DP / rn - dot_product(v,v) / mu
      if (ainv <= 0.0_DP) return
      h = r .cross. v
      hn = sqrt(dot_product(h,h))
      if (hn <= 0.0_DP) return
      normal = h / hn
      flux = lum * sqrt(mu * ainv**3) / (4.0_DP * PI * hn)
   end procedure swiftest_source_mean_flux


   module function swiftest_spherical_mask(self, param) result(mask)
      !! Keep the spherical models on the remaining bodies only.
      class(swiftest_nbody_system), intent(in) :: self
      class(swiftest_parameters), intent(in) :: param
      logical :: mask(self%pl%nbody)
      integer(I4B) :: i, j, k
      mask = self%pl%lmask(:self%pl%nbody)
      if (.not. param%lfacet_radiation .or. .not. allocated(self%shape_of_id)) return
      do i = 1, size(mask)
         j = self%pl%id(i)
         if (j < 0 .or. j > ubound(self%shape_of_id,1)) cycle
         k = self%shape_of_id(j)
         if (k > 0) mask(i) = mask(i) .and. .not. self%shapes(k)%lmesh
      end do
   end function swiftest_spherical_mask


   subroutine facet_light_start(light, nf, nbeam)
      !! Makes room for the light on a mesh and puts it out
      implicit none
      ! Arguments
      type(swiftest_facet_light), intent(inout) :: light !! The light on the mesh
      integer(I4B),               intent(in)    :: nf    !! Number of facets
      integer(I4B),               intent(in)    :: nbeam !! Number of sources that may light it

      if (.not. allocated(light%solar)) then
         allocate(light%solar(nf), light%thermal(nf), light%all_solar(nf), light%all_thermal(nf), light%out_solar(nf), &
                  light%out_thermal(nf), light%surface(nf), light%inflow(nf), light%work(nf), light%source(nf, 2), &
                  light%solved(nf, 2))
      end if
      if (allocated(light%beam)) then
         if (size(light%beam) < min(nbeam, MAX_BEAMS)) deallocate(light%beam)
      end if
      if (.not. allocated(light%beam)) allocate(light%beam(min(nbeam, MAX_BEAMS)))
      light%solar(:) = 0.0_DP
      light%thermal(:) = 0.0_DP
      light%force(:) = 0.0_DP
      light%torque(:) = 0.0_DP

      return
   end subroutine facet_light_start


   subroutine facet_illuminate(shp, ibeam, solar, thermal, dir, lshadow)
      !! author: David A. Minton
      !!
      !! Adds a parallel beam to the light on the facets of a body: the flux that lands on each and the momentum it brings.
      implicit none
      ! Arguments
      type(swiftest_shape),       intent(inout) :: shp     !! Shape of the body, with the light on it
      integer(I4B),               intent(in)    :: ibeam   !! Number of the source, which picks the beam to reuse
      real(DP),                   intent(in)    :: solar   !! Energy flux of the beam in sunlight
      real(DP),                   intent(in)    :: thermal !! Energy flux of the beam in thermal radiation
      real(DP), dimension(NDIM),  intent(in)    :: dir     !! Unit vector toward its source in the body frame
      logical,                    intent(in)    :: lshadow !! The facets shadow each other

      associate(light => shp%light, beam => shp%light%beam(mod(ibeam - 1, size(shp%light%beam)) + 1))
         call beam%aim(shp%mesh, shp%exchange%area, dir, lshadow)
         if (solar > 0.0_DP) light%solar(:) = light%solar(:) + solar * beam%cosine(:)
         if (thermal > 0.0_DP) light%thermal(:) = light%thermal(:) + thermal * beam%cosine(:)
         light%force(:) = light%force(:) + (solar + thermal) * beam%force(:)
         light%torque(:) = light%torque(:) + (solar + thermal) * beam%torque(:)
      end associate

      return
   end subroutine facet_illuminate


   pure subroutine facet_column(step, elapsed, gamma, cap, slope, gain, share, conductance)
      !! author: David A. Minton
      !!
      !! Backward Euler on a plane-parallel column. In depth / sqrt(diffusivity), heat capacity per area is gamma * dx and
      !! conductance is gamma / dx. Eliminating the insulated interior from below leaves the surface balance
      !! es * T**4 + conductance * T = inflow + absorbed. The columns of a body share their grid and so all the
      !! coefficients here: with x(n+1) = 0 and x(i) = slope(i) * (cap(i) * old(i) + x(i+1)), the inflow is
      !! cap(1) * old(1) + x(2) = sum(share * old).
      implicit none
      ! Arguments
      real(DP),               intent(in)  :: step        !! Time step that sets the grid
      real(DP),               intent(in)  :: elapsed     !! Time to advance the column
      real(DP),               intent(in)  :: gamma       !! Thermal inertia
      real(DP), dimension(:), intent(out) :: cap         !! Heat capacity of each layer over elapsed
      real(DP), dimension(:), intent(out) :: slope       !! Change of a layer's temperature with that of the one above
      real(DP), dimension(:), intent(out) :: gain        !! Temperature of a layer per unit heat, with the one above at 0
      real(DP), dimension(:), intent(out) :: share       !! Share of each layer's old temperature in the inflow
      real(DP),               intent(out) :: conductance !! Heat into the column per unit temperature of the surface
      ! Internals
      integer(I4B) :: i, n
      real(DP)     :: g, below
      real(DP), dimension(size(cap)) :: dx

      n = size(cap)
      dx(1) = 0.5_DP * sqrt(step)
      do i = 2, n
         dx(i) = 1.35_DP * dx(i-1)
      end do
      cap(:) = gamma * dx(:) / elapsed
      below = 0.0_DP
      slope(1) = 1.0_DP
      do i = n, 2, -1
         g = 2 * gamma / (dx(i-1) + dx(i))
         gain(i) = 1.0_DP / (cap(i) + below + g)
         slope(i) = g * gain(i)
         below = g * (1.0_DP - slope(i))
      end do
      gain(1) = 1.0_DP
      conductance = cap(1) + below
      g = 1.0_DP
      do i = 1, n
         g = g * slope(i)
         share(i) = cap(i) * g
      end do

      return
   end subroutine facet_column


   subroutine facet_columns_inflow(nf, fid, old, share, inflow)
      !! What the heat columns add to the balance of the surfaces (facet_column)
      implicit none
      ! Arguments
      integer(I4B),                          intent(in)  :: nf     !! Number of facets
      integer(I4B), dimension(:),            intent(in)  :: fid    !! Column of each facet
      real(DP), dimension(FACET_LAYERS, nf), intent(in)  :: old    !! Temperatures of the columns
      real(DP), dimension(FACET_LAYERS),     intent(in)  :: share  !! Share of each layer
      real(DP), dimension(:),                intent(out) :: inflow !! The inflow of each facet
      ! Internals
      integer(I4B) :: f, i, k
      real(DP)     :: x

      !$omp parallel do schedule(static) default(none) private(f, i, k, x) shared(nf, fid, old, share, inflow) &
      !$omp if(nf > FACET_PARALLEL_MIN)
      do f = 1, nf
         k = fid(f)
         x = 0.0_DP
         !$omp simd reduction(+:x)
         do i = 1, FACET_LAYERS
            x = x + share(i) * old(i, k)
         end do
         inflow(f) = x
      end do
      !$omp end parallel do

      return
   end subroutine facet_columns_inflow


   subroutine facet_columns_advance(nf, fid, cap, slope, gain, surface, state)
      !! Advances the heat columns under their new surface temperatures (facet_column). The layers depend on each other, so
      !! the vectorized loops run over the columns of a block.
      implicit none
      ! Arguments
      integer(I4B),                          intent(in)    :: nf          !! Number of facets
      integer(I4B), dimension(:),            intent(in)    :: fid         !! Column of each facet
      real(DP), dimension(FACET_LAYERS),     intent(in)    :: cap         !! Heat capacity of each layer over the step
      real(DP), dimension(FACET_LAYERS),     intent(in)    :: slope       !! Change of a layer with the one above
      real(DP), dimension(FACET_LAYERS),     intent(in)    :: gain        !! Temperature of a layer per unit heat
      real(DP), dimension(:),                intent(in)    :: surface     !! New temperature of each facet's surface
      real(DP), dimension(FACET_LAYERS, nf), intent(inout) :: state       !! Temperatures of the columns
      ! Internals
      integer(I4B) :: f, f0, i, m
      real(DP), dimension(FACET_BLOCK, FACET_LAYERS) :: temp
      real(DP), dimension(FACET_BLOCK) :: x

      !$omp parallel do schedule(static) default(none) private(f, f0, i, m, temp, x) &
      !$omp shared(nf, fid, cap, slope, gain, surface, state) if(nf > FACET_PARALLEL_MIN)
      do f0 = 0, nf - 1, FACET_BLOCK
         m = min(FACET_BLOCK, nf - f0)
         do f = 1, m
            temp(f, :) = state(:, fid(f0 + f))
         end do
         x(1:m) = 0.0_DP
         do i = FACET_LAYERS, 2, -1
            !$omp simd
            do f = 1, m
               x(f) = cap(i) * temp(f, i) + x(f)
               temp(f, i) = gain(i) * x(f)
               x(f) = slope(i) * x(f)
            end do
         end do
         temp(1:m, 1) = surface(f0 + 1:f0 + m)
         do i = 2, FACET_LAYERS
            !$omp simd
            do f = 1, m
               temp(f, i) = temp(f, i) + slope(i) * temp(f, i - 1)
            end do
         end do
         do f = 1, m
            state(:, fid(f0 + f)) = temp(f, :)
         end do
      end do
      !$omp end parallel do

      return
   end subroutine facet_columns_advance


   subroutine facet_surfaces(nf, lbalance, lguess, conductance, inflow, absorptivity, solar, emissivity, sigma, landing, &
                             surface, leaving)
      !! author: David A. Minton
      !!
      !! Thermal radiation leaving each facet, $\epsilon \sigma T^4$ and what it reflects of what lands on it. T is either
      !! given or the solution of the balance es * T**4 + conductance * T = inflow + absorbed. Newton's method on this
      !! convex function comes from above after its first step, wherever it starts, and is kept below the bound that either
      !! term gives alone.
      implicit none
      ! Arguments
      integer(I4B),           intent(in)    :: nf           !! Number of facets
      logical,                intent(in)    :: lbalance     !! Solve for the temperatures
      logical,                intent(in)    :: lguess       !! Start from the temperatures in surface
      real(DP),               intent(in)    :: conductance  !! Heat into the column per unit temperature
      real(DP), dimension(:), intent(in)    :: inflow       !! What the heat columns add
      real(DP),               intent(in)    :: absorptivity !! Fraction of the sunlight absorbed
      real(DP), dimension(:), intent(in)    :: solar        !! Sunlight landing
      real(DP),               intent(in)    :: emissivity   !! Emissivity, and fraction of the thermal radiation absorbed
      real(DP),               intent(in)    :: sigma        !! Stefan-Boltzmann constant
      real(DP), dimension(:), intent(in)    :: landing      !! Thermal radiation landing
      real(DP), dimension(:), intent(inout) :: surface      !! Temperature of each surface
      real(DP), dimension(:), intent(out)   :: leaving      !! Thermal radiation leaving
      ! Internals
      integer(I4B), parameter :: MAX_NEWTON = 16
      real(DP),     parameter :: TOL_NEWTON = 1.0e-8_DP !! The step after one this small is lost in rounding
      integer(I4B) :: f, f0, m, n
      real(DP)     :: es, change, step, x3
      real(DP), dimension(FACET_BLOCK) :: heat, top, x

      es = emissivity * sigma
      !$omp parallel do schedule(static) default(none) private(f, f0, m, n, change, step, x3, heat, top, x) &
      !$omp shared(nf, lbalance, lguess, conductance, inflow, absorptivity, solar, emissivity, landing, surface, leaving, es) &
      !$omp if(nf > FACET_PARALLEL_MIN)
      do f0 = 0, nf - 1, FACET_BLOCK
         m = min(FACET_BLOCK, nf - f0)
         if (lbalance) then
            do f = 1, m
               heat(f) = inflow(f0 + f) + absorptivity * solar(f0 + f) + emissivity * landing(f0 + f)
               top(f) = min(heat(f) / conductance, sqrt(sqrt(heat(f) / es)))
            end do
            if (lguess) then
               x(1:m) = surface(f0 + 1:f0 + m)
            else
               x(1:m) = top(1:m)
            end if
            do n = 1, MAX_NEWTON
               change = 0.0_DP
               !$omp simd private(x3, step) reduction(max:change)
               do f = 1, m
                  x3 = es * x(f) * x(f) * x(f)
                  step = (x(f) * (x3 + conductance) - heat(f)) / (4 * x3 + conductance)
                  x(f) = min(x(f) - step, top(f))
                  change = max(change, abs(step) / top(f))
               end do
               if (change < TOL_NEWTON) exit
            end do
            surface(f0 + 1:f0 + m) = x(1:m)
         end if
         do f = f0 + 1, f0 + m
            leaving(f) = es * (surface(f) * surface(f))**2 + (1.0_DP - emissivity) * landing(f)
         end do
      end do
      !$omp end parallel do

      return
   end subroutine facet_surfaces


   subroutine facet_reradiate(shp, ipass, lheating, albedo, emissivity, sigma, gamma, elapsed, state, lcommit)
      !! author: David A. Minton
      !!
      !! The light leaving each facet of a body: sunlight scattered with the Bond albedo and thermal radiation, both
      !! diffuse. With self-heating the light that lands on a facet includes what the others send it, through every bounce:
      !! $H = E + \rho F H$ for the sunlight, with $\rho$ the albedo. For the thermal radiation each facet emits
      !! $\epsilon \sigma T^4$ and reflects a fraction $1 - \epsilon$ of what lands on it (Kirchhoff's law), and T follows
      !! from the balance of its heat column, solved together with the exchange. Without thermal inertia a facet gives off all
      !! that it absorbs at once.
      !!
      !! The second pass of an evaluation, with the light of the other meshes, starts from the solution of the first. A
      !! solution never starts from that of an earlier step, so a restarted run takes the same steps.
      implicit none
      ! Arguments
      type(swiftest_shape),   intent(inout) :: shp
         !! Shape of the body, with the light on it
      integer(I4B),           intent(in)    :: ipass
         !! 1: with the light of the luminous bodies; 2: after that, with the light of the other meshes too
      logical,                intent(in)    :: lheating
         !! The facets absorb and scatter each other's light
      real(DP),               intent(in)    :: albedo, emissivity, sigma, gamma
         !! Bond albedo, emissivity, Stefan-Boltzmann constant and thermal inertia (0: none)
      real(DP),               intent(in)    :: elapsed
         !! Time since the heat columns were last advanced
      real(DP), dimension(:), intent(inout) :: state
         !! Heat columns of the body: the step that sets their grid, then the temperatures of each facet in input order. Empty
         !! without thermal inertia
      logical,                intent(in)    :: lcommit
         !! Keep the new temperatures in state
      ! Internals
      integer(I4B), parameter :: MAX_EXCHANGE = 1000
      real(DP),     parameter :: TOL_EXCHANGE = 1.0e-12_DP
      integer(I4B) :: f, n, nf
      real(DP) :: change, largest, conductance
      real(DP), dimension(FACET_LAYERS) :: cap, slope, gain, share
      logical :: lsolved

      nf = shp%mesh%nface
      associate(light => shp%light, mesh => shp%mesh, exchange => shp%exchange)
         if (lheating) then
            ! The sunlight does not depend on the temperatures, so the kicks reuse the solution of the commit
            lsolved = light%lsolved(ipass) .and. (light%albedo(ipass) == albedo)
            if (lsolved) lsolved = all(light%source(:, ipass) == light%solar(:))
            if (lsolved) then
               light%all_solar(:) = light%solved(:, ipass)
            else
               if (ipass == 2) light%all_solar(:) = light%solved(:, 1) + (light%solar(:) - light%source(:, 1))
               call exchange%solve(light%solar, albedo, light%all_solar, lguess=(ipass == 2))
               light%source(:, ipass) = light%solar(:)
               light%solved(:, ipass) = light%all_solar(:)
               light%albedo(ipass) = albedo
               light%lsolved(ipass) = .true.
            end if
         else
            light%all_solar(:) = light%solar(:)
         end if
         light%out_solar(:) = albedo * light%all_solar(:)

         if (gamma <= 0.0_DP) then
            light%all_thermal(:) = (1.0_DP - albedo) * light%all_solar(:) + light%thermal(:)
            if (lheating) then
               call exchange%solve(light%all_thermal, 1.0_DP, light%out_thermal)
            else
               light%out_thermal(:) = light%all_thermal(:)
            end if
            return
         end if

         conductance = 0.0_DP
         if (elapsed > 0.0_DP) then
            call facet_column(state(1), elapsed, gamma, cap, slope, gain, share, conductance)
            if (ipass == 1) call facet_columns_inflow(nf, mesh%fid, state(2:), share, light%inflow)
         else if (ipass == 1) then
            do f = 1, nf
               light%surface(f) = state(2 + FACET_LAYERS * (mesh%fid(f) - 1))
            end do
         end if

         if (lheating .and. (ipass == 2)) then
            light%all_thermal(:) = light%all_thermal(:) + light%thermal(:)
         else
            light%all_thermal(:) = light%thermal(:)
         end if
         do n = 1, MAX_EXCHANGE
            call facet_surfaces(nf, elapsed > 0.0_DP, (ipass == 2) .or. (n > 1), conductance, light%inflow, &
                                1.0_DP - albedo, light%all_solar, emissivity, sigma, light%all_thermal, light%surface, &
                                light%out_thermal)
            if (.not. lheating) exit
            call exchange%bounce(light%thermal, 1.0_DP, light%out_thermal, light%all_thermal, change, largest)
            if (change <= TOL_EXCHANGE * largest) exit
         end do

         if (lcommit .and. (elapsed > 0.0_DP)) then
            call facet_columns_advance(nf, mesh%fid, cap, slope, gain, light%surface, state(2:))
         end if
      end associate

      return
   end subroutine facet_reradiate


   pure subroutine facet_recoil(area, flux, recoil, force, torque)
      !! Adds the recoil of the light leaving the facets, in order, so that it does not depend on the number of threads
      implicit none
      ! Arguments
      real(DP), dimension(:),    intent(in)    :: area   !! Area of each facet
      real(DP), dimension(:),    intent(in)    :: flux   !! Flux leaving each facet
      real(DP), dimension(:,:),  intent(in)    :: recoil !! Force (1:3) and torque (4:6) per unit area and flux
      real(DP), dimension(NDIM), intent(inout) :: force  !! Force on the body
      real(DP), dimension(NDIM), intent(inout) :: torque !! Torque on it
      ! Internals
      integer(I4B) :: f, k
      real(DP), dimension(6) :: s

      s(:) = 0.0_DP
      do f = 1, size(area)
         do k = 1, 6
            s(k) = s(k) + area(f) * flux(f) * recoil(k, f)
         end do
      end do
      force(:) = force(:) + s(1:3)
      torque(:) = torque(:) + s(4:6)

      return
   end subroutine facet_recoil


   pure subroutine facet_beam(shp, dir, solar, thermal)
      !! author: David A. Minton
      !!
      !! Radiant intensity (power per unit solid angle) of a body toward a distant point, from the diffuse light leaving the
      !! facets that face it, $\frac{1}{\pi} \sum_i A_i B_i \max(0, \hat{n}_i \cdot \hat{u})$. Light that the body itself
      !! catches never gets there, so the sum is scaled to carry the body's luminosity, $\sum_i A_i B_i (1 - \sum_j F_{ij})$,
      !! over all directions.
      implicit none
      ! Arguments
      type(swiftest_shape),      intent(in)  :: shp     !! Shape of the body, with the light leaving it
      real(DP), dimension(NDIM), intent(in)  :: dir     !! Unit vector toward the point in the body frame
      real(DP),                  intent(out) :: solar   !! Intensity of the scattered sunlight
      real(DP),                  intent(out) :: thermal !! Intensity of the thermal radiation
      ! Internals
      integer(I4B) :: f
      real(DP) :: mu
      real(DP), dimension(2) :: power, gross, escaping, leaving

      power(:) = 0.0_DP
      gross(:) = 0.0_DP
      escaping(:) = 0.0_DP
      do f = 1, shp%mesh%nface
         leaving(1) = shp%exchange%area(f) * shp%light%out_solar(f)
         leaving(2) = shp%exchange%area(f) * shp%light%out_thermal(f)
         mu = max(0.0_DP, dot_product(shp%mesh%pnorm(1:3, f), dir(:)))
         power(:) = power(:) + mu * leaving(:)
         gross(:) = gross(:) + leaving(:)
         escaping(:) = escaping(:) + shp%exchange%sky(f) * leaving(:)
      end do
      power(:) = power(:) / PI
      where (gross(:) > 0.0_DP) power(:) = power(:) * escaping(:) / gross(:)
      solar = power(1)
      thermal = power(2)

      return
   end subroutine facet_beam


   module subroutine swiftest_facet_radiation(self, param, t, dt, torques)
      !! A kick with dt, an IAS15 evaluation with torques, or commit temperatures
      !! at the end of an accepted outer step with neither argument.
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self
      class(swiftest_parameters), intent(in) :: param
      real(DP), intent(in) :: t
      real(DP), optional, intent(in) :: dt
      real(DP), optional, intent(out) :: torques(:,0:)
      integer(I4B) :: i, j, k, b, e, s, nsrc, nocc, id, n, ifig
      integer(I4B), allocatable :: src_id(:), ishape(:)
      real(DP), allocatable :: rsrc(:,:), rocc(:,:), lum(:), rad(:), rad_occ(:), rpl(:,:), acc(:,:), tau(:,:)
      real(DP), allocatable :: r(:,:), a(:,:,:), mass(:), size_of(:), gamma(:), alb(:), emis(:), flux(:)
      real(DP), allocatable :: key(:)
      real(DP) :: dist, d(3), w0(3), w1(3), im(3), dl(3), mr2, beam(2), amat(3,3), lit
      logical :: commit, lshadow, lheating, lmutual, lsame
      logical, allocatable :: lactive(:)

      if (present(torques)) torques = 0
      if (.not. allocated(self%shape_of_id)) return
      commit = .not. present(dt) .and. .not. present(torques)
      if (commit .and. param%nfacet_state == 0) return
      lshadow = param%ifacet_self >= FACET_SELF_SHADOW
      lheating = param%ifacet_self == FACET_SELF_HEATING
      associate(pl => self%pl, cb => self%cb, tp => self%tp, reg => self%body_registry)
         n = pl%nbody
         allocate(rpl(3,n), acc(3,0:n), tau(3,0:n), lactive(0:n), ishape(0:n), r(3,0:n), a(3,3,0:n), mass(0:n), &
                  size_of(0:n), gamma(0:n), alb(0:n), emis(0:n))
         if (n > 0) rpl = pl%rh(:,:n)
         call swiftest_radiation_sources(self, t, .false., nsrc, rsrc, lum, rad, rpl=rpl, src_id=src_id)
         call radiation_occulters(self, param, rpl, nocc, rocc, rad_occ)
         allocate(flux(nsrc))
         acc = 0
         tau = 0
         lactive = .false.

         ! The bodies with a mesh and an attitude, and their light from the luminous bodies
         do b = 0, n
            if (b == 0) then
               if (.not. cb%is_rigid()) cycle
               j = cb%id
               mass(b) = cb%mass
               size_of(b) = cb%radius
               r(:,b) = 0
               amat = rigid_body_quat_to_matrix(cb%attitude)
            else
               if (.not. pl%lmask(b)) cycle
               j = pl%id(b)
               mass(b) = pl%mass(b)
               size_of(b) = pl%radius(b)
               r(:,b) = rpl(:,b)
               if (j < 0 .or. j > ubound(self%shape_of_id,1)) cycle
               if (self%shape_of_id(j) == 0) cycle
               if (all(pl%attitude(:,b) == 0)) cycle
               amat = rigid_body_quat_to_matrix(pl%attitude(:,b))
            end if
            if (mass(b) <= 0) cycle
            k = self%shape_of_id(j)
            if (k == 0) cycle
            if (.not. self%shapes(k)%lmesh) cycle
            ishape(b) = k
            a(:,:,b) = amat
            i = reg%find(j)
            gamma(b) = 0
            alb(b) = 0
            emis(b) = 1
            if (i > 0) then
               if (reg%gamma(i) > 0) gamma(b) = reg%gamma(i)
               if (reg%albedo(i) > 0) alb(b) = reg%albedo(i)
               if (reg%emissivity(i) > 0) emis(b) = reg%emissivity(i)
            end if
            ! Only a body whose temperatures are to be kept, or that lights one, matters to a commit
            if (commit .and. gamma(b) == 0 .and. .not. param%lfacet_mutual_heating) cycle
            lactive(b) = .true.
         end do

         ! With the same bodies, light and temperatures as the last time the forces are the same too. The temperatures change
         ! only in a commit, which discards what is kept here
         if (commit) then
            if (allocated(self%facet_key)) deallocate(self%facet_key)
         else
            key = [t, self%facet_time, real(n, DP), real(nsrc, DP), real(nocc, DP), merge(1.0_DP, 0.0_DP, lactive), rpl, &
                   reshape(rsrc(:,:nsrc), [3 * nsrc]), lum(:nsrc), rad(:nsrc), reshape(rocc(:,:nocc), [3 * nocc]), &
                   rad_occ(:nocc)]
            do b = 0, n
               if (lactive(b)) key = [key, real(ishape(b), DP), a(:,:,b), mass(b), size_of(b), gamma(b), alb(b), emis(b)]
            end do
            lsame = allocated(self%facet_key)
            if (lsame) lsame = size(self%facet_key) == size(key)
            if (lsame) lsame = all(self%facet_key == key)
            if (lsame) then
               acc = self%facet_acc
               tau = self%facet_torque
               lactive = .false.
            end if
         end if

         do b = 0, n
            if (.not. lactive(b)) cycle
            associate(shp => self%shapes(ishape(b)))
               if (shp%exchange%nface == 0) call shp%exchange%setup(shp%mesh, &
                                                   merge(param%facet_view_rays, 0_I4B, param%ifacet_self >= FACET_SELF_RECAPTURE))
               call facet_light_start(shp%light, shp%mesh%nface, nsrc + 1 + n)
               flux = 0
               do s = 1, nsrc
                  if (src_id(s) == b) cycle
                  d = rsrc(:,s) - r(:,b)
                  dist = norm2(d)
                  if (dist <= rad(s)) cycle
                  flux(s) = lum(s) / (4 * PI * dist**2) * &
                            swiftest_radiation_lit_fraction(r(:,b), rsrc(:,s), rad(s), nocc, rocc, rad_occ)
                  if (flux(s) > 0) call facet_illuminate(shp, s, flux(s), 0.0_DP, matmul(d / dist, a(:,:,b)), lshadow)
               end do
               if (shp%heat_offset >= 0) then
                  s = shp%heat_offset + 1
                  if (self%facet_state(s) == 0) then
                     self%facet_state(s) = param%dt
                     self%facet_state(s+1:s+FACET_LAYERS*shp%mesh%nface) = &
                        ((1-alb(b)) * sum(flux) / (4 * emis(b) * param%sigma_sys))**0.25_DP
                  end if
               end if
            end associate
         end do

         ! The light of the other meshes, from what they give off under the luminous bodies alone. Light that goes from one
         ! body to another and back is left out: it is weaker by the solid angle of a body seen from the other, over pi.
         lmutual = param%lfacet_mutual_heating .and. count(lactive(:)) > 1
         if (lmutual) then
            do e = 0, n
               if (lactive(e)) call reradiate(e, 1_I4B, .false.)
            end do
            do b = 0, n
               if (.not. lactive(b)) cycle
               do e = 0, n
                  if ((e == b) .or. (.not. lactive(e))) cycle
                  d = r(:,e) - r(:,b)
                  dist = norm2(d)
                  if (dist <= size_of(e)) cycle
                  d = d / dist
                  call facet_beam(self%shapes(ishape(e)), matmul(-d, a(:,:,e)), beam(1), beam(2))
                  lit = swiftest_radiation_lit_fraction(r(:,b), r(:,e), size_of(e), nocc, rocc, rad_occ) / dist**2
                  beam = beam * lit
                  if (all(beam <= 0)) cycle
                  call facet_illuminate(self%shapes(ishape(b)), nsrc + 1 + e, beam(1), beam(2), matmul(d, a(:,:,b)), lshadow)
               end do
            end do
         end if

         do b = 0, n
            if (.not. lactive(b)) cycle
            associate(light => self%shapes(ishape(b))%light, ex => self%shapes(ishape(b))%exchange)
               acc(:,b) = light%force
               tau(:,b) = light%torque
               if (lheating .and. gamma(b) == 0) then
                  ! All that lands leaves at once, so that the recoil after every bounce follows from where it first lands
                  light%work(:) = light%solar(:) + light%thermal(:)
                  call facet_recoil(ex%area, light%work, ex%recoil_all, acc(:,b), tau(:,b))
               else
                  call reradiate(b, merge(2_I4B, 1_I4B, lmutual), commit)
                  light%work(:) = light%out_solar(:) + light%out_thermal(:)
                  call facet_recoil(ex%area, light%work, ex%recoil, acc(:,b), tau(:,b))
               end if
               acc(:,b) = sqrt(param%inv_c2) * matmul(a(:,:,b), acc(:,b)) / mass(b)
               tau(:,b) = sqrt(param%inv_c2) * matmul(a(:,:,b), tau(:,b))
            end associate
         end do
         if (commit) then
            self%facet_time = t
            return
         end if
         if (.not. lsame) then
            call move_alloc(key, self%facet_key)
            self%facet_acc = acc
            self%facet_torque = tau
         end if
         id = 0
         if (param%lenergy) id = self%get_ledger_id("facet_radiation")
         if (present(torques)) then
            torques = tau
            if (id > 0 .and. n > 0) call self%begin_ledger_accel(pl)
         end if
         do i = 1, n
            if (.not. pl%lmask(i)) cycle
            acc(:,i) = acc(:,i) - acc(:,0)
            if (present(dt)) then
               acc(:,i) = dt * acc(:,i)
            else
               pl%ah(:,i) = pl%ah(:,i) + acc(:,i)
            end if
         end do
         do i = 1, tp%nbody
            if (tp%status(i) /= ACTIVE) cycle
            if (present(dt)) then
               tp%vh(:,i) = tp%vh(:,i) - dt * acc(:,0)
            else
               tp%ah(:,i) = tp%ah(:,i) - acc(:,0)
            end if
         end do
         if (.not. present(dt)) then
            if (id > 0 .and. n > 0) call self%end_ledger_accel(pl, id)
            return
         end if
         if (n > 0) then
            if (id > 0) call radiation_book(self, pl, .false., acc(:,1:), acc(:,1:), id)
            pl%vh(:,:n) = pl%vh(:,:n) + acc(:,1:)
         end if
         do i = 0, n
            dl = dt * tau(:,i)
            if (all(dl == 0)) cycle
            if (i == 0) then
               w0 = cb%rot * DEG2RAD
               cb%dL = cb%dL + dl
               call swiftest_obl_set_cb_rot(cb)
               w1 = cb%rot * DEG2RAD
            else
               amat = rigid_body_principal_matrix(pl%attitude(:,i), self%figure_principal(pl%id(i)))
               im = pl%Ip(:,i)
               ifig = self%figure_index(pl%id(i))
               if (ifig > 0) im = im - self%figures(ifig)%core_inertia
               mr2 = pl%mass(i) * pl%radius(i)**2
               w0 = pl%rot(:,i) * DEG2RAD
               w1 = w0 + matmul(amat, matmul(dl,amat) / im) / mr2
               pl%rot(:,i) = w1 * RAD2DEG
            end if
            if (id > 0) call self%book_ledger(id, dE=0.5_DP * dot_product(w0+w1, dl), dL=dl)
         end do
      end associate

   contains

      subroutine reradiate(ib, ipass, lcommit)
         !! The light leaving body ib, with its heat columns if it has any
         implicit none
         integer(I4B), intent(in) :: ib      !! The body
         integer(I4B), intent(in) :: ipass   !! Pass of the evaluation (facet_reradiate)
         logical,      intent(in) :: lcommit !! Keep the new temperatures
         integer(I4B) :: i0, i1
         real(DP), dimension(0) :: none

         associate(shp => self%shapes(ishape(ib)))
            if (shp%heat_offset >= 0) then
               i0 = shp%heat_offset + 1
               i1 = shp%heat_offset + 1 + FACET_LAYERS * shp%mesh%nface
               call facet_reradiate(shp, ipass, lheating, alb(ib), emis(ib), param%sigma_sys, gamma(ib), t - self%facet_time, &
                                    self%facet_state(i0:i1), lcommit)
            else
               gamma(ib) = 0
               call facet_reradiate(shp, ipass, lheating, alb(ib), emis(ib), param%sigma_sys, 0.0_DP, 0.0_DP, none, .false.)
            end if
         end associate
      end subroutine reradiate

   end subroutine swiftest_facet_radiation


   module subroutine swiftest_byorp(self, param, t, dt)
      !! Cuk & Nesvorny (2010): the signed, illumination-averaged recoil is along body +y.
      !! Its radial and transverse components are -B sin(psi) and B cos(psi). The photons
      !! carry the reaction. The primary receives no compensating gravitational kick.
      use rigid_body, only: rigid_body_quat_to_matrix
      implicit none
      class(swiftest_nbody_system), target, intent(inout) :: self
      class(swiftest_parameters), intent(in) :: param
      real(DP), intent(in) :: t
      real(DP), optional, intent(in) :: dt
      integer(I4B) :: i, id, j, s, nsrc
      integer(I4B), allocatable :: src_id(:)
      real(DP), allocatable :: rsrc(:,:), vsrc(:,:), lum(:), rad(:), gm(:), poles(:,:), pressure(:)
      real(DP) :: host, mu, flux, scale, coeff(2), si, ci, proj(2)
      real(DP) :: a(3,3), recoil(3)
      real(DP), allocatable :: dv(:,:)

      associate(pl => self%pl)
         if (pl%nbody == 0) return
         nsrc = 0
         if (allocated(param%byorp_tables)) then
            ! The illuminating orbit is the year of the primary, never the mutual orbit.
            call swiftest_radiation_sources(self, t, .true., nsrc, rsrc, lum, rad, vsrc=vsrc, src_id=src_id, gm_src=gm)
            allocate(poles(3,nsrc), pressure(nsrc))
            host = self%cb%Gmass + sum(pl%Gmass(:pl%nbody), mask=pl%lmask(:pl%nbody))
            do s = 1, nsrc
               mu = merge(host, self%cb%Gmass, src_id(s) < 0) + gm(s)
               call swiftest_source_mean_flux(rsrc(:,s), vsrc(:,s), mu, lum(s), poles(:,s), flux)
               pressure(s) = flux * param%DU2M / (einsteinC * param%TU2S)
            end do
         end if
         if (param%lenergy) then
            id = self%get_ledger_id("byorp")
            if (present(dt)) then
               allocate(dv(NDIM, pl%nbody), source=0.0_DP)
            else
               call self%begin_ledger_accel(pl)
            end if
         end if
         do i = 1, pl%nbody
            if (.not. pl%lmask(i)) cycle
            if (pl%byorp_accel(i) == 0.0_DP .and. nsrc == 0) cycle
            if (all(pl%attitude(:, i) == 0.0_DP)) cycle
            a = rigid_body_quat_to_matrix(pl%attitude(:, i))
            recoil = pl%byorp_accel(i) * a(:, 2)
            if (nsrc > 0 .and. pl%mass(i) > 0.0_DP) then
               do j = 1, size(param%byorp_tables)
                  associate(table => param%byorp_tables(j))
                     if (table%name /= pl%info(i)%name) cycle
                     recoil = 0.0_DP
                     do s = 1, nsrc
                        if (src_id(s) == i .or. pressure(s) <= 0.0_DP) cycle
                        proj = matmul(poles(:,s), a(:,1:2))
                        si = norm2(proj)
                        ci = dot_product(poles(:,s), a(:,3))
                        coeff = yorp_rate(table, atan2(si,ci))
                        scale = table%efficiency * pressure(s) * pl%radius(i)**2 / pl%mass(i)
                        recoil = recoil + scale * coeff(1) * a(:,2)
                        ! For a locked moon proj(2)/sin(i) = -cos(f) from the ascending node
                        ! of the apparent solar orbit. Its mean square is 1/2, so this first
                        ! harmonic gives <di/dt> = scale * B_i / v on a circular orbit.
                        if (si > 16*epsilon(si)) recoil = recoil + &
                           2.0_DP * scale * coeff(2) * (proj(2)/si) * a(:,3)
                     end do
                     exit
                  end associate
               end do
            end if
            if (all(recoil == 0.0_DP)) cycle
            if (present(dt)) then
               if (param%lenergy) dv(:, i) = dt * recoil
               if (.not. param%lenergy) pl%vh(:, i) = pl%vh(:, i) + dt * recoil
            else
               pl%ah(:, i) = pl%ah(:, i) + recoil
            end if
         end do
         if (param%lenergy) then
            if (present(dt)) then
               call radiation_book(self, pl, .false., dv, dv, id)
               pl%vh(:, 1:pl%nbody) = pl%vh(:, 1:pl%nbody) + dv
            else
               call self%end_ledger_accel(pl, id)
            end if
         end if
      end associate
   end subroutine swiftest_byorp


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
                                          tp%emissivity, tp%gamma, tp%heat_capacity, tp%albedo, tp%rot_k, rpl, vhpl, &
                                          tp%thermal, ay)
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


   module subroutine swiftest_facet_radiation_resolve(nbody_system, param)
      !! author: David A. Minton
      !!
      !! FACET_RADIATION asks for photon forces and torques on the illuminated rotating meshes wherever they apply, as the
      !! Python frontend reads it, so that a parameter file gives the same run from either. The parameter reader has
      !! already left it off without rigid rotation or alongside prescribed YORP or BYORP. Here, with the bodies and the
      !! external perturbers set up, it stays on only if some body has a mesh and, on a run that is not a restart, some
      !! body shines. When it goes off the thermal properties and facet states it called for go with it, and so does its
      !! ledger entry, registered before the bodies were read: it keeps its place, so that the ids of the entries after
      !! it do not change, but loses its name, which leaves it out of the output.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: nsrc
      real(DP), dimension(:,:), allocatable :: rsrc
      real(DP), dimension(:),   allocatable :: lum, radius
      integer(I4B) :: id
      logical :: lmesh

      if (.not. param%lfacet_radiation) return
      lmesh = .false.
      if (allocated(nbody_system%shapes)) lmesh = any(nbody_system%shapes(:)%lmesh)
      if (lmesh .and. .not. param%lrestart) then
         call swiftest_radiation_sources(nbody_system, nbody_system%t, .false., nsrc, rsrc, lum, radius)
         lmesh = (nsrc > 0)
      end if
      if (lmesh) return
      param%lfacet_radiation = .false.
      param%nfacet_state = 0
      param%lthermal_pl = param%lyarkovsky .or. param%lradiation
      id = nbody_system%get_ledger_id("facet_radiation")
      if (id > 0) nbody_system%ledger(id)%name = ""
      write(param%display_unit, '(A)') " Radiation on meshes is off: no body with a mesh is lit by a light source."

      return
   end subroutine swiftest_facet_radiation_resolve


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

      call radiation_occulted_one(alpha_occ, alpha_src, theta, frac)

      return
   end function swiftest_radiation_occulted_fraction


   pure elemental subroutine radiation_occulted_one(alpha_occ, alpha_src, theta, frac)
      !! author: David A. Minton
      !!
      !! Common disk-overlap kernel (swiftest_radiation_occulted_one.inc).
      implicit none
      include "swiftest_radiation_occulted_one.inc"
   end subroutine radiation_occulted_one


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
