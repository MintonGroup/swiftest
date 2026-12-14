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
!!  - YORP effect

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
        !! Linear l=1 thermal response of a conducting sphere (Vokrouhlický 1998, 1999).
        !! scaled_radius = radius / skin depth. The log derivative is z j1'(z) / j1(z).
        implicit none
        real(DP), intent(in) :: scaled_radius, lambda
        complex(DP) :: response, z, z2, derivative, cot_z, w
        complex(DP), parameter :: eye = (0.0_DP, 1.0_DP)

        z = (1.0_DP - eye) * (scaled_radius / sqrt(2.0_DP))
        z2 = z*z
        if (scaled_radius < 0.05_DP) then
            ! The direct denominator 1 - z cot(z) loses precision for small bodies.
            derivative = 1.0_DP - z2 * (0.2_DP + z2 * (1.0_DP/175 + z2 * (2.0_DP/7875)))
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
        !! Linear finite-sphere diurnal and seasonal recoil, following the conventions of
        !! Brož's swift_rmvs3_fp_ye_yorp. See Vokrouhlický (1998, A&A 335, 1093)
        !! and Vokrouhlický & Farinella (1999, AJ 118, 3049).
        !! All inputs in simulation units, spin in radians/TU.
        implicit none
        real(DP), intent(in) :: mu, mass, radius, r(NDIM), v(NDIM), rot(NDIM)
        real(DP), intent(in) :: emissivity, gamma, albedo, rho_cp, lum, inv_c2, sigma
        real(DP), intent(out) :: acc(NDIM)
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
            jm = bessel_jn(k-1, k*ecc)
            jp = bessel_jn(k+1, k*ecc)
            forcing = k * cmplx(sp * (jm - jp), -sq * eta * (jm + jp), kind=DP)
            g = sphere_response(size_factor * sqrt(k*n), lambda)
            phase = phase * step
            seasonal = seasonal + real(g * forcing * phase, DP)
            if (ecc == 0.0_DP) exit
        end do
        acc = acc + scale * seasonal * spin
    end subroutine yarkovsky_vokrouhlicky

    module subroutine swiftest_yarkovsky_getacch_pl_all(nbody, lmask, mu, mass, radius, r_vec, v_vec, acc, rot, emissivity, &
                                                        gamma, albedo, rot_k, L_SUN_sys, inv_c2, sigma_sys, &
                                                        yark_radius_threshold_sys, model, rho_cp)
        !! Apply the selected recoil law to active massive bodies below the radius cutoff.
        implicit none
        ! Arguments
        integer(I4B), intent(in)                        :: nbody
            !! number of bodies in the system)
        logical, dimension(:), intent(in)               :: lmask
            !! logical mask for active bodies in the system
        real(DP), intent(in)                            :: L_SUN_sys, inv_c2, sigma_sys, yark_radius_threshold_sys
        character(*), intent(in)                       :: model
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
        real(DP) :: lag_angle_constants, a_yark(NDIM)

        if (model == "VERAS") lag_angle_constants = 0.5_DP * (sigma_sys / PI**5)**0.25_DP * L_SUN_sys**0.75_DP
        do i = 1, nbody
            if (.not. lmask(i) .or. radius(i) > yark_radius_threshold_sys) cycle
            if (radius(i) <= 0.0_DP .or. mass(i) <= 0.0_DP .or. mu(i) <= 0.0_DP) cycle
            if (gamma(i) <= 0.0_DP .or. emissivity(i) <= 0.0_DP .or. albedo(i) >= 1.0_DP) cycle
            if (all(rot(:, i) == 0.0_DP) .or. all(r_vec(:, i) == 0.0_DP)) cycle
            select case (model)
            case ("VOKROUHLICKY")
                call yarkovsky_vokrouhlicky(mu(i), mass(i), radius(i), r_vec(:, i), v_vec(:, i), rot(:, i) * DEG2RAD, &
                    emissivity(i), gamma(i), albedo(i), rho_cp, L_SUN_sys, inv_c2, sigma_sys, a_yark)
            case ("VERAS")
                call swiftest_yarkovsky_getacch_pl_one(lag_angle_constants, mu(i), mass(i), radius(i), r_vec(:, i), &
                    v_vec(:, i), rot(:, i) * DEG2RAD, emissivity(i), gamma(i), albedo(i), rot_k(i), L_SUN_sys, inv_c2, a_yark)
            case default
                error stop "Unknown Yarkovsky model"
            end select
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
    !     class(swiftest_nbody_system), intent(inout) :: nbody_system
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
        class(swiftest_nbody_system), intent(inout) :: nbody_system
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
                    
        !             fac1 = param%L_SUN_sys * (param%TU2S)**3 / (param%MU2KG * param%DU2M**2) * sqrt(param%inv_c2) * pl%radius(i)**2 / (4.0_DP * pl%mass(i) * rmag**2) ! SA/mc = L_sun * radius^2 / (4 * c * distance^2 * pl_mass)

        !             pl%ah(:, i) = pl%ah(:, i) + fac1 * Q_pr * ((vmag * param%inv_c - 1.0_DP) * pl%rh(:, i) / rmag - pl%vh(:, i) * param%inv_c) ! eqn. 5 in Burns, et al, 1979. https://doi.org/10.1016/0019-1035(79)90050-2; ICARUS 40, 1 - 48 (1979)

        !         end if
        !     end do
        ! end associate
            

        return
    end subroutine swiftest_radiation_getacch_pl

    ! module subroutine swiftest_yorp_getacch_pl(self, nbody_system, param)
    !     !! author: Kaustub P. Anand and David A. Minton
    !     !!
    !     !! Calculate the Yorp effect on massive bodies. 
    !     !! Based on << >>
    !     implicit none
    !     ! Arguments
    !     class(swiftest_pl),         intent(inout) :: self
    !         !! Swiftest body object
    !     class(swiftest_nbody_system), intent(inout) :: nbody_system
    !         !! Swiftest nbody system object
    !     class(swiftest_parameters),   intent(in)    :: param
    !         !! Current run configuration parameters
    !     ! Internals


    !     associate(pl => self)

    !     end associate

    !     return
    ! end subroutine swiftest_yorp_getacch_pl

end submodule s_swiftest_radiation