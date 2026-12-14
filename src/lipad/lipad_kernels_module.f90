! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module lipad_kernels
   !! author: David A. Minton
   !!
   !! Stateless physics kernels for the LIPAD statistical (sub-grid) model of planetesimal disks.
   !!
   !! Every procedure in this module is pure (most are elemental) and depends only on its arguments. None of them know about
   !! Swiftest bodies, tracers, disk grids, or parameters. Stochastic choices are made by the caller, which passes uniform
   !! deviates in as arguments. The deviates themselves come from a counter-based generator (lipad_kernel_philox4x32), which
   !! is also a pure function: it maps a key and a counter to random bits, with no state, so the operators can name each
   !! deviate by (body, step, event) and get the same numbers whatever the number of threads. This keeps the physics testable
   !! in isolation and lets the operator layer (module `lipad`) decide how the kernels are sampled, parallelized, and applied.
   !!
   !! All quantities are in the caller's consistent system of units. Masses are always passed as gravitational masses
   !! (G * m, as stored in Swiftest's `Gmass` arrays), so no explicit gravitational constant appears in any kernel.
   !!
   !! The physical model is adapted from LIPAD, the Lagrangian Integrator for Planetary Accretion and Dynamics, developed by
   !! Harold F. Levison, Martin J. Duncan, and Edward Thommes, and later extended by Kevin J. Walsh. Formulas were checked
   !! against both the paper and the LIPAD source (`swift_lipadBC.f`); where the two differ, the source is followed and the
   !! difference is noted in the procedure's documentation.
   !!
   !! Reference:
   !!
   !!    Levison, H.F., Duncan, M.J., Thommes, E., 2012. A Lagrangian Integrator for Planetary Accretion and Dynamics (LIPAD).
   !!       AJ 144, 119. https://doi.org/10.1088/0004-6256/144/4/119
   use globals
   implicit none
   public

   real(DP), parameter :: LIPAD_ISOLATION_CH = 2 * sqrt(3._DP)
      !! Default spacing coefficient (in mutual Hill radii) for the isolation criterion. Wetherill & Stewart (1993)
   real(DP), parameter :: LIPAD_GAMMA_GAS = 1.4_DP
      !! Default adiabatic index of the nebular gas (used for the drag coefficient). Matches LIPAD's sqrt(2*gamma) = 1.67
   integer(I4B), parameter :: LIPAD_MIGR_NDEV = 61
      !! Uniform deviates lipad_kernel_migr_entry takes: three for each of its 20 points on the encounter sphere, and one to
      !! choose the entry state

   ! Encounter geometry, rates, and gravitational focusing
   interface
      elemental module function lipad_kernel_hill_radius(a, Gm1, Gm2, GMcb) result(rhill)
         implicit none
         real(DP), intent(in) :: a
            !! Heliocentric distance (or semimajor axis) of the pair
         real(DP), intent(in) :: Gm1
            !! G * mass of the first body
         real(DP), intent(in) :: Gm2
            !! G * mass of the second body
         real(DP), intent(in) :: GMcb
            !! G * mass of the central body
         real(DP)             :: rhill
            !! Mutual Hill radius
      end function lipad_kernel_hill_radius

      elemental module function lipad_kernel_focusing_factor(Gm1, r1, Gm2, r2, a, vrel, GMcb) result(fg)
         implicit none
         real(DP), intent(in) :: Gm1
            !! G * mass of the target
         real(DP), intent(in) :: r1
            !! Physical radius of the target
         real(DP), intent(in) :: Gm2
            !! G * mass of the impactor
         real(DP), intent(in) :: r2
            !! Physical radius of the impactor
         real(DP), intent(in) :: a
            !! Heliocentric distance of the encounter
         real(DP), intent(in) :: vrel
            !! Relative encounter speed
         real(DP), intent(in) :: GMcb
            !! G * mass of the central body
         real(DP)             :: fg
            !! Gravitational focusing factor multiplying the geometric cross-section
      end function lipad_kernel_focusing_factor

      elemental module function lipad_kernel_cross_section_collision(radius_t, radius_mean, radius2_mean, fg, h) &
                                                                                                         result(sigma)
         implicit none
         real(DP), intent(in) :: radius_t
            !! Radius of the target planetesimal
         real(DP), intent(in) :: radius_mean
            !! Mean radius of impactors in the population, <s>
         real(DP), intent(in) :: radius2_mean
            !! Mean square radius of impactors in the population, <s**2>
         real(DP), intent(in) :: fg
            !! Gravitational focusing factor
         real(DP), intent(in) :: h
            !! Vertical scale height of the impactor population. Pass zero to skip the thin-disk correction
         real(DP)             :: sigma
            !! Collision cross-section
      end function lipad_kernel_cross_section_collision

      elemental module function lipad_kernel_cross_section_scatter(r_enc, h_eff) result(sigma)
         implicit none
         real(DP), intent(in) :: r_enc
            !! Encounter radius (a multiple of the Hill radius)
         real(DP), intent(in) :: h_eff
            !! Effective half-thickness of the slab that impactors can occupy
         real(DP)             :: sigma
            !! Cross-section for a gravitational scattering encounter
      end function lipad_kernel_cross_section_scatter

      elemental module function lipad_kernel_encounter_probability(n, sigma, w, dt) result(p)
         implicit none
         real(DP), intent(in) :: n
            !! Local number density of interlopers
         real(DP), intent(in) :: sigma
            !! Encounter cross-section
         real(DP), intent(in) :: w
            !! Encounter speed
         real(DP), intent(in) :: dt
            !! Statistical time step
         real(DP)             :: p
            !! Expected number of encounters per planetesimal in dt (a probability when p << 1)
      end function lipad_kernel_encounter_probability

      elemental module function lipad_kernel_encounter_speed(dv_r, dv_z, dv_phi, v_shear) result(w)
         implicit none
         real(DP), intent(in) :: dv_r
            !! Radial component of the relative velocity
         real(DP), intent(in) :: dv_z
            !! Vertical component of the relative velocity
         real(DP), intent(in) :: dv_phi
            !! Azimuthal component of the relative velocity
         real(DP), intent(in) :: v_shear
            !! Keplerian shear velocity across the encounter radius
         real(DP)             :: w
            !! Encounter speed including shear
      end function lipad_kernel_encounter_speed

      elemental module function lipad_kernel_midplane_number_density(number, area, h) result(n0)
         implicit none
         real(DP), intent(in) :: number
            !! Number of planetesimals in the annulus
         real(DP), intent(in) :: area
            !! Area of the annulus
         real(DP), intent(in) :: h
            !! Gaussian vertical scale height of the population
         real(DP)             :: n0
            !! Midplane number density
      end function lipad_kernel_midplane_number_density

      elemental module function lipad_kernel_number_density(n0, z, h) result(n)
         implicit none
         real(DP), intent(in) :: n0
            !! Midplane number density
         real(DP), intent(in) :: z
            !! Height above the midplane
         real(DP), intent(in) :: h
            !! Gaussian vertical scale height
         real(DP)             :: n
            !! Number density at height z
      end function lipad_kernel_number_density

      elemental module function lipad_kernel_isolation_width(a, Gm, GMcb, sigma_r, vc, c_h) result(width)
         implicit none
         real(DP), intent(in) :: a
            !! Heliocentric distance of the annulus
         real(DP), intent(in) :: Gm
            !! G * mass of a typical planetesimal in the size bin
         real(DP), intent(in) :: GMcb
            !! G * mass of the central body
         real(DP), intent(in) :: sigma_r
            !! Radial velocity dispersion of the size bin
         real(DP), intent(in) :: vc
            !! Local circular speed
         real(DP), intent(in) :: c_h
            !! Spacing coefficient in mutual Hill radii (see LIPAD_ISOLATION_CH)
         real(DP)             :: width
            !! Radial width of the zone each body dynamically controls
      end function lipad_kernel_isolation_width

      elemental module function lipad_kernel_isolation_bmin(delta_a, number, a, sigma_r, vc) result(bmin)
         implicit none
         real(DP), intent(in) :: delta_a
            !! Radial width of the annulus
         real(DP), intent(in) :: number
            !! Number of planetesimals in the annulus at this size and larger
         real(DP), intent(in) :: a
            !! Heliocentric distance of the annulus
         real(DP), intent(in) :: sigma_r
            !! Radial velocity dispersion
         real(DP), intent(in) :: vc
            !! Local circular speed
         real(DP)             :: bmin
            !! Minimum impact parameter for encounters between isolated bodies (never negative)
      end function lipad_kernel_isolation_bmin

      elemental module function lipad_kernel_impact_accept(b_r, b_z, r_enc, bz_max, bmin) result(laccept)
         implicit none
         real(DP), intent(in) :: b_r
            !! In-plane component of the trial impact parameter
         real(DP), intent(in) :: b_z
            !! Out-of-plane component of the trial impact parameter
         real(DP), intent(in) :: r_enc
            !! Encounter radius
         real(DP), intent(in) :: bz_max
            !! Largest out-of-plane offset allowed by the disk thickness
         real(DP), intent(in) :: bmin
            !! Smallest allowed impact parameter
         logical              :: laccept
            !! True if the trial point lies in the allowed region of the encounter plane
      end function lipad_kernel_impact_accept
   end interface

   ! Collisional outcomes: specific energy, catastrophic disruption threshold, fragment distribution
   interface
      elemental module function lipad_kernel_specific_impact_energy(Gm_t, Gm_i, vrel2) result(Q)
         implicit none
         real(DP), intent(in) :: Gm_t
            !! G * mass of the target
         real(DP), intent(in) :: Gm_i
            !! G * mass of the impactor
         real(DP), intent(in) :: vrel2
            !! Square of the impact speed
         real(DP)             :: Q
            !! Kinetic energy of the impactor per unit total mass
      end function lipad_kernel_specific_impact_energy

      elemental module function lipad_kernel_qstar_d(radius, density, Q0, B, alpha, beta, radius_ref) result(qstar)
         implicit none
         real(DP), intent(in) :: radius
            !! Radius at which the threshold is evaluated
         real(DP), intent(in) :: density
            !! Bulk density of the body
         real(DP), intent(in) :: Q0
            !! Strength-regime coefficient (specific energy units)
         real(DP), intent(in) :: B
            !! Gravity-regime coefficient (specific energy per unit density)
         real(DP), intent(in) :: alpha
            !! Strength-regime exponent
         real(DP), intent(in) :: beta
            !! Gravity-regime exponent
         real(DP), intent(in) :: radius_ref
            !! Reference radius that the power laws are normalized to (1 cm for Benz & Asphaug 1999)
         real(DP)             :: qstar
            !! Specific energy needed to disperse half the total mass
      end function lipad_kernel_qstar_d

      elemental module subroutine lipad_kernel_fragment_parameters(q_ratio, mlr, mlf, qpow)
         implicit none
         real(DP), intent(in)  :: q_ratio
            !! Ratio of the specific impact energy to the disruption threshold, Q/Q*_D
         real(DP), intent(out) :: mlr
            !! Mass of the largest remnant, as a fraction of the total colliding mass
         real(DP), intent(out) :: mlf
            !! Mass of the largest fragment, as a fraction of the total colliding mass
         real(DP), intent(out) :: qpow
            !! Cumulative power-law slope of the fragment size distribution
      end subroutine lipad_kernel_fragment_parameters

      pure module function lipad_kernel_fragment_mass_icdf(u, qpow, mlr, mlf) result(mfrag)
         implicit none
         real(DP), intent(in) :: u
            !! Uniform deviate in [0,1)
         real(DP), intent(in) :: qpow
            !! Cumulative size-distribution slope of the large fragments
         real(DP), intent(in) :: mlr
            !! Largest remnant mass fraction
         real(DP), intent(in) :: mlf
            !! Largest fragment mass fraction
         real(DP)             :: mfrag
            !! Fragment mass fraction drawn by mass (zero if the distribution is degenerate)
      end function lipad_kernel_fragment_mass_icdf

      pure module function lipad_kernel_restitution_bounce(xr, vr, cn, ct) result(vrn)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: xr
            !! Relative position of the impactor with respect to the target
         real(DP), dimension(NDIM), intent(in) :: vr
            !! Relative velocity of the impactor with respect to the target before the bounce
         real(DP),                  intent(in) :: cn
            !! Coefficient of restitution along the line of centers
         real(DP),                  intent(in) :: ct
            !! Coefficient of restitution across the line of centers
         real(DP), dimension(NDIM)             :: vrn
            !! Relative velocity after the bounce
      end function lipad_kernel_restitution_bounce
   end interface

   ! Velocity evolution: impulse-approximation stirring kicks and dynamical friction
   interface
      elemental module subroutine lipad_kernel_impulse_kick(Gm_t, Gm_i, b, vrel, dv_perp, dv_par)
         implicit none
         real(DP), intent(in)  :: Gm_t
            !! G * mass of the target
         real(DP), intent(in)  :: Gm_i
            !! G * mass of the interloper
         real(DP), intent(in)  :: b
            !! Impact parameter
         real(DP), intent(in)  :: vrel
            !! Relative speed at infinity
         real(DP), intent(out) :: dv_perp
            !! Velocity change of the target perpendicular to the relative velocity (toward the interloper)
         real(DP), intent(out) :: dv_par
            !! Velocity change of the target antiparallel to the relative velocity
      end subroutine lipad_kernel_impulse_kick

      elemental module function lipad_kernel_coulomb_log(bmax, bmin, b0) result(lnlam)
         implicit none
         real(DP), intent(in) :: bmax
            !! Largest impact parameter that contributes
         real(DP), intent(in) :: bmin
            !! Smallest impact parameter (physical contact, including focusing)
         real(DP), intent(in) :: b0
            !! Impact parameter for a 90 degree deflection
         real(DP)             :: lnlam
            !! Coulomb logarithm (never negative)
      end function lipad_kernel_coulomb_log

      elemental module function lipad_kernel_dynfric_speed(vrel, vc, hill_factor, sigma_r) result(vcor)
         implicit none
         real(DP), intent(in) :: vrel
            !! Speed of the body relative to the local mean flow of the field particles
         real(DP), intent(in) :: vc
            !! Local circular speed
         real(DP), intent(in) :: hill_factor
            !! Reduced Hill radius of the body, (m / 3 M_cb)**(1/3)
         real(DP), intent(in) :: sigma_r
            !! Radial velocity dispersion of the field particles
         real(DP)             :: vcor
            !! Encounter speed used in the friction formula, floored at the Hill speed in the shear-dominated regime
      end function lipad_kernel_dynfric_speed

      elemental module function lipad_kernel_dynfric_accel(Gm_t, radius_t, Gm_f, radius_f, n_f, vrel, vcor, sigma, bmax) &
                                                                                                         result(accel)
         implicit none
         real(DP), intent(in) :: Gm_t
            !! G * mass of the body being decelerated
         real(DP), intent(in) :: radius_t
            !! Radius of the body being decelerated
         real(DP), intent(in) :: Gm_f
            !! G * mass of a typical field particle
         real(DP), intent(in) :: radius_f
            !! Radius of a typical field particle
         real(DP), intent(in) :: n_f
            !! Number density of field particles
         real(DP), intent(in) :: vrel
            !! Speed of the body relative to the field particles' mean flow
         real(DP), intent(in) :: vcor
            !! Shear-corrected encounter speed (see lipad_kernel_dynfric_speed)
         real(DP), intent(in) :: sigma
            !! One-dimensional velocity dispersion of the field (floored at the shear speed by the caller)
         real(DP), intent(in) :: bmax
            !! Largest impact parameter that contributes
         real(DP)             :: accel
            !! Magnitude of the dynamical friction deceleration, directed against the relative velocity
      end function lipad_kernel_dynfric_accel
   end interface

   ! Gas disk: structure, aerodynamic drag, and Type I tidal damping
   interface
      elemental module function lipad_kernel_gas_density(rho0, r, z, r_ref, alpha, zs) result(rho)
         implicit none
         real(DP), intent(in) :: rho0
            !! Midplane gas density at r_ref
         real(DP), intent(in) :: r
            !! Cylindrical radius
         real(DP), intent(in) :: z
            !! Height above the midplane
         real(DP), intent(in) :: r_ref
            !! Reference radius for rho0
         real(DP), intent(in) :: alpha
            !! Power-law index of the midplane density, rho ~ r**(-alpha)
         real(DP), intent(in) :: zs
            !! Gas scale height at r, in the convention rho ~ exp(-z**2 / zs**2)
         real(DP)             :: rho
            !! Gas density
      end function lipad_kernel_gas_density

      elemental module function lipad_kernel_gas_scale_height(zs0, r, r_ref, flare) result(zs)
         implicit none
         real(DP), intent(in) :: zs0
            !! Scale height at r_ref
         real(DP), intent(in) :: r
            !! Cylindrical radius
         real(DP), intent(in) :: r_ref
            !! Reference radius for zs0
         real(DP), intent(in) :: flare
            !! Flaring index, zs ~ r**flare (5/4 for the Hayashi 1981 nebula)
         real(DP)             :: zs
            !! Scale height at r
      end function lipad_kernel_gas_scale_height

      elemental module function lipad_kernel_gas_eta(cs_over_vk, dlnP_dlnr) result(eta)
         implicit none
         real(DP), intent(in) :: cs_over_vk
            !! Ratio of the gas sound speed to the Keplerian speed
         real(DP), intent(in) :: dlnP_dlnr
            !! Logarithmic radial gradient of the midplane gas pressure
         real(DP)             :: eta
            !! Fractional deviation of the gas rotation from Keplerian, eta = (1 - (v_g / v_K)**2) / 2
      end function lipad_kernel_gas_eta

      elemental module function lipad_kernel_gas_drag_coefficient(mach, knudsen, gamma) result(cd)
         implicit none
         real(DP), intent(in) :: mach
            !! Mach number of the body relative to the gas
         real(DP), intent(in) :: knudsen
            !! Knudsen number (gas mean free path over body radius)
         real(DP), intent(in) :: gamma
            !! Adiabatic index of the gas
         real(DP)             :: cd
            !! Aerodynamic drag coefficient
      end function lipad_kernel_gas_drag_coefficient

      elemental module function lipad_kernel_gas_drag_rate(vrel, rho_g, cs, mfp, s, rho_p, gamma) result(rate)
         implicit none
         real(DP), intent(in) :: vrel
            !! Speed of the body relative to the gas
         real(DP), intent(in) :: rho_g
            !! Gas density
         real(DP), intent(in) :: cs
            !! Adiabatic sound speed of the gas (sets the Mach number)
         real(DP), intent(in) :: mfp
            !! Mean free path of the gas molecules
         real(DP), intent(in) :: s
            !! Radius of the body
         real(DP), intent(in) :: rho_p
            !! Bulk density of the body
         real(DP), intent(in) :: gamma
            !! Adiabatic index of the gas
         real(DP)             :: rate
            !! Drag deceleration divided by the relative speed: the inverse stopping time
      end function lipad_kernel_gas_drag_rate

      pure module subroutine lipad_kernel_gas_gap(GMcb, Gm, r, zs, gamma, alpha, lopen, dgap, drepul)
         implicit none
         real(DP), intent(in)  :: GMcb
            !! G * mass of the central body
         real(DP), intent(in)  :: Gm
            !! G * mass of the body
         real(DP), intent(in)  :: r
            !! Cylindrical distance of the body from the central body
         real(DP), intent(in)  :: zs
            !! Gas scale height at r, in the convention rho ~ exp(-z**2 / zs**2)
         real(DP), intent(in)  :: gamma
            !! Adiabatic index of the gas
         real(DP), intent(in)  :: alpha
            !! Viscosity parameter of the gas disk
         logical,  intent(out) :: lopen
            !! True if the body opens a gap
         real(DP), intent(out) :: dgap
            !! Half-width of the gap
         real(DP), intent(out) :: drepul
            !! Distance from the body to the outer end of the repulsive region
      end subroutine lipad_kernel_gas_gap

      elemental module function lipad_kernel_gas_gap_eta_factor(r, rgap_out, rrepul) result(f)
         implicit none
         real(DP), intent(in) :: r
            !! Cylindrical distance from the central body
         real(DP), intent(in) :: rgap_out
            !! Outer edge of the gap
         real(DP), intent(in) :: rrepul
            !! Outer end of the repulsive region of the gap
         real(DP)             :: f
            !! Factor on eta
      end function lipad_kernel_gas_gap_eta_factor

      pure module function lipad_kernel_gas_velocity(rh, GMcb, eta) result(vgas)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: rh
            !! Heliocentric position
         real(DP),                  intent(in) :: GMcb
            !! G * mass of the central body
         real(DP),                  intent(in) :: eta
            !! Pressure-support parameter of the gas at rh
         real(DP), dimension(NDIM)             :: vgas
            !! Heliocentric velocity of the gas at rh
      end function lipad_kernel_gas_velocity

      elemental module subroutine lipad_kernel_gas_drift_velocity(vk, rcyl, eta, tstop, vphi, vr)
         implicit none
         real(DP), intent(in)  :: vk
            !! Keplerian speed at the body's distance from the central body
         real(DP), intent(in)  :: rcyl
            !! Distance from the z axis
         real(DP), intent(in)  :: eta
            !! Pressure-support parameter of the gas
         real(DP), intent(in)  :: tstop
            !! Stopping time
         real(DP), intent(out) :: vphi
            !! Azimuthal velocity of the drift
         real(DP), intent(out) :: vr
            !! Radial velocity of the drift (negative inward)
      end subroutine lipad_kernel_gas_drift_velocity

      elemental module function lipad_kernel_bondi_radius(Gm, vrel, tstop) result(rcap)
         implicit none
         real(DP), intent(in) :: Gm
            !! G * mass of the accreting body
         real(DP), intent(in) :: vrel
            !! Speed of the accreting body relative to the mean flow of the pebbles
         real(DP), intent(in) :: tstop
            !! Stopping time of the pebbles
         real(DP)             :: rcap
            !! Capture radius in the settling regime, before any limits
      end function lipad_kernel_bondi_radius

      elemental module subroutine lipad_kernel_typeI_timescales(GMcb, Gm, a, e, h_over_a, sigma_a2_over_mcb, c_a, c_e, &
                                                               spower, ledge, ta, te, ti)
         implicit none
         real(DP), intent(in)  :: GMcb
            !! G * mass of the central body
         real(DP), intent(in)  :: Gm
            !! G * mass of the embryo
         real(DP), intent(in)  :: a
            !! Semimajor axis of the embryo
         real(DP), intent(in)  :: e
            !! Eccentricity of the embryo
         real(DP), intent(in)  :: h_over_a
            !! Gas aspect ratio at a (sound speed over Keplerian speed)
         real(DP), intent(in)  :: sigma_a2_over_mcb
            !! Local gas surface density times a**2, divided by the central body mass
         real(DP), intent(in)  :: c_a
            !! Efficiency factor for semimajor axis damping (1 for Tanaka et al. 2002)
         real(DP), intent(in)  :: c_e
            !! Efficiency factor for eccentricity damping
         real(DP), intent(in)  :: spower
            !! Power-law index of the gas surface density, Sigma ~ r**(-spower)
         logical,  intent(in)  :: ledge
            !! True inside the repulsive inner-edge region, where the eccentricity correction is not applied
         real(DP), intent(out) :: ta
            !! Semimajor axis damping timescale
         real(DP), intent(out) :: te
            !! Eccentricity damping timescale
         real(DP), intent(out) :: ti
            !! Inclination damping timescale
      end subroutine lipad_kernel_typeI_timescales

      pure module function lipad_kernel_typeI_accel(rh, vh, ta, te, ti, sgn) result(accel)
         implicit none
         real(DP), dimension(NDIM), intent(in) :: rh
            !! Heliocentric position
         real(DP), dimension(NDIM), intent(in) :: vh
            !! Heliocentric velocity
         real(DP),                  intent(in) :: ta
            !! Semimajor axis damping timescale
         real(DP),                  intent(in) :: te
            !! Eccentricity damping timescale
         real(DP),                  intent(in) :: ti
            !! Inclination damping timescale
         real(DP),                  intent(in) :: sgn
            !! -1 for inward migration in the main disk, +1 in the repulsive inner-edge region
         real(DP), dimension(NDIM)             :: accel
            !! Tidal acceleration
      end function lipad_kernel_typeI_accel
   end interface

   ! Orbit-averaged quantities used to build the disk field from tracer orbits
   interface
      elemental module function lipad_kernel_orbit_radial_cdf(a, e, r) result(frac)
         implicit none
         real(DP), intent(in) :: a
            !! Semimajor axis
         real(DP), intent(in) :: e
            !! Eccentricity (bound orbits, 0 <= e < 1)
         real(DP), intent(in) :: r
            !! Heliocentric distance
         real(DP)             :: frac
            !! Fraction of the orbital period spent at heliocentric distance less than r
      end function lipad_kernel_orbit_radial_cdf

      elemental module function lipad_kernel_orbit_radial_fraction(a, e, r_in, r_out) result(frac)
         implicit none
         real(DP), intent(in) :: a
            !! Semimajor axis
         real(DP), intent(in) :: e
            !! Eccentricity (bound orbits, 0 <= e < 1)
         real(DP), intent(in) :: r_in
            !! Inner edge of the annulus
         real(DP), intent(in) :: r_out
            !! Outer edge of the annulus
         real(DP)             :: frac
            !! Fraction of the orbital period spent in r_in <= r < r_out
      end function lipad_kernel_orbit_radial_fraction
   end interface

   ! Counter-based random numbers
   interface
      pure module function lipad_kernel_philox4x32(ctr, key) result(bits)
         implicit none
         integer(I8B), dimension(4), intent(in) :: ctr
            !! Counter: four words in [0, 2**32)
         integer(I8B), dimension(2), intent(in) :: key
            !! Key: two words in [0, 2**32)
         integer(I8B), dimension(4)             :: bits
            !! Four random words in [0, 2**32)
      end function lipad_kernel_philox4x32

      elemental module function lipad_kernel_uniform53(hi, lo) result(u)
         implicit none
         integer(I8B), intent(in) :: hi
            !! A random word in [0, 2**32), giving the high 27 bits
         integer(I8B), intent(in) :: lo
            !! A random word in [0, 2**32), giving the low 26 bits
         real(DP)                 :: u
            !! Uniform deviate in the open interval (0, 1), with 53 random bits
      end function lipad_kernel_uniform53
   end interface

   ! Three-body integration
   interface
      pure module subroutine lipad_kernel_integrate_three_body(GMcb, Gm0, Gm1, rcontact, x0, w0, x1, w1, tspan, lbad, &
                                                               hguess, lcontact)
         implicit none
         real(DP),                  intent(in)    :: GMcb, Gm0, Gm1
            !! G * mass of the central body and of the two bodies
         real(DP),                  intent(in)    :: rcontact
            !! Separation at which the bodies touch
         real(DP), dimension(NDIM), intent(inout) :: x0, w0, x1, w1
            !! Heliocentric positions and velocities of the two bodies
         real(DP),                  intent(in)    :: tspan
            !! Time to integrate over
         logical,                   intent(out)   :: lbad
            !! .true. if the bodies collided or the integration failed
         real(DP), optional,        intent(inout) :: hguess
            !! Step size to try first (used if positive); on return, the step size to try next
         logical,  optional,        intent(out)   :: lcontact
            !! .true. if the bodies came within rcontact of each other
      end subroutine lipad_kernel_integrate_three_body
   end interface

   ! Encounters of a sub-embryo with single planetesimals (planetesimal-driven migration). G * M of the central body is 1
   interface
      pure module function lipad_kernel_migr_overlap(apl, mpl, nhill, a, e) result(loverlap)
         implicit none
         real(DP), intent(in) :: apl
            !! Semimajor axis of the sub-embryo
         real(DP), intent(in) :: mpl
            !! Mass of the sub-embryo in units of the central body's
         real(DP), intent(in) :: nhill
            !! Encounter radius in Hill radii (LIPAD's ArnldK)
         real(DP), intent(in) :: a, e
            !! Semimajor axis and eccentricity of the planetesimal
         logical              :: loverlap
            !! .true. if the planetesimal can meet the sub-embryo
      end function lipad_kernel_migr_overlap

      pure module function lipad_kernel_migr_density(a, e, inc, po, z) result(den)
         implicit none
         real(DP), intent(in) :: a, e, inc
            !! Semimajor axis, eccentricity, and inclination
         real(DP), intent(in) :: po, z
            !! Cylindrical radius and height of the point
         real(DP)             :: den
            !! Density at the point
      end function lipad_kernel_migr_density

      pure module subroutine lipad_kernel_migr_velocities(a, e, inc, xc, yc, zc, vx, vy, vz, lbad)
         implicit none
         real(DP),               intent(in)  :: a, e, inc
            !! Semimajor axis, eccentricity, and inclination
         real(DP),               intent(in)  :: xc, yc, zc
            !! Heliocentric position of the point
         real(DP), dimension(4), intent(out) :: vx, vy, vz
            !! The four velocities
         logical,                intent(out) :: lbad
            !! .true. if there is no solution
      end subroutine lipad_kernel_migr_velocities

      pure module subroutine lipad_kernel_migr_entry(a, e, inc, apl, ruse, u, prob, x, v)
         implicit none
         real(DP),                  intent(in)  :: a, e, inc
            !! Semimajor axis, eccentricity, and inclination of the planetesimal
         real(DP),                  intent(in)  :: apl
            !! Radius of the sub-embryo's circular orbit, which is at (apl, 0, 0)
         real(DP),                  intent(in)  :: ruse
            !! Radius of the encounter sphere
         real(DP), dimension(:),    intent(in)  :: u
            !! LIPAD_MIGR_NDEV uniform deviates in (0, 1)
         real(DP),                  intent(out) :: prob
            !! Rate of entry into the sphere (zero if the planetesimal cannot enter)
         real(DP), dimension(NDIM), intent(out) :: x, v
            !! Heliocentric position and velocity of the planetesimal as it enters the sphere
      end subroutine lipad_kernel_migr_entry

      pure module function lipad_kernel_migr_hp_radius(apl, mpl, a) result(rhp)
         implicit none
         real(DP), intent(in) :: apl
            !! Semimajor axis of the sub-embryo
         real(DP), intent(in) :: mpl
            !! Mass of the sub-embryo in units of the central body's
         real(DP), intent(in) :: a
            !! Semimajor axis of the planetesimal
         real(DP)             :: rhp
            !! Encounter radius
      end function lipad_kernel_migr_hp_radius
   end interface

   ! Particle-mesh self-gravity of the tracer disk (lipad_kernels_pm.f90)
   real(DP), parameter :: PM_DELTAPO = 1.01_DP
      !! Ratio of the radii at which the potential is differenced for the radial force of the tracer disk (LIPAD's DELTAPO)

   interface
      pure module subroutine lipad_kernel_pm_grid(uin, du, ucent, po, scale, sqrpoi)
         implicit none
         real(DP),                intent(in)  :: uin, du
            !! ln r of the inner edge of the grid, and the width of the annuli in ln r
         real(DP), dimension(0:), intent(out) :: ucent
            !! ln r of the annulus centers, 0 to n + 1
         real(DP), dimension(:),  intent(out) :: po, scale, sqrpoi
            !! Radius of the annulus centers, reduced mass per unit G * mass, and 1 / sqrt(po)
      end subroutine lipad_kernel_pm_grid

      pure module subroutine lipad_kernel_pm_deposit(sgn, Gm, u, uin, du, ucent, scale, mb)
         implicit none
         real(DP),                intent(in)    :: sgn, Gm, u
            !! Sign, G * mass, and ln r of the body
         real(DP),                intent(in)    :: uin, du
            !! ln r of the inner edge of the grid, and the width of the annuli in ln r
         real(DP), dimension(0:), intent(in)    :: ucent
            !! ln r of the annulus centers, 0 to n + 1
         real(DP), dimension(:),  intent(in)    :: scale
            !! Reduced mass per unit G * mass of each annulus
         real(DP), dimension(:),  intent(inout) :: mb
            !! Reduced mass of each annulus
      end subroutine lipad_kernel_pm_deposit

      pure module subroutine lipad_kernel_pm_potential(gt, sqrpoi, mb, pot)
         implicit none
         real(DP), dimension(0:), intent(in)  :: gt
            !! Green's function at separations of 0 to n - 1 annuli
         real(DP), dimension(:),  intent(in)  :: sqrpoi
            !! 1 / sqrt(r) at the annulus centers
         real(DP), dimension(:),  intent(in)  :: mb
            !! Reduced mass of each annulus
         real(DP), dimension(:),  intent(out) :: pot
            !! Potential at the annulus centers
      end subroutine lipad_kernel_pm_potential

      pure module function lipad_kernel_pm_radial_accel(x, y, Gm, u0, uin, du, ucent, scale, sqrpoi, gt, pot) result(ar)
         implicit none
         real(DP),                intent(in) :: x, y
            !! Position in the plane
         real(DP),                intent(in) :: Gm, u0
            !! G * mass and ln r of the body itself, if it is in pot (else Gm = 0)
         real(DP),                intent(in) :: uin, du
            !! ln r of the inner edge of the grid, and the width of the annuli in ln r
         real(DP), dimension(0:), intent(in) :: ucent
            !! ln r of the annulus centers, 0 to n + 1
         real(DP), dimension(:),  intent(in) :: scale, sqrpoi
            !! Reduced mass per unit G * mass, and 1 / sqrt(r), at the annulus centers
         real(DP), dimension(0:), intent(in) :: gt
            !! Green's function at separations of 0 to n - 1 annuli
         real(DP), dimension(:),  intent(in) :: pot
            !! Potential at the annulus centers
         real(DP)                            :: ar
            !! Radial acceleration (negative inward)
      end function lipad_kernel_pm_radial_accel

      pure module subroutine lipad_kernel_pm_green(du, nphi, gt)
         implicit none
         real(DP),                intent(in)  :: du
            !! Width of the annuli in u = ln r
         integer(I4B),            intent(in)  :: nphi
            !! Number of cells around a ring
         real(DP), dimension(0:), intent(out) :: gt
            !! Green's function at separations of 0, 1, 2, ... annuli
      end subroutine lipad_kernel_pm_green

      pure module subroutine lipad_kernel_pm_weights(u, uin, du, ucent, iul, iuu, fm, lin)
         implicit none
         real(DP),                intent(in)  :: u
            !! ln r of the body
         real(DP),                intent(in)  :: uin, du
            !! ln r of the inner edge of the grid, and the width of the annuli in ln r
         real(DP), dimension(0:), intent(in)  :: ucent
            !! ln r of the annulus centers, 0 to n + 1
         integer(I4B),            intent(out) :: iul, iuu
            !! The two annuli the mass goes to
         real(DP),                intent(out) :: fm
            !! Fraction of the mass that goes to iuu
         logical,                 intent(out) :: lin
            !! .false. if the body is off the grid
      end subroutine lipad_kernel_pm_weights

      pure module subroutine lipad_kernel_pm_stencil(u, uin, du, ucent, iu1, delu, lin)
         implicit none
         real(DP),                intent(in)  :: u
            !! ln r of the point
         real(DP),                intent(in)  :: uin, du
            !! ln r of the inner edge of the grid, and the width of the annuli in ln r
         real(DP), dimension(0:), intent(in)  :: ucent
            !! ln r of the annulus centers, 0 to n + 1
         integer(I4B),            intent(out) :: iu1
            !! First annulus of the stencil
         real(DP),                intent(out) :: delu
            !! Position between the middle two centers of the stencil, from 0 to 1
         logical,                 intent(out) :: lin
            !! .false. if the point is off the grid
      end subroutine lipad_kernel_pm_stencil

      pure module function lipad_kernel_pm_interp(y, delu) result(p)
         implicit none
         real(DP), dimension(0:3), intent(in) :: y
            !! Values at four consecutive, evenly spaced points
         real(DP),                 intent(in) :: delu
            !! Position between the middle two, from 0 to 1
         real(DP)                             :: p
            !! Interpolated value
      end function lipad_kernel_pm_interp
   end interface

end module lipad_kernels
