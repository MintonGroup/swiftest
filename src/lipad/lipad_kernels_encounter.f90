! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_encounter
   !! author: David A. Minton
   !!
   !! Encounter geometry, rates, and gravitational focusing for the LIPAD particle-in-a-box model.
contains

   elemental module function lipad_kernel_hill_radius(a, Gm1, Gm2, GMcb) result(rhill)
      !! author: David A. Minton
      !!
      !! Mutual Hill radius of a pair of bodies, \( r_H = a [(m_1 + m_2) / (3 M_\odot)]^{1/3} \).
      !!
      !! Adapted from the LIPAD routine focusing_factor (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in) :: a
         !! Heliocentric distance (or semimajor axis) of the pair
      real(DP), intent(in) :: Gm1
         !! G * mass of the first body
      real(DP), intent(in) :: Gm2
         !! G * mass of the second body
      real(DP), intent(in) :: GMcb
         !! G * mass of the central body
      ! Result
      real(DP)             :: rhill
         !! Mutual Hill radius

      rhill = a * ((Gm1 + Gm2) / (3 * GMcb))**THIRD

      return
   end function lipad_kernel_hill_radius


   elemental module function lipad_kernel_focusing_factor(Gm1, r1, Gm2, r2, a, vrel, GMcb) result(fg)
      !! author: David A. Minton
      !!
      !! Gravitational focusing factor for a collision between two planetesimals in a disk, including the effects of the
      !! solar tide when the encounter speed is comparable to or below the Hill speed.
      !!
      !! The two-body factor \( 1 + \beta v_{esc}^2 / v^2 \) uses the Wetherill & Stewart (1993) correction \( \beta \) for a
      !! Gaussian distribution of encounter speeds. In the low-speed regime the factor is replaced by the fits of Greenzweig
      !! & Lissauer (1990) to three-body integrations, rescaled so that they reduce to the two-body value at high speed. The
      !! effective relative inclination uses \( e_H = 2 i_H \) and the speed decomposition of Kenyon & Luu (1998), Eq. A1.
      !!
      !! Adapted from the LIPAD routines focusing_factor, LogF25, and LogF50 (Levison, Duncan & Thommes 2012;
      !! swift_lipadBC.f). The numerical coefficients match LIPAD's, written here in double precision (LIPAD used default
      !! real literals for several of them), so results agree with LIPAD to about single-precision accuracy.
      !!
      !! References:
      !!
      !!    Greenzweig, Y., Lissauer, J.J., 1990. Accretion rates of protoplanets. Icarus 87, 40-77.
      !!
      !!    Wetherill, G.W., Stewart, G.R., 1993. Formation of planetary embryos: Effects of fragmentation, low relative
      !!       velocity, and independent variation of eccentricity and inclination. Icarus 106, 190-209.
      !!
      !!    Kenyon, S.J., Luu, J.X., 1998. Accretion in the early Kuiper Belt. I. AJ 115, 2136-2160.
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: fg
         !! Gravitational focusing factor multiplying the geometric cross-section
      ! Internals
      real(DP) :: vesc2, rhill, v2k, vhill, beta, d, f2b, ri, f2b_liss, rlf2b, rlf2b_liss, rlfg

      if (vrel <= 0.0_DP) then
         fg = huge(fg)
         return
      end if

      vesc2 = 2 * (Gm1 + Gm2) / (r1 + r2)
      rhill = lipad_kernel_hill_radius(a, Gm1, Gm2, GMcb)
      v2k = GMcb / a

      ! Correction for a Gaussian distribution of encounter speeds (Wetherill & Stewart 1993)
      vhill = vrel / sqrt(v2k) / (rhill / a)
      if (vhill >= 2.0_DP) then
         beta = 2.7_DP
      else if (vhill < 1.0_DP) then
         beta = 1.0_DP
      else
         beta = 1.0_DP + (vhill - 1.0_DP) * 1.7_DP
      end if

      ! Sum of radii in units of the Hill radius, and the two-body focusing factor
      d = (r1 + r2) / rhill
      f2b = 1.0_DP + beta * vesc2 / vrel**2

      ! Effective relative inclination in Hill units (i_H in Greenzweig & Lissauer 1990), from Kenyon & Luu (1998) Eq. A1
      ri = a * sqrt((vrel**2 / v2k) * 4.0_DP / 7.0_DP) / rhill

      rlf2b = log10(f2b)
      f2b_liss = 1.0_DP + 1.80178_DP / d / ri**2
      rlf2b_liss = log10(f2b_liss)

      if (ri <= 0.25_DP) then
         rlfg = log_f25(ri, d) / rlf2b_liss * rlf2b
      else if (ri <= 0.5_DP) then
         ! Linear blend between the two fitting regimes
         rlfg = (2.0_DP - 4 * ri) * log_f25(0.25_DP, d * (4 * ri)**(-2)) &
              + (4 * ri - 1.0_DP) * log_f50(0.5_DP, d * (2 * ri)**(-2))
         rlfg = rlfg / rlf2b_liss * rlf2b
      else if (ri <= 2.5_DP) then
         rlfg = log_f50(ri, d) / rlf2b_liss * rlf2b
      else
         rlfg = rlf2b
      end if

      fg = 10.0_DP**rlfg

      return
   end function lipad_kernel_focusing_factor


   pure function log_f25(ri, d) result(rlfg)
      !! author: David A. Minton
      !!
      !! Greenzweig & Lissauer (1990) fit to log10 of the focusing factor for i_H <= 0.25.
      !!
      !! Adapted from the LIPAD function LogF25 (Levison, Duncan & Thommes 2012; swift_lipadBC.f). LIPAD stops with an
      !! error when i_H > 0.25; callers here only use it in that range, so the last branch is used for any larger value.
      implicit none
      ! Arguments
      real(DP), intent(in) :: ri
         !! Relative inclination in Hill units
      real(DP), intent(in) :: d
         !! Sum of radii in Hill units
      ! Result
      real(DP)             :: rlfg
         !! log10 of the focusing factor
      ! Internals
      real(DP) :: q

      q = 2.2_DP * d / ri**2
      if (q <= 0.4_DP) then
         rlfg = 0.725_DP - log10(d) - log10(ri)
      else if (q <= 1.0_DP) then
         rlfg = 0.96_DP - 0.685_DP * log10(d) - 1.63_DP * log10(ri)
      else if (q <= 6.3_DP) then
         rlfg = 1.195_DP - (1.375_DP + 0.219_DP * ri) * log10(q) - 3 * log10(ri)
      else
         rlfg = 0.78_DP - 0.175_DP * ri - 1.5_DP * log10(d)
      end if

      return
   end function log_f25


   pure function log_f50(ri, d) result(rlfg)
      !! author: David A. Minton
      !!
      !! Greenzweig & Lissauer (1990) fit to log10 of the focusing factor for 0.5 <= i_H <= 2.5.
      !!
      !! Adapted from the LIPAD function LogF50 (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in) :: ri
         !! Relative inclination in Hill units
      real(DP), intent(in) :: d
         !! Sum of radii in Hill units
      ! Result
      real(DP)             :: rlfg
         !! log10 of the focusing factor

      rlfg = log10(1.0_DP + 1.80178_DP / d / ri**2) + (0.0971_DP + 0.0794_DP * log10(ri)) * (ri - 2.5_DP)**2
      if (log10(d) > ri - 3.0_DP) then
         rlfg = rlfg - 0.0216_DP * (3.0_DP - ri + log10(d)) * (ri - 2.5_DP)**2
      end if

      return
   end function log_f50


   elemental module function lipad_kernel_cross_section_collision(radius_t, radius_mean, radius2_mean, fg, h) result(sigma)
      !! author: David A. Minton
      !!
      !! Collision cross-section between a target planetesimal and a population of impactors,
      !! \( \sigma = \pi \langle (s_t + s_i)^2 \rangle F_g \).
      !!
      !! When the focused cross-section is wider than the population's scale height, the part of the circle that lies
      !! outside the slab \( |z| < h \) cannot contain impactors and is removed.
      !!
      !! Adapted from LIPAD routine col_disk (Levison, Duncan & Thommes 2012, Section 2.1.1; swift_lipadBC.f)
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: sigma
         !! Collision cross-section
      ! Internals
      real(DP) :: reff, oang

      sigma = PI * (radius2_mean + 2 * radius_t * radius_mean + radius_t**2) * fg

      if ((h > 0.0_DP) .and. (sigma > PI * h**2)) then
         reff = sqrt(sigma / PI)
         oang = 2 * acos(h / reff)
         sigma = sigma * (1.0_DP - (oang - sin(oang)) / PI)
      end if

      return
   end function lipad_kernel_cross_section_collision


   elemental module function lipad_kernel_cross_section_scatter(r_enc, h_eff) result(sigma)
      !! author: David A. Minton
      !!
      !! Cross-section for a gravitational scattering encounter within a circle of radius r_enc in the encounter plane.
      !!
      !! In the dispersion-dominated regime the whole circle is available. In the shear-dominated regime the encounter plane
      !! is limited to the slab \( |z| < h_{eff} \), and the cross-section is the area of the circle inside the slab
      !! (Levison, Duncan & Thommes 2012, Eq. 4).
      !!
      !! Adapted from LIPAD routine col_disk (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in) :: r_enc
         !! Encounter radius (a multiple of the Hill radius)
      real(DP), intent(in) :: h_eff
         !! Effective half-thickness of the slab that impactors can occupy
      ! Result
      real(DP)             :: sigma
         !! Cross-section for a gravitational scattering encounter

      if (h_eff >= r_enc) then
         sigma = PI * r_enc**2
      else
         sigma = 2 * r_enc**2 * asin(h_eff / r_enc) + 2 * h_eff * sqrt(r_enc**2 - h_eff**2)
      end if

      return
   end function lipad_kernel_cross_section_scatter


   elemental module function lipad_kernel_encounter_probability(n, sigma, w, dt) result(p)
      !! author: David A. Minton
      !!
      !! Particle-in-a-box expected number of encounters per planetesimal, \( p = n \sigma w \, dt \)
      !! (Levison, Duncan & Thommes 2012, Section 2.1.1).
      !!
      !! Because a tracer stands for many identical planetesimals, p is also the fraction of a tracer's planetesimals that
      !! suffer the encounter, and it can be applied directly to the tracer.
      implicit none
      ! Arguments
      real(DP), intent(in) :: n
         !! Local number density of interlopers
      real(DP), intent(in) :: sigma
         !! Encounter cross-section
      real(DP), intent(in) :: w
         !! Encounter speed
      real(DP), intent(in) :: dt
         !! Statistical time step
      ! Result
      real(DP)             :: p
         !! Expected number of encounters per planetesimal in dt (a probability when p << 1)

      p = n * sigma * w * dt

      return
   end function lipad_kernel_encounter_probability


   elemental module function lipad_kernel_encounter_speed(dv_r, dv_z, dv_phi, v_shear) result(w)
      !! author: David A. Minton
      !!
      !! Encounter speed in cylindrical components, including Keplerian shear, so that encounters can occur in a dynamically
      !! cold disk (Levison, Duncan & Thommes 2012, Eq. 3).
      implicit none
      ! Arguments
      real(DP), intent(in) :: dv_r
         !! Radial component of the relative velocity
      real(DP), intent(in) :: dv_z
         !! Vertical component of the relative velocity
      real(DP), intent(in) :: dv_phi
         !! Azimuthal component of the relative velocity
      real(DP), intent(in) :: v_shear
         !! Keplerian shear velocity across the encounter radius
      ! Result
      real(DP)             :: w
         !! Encounter speed including shear

      w = sqrt(dv_r**2 + dv_z**2 + (dv_phi + v_shear)**2)

      return
   end function lipad_kernel_encounter_speed


   elemental module function lipad_kernel_midplane_number_density(number, area, h) result(n0)
      !! author: David A. Minton
      !!
      !! Midplane number density of a population with a Gaussian vertical profile, \( n_0 = N / (A \sqrt{2\pi} h) \).
      !!
      !! Adapted from LIPAD routine build_disk (Levison, Duncan & Thommes 2012, Eq. 1; swift_lipadBC.f). The code uses a
      !! Gaussian vertical profile, which is what is implemented here; the exponential profile written in the paper's Eq. 2
      !! is not what LIPAD computes.
      implicit none
      ! Arguments
      real(DP), intent(in) :: number
         !! Number of planetesimals in the annulus
      real(DP), intent(in) :: area
         !! Area of the annulus
      real(DP), intent(in) :: h
         !! Gaussian vertical scale height of the population
      ! Result
      real(DP)             :: n0
         !! Midplane number density

      if ((h <= 0.0_DP) .or. (area <= 0.0_DP)) then
         n0 = 0.0_DP
      else
         n0 = number / (area * sqrt(TWOPI) * h)
      end if

      return
   end function lipad_kernel_midplane_number_density


   elemental module function lipad_kernel_number_density(n0, z, h) result(n)
      !! author: David A. Minton
      !!
      !! Number density at height z for a Gaussian vertical profile, \( n = n_0 \exp(-z^2 / 2h^2) \).
      !!
      !! Adapted from LIPAD routine col_disk (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in) :: n0
         !! Midplane number density
      real(DP), intent(in) :: z
         !! Height above the midplane
      real(DP), intent(in) :: h
         !! Gaussian vertical scale height
      ! Result
      real(DP)             :: n
         !! Number density at height z

      if (h <= 0.0_DP) then
         n = 0.0_DP
      else
         n = n0 * exp(-0.5_DP * (z / h)**2)
      end if

      return
   end function lipad_kernel_number_density


   elemental module function lipad_kernel_isolation_width(a, Gm, GMcb, sigma_r, vc, c_h) result(width)
      !! author: David A. Minton
      !!
      !! Radial width of the zone controlled by one body of a size bin, \( r_g = C_H r_H + 2 a u / v_c \), where r_H is the
      !! mutual Hill radius of two such bodies and u is the radial velocity dispersion. A population is isolated when the
      !! sum of N r_g over it and all larger bins is smaller than the width of the annulus (Levison, Duncan & Thommes 2012,
      !! Eq. 12).
      !!
      !! Adapted from LIPAD routine build_disk (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: width
         !! Radial width of the zone each body dynamically controls

      width = c_h * lipad_kernel_hill_radius(a, Gm, Gm, GMcb) + 2 * a * sigma_r / vc

      return
   end function lipad_kernel_isolation_width


   elemental module function lipad_kernel_isolation_bmin(delta_a, number, a, sigma_r, vc) result(bmin)
      !! author: David A. Minton
      !!
      !! Minimum impact parameter for encounters within an isolated population,
      !! \( b_{min} = \delta a / N - 2 a u / v_c \), floored at zero (Levison, Duncan & Thommes 2012, Eq. 13).
      !!
      !! Adapted from LIPAD routine build_disk (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: bmin
         !! Minimum impact parameter for encounters between isolated bodies (never negative)

      if (number <= 0.0_DP) then
         bmin = 0.0_DP
      else
         bmin = max(delta_a / number - 2 * a * sigma_r / vc, 0.0_DP)
      end if

      return
   end function lipad_kernel_isolation_bmin


   elemental module function lipad_kernel_impact_accept(b_r, b_z, r_enc, bz_max, bmin) result(laccept)
      !! author: David A. Minton
      !!
      !! Acceptance test for a trial impact point in the encounter plane. A point is accepted if it lies inside the encounter
      !! circle, inside the slab the disk thickness allows, and outside the minimum impact parameter (from physical contact
      !! or isolation). Callers draw b_r and b_z uniformly in [0, r_enc) and repeat until a point is accepted.
      !!
      !! Adapted from LIPAD routine col_disk (Levison, Duncan & Thommes 2012, Section 2.1.3; swift_lipadBC.f)
      implicit none
      ! Arguments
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
      ! Result
      logical              :: laccept
         !! True if the trial point lies in the allowed region of the encounter plane
      ! Internals
      real(DP) :: bsq

      bsq = b_r**2 + b_z**2
      laccept = (bsq <= r_enc**2) .and. (b_z <= bz_max) .and. (bsq > bmin**2)

      return
   end function lipad_kernel_impact_accept

end submodule s_lipad_kernels_encounter
