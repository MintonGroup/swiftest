! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_stirring
   !! author: David A. Minton
   !!
   !! Velocity evolution of LIPAD tracers: velocity kicks from individual gravitational encounters (viscous stirring) and
   !! the mean deceleration from many weak encounters with smaller bodies (dynamical friction).
contains

   elemental module subroutine lipad_kernel_impulse_kick(Gm_t, Gm_i, b, vrel, dv_perp, dv_par)
      !! author: David A. Minton
      !!
      !! Velocity change of a target in a two-body hyperbolic encounter in the impulse approximation (Spitzer 1987;
      !! Levison, Duncan & Thommes 2012, Eqs. 14-16). The relative orbit is deflected by angle gamma, with
      !! \( \tan(\gamma/2) = G(m_t + m_i) / (b v^2) \). The target's velocity changes by
      !! \( \delta v_\perp = \frac{m_i}{m_t + m_i} v \sin\gamma \) toward the interloper and
      !! \( \delta v_\parallel = \frac{m_i}{m_t + m_i} v (1 - \cos\gamma) \) against the relative velocity.
      !!
      !! Adapted from LIPAD routine col_disk (Levison, Duncan & Thommes 2012; swift_lipadBC.f), where it is attributed to
      !! Glen Stewart. The source uses the exact two-body deflection written here. The printed Eq. 16 of the paper does not
      !! reduce to this form and appears to contain a typo.
      !!
      !! Reference:
      !!
      !!    Spitzer, L., 1987. Dynamical Evolution of Globular Clusters. Princeton University Press.
      implicit none
      ! Arguments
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
      ! Internals
      real(DP) :: Gmtot, brat, sin_gam, one_minus_cos_gam, vfac

      Gmtot = Gm_t + Gm_i
      brat = b * vrel**2 / Gmtot  ! = 1 / tan(gamma / 2)
      sin_gam = 2 * brat / (1.0_DP + brat**2)
      one_minus_cos_gam = 2.0_DP / (1.0_DP + brat**2)

      vfac = Gm_i * vrel / Gmtot
      dv_perp = vfac * sin_gam
      dv_par = vfac * one_minus_cos_gam

      return
   end subroutine lipad_kernel_impulse_kick


   elemental module function lipad_kernel_coulomb_log(bmax, bmin, b0) result(lnlam)
      !! author: David A. Minton
      !!
      !! Coulomb logarithm for dynamical friction, with the impact parameters measured against the 90-degree deflection
      !! radius b0: \( \ln\Lambda = \ln[\sqrt{1 + (b_{max}/b_0)^2} / \sqrt{1 + (b_{min}/b_0)^2}] \), floored at zero.
      !!
      !! Adapted from LIPAD routines col_disk and smem_dyfric (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in) :: bmax
         !! Largest impact parameter that contributes
      real(DP), intent(in) :: bmin
         !! Smallest impact parameter (physical contact, including focusing)
      real(DP), intent(in) :: b0
         !! Impact parameter for a 90 degree deflection
      ! Result
      real(DP)             :: lnlam
         !! Coulomb logarithm (never negative)

      lnlam = max(0.5_DP * log((1.0_DP + (bmax / b0)**2) / (1.0_DP + (bmin / b0)**2)), 0.0_DP)

      return
   end function lipad_kernel_coulomb_log


   elemental module function lipad_kernel_dynfric_speed(vrel, vc, hill_factor, sigma_r) result(vcor)
      !! author: David A. Minton
      !!
      !! Encounter speed to use in the dynamical friction formula. When both the body's random speed and the field's
      !! dispersion are below about twice the Hill speed, encounters are driven by Keplerian shear, so the speed is floored
      !! at a shear-dominated value. Otherwise it is the body's speed relative to the field's mean flow.
      !!
      !! Adapted from LIPAD routines col_disk and smem_dyfric (Levison, Duncan & Thommes 2012; swift_lipadBC.f). The factor
      !! 1.26 converts the radial dispersion to a Hill eccentricity, as in LIPAD.
      implicit none
      ! Arguments
      real(DP), intent(in) :: vrel
         !! Speed of the body relative to the local mean flow of the field particles
      real(DP), intent(in) :: vc
         !! Local circular speed
      real(DP), intent(in) :: hill_factor
         !! Reduced Hill radius of the body, (m / 3 M_cb)**(1/3)
      real(DP), intent(in) :: sigma_r
         !! Radial velocity dispersion of the field particles
      ! Result
      real(DP)             :: vcor
         !! Encounter speed used in the friction formula, floored at the Hill speed in the shear-dominated regime
      ! Internals
      real(DP) :: vhill, vrelh, eh

      vhill = vc * hill_factor
      vrelh = vrel / vhill
      eh = 1.26_DP * sigma_r / vhill
      if (sqrt(vrelh**2 + eh**2) <= 2.0_DP) then
         vcor = vhill * sqrt(4.0_DP - eh**2)
      else
         vcor = vrel
      end if

      return
   end function lipad_kernel_dynfric_speed


   elemental module function lipad_kernel_dynfric_accel(Gm_t, radius_t, Gm_f, radius_f, n_f, vrel, vcor, sigma, bmax) &
                                                                                                         result(accel)
      !! author: David A. Minton
      !!
      !! Dynamical friction deceleration of a body moving through a Maxwellian field of smaller bodies (Chandrasekhar 1943;
      !! Binney & Tremaine 1987; Levison, Duncan & Thommes 2012, Eq. 10):
      !! \( a = 4\pi G^2 m_t n_f m_f (\ln\Lambda + 0.55) [\mathrm{erf}(X) - 2X e^{-X^2}/\sqrt{\pi}] \, v / v_{cor}^3 \),
      !! with \( X = v_{cor} / (\sqrt{2}\sigma) \).
      !!
      !! The deceleration is directed against the body's velocity relative to the field. Callers apply it only when the
      !! body is hotter than equipartition with the field, so that large bodies are not cooled below it.
      !!
      !! Adapted from LIPAD routines col_disk and smem_dyfric (Levison, Duncan & Thommes 2012; swift_lipadBC.f). As in the
      !! source, the prefactor uses the target mass alone (the paper's Eq. 10 writes m_t + m_int), the minimum impact
      !! parameter is the focused physical radius of the target, and 0.55 is added to the Coulomb logarithm. For very small
      !! X the bracket is replaced by its leading term, 4X^3 / (3 sqrt(pi)), to avoid cancellation.
      !!
      !! References:
      !!
      !!    Chandrasekhar, S., 1943. Dynamical Friction. I. ApJ 97, 255-262.
      !!
      !!    Binney, J., Tremaine, S., 1987. Galactic Dynamics. Princeton University Press.
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: accel
         !! Magnitude of the dynamical friction deceleration, directed against the relative velocity
      ! Internals
      real(DP), parameter :: XSMALL = 1.0e-5_DP
      real(DP), parameter :: LNLAM_OFFSET = 0.55_DP
      real(DP) :: b0, bmin, lnlam, capx, brac

      if ((n_f <= 0.0_DP) .or. (vcor <= 0.0_DP) .or. (sigma <= 0.0_DP)) then
         accel = 0.0_DP
         return
      end if

      b0 = (Gm_t + Gm_f) / (vcor**2 + sigma**2)
      bmin = radius_t * sqrt(1.0_DP + 2 * b0 / (radius_t + radius_f))
      lnlam = lipad_kernel_coulomb_log(bmax, bmin, b0)

      capx = vcor / (sqrt(2.0_DP) * sigma)
      if (capx > XSMALL) then
         brac = erf(capx) - 2 * capx * exp(-capx**2) / sqrt(PI)
      else
         brac = 4 * capx**3 / (3 * sqrt(PI))
      end if

      accel = 4 * PI * Gm_t * n_f * Gm_f * (lnlam + LNLAM_OFFSET) * brac * vrel / vcor**3

      return
   end function lipad_kernel_dynfric_accel

end submodule s_lipad_kernels_stirring
