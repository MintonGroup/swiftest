! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_fragmentation
   !! author: David A. Minton
   !!
   !! Collisional outcome model for LIPAD tracers: impact energy, disruption threshold, and the size distribution of the
   !! largest remnant and fragments, following Morbidelli et al. (2009), who base it on Benz & Asphaug (1999) and the SPH
   !! results of Durda et al. (2007).
   !!
   !! References:
   !!
   !!    Benz, W., Asphaug, E., 1999. Catastrophic disruptions revisited. Icarus 142, 5-20.
   !!
   !!    Morbidelli, A., Bottke, W.F., Nesvorny, D., Levison, H.F., 2009. Asteroids were born big. Icarus 204, 558-573.
   !!
   !!    Durda, D.D., Bottke, W.F., Nesvorny, D., Enke, B.L., Merline, W.J., Asphaug, E., Richardson, D.C., 2007. Size-frequency
   !!       distributions of fragments from SPH/N-body simulations of asteroid impacts. Icarus 186, 498-516.
   !!
   !!    Dohnanyi, J.S., 1969. Collisional model of asteroids and their debris. JGR 74, 2531-2554.
contains

   elemental module function lipad_kernel_specific_impact_energy(Gm_t, Gm_i, vrel2) result(Q)
      !! author: David A. Minton
      !!
      !! Specific impact energy, \( Q = \frac{1}{2} m_i v^2 / (m_t + m_i) \): the impactor's kinetic energy per unit total
      !! mass of the colliding pair.
      !!
      !! Adapted from LIPAD routine size_qstarrat (Levison, Duncan & Thommes 2012; swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in) :: Gm_t
         !! G * mass of the target
      real(DP), intent(in) :: Gm_i
         !! G * mass of the impactor
      real(DP), intent(in) :: vrel2
         !! Square of the impact speed
      ! Result
      real(DP)             :: Q
         !! Kinetic energy of the impactor per unit total mass

      Q = 0.5_DP * Gm_i * vrel2 / (Gm_t + Gm_i)

      return
   end function lipad_kernel_specific_impact_energy


   elemental module function lipad_kernel_qstar_d(radius, density, Q0, B, alpha, beta, radius_ref) result(qstar)
      !! author: David A. Minton
      !!
      !! Catastrophic disruption threshold, \( Q^*_D = Q_0 (s / s_{ref})^\alpha + B \rho (s / s_{ref})^\beta \)
      !! (Benz & Asphaug 1999; Levison, Duncan & Thommes 2012, Eq. 6).
      !!
      !! The coefficients must be in the caller's unit system. Benz & Asphaug (1999) give them in cgs with s_ref = 1 cm, so a
      !! caller working in other units converts Q0 (erg/g) and B (erg cm^3 g^-2) and passes s_ref = 1 cm in its own length
      !! unit.
      !!
      !! Adapted from LIPAD routine size_qstarrat (Levison, Duncan & Thommes 2012; swift_lipadBC.f). The paper evaluates the
      !! threshold at the radius of the combined mass, s_eff; the LIPAD source evaluates it at the target radius. This kernel
      !! takes the radius as an argument, and the operator layer chooses which one to pass.
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: qstar
         !! Specific energy needed to disperse half the total mass
      ! Internals
      real(DP) :: x

      x = radius / radius_ref
      qstar = Q0 * x**alpha + B * density * x**beta

      return
   end function lipad_kernel_qstar_d


   elemental module subroutine lipad_kernel_fragment_parameters(q_ratio, mlr, mlf, qpow)
      !! author: David A. Minton
      !!
      !! Largest remnant mass, largest fragment mass, and fragment size-distribution slope as functions of Q/Q*_D
      !! (Morbidelli et al. 2009, Eqs. 10-13; Levison, Duncan & Thommes 2012, Eqs. 7-9). Masses are fractions of the total
      !! colliding mass.
      !!
      !! Following LIPAD, the largest remnant is set to zero when it is negative or smaller than the largest fragment (the
      !! target is then fully destroyed), and the slope is held below -3.1 so that the fragment mass stays finite.
      !!
      !! Adapted from Martin J. Duncan's LIPAD routine size_fragparam (swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), intent(in)  :: q_ratio
         !! Ratio of the specific impact energy to the disruption threshold, Q/Q*_D
      real(DP), intent(out) :: mlr
         !! Mass of the largest remnant, as a fraction of the total colliding mass
      real(DP), intent(out) :: mlf
         !! Mass of the largest fragment, as a fraction of the total colliding mass
      real(DP), intent(out) :: qpow
         !! Cumulative power-law slope of the fragment size distribution
      ! Internals
      real(DP), parameter :: QPOW_MAX = -3.1_DP
      real(DP) :: fac

      fac = q_ratio - 1.0_DP
      if (q_ratio <= 1.0_DP) then
         mlr = 0.5_DP * (1.0_DP - fac)
      else
         mlr = 0.5_DP - 0.35_DP * fac
      end if
      mlr = max(mlr, 0.0_DP)

      mlf = 8.0e-3_DP * q_ratio * exp(-(0.25_DP * q_ratio)**2)
      qpow = -10.0_DP + 7.0_DP * q_ratio**0.4_DP * exp(-q_ratio / 7.0_DP)

      if (mlr < mlf) mlr = 0.0_DP
      qpow = min(qpow, QPOW_MAX)

      return
   end subroutine lipad_kernel_fragment_parameters


   pure module function lipad_kernel_fragment_mass_icdf(u, qpow, mlr, mlf) result(mfrag)
      !! author: David A. Minton
      !!
      !! Draws the mass of a fragment, weighted by mass, from the post-collision fragment distribution by inverting its
      !! cumulative mass distribution at the uniform deviate u.
      !!
      !! The fragments (total mass fraction 1 - mlr) follow a broken power law. Above the break mass they follow the slope
      !! from lipad_kernel_fragment_parameters, normalized so that exactly one fragment is larger than mlf. Below the break
      !! they follow a Dohnanyi (1969) cumulative slope of -2.5. The break is placed where the total fragment mass comes out
      !! right (Morbidelli et al. 2009). The distribution is truncated at mlf, so any u in [0,1) maps to a mass fraction in
      !! [0, mlf].
      !!
      !! The result is zero if the distribution is degenerate (no largest remnant, no fragments, or a non-positive
      !! normalization). LIPAD then gives the tracer the remnant mass or demotes it to dust, which is the caller's decision.
      !!
      !! Adapted from Martin J. Duncan's LIPAD routines size_getfrag and size_getmdist (swift_lipadBC.f). LIPAD inverts the
      !! untruncated distribution and redraws whenever the mass exceeds mlf. Because the inverse CDF decreases monotonically
      !! in u, that rejection loop is equivalent to drawing u uniformly from the accepted interval [u_lo, 1), which is what
      !! is done here. The result has the same distribution and needs only one deviate.
      implicit none
      ! Arguments
      real(DP), intent(in) :: u
         !! Uniform deviate in [0,1)
      real(DP), intent(in) :: qpow
         !! Cumulative size-distribution slope of the large fragments
      real(DP), intent(in) :: mlr
         !! Largest remnant mass fraction
      real(DP), intent(in) :: mlf
         !! Largest fragment mass fraction
      ! Result
      real(DP)             :: mfrag
         !! Fragment mass fraction drawn by mass (zero if the distribution is degenerate)
      ! Internals
      real(DP), parameter :: QPOW_SMALL = -2.5_DP
         !! Dohnanyi (1969) cumulative slope below the break
      real(DP), parameter :: COMB_TOL = 4.0e-15_DP
         !! Roundoff tolerance on the inverted CDF (LIPAD's TINY)
      real(DP) :: mftot, p1, p11, p12, p2, p22, capk1, capk2, brak, mbrk, rbrk, comb, u_lo, uu

      mfrag = 0.0_DP
      if ((mlf <= 0.0_DP) .or. (mlr <= 0.0_DP) .or. (mlr >= 1.0_DP)) return

      mftot = 1.0_DP - mlr

      ! Differential mass-distribution exponents (dN/dm ~ m**p) above and below the break
      p1 = qpow / 3.0_DP - 1.0_DP
      p11 = p1 + 1.0_DP
      p12 = p1 + 2.0_DP
      p2 = QPOW_SMALL / 3.0_DP - 1.0_DP
      p22 = p2 + 2.0_DP

      capk1 = -p11 / mlf**p11
      if (capk1 <= 0.0_DP) return

      brak = 1.0_DP / p22 - 1.0_DP / p12
      mbrk = (mftot / (brak * capk1))**(1.0_DP / p12)
      if (mbrk <= 0.0_DP) return

      capk2 = capk1 * mbrk**(p1 - p2)
      if (capk2 <= 0.0_DP) return

      ! Fraction of the (untruncated) fragment mass that lies above the break
      rbrk = -capk1 * mbrk**p12 / (p12 * mftot)

      ! Fraction of the untruncated mass above the largest fragment. Deviates below u_lo are the ones LIPAD rejects.
      if (mlf >= mbrk) then
         u_lo = -capk1 * mlf**p12 / (p12 * mftot)
      else
         u_lo = 0.0_DP ! Degenerate case (break above the largest fragment); the result is clipped to mlf below
      end if
      uu = u_lo + u * (1.0_DP - u_lo)

      if (rbrk >= uu) then
         mfrag = (-p12 * uu * mftot / capk1)**(1.0_DP / p12)
      else
         comb = mbrk**p22 - capk1 * p22 * mbrk**p12 / (capk2 * p12) - p22 * uu * mftot / capk2
         if (comb >= 0.0_DP) then
            mfrag = comb**(1.0_DP / p22)
         else if (comb >= -COMB_TOL) then
            mfrag = 0.0_DP
         else
            error stop "lipad_kernel_fragment_mass_icdf: inverted fragment CDF is negative"
         end if
      end if

      mfrag = min(mfrag, mlf)

      return
   end function lipad_kernel_fragment_mass_icdf


   pure module function lipad_kernel_restitution_bounce(xr, vr, cn, ct) result(vrn)
      !! author: David A. Minton
      !!
      !! Relative velocity of two bodies after they bounce: the component of the relative velocity along the line of
      !! centers is reversed and multiplied by the coefficient of restitution cn, and the component across it is 
      !! multiplied by ct. With cn = ct = 1 the bounce is elastic.
      !!
      !! Adapted from Hal Levison's LIPAD routine emfrac_bounce (swift_lipadBC.f)
      implicit none
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: xr
         !! Relative position of the impactor with respect to the target
      real(DP), dimension(NDIM), intent(in) :: vr
         !! Relative velocity of the impactor with respect to the target before the bounce
      real(DP),                  intent(in) :: cn
         !! Coefficient of restitution along the line of centers
      real(DP),                  intent(in) :: ct
         !! Coefficient of restitution across the line of centers
      ! Result
      real(DP), dimension(NDIM)             :: vrn
         !! Relative velocity after the bounce
      ! Internals
      real(DP), dimension(NDIM) :: u, vpar

      u(:) = xr(:) / norm2(xr(:))
      vpar(:) = dot_product(vr(:), u(:)) * u(:)
      vrn(:) = ct * (vr(:) - vpar(:)) - cn * vpar(:)

      return
   end function lipad_kernel_restitution_bounce

end submodule s_lipad_kernels_fragmentation
