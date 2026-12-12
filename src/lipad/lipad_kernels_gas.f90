! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad_kernels) s_lipad_kernels_gas
   !! author: David A. Minton
   !!
   !! Gas disk structure and gas-body interactions used by LIPAD: the nebula model, aerodynamic drag on planetesimals, and
   !! Type I tidal damping of embryos.
   !!
   !! References:
   !!
   !!    Hayashi, C., Nakazawa, K., Nakagawa, Y., 1985. Formation of the solar system. In: Protostars and Planets II,
   !!       1100-1153.
   !!
   !!    Adachi, I., Hayashi, C., Nakazawa, K., 1976. The gas drag effect on the elliptic motion of a solid body in the
   !!       primordial solar nebula. Prog. Theor. Phys. 56, 1756-1771.
   !!
   !!    Tanaka, H., Takeuchi, T., Ward, W.R., 2002. Three-dimensional interaction between a planet and an isothermal gaseous
   !!       disk. I. ApJ 565, 1257-1274.
   !!
   !!    Papaloizou, J.C.B., Larwood, J.D., 2000. On the orbital evolution and growth of protoplanets embedded in a gaseous
   !!       disc. MNRAS 315, 823-833.
contains

   elemental module function lipad_kernel_gas_density(rho0, r, z, r_ref, alpha, zs) result(rho)
      !! author: David A. Minton
      !!
      !! Gas density of a power-law nebula, \( \rho_g = \rho_0 (r / r_{ref})^{-\alpha} \exp(-z^2 / z_s^2) \)
      !! (Hayashi et al. 1985; Levison, Duncan & Thommes 2012, Eq. 24).
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: rho
         !! Gas density

      rho = rho0 * (r / r_ref)**(-alpha) * exp(-(z / zs)**2)

      return
   end function lipad_kernel_gas_density


   elemental module function lipad_kernel_gas_scale_height(zs0, r, r_ref, flare) result(zs)
      !! author: David A. Minton
      !!
      !! Gas scale height of a flared nebula, \( z_s = z_{s,0} (r / r_{ref})^f \) (Levison, Duncan & Thommes 2012, Eq. 25,
      !! where f = 5/4).
      !!
      !! Adapted from LIPAD routine a_drag1 (Levison, Duncan & Thommes 2012; swift_lipadBC.f), where the flaring index is an
      !! input parameter.
      implicit none
      ! Arguments
      real(DP), intent(in) :: zs0
         !! Scale height at r_ref
      real(DP), intent(in) :: r
         !! Cylindrical radius
      real(DP), intent(in) :: r_ref
         !! Reference radius for zs0
      real(DP), intent(in) :: flare
         !! Flaring index, zs ~ r**flare (5/4 for the Hayashi 1981 nebula)
      ! Result
      real(DP)             :: zs
         !! Scale height at r

      zs = zs0 * (r / r_ref)**flare

      return
   end function lipad_kernel_gas_scale_height


   elemental module function lipad_kernel_gas_eta(cs_over_vk, dlnP_dlnr) result(eta)
      !! author: David A. Minton
      !!
      !! Pressure-support parameter of the gas, \( \eta = \frac{1}{2}[1 - (v_g / v_K)^2] = -\frac{1}{2} (c_s / v_K)^2
      !! \, d\ln P / d\ln r \) (Levison, Duncan & Thommes 2012, Eq. 26).
      !!
      !! This is the general form. The paper's Eq. 27 is this expression evaluated for the Hayashi (1985) temperature
      !! profile in AU and years, so the caller computes the sound speed and pressure gradient from its own disk model.
      implicit none
      ! Arguments
      real(DP), intent(in) :: cs_over_vk
         !! Ratio of the gas sound speed to the Keplerian speed
      real(DP), intent(in) :: dlnP_dlnr
         !! Logarithmic radial gradient of the midplane gas pressure
      ! Result
      real(DP)             :: eta
         !! Fractional deviation of the gas rotation from Keplerian, eta = (1 - (v_g / v_K)**2) / 2

      eta = -0.5_DP * cs_over_vk**2 * dlnP_dlnr

      return
   end function lipad_kernel_gas_eta


   elemental module function lipad_kernel_gas_drag_coefficient(mach, knudsen, gamma) result(cd)
      !! author: David A. Minton
      !!
      !! Aerodynamic drag coefficient for a sphere, valid from the free-molecular (Epstein) to the fluid (Stokes and
      !! turbulent) regimes, following Adachi et al. (1976).
      !!
      !! The fluid-regime coefficient depends on the Mach number and on the Reynolds number,
      !! \( Re = 3\sqrt{\pi\gamma/2} \, Ma / Kn \). The free-molecular coefficient is \( C_D = \frac{8}{3}
      !! \sqrt{8 / (\pi\gamma)} / Ma \). The smaller of the two is returned, which selects the right regime automatically.
      !!
      !! Adapted from LIPAD function dragcoef (Levison, Duncan & Thommes 2012; swift_lipadBC.f). LIPAD hard-codes the two
      !! regime constants for gamma = 1.4 (4.4488 and 3.5965). Here they are computed from gamma and reproduce LIPAD's values
      !! when gamma = LIPAD_GAMMA_GAS. Mach and Knudsen numbers are computed by the caller from its gas model, which removes
      !! LIPAD's dependence on AU and year units.
      implicit none
      ! Arguments
      real(DP), intent(in) :: mach
         !! Mach number of the body relative to the gas
      real(DP), intent(in) :: knudsen
         !! Knudsen number (gas mean free path over body radius)
      real(DP), intent(in) :: gamma
         !! Adiabatic index of the gas
      ! Result
      real(DP)             :: cd
         !! Aerodynamic drag coefficient
      ! Internals
      real(DP) :: re, cd_fluid, cd_free

      if (mach <= 0.0_DP) then
         cd = huge(cd)
         return
      end if

      cd_free = (8.0_DP / 3.0_DP) * sqrt(8.0_DP / (PI * gamma)) / mach

      if (knudsen <= 0.0_DP) then
         re = huge(re)
      else
         re = 3 * sqrt(0.5_DP * PI * gamma) * mach / knudsen
      end if

      if (mach >= 1.0_DP) then
         cd_fluid = 2.0_DP
      else if (re > 1.0e3_DP) then
         cd_fluid = 0.44_DP + 1.56_DP * mach**2
      else
         cd_fluid = 2 * mach**2 + (1.0_DP - mach**2) * (24 * (1.0_DP + 0.15_DP * re**0.687_DP) / re)
      end if

      cd = min(cd_fluid, cd_free)

      return
   end function lipad_kernel_gas_drag_coefficient


   elemental module function lipad_kernel_gas_drag_rate(vrel, rho_g, cs, mfp, s, rho_p, gamma) result(rate)
      !! author: David A. Minton
      !!
      !! Inverse stopping time of a sphere moving through gas, \( 1/t_s = |\mathbf{a}| / v_{rel} = \frac{3}{8}
      !! \frac{C_D \rho_g v_{rel}}{\rho_p s} \), so that the drag acceleration is \( \mathbf{a} = -\mathbf{v}_{rel} / t_s \)
      !! (Adachi et al. 1976; Levison, Duncan & Thommes 2012, Eq. 23).
      !!
      !! The drag coefficient comes from lipad_kernel_gas_drag_coefficient with Mach number \( v_{rel}/c_s \) and Knudsen
      !! number \( \lambda / s \). Returning the rate rather than the acceleration lets the caller integrate the drag stably
      !! however short the stopping time is. The rate stays finite as v_rel goes to zero, where it tends to the Epstein or
      !! Stokes value, so v_rel = 0 is evaluated at a vanishingly small Mach number instead.
      !!
      !! Adapted from LIPAD routines a_drag1 and dragcoef (Levison, Duncan & Thommes 2012; swift_lipadBC.f), which use the
      !! same formula with the constants written out for AU, years, and the Hayashi (1981) nebula. As in dragcoef, the
      !! Knudsen number is the mean free path over the body's radius.
      implicit none
      ! Arguments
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
      ! Result
      real(DP)             :: rate
         !! Drag deceleration divided by the relative speed: the inverse stopping time
      ! Internals
      real(DP) :: v, cd

      if ((rho_g <= 0.0_DP) .or. (s <= 0.0_DP) .or. (rho_p <= 0.0_DP) .or. (cs <= 0.0_DP)) then
         rate = 0.0_DP
         return
      end if

      v = max(vrel, epsilon(1.0_DP) * cs)
      cd = lipad_kernel_gas_drag_coefficient(v / cs, mfp / s, gamma)
      rate = 3 * cd * rho_g * v / (8 * rho_p * s)

      return
   end function lipad_kernel_gas_drag_rate


   pure module function lipad_kernel_gas_velocity(rh, GMcb, eta) result(vgas)
      !! author: David A. Minton
      !!
      !! Velocity of the nebular gas: circular motion about the z axis at \( v_K (1 - \eta) \), where v_K is the Keplerian
      !! speed at the body's distance from the central body (Adachi et al. 1976; Levison, Duncan & Thommes 2012, Section
      !! 2.4.1).
      !!
      !! Adapted from LIPAD routine a_drag1 (swift_lipadBC.f), which uses the same first-order form of
      !! \( v_g = v_K \sqrt{1 - 2\eta} \). The gas has no vertical or radial motion. On the z axis it is at rest.
      implicit none
      ! Arguments
      real(DP), dimension(NDIM), intent(in) :: rh
         !! Heliocentric position
      real(DP),                  intent(in) :: GMcb
         !! G * mass of the central body
      real(DP),                  intent(in) :: eta
         !! Pressure-support parameter of the gas at rh
      ! Result
      real(DP), dimension(NDIM)             :: vgas
         !! Heliocentric velocity of the gas at rh
      ! Internals
      real(DP) :: rcyl, vc

      vgas(:) = 0.0_DP
      rcyl = sqrt(rh(1)**2 + rh(2)**2)
      if (rcyl <= 0.0_DP) return
      vc = sqrt(GMcb / norm2(rh)) * (1.0_DP - eta)
      vgas(1) = -vc * rh(2) / rcyl
      vgas(2) = vc * rh(1) / rcyl

      return
   end function lipad_kernel_gas_velocity


   elemental module subroutine lipad_kernel_gas_drift_velocity(vk, rcyl, eta, tstop, vphi, vr)
      !! author: David A. Minton
      !!
      !! Steady drift of a solid body through the nebular gas: the azimuthal and radial velocities of a body with stopping
      !! time t_s in gas that orbits at \( v_K (1 - \eta) \),
      !!
      !! \[ v_\phi = v_K \left(1 - \frac{\eta}{1 + \tau_s^2}\right), \qquad
      !!    v_r = -\frac{2 \eta v_K \tau_s}{1 + \tau_s^2}, \qquad \tau_s = \Omega t_s, \]
      !!
      !! the first-order solution of Adachi et al. (1976) and Weidenschilling (1977) without the gas's own radial motion.
      !! Tightly coupled bodies move with the gas; loosely coupled ones stay on circular Keplerian orbits.
      !!
      !! Adapted from Hal Levison's LIPAD routine bondi_getAll_1 (Levison, Duncan & Thommes 2012; swift_lipadBC.f), which
      !! takes v_K at the body's distance from the central body and Omega = v_K / r_cyl, as here.
      !!
      !! References:
      !!
      !!    Weidenschilling, S. J., 1977. Aerodynamics of solid bodies in the solar nebula. MNRAS 180, 57-70.
      implicit none
      ! Arguments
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
      ! Internals
      real(DP) :: taus, trat

      taus = vk / rcyl * tstop
      trat = 1.0_DP / (1.0_DP + taus**2)
      vphi = vk * (1.0_DP - eta * trat)
      vr = -2 * eta * vk * taus * trat

      return
   end subroutine lipad_kernel_gas_drift_velocity


   elemental module function lipad_kernel_bondi_radius(Gm, vrel, tstop) result(rcap)
      !! author: David A. Minton
      !!
      !! Gas-assisted capture radius of pebbles by a massive body in the settling regime: a pebble that passes within
      !! r_cap is dragged onto the body before it can leave,
      !!
      !! \[ r_{cap} = \sqrt{4 t_s r_B v} \, \exp\left[-\left(\frac{t_s}{4 t_B}\right)^{0.65}\right],
      !!    \qquad r_B = \frac{G M}{v^2}, \quad t_B = \frac{r_B}{v}, \]
      !!
      !! with v the body's speed relative to the pebbles' mean flow. The square root is the radius at which the pebble's
      !! settling time onto the body equals its encounter time (Ormel & Klahr 2010). The exponential cuts the capture off
      !! for pebbles whose stopping time exceeds the Bondi time t_B, which are too loosely coupled to settle; since
      !! \( 4^{-0.65} = 0.41 \), it is the cutoff \( \exp[-0.4 (t_s/t_B)^{0.65}] \) of Ormel & Klahr (2010) in their
      !! headwind regime. The limits (no smaller than the body, no larger than its Hill radius) are left to the caller.
      !!
      !! Adapted from Hal Levison's LIPAD routines bondi_rpl and bondi_rpl_tr (swift_lipadBC.f).
      !!
      !! References:
      !!
      !!    Ormel, C. W., Klahr, H. H., 2010. The effect of gas drag on the growth of protoplanets. Analytical expressions
      !!       for the accretion of small bodies in laminar disks. A&A 520, A43.
      implicit none
      ! Arguments
      real(DP), intent(in) :: Gm
         !! G * mass of the accreting body
      real(DP), intent(in) :: vrel
         !! Speed of the accreting body relative to the mean flow of the pebbles
      real(DP), intent(in) :: tstop
         !! Stopping time of the pebbles
      real(DP)             :: rcap
         !! Capture radius in the settling regime, before any limits
      ! Internals
      real(DP) :: rbondi, tbondi

      if (tstop <= 0.0_DP) then
         rcap = 0.0_DP
         return
      else if (vrel <= 0.0_DP) then
         ! The limit of a body at rest in the flow: every pebble that reaches it settles onto it
         rcap = huge(1.0_DP)
         return
      end if
      rbondi = Gm / vrel**2
      tbondi = rbondi / vrel
      rcap = sqrt(4.0_DP * tstop * rbondi * vrel) * exp(-(tstop / (4.0_DP * tbondi))**0.65_DP)

      return
   end function lipad_kernel_bondi_radius


   elemental module subroutine lipad_kernel_typeI_timescales(GMcb, Gm, a, e, h_over_a, sigma_a2_over_mcb, c_a, c_e, &
                                                            spower, ledge, ta, te, ti)
      !! author: David A. Minton
      !!
      !! Damping timescales of semimajor axis, eccentricity, and inclination for an embryo embedded in a gas disk
      !! (Type I tidal interaction).
      !!
      !! The circular-orbit rates are those of Tanaka et al. (2002), scaled by user efficiency factors. Outside the repulsive
      !! inner-edge region they are multiplied by the eccentricity corrections of Papaloizou & Larwood (2000), and the
      !! inclination timescale is taken as 1.4 t_e, following Tanaka & Ward (2004).
      !!
      !! Adapted from LIPAD routine a_typeI (Levison, Duncan & Thommes 2012; swift_lipadBC.f). The paper (Eqs. 28 and 29)
      !! quotes the Papaloizou & Larwood (2000) timescales; the LIPAD source uses the Tanaka et al. (2002) coefficients with
      !! the Papaloizou & Larwood eccentricity corrections, which is what is implemented here. As in LIPAD, the t_a correction
      !! changes sign when e > 1.1 h/a, which reverses the torque.
      !!
      !! Reference:
      !!
      !!    Tanaka, H., Ward, W.R., 2004. Three-dimensional interaction between a planet and an isothermal gaseous disk. II.
      !!       ApJ 602, 388-395.
      implicit none
      ! Arguments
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
      ! Internals
      real(DP) :: inv_omega, mrat, erat

      mrat = Gm / GMcb
      if ((mrat <= 0.0_DP) .or. (sigma_a2_over_mcb <= 0.0_DP)) then
         ta = huge(ta)
         te = huge(te)
         ti = huge(ti)
         return
      end if

      inv_omega = sqrt(a**3 / (GMcb + Gm))

      if (c_a > 0.0_DP) then
         ta = inv_omega * h_over_a**2 / (c_a * (2.7_DP + 1.1_DP * spower) * mrat * sigma_a2_over_mcb)
      else
         ta = huge(ta)
      end if

      if (c_e > 0.0_DP) then
         te = inv_omega * h_over_a**4 / (0.78_DP * c_e * mrat * sigma_a2_over_mcb)
      else
         te = huge(te)
      end if

      if (.not. ledge) then
         erat = e / h_over_a
         if (ta < huge(ta)) ta = ta * (1.0_DP + (erat / 1.3_DP)**5) / (1.0_DP - (erat / 1.1_DP)**4)
         if (te < huge(te)) te = te * (1.0_DP + 0.25_DP * erat**3)
      end if

      if (te < huge(te)) then
         ti = 1.4_DP * te
      else
         ti = huge(ti)
      end if

      return
   end subroutine lipad_kernel_typeI_timescales


   pure module function lipad_kernel_typeI_accel(rh, vh, ta, te, ti, sgn) result(accel)
      !! author: David A. Minton
      !!
      !! Acceleration that produces Type I damping on the timescales ta, te, and ti (Papaloizou & Larwood 2000):
      !! \( \mathbf{a} = \pm \mathbf{v} / (2 t_a) - 2 (\mathbf{v}\cdot\mathbf{r}) \mathbf{r} / (r^2 t_e)
      !! - 2 v_z \hat{\mathbf{k}} / t_i \).
      !!
      !! Adapted from LIPAD routine a_typeI (Levison, Duncan & Thommes 2012, Eq. 30; swift_lipadBC.f). LIPAD damps the
      !! angular momentum on 2 t_a (the factor of 2 relates the angular momentum and semimajor axis timescales) and reverses
      !! the sign of that term in the repulsive inner-edge region. The paper's Eq. 30 shows only the main-disk case.
      implicit none
      ! Arguments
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
      ! Result
      real(DP), dimension(NDIM)             :: accel
         !! Tidal acceleration

      accel(:) = sgn * vh(:) / (2 * ta) - 2 * dot_product(vh, rh) * rh(:) / (dot_product(rh, rh) * te)
      accel(3) = accel(3) - 2 * vh(3) / ti

      return
   end function lipad_kernel_typeI_accel

   pure module subroutine lipad_kernel_gas_gap(GMcb, Gm, r, zs, gamma, alpha, lopen, dgap, drepul)
      !! author: David A. Minton
      !!
      !! Whether a body opens a gap in the gas disk, and the gap's half-width and repulsive outer edge, as LIPAD finds them.
      !!
      !! A body of mass ratio \( q \) on a circular orbit at r opens a gap if
      !! \[ \frac{3}{4} \frac{H}{r_H} + \frac{50}{q \mathcal{R}} < 1, \]
      !! where \( H = z_s/\sqrt{2} \) is the scale height, \( r_H = r (q/3)^{1/3} \) the Hill radius and
      !! \( \mathcal{R} = (v_K/c_s)^2 / \alpha \) the Reynolds number of a disk with viscosity parameter \( \alpha \) and sound
      !! speed \( c_s = \sqrt{\gamma} H \Omega \). The gap runs from \( r - \Delta \) to \( r + \Delta \), with
      !! \( \Delta = 0.29 \, q^{2/3} \mathcal{R}^{1/3} r \). Beyond it, the pressure gradient of the gas is reversed out to
      !! \( r + \Delta_{rep} \), with \( \Delta_{rep} = 0.8265 \, r \sqrt{q r / H} \, \alpha^{-1/4} \)
      !! (see lipad_kernel_gas_gap_eta_factor).
      !!
      !! Adapted from LIPAD routine gaps_gen (swift_lipadBC.f), which writes the sound speed as 1.183 H Omega: that is
      !! \( \sqrt{\gamma} H \Omega \) for LIPAD's \( \gamma = 1.4 \), which this reproduces.
      implicit none
      ! Arguments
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
      ! Internals
      real(DP) :: height, cs, q, vk, capr, rhill

      lopen = .false.
      dgap = 0.0_DP
      drepul = 0.0_DP
      if ((GMcb <= 0.0_DP) .or. (Gm <= 0.0_DP) .or. (r <= 0.0_DP) .or. (zs <= 0.0_DP) .or. (alpha <= 0.0_DP)) return

      height = zs / sqrt(2.0_DP)
      cs = sqrt(gamma) * height * sqrt(GMcb / r**3)
      q = Gm / GMcb
      vk = sqrt(GMcb / r)
      capr = (vk / cs)**2 / alpha
      rhill = r * (q / 3.0_DP)**(1.0_DP / 3.0_DP)
      lopen = (0.75_DP * height / rhill + 50.0_DP / (q * capr)) < 1.0_DP
      dgap = 0.29_DP * q**(2.0_DP / 3.0_DP) * capr**(1.0_DP / 3.0_DP) * r
      drepul = 0.8265168_DP * r * sqrt(q * r / height) / alpha**0.25_DP

      return
   end subroutine lipad_kernel_gas_gap


   elemental module function lipad_kernel_gas_gap_eta_factor(r, rgap_out, rrepul) result(f)
      !! author: David A. Minton
      !!
      !! Factor on the pressure-support parameter eta of the gas just outside a gap. With \( x = (r - r_{out}) /
      !! (2 (r_{rep} - r_{out})) \), it is \( 6x^2 - 4x^3 - 1 \) for \( 0 < x < 1 \): -1 at the gap's outer edge, where the
      !! gas then orbits faster than Keplerian (a pressure maximum that traps drifting solids), rising smoothly to 1.
      !! Elsewhere it is 1.
      !!
      !! Adapted from LIPAD function gaps_replu (swift_lipadBC.f).
      implicit none
      ! Arguments
      real(DP), intent(in) :: r
         !! Cylindrical distance from the central body
      real(DP), intent(in) :: rgap_out
         !! Outer edge of the gap
      real(DP), intent(in) :: rrepul
         !! Outer end of the repulsive region of the gap
      ! Result
      real(DP)             :: f
         !! Factor on eta
      ! Internals
      real(DP) :: x

      f = 1.0_DP
      if (rrepul <= rgap_out) return
      x = 0.5_DP * (r - rgap_out) / (rrepul - rgap_out)
      if ((x > 0.0_DP) .and. (x < 1.0_DP)) f = 6 * x**2 - 4 * x**3 - 1.0_DP

      return
   end function lipad_kernel_gas_gap_eta_factor

end submodule s_lipad_kernels_gas
