! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ringmoons) s_ringmoons_torque
   use swiftest
contains

   module function ringmoons_torque_lindblad_ring(self, cb, a, mass, Tbody, param, Torque_by_body) result(Torque)
      !! author: David A. Minton
      !!
      !! Calculates the Lindblad torques between each ring element and each of the input bodies (seeds or massive bodies),
      !! given as arrays of semimajor axis and mass.
      !!
      !! Returns the Lindblad torque acting on each ring element. Each body receives an equal and opposite torque, which is
      !! added to its entry in Tbody.
      !!
      !! References:
      !! Tajeddine, R., Nicholson, P.D., Longaretti, P.-Y., Moutamid, M.E., Burns, J.A., 2017. What Confines the Rings of Saturn?
      !!     ApJS 232, 28. https://doi.org/10.3847/1538-4365/aa8c09
      !!
      !! Adapted from Andy Hesselbrock's ringmoons Python scripts.
      implicit none
      ! Arguments
      class(ringmoons_ring),      intent(inout) :: self
         !! Ringmoons ring object
      class(swiftest_cb),         intent(in)    :: cb
         !! Swiftest central body object
      real(DP), dimension(:),     intent(in)    :: a
         !! Semimajor axis of each body
      real(DP), dimension(:),     intent(in)    :: mass
         !! Mass of each body
      real(DP), dimension(:),     intent(inout) :: Tbody
         !! Torque on each body. The Lindblad torque from the ring is added to the body and vice versa
      class(swiftest_parameters), intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(0:, :),  intent(out), optional :: Torque_by_body
         !! Lindblad torque of each body (second index) on each ring bin (first index)
      real(DP), dimension(0:self%nbins+1)       :: Torque
         !! Lindblad torque on each ring bin
      ! Internals
      real(DP)                               :: esat, isat
      integer(I4B)                           :: i, j, m, inner_outer_sign, il, w1, w2, mshep
      real(DP)                               :: beta, Amk, nw, lap, dlap, da3, Xs, Xlo, Xhi, rlo, rhi, mratio, lind_factor
      real(DP)                               :: awidth, Xw2
      real(DP), parameter                    :: g = 2.24_DP !! see Tajeddine et al. (2017) eq. 7
      integer(I4B), parameter :: M_MAX = 100
         !! Maximum number of Lindblad modes to compute
      real(DP), dimension(2:M_MAX)            :: Xring, aring
      logical, dimension(0:self%nbins+1)      :: T_mask
      integer(I4B), dimension(2:M_MAX)        :: w1_arr, w2_arr
      real(DP), dimension(0:self%nbins+1)     :: iTorque
      real(DP), dimension(2:M_MAX, -1:1), save :: lapm, dlapm, marr
         !! Laplace coefficients and mode array
      real(DP), dimension(2:M_MAX), save :: mfac
         !! Mode factor for computation
      logical, save :: lfirst = .true.

      ! For performance reasons, we compute a table of Laplace coefficient terms in Am,k from Tajeddine et al. (2017) eq. 27
      ! lapm and dlapm are the two Laplace coefficient terms
      ! marr is an array used to locate the resonance in X space given a satellite location Xs. It is based on the mode and
      ! Kepler's 3rd law (which is where the 1/3 power comes from)
      ! mfac is the leading term of the equation for the torque. See Tajeddine et al. (2017) eq. 4
      if (lfirst) then
         do m = 2, M_MAX
            do inner_outer_sign = -1, 1, 2
               beta =  (1._DP + inner_outer_sign * 1.0_DP / real(m, kind=DP))**(-inner_outer_sign * 2._DP / 3._DP)
               lapm(m, inner_outer_sign)  = 2 * m * compute_laplace_coefficient(beta, m, 0.5_DP, 0)
               dlapm(m, inner_outer_sign) = beta * compute_laplace_coefficient(beta, m, 0.5_DP, 1)
               marr(m, inner_outer_sign) = (1._DP + inner_outer_sign / real(m, kind=DP))**(1._DP / 3._DP)
            end do
            mfac(m) = 4 * PI**2 / (3._DP) * m / real(m - 1, kind=DP)
         end do
         lfirst = .false.
      end if
      Torque(:) = 0.0_DP
      esat = 0.0_DP
      isat = 0.0_DP

      associate(ring => self, nbins => self%nbins)
         do i = 1, size(a)
            associate(asat => a(i), msat => mass(i))
               mratio = abs(msat / cb%mass)
               ! Mask out any ring bins that don't have enough mass in them
               where (ring%sigma(0:nbins+1) > 1000 * VSMALL)
                  T_mask(0:nbins+1) = .true.
               elsewhere
                  T_mask(0:nbins+1) = .false.
               end where

               Xs = 2 * sqrt(asat)
               ! Resonance width: See Longaretti sec. 5.3.1
               awidth = asat * sqrt(mratio)
               Xw2 = 0.5_DP * Xs**2 * sqrt(mratio)
               Xlo = ring%X_inner + ring%deltaX * ring%inside
               Xhi = ring%X_outer
               rlo = 0.25_DP * Xlo**2
               rhi = 0.25_DP * Xhi**2

               ! Just do the first order resonances for now. The full suite of resonances will come later
               iTorque(:) = 0.0_DP
               ! Calculate the number of modes that are separated by at least 1 bin width in X space
               mshep = max(2, min(M_MAX - 1, ceiling(0.5_DP * (sqrt(1._DP + 4._DP / 3._DP * Xs / ring%deltaX) - 1._DP))))

               ! Inner then outer Lindblads
               do il = -1, 1, 2
                  ! Calculate resonance location space
                  Xring(2:mshep+1) = Xs * marr(2:mshep+1, il)
                  aring(2:mshep+1) = 0.25_DP * Xring(2:mshep+1)**2

                  ! Calculate bin boundaries of resonance using its width in X space
                  where((Xring(2:mshep) > Xlo).and.(Xring(2:mshep) <= Xhi))
                     w1_arr(2:mshep) = min(max(ceiling((sqrt(Xring(2:mshep)**2-Xw2)-ring%X_inner)/ring%deltaX), 0), nbins+1)
                     w2_arr(2:mshep) = min(max(ceiling((sqrt(Xring(2:mshep)**2+Xw2)-ring%X_inner)/ring%deltaX), 0), nbins+1)
                  elsewhere
                     w1_arr(2:mshep) = 0
                     w2_arr(2:mshep) = 0
                  end where

                  do m  = 2, mshep
                     if ((Xring(m) > Xlo).and.(Xring(m) < Xhi)) then
                        beta = (Xs / Xring(m))**(il * 2)
                        lap  =  lapm(m, il)
                        dlap = dlapm(m, il)
                        Amk = 0.5_DP * (lap + dlap)
                        w1 = w1_arr(m)
                        w2 = w2_arr(m)
                        nw = real(abs(w2 - w1) + 1, kind=DP)
                        ! Calculate the 1st order Lindblad torques and distribute them over the bins that include the
                        ! resonance
                        lind_factor = il * mfac(m) / nw * aring(m)**4 * (beta * mratio * Amk)**2
                        where(T_mask(w1:w2))
                           iTorque(w1:w2) = iTorque(w1:w2) + lind_factor * ring%sigma(w1:w2) * (ring%nkep(w1:w2))**2
                        endwhere
                     end if
                  end do

                  ! Add in shepherding torque
                  if ((aring(mshep+1) > rhi).or.(aring(mshep+1) < rlo)) cycle
                  j = ring%find_bin(aring(mshep+1)) !ring location of resonance
                  da3 = il * max(abs((aring(mshep+1) - asat)**3), epsilon(asat))
                  if (T_mask(j)) then
                     iTorque(j) = iTorque(j) + g**2 / 6._DP * aring(mshep+1)**3 / da3 * mratio**2  &
                                    * ring%sigma(j) * (ring%nkep(j))**2 * aring(mshep+1)**4
                  end if
               end do

               ! Apply the torques to the ring and the body. The ring gets a torque equal and opposite to the body, but
               ! distributed over the bins that include the resonance.
               Tbody(i) = Tbody(i) - sum(iTorque(:))
               Torque(:) = Torque(:) + iTorque(:)
               if (present(Torque_by_body)) Torque_by_body(:, i) = iTorque(:)
            end associate
         end do
      end associate
      return
   end function ringmoons_torque_lindblad_ring

   module subroutine ringmoons_torque_yarkovsky_schach_ring(self, cb, param, Torque)
      !! author: Kaustub P. Anand and David A. Minton
      !!
      !! The Yarkovsky-Schach (eclipse) torque on each ring bin, from the light sources set by ringmoons_step_set_lighting.
      !! The torque is averaged over a particle's orbit around the planet, through the first Fourier coefficient of the
      !! planet's shadow times cos(beta), the projection of the source direction onto the ring plane
      !! (swiftest_radiation_eclipse_factor; c1 sin(theta_0) in Vokrouhlicky et al. 2007, Eq. 51). That is the only one of
      !! the paper's averages made here: the planet's year is resolved by the steps, which follow the actual direction of
      !! the source, in place of its Eq. 53, and the particles do not spin, in place of its Eq. 54. The factor cos(beta) is
      !! not a leftover of those averages; see swiftest_radiation_eclipse_factor. For each source, at distance d and
      !! declination beta over the planet's equator:
      !!
      !! - the flux at the planet is L / (4 pi d**2);
      !! - beta comes from the direction to the source and the planet's spin axis (z if the planet does not spin), so the
      !!   torque follows changes of the planet's obliquity and orbit;
      !! - the source is a disk of its own radius, so the shadow has a penumbra;
      !! - the thermal lag of a particle is that of a body heated once per orbit around the planet, at distance d from the
      !!   source (swiftest_radiation_seasonal_lag), and Y_21 = -sin(zeta) for non-spinning particles on prograde orbits.
      !!
      !! The ring and the seeds are taken to lie in the reference plane (z = 0), which should be the planet's equator.
      !!
      !! References:
      !! Ferich, et al, 2022, ApJS 263, 2
      !! Veras, et al, 2015, MNRAS 451, 2814
      !! Vokrouhlicky, Nesvorny, Dones & Bottke, 2007, A&A 471, 717
      implicit none
      ! Arguments
      class(ringmoons_ring),               intent(inout) :: self
         !! Ringmoons ring object
      class(swiftest_cb),                  intent(in)    :: cb
         !! Swiftest central body object
      class(swiftest_parameters),          intent(in)    :: param
         !! Current run configuration parameters
      real(DP), dimension(0:self%nbins+1), intent(inout) :: Torque
         !! Torque on each ring bin, to which the Yarkovsky-Schach torque is added
      ! Internals
      integer(I4B)                         :: k, i
      real(DP)                             :: binwidth, d, sin_beta, sin_as, lag_c, rho, period, zeta, f_ecl, Y_21, a_ys_mag
      real(DP), dimension(NDIM)            :: khat, shat

      if (self%nlight <= 0) return
      binwidth = (self%r_outer - self%r_inner) / self%nbins ! Assuming uniform bin widths
      if (any(cb%rot(:) /= 0.0_DP)) then
         khat(:) = .unit. cb%rot(:)
      else
         khat(:) = [0.0_DP, 0.0_DP, 1.0_DP]
      end if

      associate(ring => self, nbins => self%nbins)
         do k = 1, ring%nlight
            d = .mag. ring%light_r(:, k)
            if (d <= 0.0_DP .or. ring%light_lum(k) <= 0.0_DP) cycle
            shat(:) = ring%light_r(:, k) / d
            sin_beta = dot_product(shat(:), khat(:))
            sin_as = min(1.0_DP, ring%light_radius(k) / d)
            lag_c = 0.5_DP * (param%sigma_sys / PI**5)**0.25_DP * ring%light_lum(k)**0.75_DP
            do i = 1, nbins
               if (ring%m_p(i) <= 0.0_DP .or. ring%r(i) <= 0.0_DP) cycle
               rho = cb%radius / ring%r(i)
               f_ecl = swiftest_radiation_eclipse_factor(rho, sin_beta, sin_as)
               if (f_ecl == 0.0_DP) cycle
               period = 2 * PI * sqrt(ring%r(i)**3 / cb%Gmass)
               zeta = swiftest_radiation_seasonal_lag(lag_c, ring%emissivity, ring%gamma, ring%albedo, period, d)
               Y_21 = -sin(zeta)
               ! The torque on the annulus: (1 - A) L / c times the optical depth and the annulus area, over 2 d**2
               a_ys_mag = ring%rot_k * (1.0_DP - ring%albedo) * ring%light_lum(k) * sqrt(param%inv_c2) * ring%tau(i) &
                          * ring%r(i) * binwidth / (2.0_DP * d**2)
               Torque(i) = Torque(i) - a_ys_mag * ring%r(i) * f_ecl * Y_21
            end do
         end do
      end associate

      return
   end subroutine ringmoons_torque_yarkovsky_schach_ring

end submodule s_ringmoons_torque
