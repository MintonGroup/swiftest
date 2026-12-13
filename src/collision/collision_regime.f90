! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(collision) s_collision_regime
   use swiftest
contains

   module subroutine collision_regime_collider(self, nbody_system, param)
      !! Author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton 
      !!
      !! Determine which fragmentation regime the set of impactors will be. This subroutine is a wrapper that converts the 
      !! impactors to SI units and calls collision_regime_SI, which holds all of the regime physics.
      implicit none 
      ! Arguments
      class(collision_basic),   intent(inout) :: self         
         !! Collision system impactors object
      class(base_nbody_system), intent(in)    :: nbody_system 
         !! Swiftest nbody system object
      class(base_parameters),   intent(in)    :: param        
         !! Current Swiftest run configuration parameters
      ! Internals
      real(DP), dimension(2) :: mass_si, radius_si
      real(DP), dimension(NDIM,2) :: rb_si, vb_si
      real(DP), dimension(NDIM,2) :: Lrot_si
      real(DP), dimension(NMASS_DIST) :: mass_dist_si
      real(DP) :: Mcb_si, min_mfrag_si, max_rot_si, Qloss_si
      logical :: lbelow_min
      
      associate(impactors => self%impactors)
      select type (nbody_system)
      class is (swiftest_nbody_system)
      select type(param)
      class is (swiftest_parameters)

         select case(param%collision_model)
         case("MERGE")
            impactors%regime = COLLRESOLVE_REGIME_MERGE
            if (allocated(impactors%mass_dist)) deallocate(impactors%mass_dist)
            allocate(impactors%mass_dist(1))
            impactors%mass_dist(1) = sum(impactors%mass(1:2))
         case default
            mass_si(:)     = impactors%mass(1:2) * param%MU2KG 
            radius_si(:)   = impactors%radius(1:2) * param%DU2M 
            rb_si(:,:)     = impactors%rb(:,1:2) * param%DU2M
            vb_si(:,:)     = impactors%vb(:,1:2) * param%DU2M / param%TU2S
            Lrot_si(:,:)   = impactors%L_rot(:,1:2) * param%MU2KG * param%DU2M**2 / param%TU2S
            Mcb_si         = nbody_system%cb%mass * param%MU2KG           
            min_mfrag_si   = (param%min_GMfrag / param%GU) * param%MU2KG 
            max_rot_si     = self%max_rot / param%TU2S

            call collision_regime_SI(mass_si, radius_si, impactors%Ip(:,1:2), rb_si, vb_si, Lrot_si, Mcb_si, &
                                     min_mfrag_si, max_rot_si, impactors%regime, mass_dist_si, Qloss_si, lbelow_min)
            if (lbelow_min) call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                 "Fragments would have mass below the minimum. Converting this collision into a merger.")

            if (allocated(impactors%mass_dist)) deallocate(impactors%mass_dist)
            allocate(impactors%mass_dist(NMASS_DIST))
            impactors%mass_dist(:) = mass_dist_si(:) / param%MU2KG
            impactors%Qloss = Qloss_si * (param%TU2S / param%DU2M)**2 / param%MU2KG
            call collision_io_log_regime(self%impactors)
         end select
      end select
      end select
      end associate

      return
   end subroutine collision_regime_collider


   module subroutine collision_regime_SI(mass, radius, Ip, rb, vb, Lrot, Mcb, min_mfrag, max_rot, regime, mass_dist, Qloss, &
                                         lbelow_min)
      !! Author: Jennifer L.L. Pouplin, Carlisle A. Wishard, Kaustub P. Anand, and David A. Minton 
      !!
      !! Determine the collisional regime of a pair of impactors. All dimensional quantities are in SI units. The two bodies may 
      !! be given in either order: the more massive one is the target. Collisions with a projectile to target mass ratio below
      !! 1:500 use the cratering model of Hyodo & Genda (2020); all others use Leinhardt & Stewart (2012). A merger that would
      !! spin the merged body past max_rot is reclassified as a hit and run.
      implicit none
      ! Arguments
      real(DP), dimension(:),   intent(in)  :: mass      
         !! Masses of the two impactors (kg)
      real(DP), dimension(:),   intent(in)  :: radius    
         !! Radii of the two impactors (m)
      real(DP), dimension(:,:), intent(in)  :: Ip        
         !! Principal moments of inertia of the two impactors (dimensionless, in units of mass * radius**2)
      real(DP), dimension(:,:), intent(in)  :: rb        
         !! Barycentric positions of the two impactors (m)
      real(DP), dimension(:,:), intent(in)  :: vb        
         !! Barycentric velocities of the two impactors (m/s)
      real(DP), dimension(:,:), intent(in)  :: Lrot      
         !! Spin angular momenta of the two impactors (kg m**2 rad/s)
      real(DP),                 intent(in)  :: Mcb       
         !! Mass of the central body (kg)
      real(DP),                 intent(in)  :: min_mfrag 
         !! Minimum fragment mass (kg)
      real(DP),                 intent(in)  :: max_rot   
         !! Maximum rotation rate of a merged body (deg/s)
      integer(I4B),             intent(out) :: regime    
         !! The collisional regime
      real(DP), dimension(:),   intent(out) :: mass_dist 
         !! Largest remnant, second-largest remnant, and the remainder (kg)
      real(DP),                 intent(out) :: Qloss     
         !! Energy lost in the collision (J)
      logical,                  intent(out) :: lbelow_min
         !! True if one of the impactors is below the minimum fragment mass, which forces a merger
      ! Internals
      integer(I4B) :: jtarg, jproj
      integer(I4B) :: j
      real(DP) :: mtot, mlr, mslr, mslr_hr, Qloss_frag, Qmerge, radius_merge, mu, E_before, E_after
      real(DP), dimension(2) :: density
      real(DP), dimension(NDIM) :: Ip_merge, rot, rrel, vrel, Ltot

      if (mass(1) >= mass(2)) then
         jtarg = 1
         jproj = 2
      else
         jtarg = 2
         jproj = 1
      end if
      mtot = mass(1) + mass(2)
      density(:) = mass(1:2) / (4.0_DP / 3._DP * PI * radius(1:2)**3) 
      lbelow_min = (mass(jproj) < min_mfrag)

      if (mass(jtarg) / mass(jproj) > 500.0_DP) then
         ! Cratering collisions. Mass ratio (proj:target) <~ 1:500 
         call collision_regime_HG20_SI(mass(jtarg), mass(jproj), radius(jtarg), rb(:,jtarg), rb(:,jproj), vb(:,jtarg), &
                                       vb(:,jproj), min_mfrag, regime, mlr, mslr, Qloss_frag)
      else 
         ! Large planetary collisions. Mass ratio (proj:target) >= 1:500
         call collision_regime_LS12_SI(Mcb, mass(jtarg), mass(jproj), radius(jtarg), radius(jproj), rb(:,jtarg), rb(:,jproj), &
                                       vb(:,jtarg), vb(:,jproj), density(jtarg), density(jproj), min_mfrag, regime, mlr, mslr, &
                                       mslr_hr, Qloss_frag)
      end if

      ! If this is came back as a merger, check to make sure that the rotation of the merged body doesn't exceed the rotation 
      ! barrier
      if (regime == COLLRESOLVE_REGIME_MERGE) then
         rrel(:) = rb(:,2) - rb(:,1)
         vrel(:) = vb(:,2) - vb(:,1)
         mu = mass(1) * mass(2) / mtot
         Ltot(:) = mu * (rrel(:) .cross. vrel(:)) + Lrot(:,1) + Lrot(:,2)
         radius_merge = (sum(radius(1:2)**3))**THIRD
         Ip_merge(:) = (mass(1) * Ip(:,1) + mass(2) * Ip(:,2)) / mtot
         rot(:) = Ltot(:) * RAD2DEG / (Ip_merge(3) * mtot * radius_merge**2)

         ! Energy lost in a perfect merger: the kinetic energy of the relative motion, the mutual potential energy, the 
         ! self-gravitational binding energy of uniform spheres, and the spin energy, before and after the merger.
         E_before = 0.5_DP * mu * dot_product(vrel, vrel) - GC * mass(1) * mass(2) / norm2(rrel) &
                  - 3 * GC * sum(mass(1:2)**2 / radius(1:2)) / 5
         do j = 1, 2
            if (Ip(3,j) > 0.0_DP) E_before = E_before + dot_product(Lrot(:,j), Lrot(:,j)) &
                                                                    / (2 * Ip(3,j) * mass(j) * radius(j)**2)
         end do
         E_after = - 3 * GC * mtot**2 / (5 * radius_merge) + dot_product(Ltot, Ltot) / (2 * Ip_merge(3) * mtot * radius_merge**2)
         Qmerge = E_before - E_after

         if (.mag.rot(:) > max_rot) then ! The merged body would rotate too fast, so reclassify this as a hit and run
            mlr = mass(jtarg)
            mslr = mass(jproj)
            regime = COLLRESOLVE_REGIME_HIT_AND_RUN
            Qloss = 0.0_DP
         else
            mlr = mtot
            mslr = 0.0_DP
            Qloss = Qmerge
         end if
      else
         Qloss = Qloss_frag
      end if

      mass_dist(1) = min(max(mlr, 0.0_DP), mtot)
      mass_dist(2) = min(max(mslr, 0.0_DP), mtot)
      mass_dist(3) = min(max(mtot - mlr - mslr, 0.0_DP), mtot)

      return
   end subroutine collision_regime_SI

   subroutine collision_regime_HG20_SI(M_tar, M_imp, rad_tar, & 
                                          rh_tar, rh_imp, vb_tar, vb_imp, &
                                          min_mfrag, regime, Mlr, Mslr, Qloss)
      !! Author: Kaustub P. Anand, David A. Minton
      !!
      !! Determine the collisional regime of two colliding bodies when projectile mass is very small compared to target mass
      !! Current version requires all values to be converted to SI units prior to calling the function
      !!       References:
      !!       Hyodo, R., Genda, H., 2020. Escape and Accretion by Cratering Impacts: Formulation of Scaling Relations for 
      !!          High-speed Ejecta. ApJ 898 30. https://doi.org/10.3847/1538-4357/ab9897
      !!       Housen, K., Holsapple, K., 2011. Ejecta from Impact Craters. Icarus, Volume 211, Issue 1, 2011.
      !!          https://doi.org/10.1016/j.icarus.2010.09.017
      !!       Leinhardt, Z.M., Stewart, S.T., 2012. Collisions between Gravity-dominated Bodies. I. Outcome Regimes and 
      !!          Scaling Laws 745, 79. https://doi.org/10.1088/0004-637X/745/1/79
      !!

      implicit none
      ! Arguments
      real(DP), intent(in)           :: M_tar, M_imp, rad_tar, min_mfrag 
      real(DP), dimension(:), intent(in)  :: rh_tar, rh_imp, vb_tar, vb_imp
      real(DP), intent(out) :: Mlr, Mslr
         !! Largest and second-largest remnant defined for various regimes
      real(DP), intent(out)          :: Qloss
         !! The energy lost in the collision if it was a fragmentation event
      integer(I4B), intent(out) :: regime
         !! The collisional regime

      ! Constants
      real(DP), parameter :: a_tar = 4.12e-5_DP
         !! Best-fit parameter for ejection velocity mu_HG20(theta) for the target body (Table 1 in HG20) 
      real(DP), parameter :: b_tar = 2.71e-3_DP
         !! Best-fit parameter for ejection velocity mu_HG20(theta) for the target body (Table 1 in HG20)
      real(DP), parameter :: c_tar = 5.13e-1_DP
         !! Best-fit parameter for ejection velocity mu_HG20(theta) for the target body (Table 1 in HG20)
      real(DP), parameter :: d_tar = 1.52e-5_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the target body (Table 1 in HG20)
      real(DP), parameter :: e_tar = -3.21e-3_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the target body (Table 1 in HG20)
      real(DP), parameter :: f_tar = 1.41e-1_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the target body (Table 1 in HG20)
      real(DP), parameter :: g_tar = -4.02_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the target body (Table 1 in HG20)

      real(DP), parameter :: a_imp = -7.06e-5_DP
         !! Best-fit parameter for ejection velocity mu_HG20(theta) for the impactor body (Table 1 in HG20)
      real(DP), parameter :: b_imp = 1.54e-2_DP
         !! Best-fit parameter for ejection velocity mu_HG20(theta) for the impactor body (Table 1 in HG20)
      real(DP), parameter :: c_imp = -1.93e-1_DP
         !! Best-fit parameter for ejection velocity mu_HG20(theta) for the impactor body (Table 1 in HG20)
      real(DP), parameter :: d_imp = 3.34e-5_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the impactor body (Table 1 in HG20)
      real(DP), parameter :: e_imp = -5.13e-3_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the impactor body (Table 1 in HG20)
      real(DP), parameter :: f_imp = 1.28e-1_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the impactor body (Table 1 in HG20)
      real(DP), parameter :: g_imp = -8.71e-1_DP
         !! Best-fit parameter for ejecta C_HG20(theta) for the impactor body (Table 1 in HG20)

      real(DP), parameter :: k = 0.3_DP
         !! material property constant from Housen and Holsapple (2011) (HH11)
      real(DP), parameter :: C_0 = 1.5_DP
         !! material property constant from Housen and Holsapple (2011) (HH11)
      real(DP), parameter :: mu_HH11 = 0.55_DP
         !! material property constant from Housen and Holsapple (2011) (HH11)
         !! 0.55 for nonporous rocky and icy materials

      real(DP), parameter   :: BETA = 2.85_DP 
         !! slope of sfd for remnants from LS12 2.85
      integer(I4B), parameter :: N1 = 1 
         !! number of objects with mass equal to the largest remnant from LS12
      integer(I4B), parameter :: N2 = 2  
         !! number of objects with mass larger than second largest remnant from LS12
      real(DP), parameter   :: DENSITY1 = 1000.0_DP 
         !! standard density parameter from LS12 [kg/m3]

      ! Internals
      real(DP) :: M_tot, M_esc_tar_HG20, M_esc_tar_HH11, M_esc_tar, M_esc_imp, M_acc_imp, M_esc_total, M_tmp
      real(DP) :: Rc1, c_star
      real(DP) :: V_imp, V_esc
      real(DP) :: theta_rad, theta
      real(DP) :: C_HH11, C_HG20_tar, C_HG20_imp, mu_HG20_tar, mu_HG20_imp
      
      M_tot = M_tar + M_imp
      Rc1 = (3 * M_tot / (4 * PI * DENSITY1))**THIRD ! Stewart and Leinhardt (2009) 
      c_star = calc_c_star(Rc1)

      V_imp = norm2(vb_imp(:) - vb_tar(:)) ! Impact velocity
      theta_rad = calc_theta(rh_tar, vb_tar, rh_imp, vb_imp) ! Impact angle in radians
      theta = theta_rad * RAD2DEG ! Impact angle in degrees
      V_esc = sqrt(2 * GC * M_tar / rad_tar) ! Escape velocity of the target body

      ! Specific binding energy

      ! Calculate target body ejecta mass that escapes from the target body 

      mu_HG20_tar = a_tar * theta**2 + b_tar * theta + c_tar
      C_HG20_tar = exp(d_tar * theta**3 + e_tar * theta**2 + f_tar * theta + g_tar)
      M_esc_tar_HG20 = C_HG20_tar * (V_esc / (V_imp * sin(theta_rad)))**(-3.0_DP * mu_HG20_tar) ! impactor mass units

      C_HH11 = 3 * k / (4 * PI) * C_0**(3.0_DP * mu_HH11)
      M_esc_tar_HH11 = C_HH11 * (V_esc / (V_imp * sin(theta_rad)))**(-3.0_DP * mu_HH11) ! impactor mass units

      M_esc_tar = min(M_esc_tar_HG20, M_esc_tar_HH11) ! impactor mass units
      M_esc_tar = max(M_esc_tar, 0.0_DP) ! Min value of M_esc_tar is 0.0 (impactor mass units)

      ! Calculate impactor body ejecta mass that escapes from the target

      if (theta < 15.0_DP) then ! Below table 1
         mu_HG20_imp = 0.0_DP
         C_HG20_imp = 1.0_DP
      else
         mu_HG20_imp = a_imp * theta**2 + b_imp * theta + c_imp
         C_HG20_imp = exp(d_imp * theta**3 + e_imp * theta**2 + f_imp * theta + g_imp) 
      end if

      M_esc_imp = C_HG20_imp * (V_esc / (V_imp * sin(theta_rad)))**(-3.0_DP * mu_HG20_imp) ! impactor mass units
      M_esc_imp = min(M_esc_imp, 1.0_DP) ! Max value of M_esc_imp is 1.0 (impactor mass units)
      M_esc_imp = max(M_esc_imp, 0.0_DP) ! Min value of M_esc_imp is 0.0 (impactor mass units)

      M_esc_total = M_esc_tar + M_esc_imp ! impactor mass units

      ! Find collisional regime (MERGE or EROSION/DISRUPTION)

      if ((M_tar < min_mfrag).or.(M_imp < min_mfrag)) then 
         regime = COLLRESOLVE_REGIME_MERGE !perfect merging regime
      else 
         if (M_esc_total < 1.0_DP) then 
            regime = COLLRESOLVE_REGIME_MERGE ! Net accretion regime       ! does partial accretion need a separate check?
         else if (M_esc_total >= 1.0_DP) then
            regime = COLLRESOLVE_REGIME_DISRUPTION ! Net erosion regime
         else 
            call swiftest_io_log_one_message(COLLISION_LOG_OUT,"Error no regime found in symba_regime")
         end if
      end if
      
      ! Convert from impactor mass units to system mass units
      M_esc_total = M_esc_total * M_imp
      M_esc_tar = M_esc_tar * M_imp
      M_esc_imp = M_esc_imp * M_imp

      M_acc_imp = M_imp - M_esc_imp ! impactor material accreted by the target body

      ! Calculate largest and second-largest remnant masses and energy loss
      Mlr = M_tar - M_esc_tar + M_acc_imp

      Mslr = max(M_tot * (3.0_DP - BETA) * (1.0_DP - N1 * Mlr / M_tot) / (N2 * BETA), min_mfrag)  !LS12 eq (37)

      if (Mslr > Mlr) then ! The second-largest fragment is actually larger than the largest, so we will swap them
         M_tmp = Mlr
         Mlr = Mslr
         Mslr = M_tmp
      end if
      
      ! Energy lost: the fraction 1 - 1/c* of the impact kinetic energy in the center of mass frame. At the catastrophic 
      ! disruption threshold of a head-on impact between equal masses this is (c* - 1) times the binding energy (LS12 eq. 28).
      Qloss = (1.0_DP - 1.0_DP / c_star) * 0.5_DP * (M_tar * M_imp / M_tot) * V_imp**2

      return
      
      contains

         function calc_theta(r_tar, v_tar, r_imp, v_imp) result(theta)
            !! author: Kaustub P. Anand, Jennifer L. L. Pouplin, David A. Minton
            !!
            !! Calculate the impact angle between two colliding bodies
            !! For HG20, theta = 90 degrees - asin(b) where b is the impact parameter 
            !! (if impactor radius << target radius)
            !! 90 degrees is a head-on collision, angle calculated from horizon
            !!
            implicit none
            ! Arguments
            real(DP), dimension(NDIM), intent(in) :: r_tar, v_tar, r_imp, v_imp
            ! Result
            real(DP) :: theta ! radians
            ! Internals
            real(DP), dimension(NDIM)  :: imp_vel, distance

            imp_vel(:) = v_imp(:) - v_tar(:)
            distance(:) = r_imp(:) - r_tar(:)

            theta = dot_product(distance(:), imp_vel(:)) / (.mag.distance(:) * .mag.imp_vel(:))

            if (abs(theta) >= 1.0_DP) then
               theta = sign(1.0_DP, theta) 
            end if

            theta = acos(theta) - PIBY2 

            return
         end function calc_theta

         function calc_c_star(Rc1) result(c_star)
            !! author: David A. Minton
            !!
            !! Calculates c_star as a function of impact equivalent radius. It interpolates between 5 for ~1 km sized bodies to
            !! 1.8 for ~10000 km sized bodies. See LS12 Fig. 4 for details.
            !! 
            implicit none
            ! Arguments
            real(DP), intent(in) :: Rc1
            ! Result
            real(DP)             :: c_star
            ! Internals
            real(DP), parameter  :: loR   = 1.0e3_DP ! Lower bound of interpolation size (m)
            real(DP), parameter  :: hiR   = 1.0e7_DP ! Upper bound of interpolation size (m)
            real(DP), parameter  :: loval = 5.0_DP   ! Value of C* at lower bound
            real(DP), parameter  :: hival = 1.9_DP   ! Value of C* at upper bound

            if (Rc1 < loR) then
               c_star = loval
            else if (Rc1 < hiR) then
               c_star = loval + (hival - loval) * log(Rc1 / loR) / log(hiR /loR)
            else
               c_star = hival
            end if
            return
         end function calc_c_star 

   end subroutine collision_regime_HG20_SI



   subroutine collision_regime_LS12_SI(Mcb, m1, m2, rad1, rad2, rh1, rh2, vb1, vb2, den1, den2, min_mfrag, &
                                                regime, Mlr, Mslr, Mslr_hitandrun, Qloss)
      !! Author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Determine the collisional regime of two colliding bodies. 
      !! Current version requires all values to be converted to SI units prior to calling the function
      !!       References:
      !!       Emsenhuber, A., Cambioni, S., Asphaug, E., Gabriel, T.S.J., Schwartz, S.R., Furfaro, R., 2020. Realistic 
      !!          On-the-fly Outcomes of Planetary Collisions. II. Bringing Machine Learning to N-body Simulations. ApJ 891, 6.
      !!          https://doi.org/10.3847/1538-4357/ab6de5
      !!       Kokubo, E., Genda, H., 2010. Formation of Terrestrial Planets from Protoplanets Under a Realistic Accretion 
      !!          Condition. ApJL 714, L21. https://doi.org/10.1088/2041-8205/714/1/L21
      !!       Leinhardt, Z.M., Stewart, S.T., 2012. Collisions between Gravity-dominated Bodies. I. Outcome Regimes and Scaling 
      !!          Laws 745, 79. https://doi.org/10.1088/0004-637X/745/1/79
      !!       Mustill, A.J., Davies, M.B., Johansen, A., 2018. The dynamical evolution of transiting planetary systems including 
      !!          a realistic collision prescription. Mon Not R Astron Soc 478, 2896–2908. https://doi.org/10.1093/mnras/sty1273
      !!       Rufu, R., Aharonson, O., 2019. Impact Dynamics of Moons Within a Planetary Potential. J. Geophys. Res. Planets 124, 
      !!          1008–1019. https://doi.org/10.1029/2018JE005798
      !!       Stewart, S.T., Leinhardt, Z.M., 2012. Collisions between Gravity-dominated Bodies. II. The Diversity of Impact 
      !!          Outcomes during the End Stage of Planet Formation. ApJ 751, 32. https://doi.org/10.1088/0004-637X/751/1/32
      !!
      implicit none
      ! Arguments
      real(DP), intent(in)           :: Mcb, m1, m2, rad1, rad2, den1, den2, min_mfrag 
      real(DP), dimension(:), intent(in)  :: rh1, rh2, vb1, vb2
      integer(I4B), intent(out)         :: regime
      real(DP), intent(out)          :: Mlr, Mslr, Mslr_hitandrun 
         !! Largest and second-largest remnant defined for various regimes
      real(DP), intent(out)          :: Qloss  
         !! The energy lost in the collision if it was a fragmentation event
      ! Constants
      integer(I4B), parameter :: N1 = 1 
         !! number of objects with mass equal to the largest remnant from LS12
      integer(I4B), parameter :: N2 = 2  
         !! number of objects with mass larger than second largest remnant from LS12
      real(DP), parameter   :: DENSITY1 = 1000.0_DP 
         !! standard density parameter from LS12 [kg/m3]
      real(DP), parameter   :: MU_BAR = 0.37_DP 
         !!0.385#0.37#0.3333# 3.978 # 1/3 material parameter for hydrodynamic planet-size bodies (LS12)
      real(DP), parameter   :: BETA = 2.85_DP 
         !! slope of sfd for remnants from LS12 2.85
      real(DP), parameter   :: ETA = -1.50_DP 
         !! LS12 eq. (44)
      real(DP), parameter   :: C1 = 2.43_DP 
         !! Kokubo & Genda (2010) eq. (3)
      real(DP), parameter   :: C2 = -0.0408_DP 
         !! Kokubo & Genda (2010) eq. (3)
      real(DP), parameter   :: C3 = 1.86_DP 
         !! Kokubo & Genda (2010) eq. (3)
      real(DP), parameter   :: C4 = 1.08_DP 
         !! Kokubo & Genda (2010) eq. (3)
      real(DP), parameter   :: CRUFU = 2.0_DP - 3 * MU_BAR 
         !! central potential variable from Rufu and Aharonson (2019)
      real(DP), parameter   :: SUPERCAT_QRATIO = 1.8_DP 
         !! See Section 4.1 of LS12
      ! Internals
      real(DP)           :: a1, alpha, b, bcrit, c_star, egy, zeta, l, mu, theta
      real(DP), dimension(NDIM) :: rcom, vcom
      real(DP)           :: Qr, Qrd_pstar, Qr_erosion, Qr_supercat
      real(DP), dimension(2) :: xi
      real(DP)           :: Vhr, Verosion, Vesc_mutual, Vesc_merge, Vhill, Vimp, Vsupercat, Mprime, Rprime
      real(DP)           :: Mtot, Mtmp
      real(DP)           :: Rc1, rhill 
      real(DP)           :: Mresidual

      Vimp = norm2(vb2(:) - vb1(:))
      b = calc_b(rh2, vb2, rh1, vb1)
      l = (rad1 + rad2) * (1 - b)
      Mtot = m1 + m2 
      mu = (m1 * m2) / Mtot
      ! Semimajor axis of the pair's center of mass about the central body, used in the Rufu & Aharonson (2019) correction.
      ! Using the center of mass rather than the target keeps the result independent of which body is the target when the 
      ! masses are equal.
      rcom(:) = (m1 * rh1(:) + m2 * rh2(:)) / Mtot
      vcom(:) = (m1 * vb1(:) + m2 * vb2(:)) / Mtot
      egy = 0.5_DP * dot_product(vcom, vcom) - GC * Mcb / norm2(rcom)
      a1 = - GC * Mcb / 2.0_DP / egy
      ! Interacting fraction of the projectile (LS12 eq. 11)
      if (l < 2 * rad2) then
         alpha = (l**2) * (3 * rad2 - l) / (4 * (rad2**3))
      else
         alpha = 1.0_DP
      end if 
      Rc1 = (3 * Mtot / (4 * PI * DENSITY1))**THIRD ! Stewart and Leinhardt (2009) 
      c_star = calc_c_star(Rc1)

      ! Mutual surface escape velocity (Kokubo & Genda 2010; Rufu & Aharonson 2019)
      Vesc_mutual = sqrt(2 * GC * Mtot / (rad1 + rad2))

      ! Merging threshold: the escape velocity from the target plus the interacting mass of the projectile (LS12 eq. 53). The 
      ! radius is that of a sphere with the combined volume, which allows the two bodies to have different densities.
      Mprime = m1 + alpha * m2
      Rprime = (3 * (m1 / den1 + alpha * m2 / den2) / (4 * PI))**THIRD
      Vesc_merge = sqrt(2 * GC * Mprime / Rprime)

      ! Escape velocity from the mutual Hill sphere (Rufu & Aharonson 2019 eq. 1, with sin**2(zeta) averaged to 1/2). It equals 
      ! the mutual escape velocity far from the central body.
      rhill = a1 * (Mtot / (3 * (Mcb + Mtot)))**THIRD
      if ((rad2 + rad1) < rhill) then 
         Vhill = sqrt(2 * GC * Mtot * ((rhill**2 - rhill * (rad1 + rad2)) / &
         (rhill**2 - 0.5_DP * (rad1 + rad2)**2)) / (rad1 + rad2))
      else
         Vhill = Vesc_mutual
      end if 

      !calculate Qr_pstar
      Qrd_pstar = calc_Qrd_pstar(m1, m2, alpha, c_star) * (Vhill / Vesc_mutual)**CRUFU !Rufu and Aharaonson eq (3)

      !calculate Verosion
      Qr_erosion = 2 * (1.0_DP - m1 / Mtot) * Qrd_pstar
      Verosion = (2 * Qr_erosion * Mtot / mu)** (1.0_DP / 2.0_DP)
      Qr = mu*(Vimp**2) / Mtot / 2.0_DP

      !calculate mass largest remnant Mlr 
      !calculate Vsupercat
      Qr_supercat = SUPERCAT_QRATIO * Qrd_pstar ! See LS12 Section 4.1 
      Vsupercat = sqrt(2 * Qr_supercat * Mtot / mu)

      !calculate Vhr
      zeta = (m1 - m2) / Mtot
      theta = 1.0_DP - b
      Vhr = Vesc_mutual * (C1 * zeta**2 * theta**(2.5_DP) + C2 * zeta**2 + C3 * theta**(2.5_DP) + C4) ! KG10 eq. (3)
      bcrit = rad1 / (rad1 + rad2)
      ! Specific binding energy

      if ((m1 < min_mfrag).or.(m2 < min_mfrag)) then 
         regime = COLLRESOLVE_REGIME_MERGE !perfect merging regime
      else 
         if( Vimp < Vesc_merge) then
            regime = COLLRESOLVE_REGIME_MERGE !perfect merging regime
         else if (Vimp < Verosion) then 
            if (b < bcrit) then
               regime = COLLRESOLVE_REGIME_MERGE !partial accretion regime"
            else if ((b > bcrit) .and. (Vimp < Vhr)) then
               regime = COLLRESOLVE_REGIME_MERGE ! graze and merge
            else
               regime = COLLRESOLVE_REGIME_HIT_AND_RUN !hit and run
            end if 
         else if (Vimp > Verosion .and. Vimp < Vsupercat) then
            regime = COLLRESOLVE_REGIME_DISRUPTION !disruption
         else if (Vimp > Vsupercat) then 
            regime = COLLRESOLVE_REGIME_SUPERCATASTROPHIC ! supercatastrophic
         else 
            call swiftest_io_log_one_message(COLLISION_LOG_OUT,"Error no regime found in symba_regime")
         end if 
      end if 

      if (regime == COLLRESOLVE_REGIME_SUPERCATASTROPHIC) then
         Mlr  = max(Mtot * 0.1_DP * (Qr / (Qrd_pstar * SUPERCAT_QRATIO))**(ETA), min_mfrag)   !LS12 eq (44)
      else if (regime == COLLRESOLVE_REGIME_HIT_AND_RUN) then
         ! Hit and run: the target and the runner keep a fraction of the projectile given by the accretion efficiencies of 
         ! Emsenhuber et al. (2020). Material that is not part of either goes into debris.
         xi(:) = calc_accretion_efficiency_E20(m1, m2 / m1, asin(min(b, 1.0_DP)) * RAD2DEG, Vimp / Vesc_mutual)
         Mlr = m1 + xi(1) * m2
         Mslr_hitandrun = max(m2 * (1.0_DP + xi(2)), min_mfrag)
      else 
         Mlr = max((1.0_DP - Qr / Qrd_pstar / 2.0_DP) * Mtot, min_mfrag) ! [kg] # LS12 eq (5)
      end if
      if (regime == COLLRESOLVE_REGIME_HIT_AND_RUN ) then
         Mslr = Mslr_hitandrun
      else
         Mslr_hitandrun = 0.0_DP
         Mslr = max(Mtot * (3.0_DP - BETA) * (1.0_DP - N1 * Mlr / Mtot) / (N2 * BETA), min_mfrag)  !LS12 eq (37)
      end if

      Mresidual = Mtot - Mlr - Mslr
      if (Mresidual < 0.0_DP) then ! prevents final masses from going negative
         Mlr = Mlr + Mresidual
      end if

      if (Mslr > Mlr) then ! The second-largest fragment is actually larger than the largest, so we will swap them
         Mtmp = Mlr
         Mlr = Mslr
         Mslr = Mtmp
      end if

      ! Energy lost: the fraction 1 - 1/c* of the impact kinetic energy in the center of mass frame. At the catastrophic 
      ! disruption threshold of a head-on impact between equal masses this is (c* - 1) times the binding energy (LS12 eq. 28).
      Qloss = (1.0_DP - 1.0_DP / c_star) * 0.5_DP * mu * Vimp**2
         
      return 

      contains

         function calc_Qrd_pstar(Mtarg, Mp, alpha, c_star) result(Qrd_pstar)
            !! author: Jennifer L.L. Pouplin and Carlisle A. Wishard
            !!
            !! Calculates the corrected Q* for oblique impacts. See Eq. (15) of LS12.
            !!       Reference:
            !!       Leinhardt, Z.M., Stewart, S.T., 2012. Collisions between Gravity-dominated Bodies. I. Outcome Regimes and 
            !!          Scaling Laws 745, 79. https://doi.org/10.1088/0004-637X/745/1/79
            !! 
            implicit none
            ! Arguments
            real(DP),intent(in) :: Mtarg, Mp, alpha, c_star
            ! Result
            real(DP)      :: Qrd_pstar
            ! Internals
            real(DP)      :: Qrd_star1, mu_alpha, mu, Qrd_star, gamma

            ! calc mu, mu_alpha
            mu = (Mtarg * Mp) / (Mtarg + Mp)  ! [kg]
            mu_alpha = (Mtarg * alpha * Mp) / (Mtarg + alpha * Mp)  ! [kg]
            gamma = Mp / Mtarg
            ! calc Qrd_star1
            Qrd_star1 = (c_star * 4 * PI * DENSITY1 * GC * Rc1**2) / 5.0_DP ! LS12 eq. 28
            ! calc Qrd_star
            Qrd_star = Qrd_star1 * (((gamma + 1.0_DP)**2) / (4 * gamma))**(2.0_DP / (3 * MU_BAR) - 1.0_DP)  !(eq 23)
            ! calc Qrd_pstar, v_pstar
            Qrd_pstar = ((mu / mu_alpha)**(2.0_DP - 3 * MU_BAR / 2.0_DP)) * Qrd_star  ! (eq 15)

            return
         end function calc_Qrd_pstar

         function calc_accretion_efficiency_E20(Mtarg, gamma, theta, vratio) result(xi)
            !! author: David A. Minton
            !!
            !! Accretion efficiencies of the largest and second-largest remnants of a giant impact, predicted by the neural network
            !! of Emsenhuber et al. (2020), which was trained on the SPH simulations of Cambioni et al. (2019). The weights are 
            !! taken from the collresolve library (Emsenhuber & Cambioni 2019, https://github.com/aemsenhuber/collresolve), 
            !! Copyright (c) 2019 Arizona Board of Regents, licensed under the Apache License, Version 2.0.
            !!
            !! The network was trained on targets of 0.01 to 1 Earth mass, projectile to target mass ratios of 0.1 to 0.7, impact 
            !! angles of 0 to 90 degrees, and impact speeds of 1 to 4 times the mutual escape speed. Inputs outside these ranges 
            !! are clamped to them. For the target mass, this assumes that outcomes in the gravity regime depend on the impact 
            !! speed only through its ratio to the escape speed.
            !! 
            !! The accretion efficiencies are xi_L = (M_L - M_T) / M_P and xi_S = M_S / M_P - 1 (Emsenhuber et al. 2020, eqs. 1 and 
            !! 4). They are limited so that mass is conserved and the debris mass is not negative.
            !!
            !! References:
            !!    Emsenhuber, A., Cambioni, S., Asphaug, E., Gabriel, T.S.J., Schwartz, S.R., Furfaro, R., 2020. Realistic 
            !!       On-the-fly Outcomes of Planetary Collisions. II. Bringing Machine Learning to N-body Simulations. ApJ 891, 6.
            !!       https://doi.org/10.3847/1538-4357/ab6de5
            implicit none
            ! Arguments
            real(DP), intent(in) :: Mtarg  
               !! Mass of the target (kg)
            real(DP), intent(in) :: gamma  
               !! Projectile to target mass ratio
            real(DP), intent(in) :: theta  
               !! Impact angle (degrees, 0 is head on)
            real(DP), intent(in) :: vratio 
               !! Impact speed in units of the mutual escape speed
            ! Result
            real(DP), dimension(2) :: xi   
               !! Accretion efficiencies of the largest and second-largest remnants
            ! Internals
            real(DP), parameter :: MEARTH = 3.986004e14_DP / 6.67408e-11_DP 
               !! Earth mass used by collresolve (kg)
            real(DP), dimension(4), parameter :: BI = [ &
               -2.0_DP, 0.1_DP, 0.1_DP, &
               1.0_DP]
            real(DP), dimension(4), parameter :: AI = [ &
               1.0_DP, 3.33333333333333_DP, 0.0223713646532438_DP, &
               0.666666666666667_DP]
            real(DP), dimension(10), parameter :: B1 = [ &
               2.6073917552308483_DP, -1.0543123438098263_DP, 0.96084184343995738_DP, &
               0.69887250663650113_DP, -0.98100464756141359_DP, -0.906472183922059_DP, &
               -1.1101160800828256_DP, 2.8254372986637817_DP, -2.9400814516311091_DP, &
               1.9583962053001855_DP]
            real(DP), dimension(7), parameter :: B2 = [ &
               1.9419204301505677_DP, -2.3602001842178129_DP, 0.063446988508151655_DP, &
               1.0048637842885846_DP, -0.55849965456441653_DP, 1.5882132856273441_DP, &
               2.4891174723212859_DP]
            real(DP), dimension(2), parameter :: B4 = [ &
               0.5941676668573361_DP, -0.9515431408306219_DP]
            real(DP), dimension(2), parameter :: AO = [ &
               0.404858299595142_DP, 2.0_DP]
            real(DP), dimension(2), parameter :: BO = [ &
               -3.94_DP, -1.0_DP]
            real(DP), dimension(10,4), parameter :: A1 = reshape([ &
               -0.99259839053989929_DP, 0.449187477909109_DP, 0.075714686288260766_DP, &
               -0.020452590896203708_DP, -0.58210516295726789_DP, -0.013375250174277573_DP, &
               -0.48230946052460555_DP, 0.16155327325554553_DP, 0.10059744565500377_DP, &
               0.13487202760093472_DP, -0.54850611624671042_DP, -1.734400064893842_DP, &
               0.12915537201987323_DP, 0.51316347585462074_DP, -1.8203395764481449_DP, &
               -1.3335444899051745_DP, -1.3867410094961816_DP, -0.052339441637571961_DP, &
               0.036215339838831268_DP, 1.207085191429994_DP, -0.74716820627104474_DP, &
               1.2785409210221961_DP, 1.2652684857190708_DP, 2.3907390150920693_DP, &
               -0.027941098981490296_DP, 1.1616118117854528_DP, 1.1396670154660771_DP, &
               1.4257102657167255_DP, 0.87383172088677019_DP, 1.3677821392485054_DP, &
               -1.4700873121241802_DP, -0.31715783969951872_DP, 2.3291763959280321_DP, &
               -0.69301858150785567_DP, 0.927299850211842_DP, 1.6777369443192311_DP, &
               1.0506189979021969_DP, 3.18380459684492_DP, -2.329702148199758_DP, &
               -0.75080966510173219_DP], [10,4])
            real(DP), dimension(7,10), parameter :: A2 = reshape([ &
               -0.87990456358613534_DP, 0.335543031246743_DP, 0.3581652750145079_DP, &
               0.58460887529764316_DP, -0.45423132008533629_DP, 0.64895072596147585_DP, &
               -0.021596476946219717_DP, 0.22475402459940549_DP, -0.17485625690465434_DP, &
               -0.67256888021927785_DP, -0.11002848850414457_DP, 0.14385499031001098_DP, &
               0.013825160492508339_DP, 0.39563080034309944_DP, 2.1447041514117435_DP, &
               1.0671671005511982_DP, -0.68997027346305106_DP, -0.27342197218341729_DP, &
               1.1158837017809888_DP, 1.4084051655938017_DP, -0.61034530498228023_DP, &
               0.56030858631123337_DP, 2.0206686741989626_DP, 1.0360206955111424_DP, &
               -1.3364754692561343_DP, 0.91162901010430253_DP, 0.7376073950802593_DP, &
               0.67893901758448283_DP, 0.74389027973146282_DP, 0.048848059692643719_DP, &
               -0.626257013955689_DP, 0.84295465866421748_DP, -0.11000121156688385_DP, &
               0.61945691827036709_DP, 0.562156280988821_DP, 1.3382486343175444_DP, &
               -0.20922932495558832_DP, 0.38144254432319952_DP, -0.52674278682366749_DP, &
               0.2243971147692253_DP, 0.016630541015777888_DP, -0.24014117875728225_DP, &
               -1.0718243092718496_DP, 0.24617839735881439_DP, 0.24867754258386898_DP, &
               -0.81352902234736746_DP, 0.17254616035570938_DP, -0.020410456814524996_DP, &
               0.068276600591814229_DP, -0.72208026395591307_DP, 2.4518440419430951_DP, &
               -0.65330625662048869_DP, -0.58097734345701046_DP, 0.78955639574419723_DP, &
               -0.824353140870295_DP, -0.33162033495057408_DP, -2.8858350457936264_DP, &
               -1.7494915582502779_DP, -0.79025917768403275_DP, -0.18106778121125583_DP, &
               -1.7844260497243247_DP, -0.47059907849077875_DP, 0.1609032536893332_DP, &
               0.46928043044999546_DP, -0.60635394949707533_DP, -0.20210050646504393_DP, &
               -0.7942878116668044_DP, -0.48335886235441328_DP, 0.087153327942112557_DP, &
               0.74539974921278862_DP], [7,10])
            real(DP), dimension(2,7), parameter :: A3 = reshape([ &
               -0.34035179476411376_DP, 2.0954445444771603_DP, -0.29216640695761847_DP, &
               1.3584206111291943_DP, 0.030079636529542306_DP, 0.36228562742969384_DP, &
               -1.731732654101318e-5_DP, -0.60968713698202848_DP, 0.12300830290120388_DP, &
               -0.97034128143693188_DP, 0.31073727469560125_DP, -0.90262887636934974_DP, &
               1.2083519248324135_DP, 0.55989998922383477_DP], [2,7])
            real(DP), dimension(4) :: x
            real(DP), dimension(10) :: h1
            real(DP), dimension(7) :: h2
            real(DP), dimension(2) :: y

            ! Clamp the predictors to the range spanned by the training data
            x(1) = log10(Mtarg / MEARTH)
            x(2) = gamma
            x(3) = theta
            x(4) = vratio
            x(:) = max(BI(:), min(x(:), BI(:) + 2.0_DP / AI(:)))

            ! Map the inputs onto [-1, 1], apply two hidden layers with a symmetric sigmoid transfer function, then map the 
            ! outputs back to physical units
            x(:) = (x(:) - BI(:)) * AI(:) - 1.0_DP
            h1(:) = tanh(matmul(A1, x) + B1)
            h2(:) = tanh(matmul(A2, h1) + B2)
            y(:) = matmul(A3, h2)
            xi(:) = (y(:) + B4(:)) / AO(:) + BO(:)

            ! Mass conservation (see collresolve_resolve_c2019)
            if (xi(1) > 1.0_DP) then
               xi(1) = 1.0_DP
               xi(2) = -1.0_DP
            else if (xi(1) + xi(2) > 0.0_DP) then
               xi(2) = -xi(1)
            end if
            xi(2) = max(xi(2), -1.0_DP)

            return
         end function calc_accretion_efficiency_E20

         function calc_b(proj_pos, proj_vel, targ_pos, targ_vel) result(sintheta)
            !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
            !!
            !! Calculates the impact factor b = sin(theta), where theta is the angle between the relative velocity
            !! and distance vectors of the target and projectile bodies. See Fig. 2 of Leinhardt and Stewart (2012)
            !! 
            implicit none
            ! Arguments
            real(DP), dimension(:), intent(in) :: proj_pos, proj_vel, targ_pos, targ_vel
            ! Result
            real(DP)             :: sintheta
            ! Internals
            real(DP), dimension(NDIM)     :: imp_vel, distance, x_cross_v      

            imp_vel(:) = proj_vel(:) - targ_vel(:)
            distance(:) = proj_pos(:) - targ_pos(:)
            x_cross_v(:) = distance(:) .cross. imp_vel(:) 
            sintheta = norm2(x_cross_v(:)) / norm2(distance(:)) / norm2(imp_vel(:))
            return 
         end function calc_b


         function calc_c_star(Rc1) result(c_star)
            !! author: David A. Minton
            !!
            !! Calculates c_star as a function of impact equivalent radius. It interpolates between 5 for ~1 km sized bodies to
            !! 1.8 for ~10000 km sized bodies. See LS12 Fig. 4 for details.
            !! 
            implicit none
            ! Arguments
            real(DP), intent(in) :: Rc1
            ! Result
            real(DP)             :: c_star
            ! Internals
            real(DP), parameter  :: loR   = 1.0e3_DP ! Lower bound of interpolation size (m)
            real(DP), parameter  :: hiR   = 1.0e7_DP ! Upper bound of interpolation size (m)
            real(DP), parameter  :: loval = 5.0_DP   ! Value of C* at lower bound
            real(DP), parameter  :: hival = 1.9_DP   ! Value of C* at upper bound

            if (Rc1 < loR) then
               c_star = loval
            else if (Rc1 < hiR) then
               c_star = loval + (hival - loval) * log(Rc1 / loR) / log(hiR /loR)
            else
               c_star = hival
            end if
            return
         end function calc_c_star 

   end subroutine collision_regime_LS12_SI

end submodule s_collision_regime