! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(fraggle) s_fraggle_generate
   use swiftest
   use symba

contains

   module subroutine fraggle_generate(self, nbody_system, param, t)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Create the fragments resulting from a non-catastrophic disruption collision
      !!
      implicit none
      ! Arguments
      class(collision_fraggle), intent(inout) :: self
         !! Fraggle collisional system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! Time of collision
      ! Internals
      integer(I4B)          :: i, ibiggest
      character(len=STRMAX) :: message
      logical               :: lfailure
      class(swiftest_nbody_system), pointer :: sys
      class(swiftest_pl), pointer :: pl

      call swiftest_parts(nbody_system, sys=sys, pl=pl)
      select type(param)
      class is (swiftest_parameters)
         associate(nbody_system => sys, impactors => self%impactors, status => self%status, maxid => sys%maxid)
            ! Set the coordinate system of the impactors
            call impactors%set_coordinate_system()
            select case (impactors%regime)
            case (COLLRESOLVE_REGIME_HIT_AND_RUN)
               call self%hitandrun(nbody_system, param, t)
               return
            case (COLLRESOLVE_REGIME_MERGE, COLLRESOLVE_REGIME_GRAZE_AND_MERGE)
               call self%merge(nbody_system, param, t) ! Use the default collision model, which is merge
               return
            case(COLLRESOLVE_REGIME_DISRUPTION)
               message = "Disruption between"
            case(COLLRESOLVE_REGIME_SUPERCATASTROPHIC)
               message = "Supercatastrophic disruption between"
            case default
               write(*,*) "Error in swiftest_collision, unrecognized collision regime"
               call base_util_exit(FAILURE, param%display_unit)
            end select
            call collision_io_collider_message(pl, impactors%id, message)
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, trim(adjustl(message)))
            if ((impactors%regime == COLLRESOLVE_REGIME_DISRUPTION) .and. (param%bounce_mass_ratio > 0.0_DP)) then
               if (minval(impactors%mass(1:2)) < param%bounce_mass_ratio * maxval(impactors%mass(1:2))) then
                  ! A cratering-scale impact: keep all of the mass in the two bodies rather than resolving the ejecta
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                    "The mass ratio is below BOUNCE_MASS_RATIO. Bouncing the bodies instead.")
                  call collision_generate_bounce_pair(self, nbody_system, param, impactors%Qloss)
                  return
               end if
            end if
            call self%set_mass_dist(param)
            if (self%fragments%nbody < iMrem) then
               call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                    "The debris would be smaller than the minimum fragment mass. Bouncing the bodies instead.")
               ! Remove the energy the collision would have lost, as far as a bounce can
               call collision_generate_bounce_pair(self, nbody_system, param, impactors%Qloss)
               return
            end if
            call self%disrupt(nbody_system, param, t, lfailure)
            if (lfailure) then
               call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                          "Fraggle failed to find a solution to match energy constraint. Treating this as a merge.")
               call self%merge(nbody_system, param, t) ! Use the default collision model, which is merge
               return
            end if

            ! Match the energy lost to the change in the energy of the whole system
            call fraggle_util_refine_energy(self, nbody_system, param, istart=1)

            associate (fragments => self%fragments)
               nfrag = fragments%nbody
               select case(impactors%regime)
               case(COLLRESOLVE_REGIME_DISRUPTION)
                  status = DISRUPTED
                  ibiggest = impactors%id(maxloc(pl%Gmass(impactors%id(:)), dim=1))
                  fragments%id(1) = pl%id(ibiggest)
                  fragments%id(2:nfrag) = [(i, i = maxid + 1, maxid + nfrag - 1)]
                  maxid = fragments%id(nfrag)
               case(COLLRESOLVE_REGIME_SUPERCATASTROPHIC)
                  status = SUPERCATASTROPHIC
                  fragments%id(1:nfrag) = [(i, i = maxid + 1, maxid + nfrag)]
                  maxid = fragments%id(nfrag)
               end select

               call collision_resolve_mergeaddsub(nbody_system, param, t, status)

            end associate
         end associate
      end select
      return
   end subroutine fraggle_generate


   module subroutine fraggle_generate_disrupt(self, nbody_system, param, t, lfailure)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Generates a nbody_system of fragments in barycentric coordinates that conserves energy and momentum.
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(collision_fraggle), intent(inout) :: self
         !! Fraggle system object the outputs will be the fragmentation
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! Time of collision
      logical,                  intent(out)   :: lfailure
         !! Answers the question: Should this have been a merger instead?
       ! Internals
      logical                              :: lk_plpl
      logical, dimension(size(IEEE_ALL))   :: fpe_halting_modes, fpe_quiet_modes
      real(DP)                             :: dE
      real(DP), dimension(NDIM)            :: dL
      character(len=STRMAX)                :: message
      integer(I4B)                         :: nfrag_start
      class(swiftest_nbody_system), pointer :: sys

      ! The minimization and linear solvers can sometimes lead to floating point exceptions. Rather than halting the code entirely
      ! if this occurs, we can simply fail the attempt and try again. So we need to turn off any floating point exception halting
      ! modes temporarily
      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)  ! Save the current halting modes so we can turn them off temporarily
      fpe_quiet_modes(:) = .false.
      call ieee_set_halting_mode(IEEE_ALL, fpe_quiet_modes)

      call swiftest_parts(nbody_system, sys=sys)
      select type(param)
      class is (swiftest_parameters)
      associate(nbody_system => sys, impactors => self%impactors, pl => sys%pl)

         nfrag_start = self%fragments%nbody
         write(message, *) nfrag_start
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Fraggle generating " // trim(adjustl(message)) // " fragments.")

         if (param%lflatten_interactions) then
            lk_plpl = allocated(pl%k_plpl)
            if (lk_plpl) deallocate(pl%k_plpl)
         else
            lk_plpl = .false.
         end if
         call ieee_set_flag(ieee_all, .false.) ! Set all fpe flags to quiet

         call self%set_natural_scale()
         lfailure = .false.
         call self%get_energy_and_momentum(nbody_system, param, phase="before")
         if (impactors%regime == COLLRESOLVE_REGIME_HIT_AND_RUN) then
            call fraggle_generate_hitandrun_arm(self, nbody_system, param, lfailure)
         else
            call fraggle_generate_pos_vec(self, nbody_system, param, lfailure)
            if (.not.lfailure) then
               call fraggle_generate_rot_vec(self, nbody_system, param)
               call fraggle_generate_vel_vec(self, nbody_system, param, lfailure)
            end if
         end if

         if (.not.lfailure) then
            if (self%fragments%nbody /= nfrag_start) then
               write(message, *) self%fragments%nbody
               call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Fraggle found a solution with " // trim(adjustl(message)) &
                                                                // " fragments" )
            end if
            call self%get_energy_and_momentum(nbody_system, param, phase="after")

            dL = self%L_total(:, 2)- self%L_total(:, 1)
            dE = self%te(2) - self%te(1)

            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "All quantities in collision system natural units")
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                             "*   Conversion factors (collision system units / nbody system units):")
            write(message, *) "*       Mass: ", self%mscale
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "*   Distance: ", self%dscale
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "*       Time: ", self%tscale
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "*   Velocity: ", self%vscale
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "*     Energy: ", self%Escale
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "*   Momentum: ", self%Lscale
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)

            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Energy constraint")
            write(message, *) "Expected: Qloss = ", -impactors%Qloss
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "Actual  :    dE = ", dE
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
            write(message, *) "Actual  :    dL = ", dL
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)

         end if
         call self%set_original_scale()
         ! Re-compute the rotation limit from scratch so it doesn't drift due to floating point errors every time we convert
         self%max_rot = real(MAX_ROT_SI * param%TU2S, DP)

         ! Restore the big array
         if (lk_plpl) call pl%flatten(param)
      end associate
      end select
      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)  ! Restore the original halting modes

      return
   end subroutine fraggle_generate_disrupt


   module subroutine fraggle_generate_hitandrun(self, nbody_system, param, t)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Create the fragments resulting from a non-catastrophic hit-and-run collision
      implicit none
      ! Arguments
      class(collision_fraggle), intent(inout) :: self
         !! Collision system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! Time of collision
      ! Result
      integer(I4B)                            :: status
         !! Status flag assigned to this outcome
      ! Internals
      integer(I4B)                            :: i, ibiggest, irunner, jtarg, jproj
      logical                                 :: lpure
      character(len=STRMAX) :: message
      class(swiftest_nbody_system), pointer :: sys
      class(swiftest_pl), pointer :: pl

      call swiftest_parts(nbody_system, sys=sys, pl=pl)
      select type(param)
      class is (swiftest_parameters)
         associate(nbody_system => sys, impactors => self%impactors, maxid => sys%maxid)
            call collision_io_collider_message(nbody_system%pl, impactors%id, message)
            if (impactors%mass(1) > impactors%mass(2)) then
               jtarg = 1
               jproj = 2
            else
               jtarg = 2
               jproj = 1
            end if

            ! The Fraggle disruption model (and its extended types allow for non-pure hit and run.
            if (impactors%mass_dist(2) > 0.9_DP * impactors%mass(jproj)) then ! Pure hit and run, so we'll just keep the two bodies
                                                                              ! untouched
               call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Pure hit and run. No new fragments generated.")
               call self%collision_basic%hitandrun(nbody_system, param, t)
               return
            end if
            call self%set_mass_dist(param)
            message = "Hit and run between"
            call collision_io_collider_message(nbody_system%pl, impactors%id, message)
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, trim(adjustl(message)))
            if (self%fragments%nbody > 2) then ! Hit and run with disruption
               call self%disrupt(nbody_system, param, t, lpure)
            else
               lpure = .true.
            end if
            if (lpure) then ! Disruption failed to find a solution. Convert to pure hit and run
               call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Pure hit and run. No new fragments generated.")
               call self%collision_basic%hitandrun(nbody_system, param, t)
               return
            end if

            ! Match the energy lost to the change in the energy of the whole system. The target is left as it was.
            call fraggle_util_refine_energy(self, nbody_system, param, istart=2)

            nfrag = self%fragments%nbody

            write(message, *) nfrag
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Generating " // trim(adjustl(message)) // " fragments")

            ibiggest = impactors%id(maxloc(pl%Gmass(impactors%id(:)), dim=1))
            irunner  = impactors%id(maxloc(pl%Gmass(impactors%id(:)), dim=1, mask=(impactors%id(:) /= ibiggest)))
            self%fragments%id(1) = pl%id(ibiggest)
            self%fragments%id(2) = pl%id(irunner)
            if (nfrag > 2) then
               self%fragments%id(3:nfrag) = [(i, i = maxid + 1, maxid + nfrag - 2)]
               maxid = self%fragments%id(nfrag)
            end if
            status = HIT_AND_RUN_DISRUPT
            call collision_resolve_mergeaddsub(nbody_system, param, t, status)
         end associate
      end select

      return
   end subroutine fraggle_generate_hitandrun


   module subroutine fraggle_generate_merge(self, nbody_system, param, t)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Merge massive bodies in any collisional system. If the rotation is too high, switch to hit and run.
      !!
      !! Adapted from David E. Kaufmann's Swifter routines symba_merge_pl.f90 and symba_discard_merge_pl.f90
      !!
      !! Adapted from Hal Levison's Swift routines symba5_merge.f and discard_mass_merge.f
      implicit none
      class(collision_fraggle), intent(inout) :: self
         !! Fraggle system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! The time of the collision

      ! Internals
      integer(I4B)                              :: i
      real(DP), dimension(NDIM)                 :: L_rot_new, Ip, rot
      real(DP)                                  :: rotmag, mass, volume, radius

      associate(impactors => self%impactors)
         mass = sum(impactors%mass(:))
         volume = 4._DP / 3._DP * PI * sum(impactors%radius(:)**3)
         radius = (3._DP * volume / (4._DP * PI))**(THIRD)
         do i = 1, NDIM
            Ip(i) = sum(impactors%mass(:) * impactors%Ip(i, :))
            L_rot_new(i) = sum(impactors%L_orbit(i, :) + impactors%L_rot(i, :))
         end do
         Ip(:) = Ip(:) / mass
         rot(:) = L_rot_new(:) / (Ip(3) * mass * radius**2) * RAD2DEG ! max_rot is in degrees per unit time
         rotmag = .mag.rot(:)
         if (rotmag < self%max_rot) then
            call self%collision_basic%merge(nbody_system, param, t)
         else
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                             "Merger would break the rotation barrier. Converting to pure hit and run" )
            impactors%mass_dist(1:2) = impactors%mass(1:2)
            call self%hitandrun(nbody_system, param, t)
         end if

      end associate
      return
   end subroutine fraggle_generate_merge


   subroutine fraggle_generate_hitandrun_arm(collider, nbody_system, param, lfailure)
      !! author: David A. Minton
      !!
      !! Places the fragments of a hit and run with disruption, and sets their velocities and spins, in the collision frame and
      !! system of units. In SPH simulations of hit and runs (Asphaug et al. 2006, Asphaug & Reufer 2014, Emsenhuber & Asphaug
      !! 2019), the target is barely touched, while the projectile goes on downrange, stretched into a tidal arm of debris
      !! that clumps along the runner's path. The arm stretches homologously: the clumps nearest the target move slowest, and
      !! some fall back, while those ahead of the runner move fastest.
      !!
      !! - The runner and the debris are strung along a thin arm that points along the projectile's velocity in the collision
      !!   frame, with the runner near the front. The arm starts at the projectile, and slides downrange along its own line as
      !!   far as needed to clear the target and the other bodies. Consecutive fragments are spaced so that they cannot overlap,
      !!   and small offsets across the arm keep it from being a perfect line. The offsets carry no net mass moment, either
      !!   about the arm's center of mass or along the arm.
      !! - The arm moves along its line with momentum p, and the target recoils with -p. On top of that, each fragment moves
      !!   along the arm at a speed proportional to its distance from the arm's center of mass, v_i = (p / M + g (s_i - s_cm)),
      !!   which leaves the momentum unchanged. The gradient g gives the fragments a spread in speed about the runner equal to
      !!   the projectile's escape speed, as debris that escapes the runner must have, or less if the energy available
      !!   cannot pay for it.
      !! - The momentum p is the one that makes the energy lost Qloss. It is less than the projectile's momentum p0, so the
      !!   orbital angular momentum falls short of the projectile's by (p0 - p) b0, where b0 is the projectile's lever arm
      !!   about the target. As in a grazing impact, the target and the runner take this up as spin. They exchange it through
      !!   equal and opposite tangential forces where they touch, whose lever arms are the radii of the target and the
      !!   projectile, so the runner takes the share of it that the projectile's radius is of the sum of the radii, and the
      !!   target the rest, each up to the spin limit (what the runner cannot take goes to the target). The runner, with the
      !!   smaller moment of inertia, is spun up much faster, as in SPH simulations. Any remainder moves the arm's line away
      !!   from the target, in the plane of the encounter, which lengthens its lever arm. Spinning up the bodies costs energy,
      !!   so if no solution is found that way, the line alone carries the remainder.
      !! - The target keeps its own spin angular momentum besides, and the projectile's fragments share its spin angular
      !!   momentum, spinning at a common rate. What the spin limits leave is removed as a small rigid rotation of the
      !!   fragments.
      !!
      !! The solution fails, and the hit and run becomes a pure one, if the arm cannot lose the energy Qloss even with no
      !! spread in speed and no spin-up of the target.
      !!
      !! References:
      !!    Asphaug, E., Agnor, C.B., Williams, Q., 2006. Hit-and-run planetary collisions. Nature 439, 155-160.
      !!       https://doi.org/10.1038/nature04311
      !!    Asphaug, E., Reufer, A., 2014. Mercury and other iron-rich planetary bodies as relics of inefficient accretion.
      !!       Nature Geoscience 7, 564-568. https://doi.org/10.1038/ngeo2189
      !!    Emsenhuber, A., Asphaug, E., 2019. Fate of the Runner in Hit-and-run Collisions. ApJ 875, 95.
      !!       https://doi.org/10.3847/1538-4357/ab0c1d
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: collider
         !! Fraggle collision system object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      logical,                      intent(out)   :: lfailure
         !! Did the generation fail?
      ! Internals
      real(DP), parameter :: rbuffer = 1.1_DP
         !! Body radii are inflated by this scale factor to prevent immediate secondary collisions
      real(DP), parameter :: ARM_WIDTH = 0.25_DP
         !! Largest offset across the arm, in units of the projectile's radius
      real(DP), parameter :: ARM_GAP = 0.25_DP
         !! Largest extra gap between consecutive fragments along the arm, in units of the sum of their buffered radii
      real(DP), parameter :: AHEAD_FRACTION = 0.25_DP
         !! Fraction of the debris fragments that lead the runner
      real(DP), parameter :: PTOL = 1e-14_DP
         !! Relative change in the momentum of the arm at which its solution has converged
      integer(I4B), parameter :: MAXITER = 50
         !! Most iterations between the momentum of the arm and the position of its line
      integer(I4B), parameter :: MAXTRY = 20
         !! Most halvings of the velocity gradient before it is set to zero
      integer(I4B) :: i, k, nfrag, npl, nahead, iter, try, mode
      integer(I4B), dimension(:), allocatable :: ind, order
      real(DP), dimension(:), allocatable :: key, s, ds
      real(DP), dimension(:,:), allocatable :: offset
      real(DP), dimension(NDIM) :: uhat, nhat, e1, e2, coef_a, coef_b, Lspin, rot_common, r21, rot1_keep, Lhat
      real(DP) :: mproj, smean, Sms, Smss, phi, rho, I1new, I2new, Itot, vesc_proj, p0, p, pnew, b0, lambda, g, Kfac, Eother
      real(DP) :: Etarget, g0, share_runner
      logical :: lsolved, lspinup
      character(len=STRMAX) :: message

      associate(fragments => collider%fragments, impactors => collider%impactors, pl => nbody_system%pl)
         lfailure = .false.
         nfrag = fragments%nbody
         npl = pl%nbody
         uhat(:) = impactors%bounce_unit(:)
         call fraggle_generate_perpendicular_basis(uhat, e1, e2)
         mproj = sum(fragments%mass(2:nfrag))

         ! The order of the fragments along the arm, from its rear to its front: the trailing debris, the runner, and the
         ! leading debris, with the debris in random order
         allocate(key(nfrag - 2), order(nfrag - 1))
         call random_number(key)
         call util_sort(key, ind)
         nahead = nint(AHEAD_FRACTION * (nfrag - 2))
         order(1:nfrag - 2 - nahead) = ind(1:nfrag - 2 - nahead) + 2
         order(nfrag - 1 - nahead) = 2
         order(nfrag - nahead:nfrag - 1) = ind(nfrag - 1 - nahead:nfrag - 2) + 2

         ! Positions along the arm, and random offsets across it within a disk
         allocate(s(nfrag), ds(nfrag), offset(NDIM, nfrag))
         s(:) = 0.0_DP
         offset(:, :) = 0.0_DP
         do k = 2, nfrag - 1
            call random_number(rho)
            s(order(k)) = s(order(k - 1)) + rbuffer * (fragments%radius(order(k - 1)) + fragments%radius(order(k))) &
                                             * (1.0_DP + ARM_GAP * rho)
         end do
         do i = 2, nfrag
            call random_number(phi)
            call random_number(rho)
            phi = TWOPI * phi
            rho = ARM_WIDTH * impactors%radius(2) * sqrt(rho)
            offset(:, i) = rho * (cos(phi) * e1(:) + sin(phi) * e2(:))
         end do

         ! Remove the mass-weighted mean and the linear trend along the arm from the offsets, so that sum m d = 0 and
         ! sum m (s - s_cm) d = 0. Then the arm's orbital angular momentum is that of a point at its line carrying its
         ! momentum, whatever the velocity gradient.
         smean = sum(fragments%mass(2:nfrag) * s(2:nfrag)) / mproj
         ds(2:nfrag) = s(2:nfrag) - smean
         Smss = sum(fragments%mass(2:nfrag) * ds(2:nfrag)**2)
         do k = 1, NDIM
            coef_a(k) = sum(fragments%mass(2:nfrag) * offset(k, 2:nfrag)) / mproj
            Sms = sum(fragments%mass(2:nfrag) * ds(2:nfrag) * offset(k, 2:nfrag))
            coef_b(k) = 0.0_DP
            if (Smss > 0.0_DP) coef_b(k) = Sms / Smss
         end do
         do i = 2, nfrag
            offset(:, i) = offset(:, i) - coef_a(:) - coef_b(:) * ds(i)
         end do

         ! Spins: the target keeps its spin angular momentum, and the projectile's fragments share its spin angular momentum at
         ! a common rate
         I1new = fragments%mass(1) * fragments%Ip(3, 1) * fragments%radius(1)**2
         rot1_keep(:) = impactors%rot(:, 1) * impactors%mass(1) * impactors%Ip(3, 1) * impactors%radius(1)**2 / I1new
         if (.mag.rot1_keep(:) > collider%max_rot) rot1_keep(:) = collider%max_rot * .unit.rot1_keep(:)
         fragments%rot(:, 1) = rot1_keep(:)
         Lspin(:) = impactors%mass(2) * impactors%Ip(3, 2) * impactors%radius(2)**2 * impactors%rot(:, 2)
         Itot = sum(fragments%mass(2:nfrag) * fragments%Ip(3, 2:nfrag) * fragments%radius(2:nfrag)**2)
         rot_common(:) = Lspin(:) / Itot
         if (.mag.rot_common(:) > collider%max_rot) rot_common(:) = collider%max_rot * .unit.rot_common(:)
         do i = 2, nfrag
            fragments%rot(:, i) = rot_common(:)
         end do
         fragments%rotmag(:) = .mag.fragments%rot(:,:)
         I2new = fragments%mass(2) * fragments%Ip(3, 2) * fragments%radius(2)**2
         share_runner = impactors%radius(2) / (impactors%radius(1) + impactors%radius(2))

         ! The lever arm of the projectile about the target, and the direction away from the target across the arm
         r21(:) = impactors%rc(:, 2) - impactors%rc(:, 1)
         nhat(:) = r21(:) - dot_product(r21(:), uhat(:)) * uhat(:)
         b0 = .mag.nhat(:)
         if (b0 > 0.0_DP) then
            nhat(:) = nhat(:) / b0
         else
            nhat(:) = e1(:)
         end if
         p0 = impactors%mass(2) * (.mag.impactors%vc(:, 2))
         Lhat(:) = nhat(:) .cross. uhat(:) ! Direction of the projectile's orbital angular momentum about the target
         Kfac = 1.0_DP / fragments%mass(1) + 1.0_DP / mproj
         Etarget = collider%te(1) - impactors%Qloss
         vesc_proj = sqrt(2 * impactors%Gmass(2) / impactors%radius(2))
         g0 = 0.0_DP
         if (Smss > 0.0_DP) g0 = vesc_proj / sqrt(Smss / mproj)

         ! Find the momentum of the arm that loses Qloss. The kinetic energy is p**2 Kfac / 2 + g**2 Smss / 2 plus the spins,
         ! and only the potential energy depends on where the arm's line is, so iterate between the two.
         lsolved = .false.
         modes: do mode = 1, 2
            lspinup = (mode == 1)
            g = g0
            do try = 1, MAXTRY + 1
               p = p0
               do iter = 1, MAXITER
                  call share_angular_momentum(p, lambda)
                  call place_arm(lambda)
                  call set_velocities(p, g)
                  call collider%get_energy_and_momentum(nbody_system, param, phase="after")
                  Eother = collider%te(2) - 0.5_DP * Kfac * p**2
                  if (Etarget <= Eother) exit
                  pnew = sqrt(2 * (Etarget - Eother) / Kfac)
                  if (abs(pnew - p) <= PTOL * p0) then
                     lsolved = .true.
                     p = pnew
                     exit modes
                  end if
                  p = pnew
               end do
               if (try == MAXTRY) then
                  g = 0.0_DP
               else
                  g = 0.5_DP * g
               end if
            end do
         end do modes
         if (.not. lsolved) then
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                             "Fraggle could not find a hit and run arm that loses the energy Qloss.")
            lfailure = .true.
            return
         end if
         call set_velocities(p, g)

         ! Remove what the spin limit and the last iteration left of the angular momentum
         call fraggle_util_remove_angular_momentum(collider, nbody_system, param, istart=2)
         do i = 1, nfrag
            fragments%vb(:, i) = fragments%vc(:, i) + impactors%vbcom(:)
         end do
         write(message, *) "Fraggle placed the hit and run fragments along an arm. p/p0 = ", p / p0, &
                           ", speed spread / projectile escape speed = ", g * sqrt(Smss / mproj) / vesc_proj, &
                           ", line offset / b0 = ", lambda / max(b0, tiny(1.0_DP))
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
      end associate

      return

   contains

      subroutine share_angular_momentum(p, lambda)
         !! author: David A. Minton
         !!
         !! Gives the runner and the target the spins that take up the orbital angular momentum the arm lacks with momentum p:
         !! the runner its share by the lever arms of the contact forces and the target the rest, each up to the spin limit.
         !! Returns the distance by which the arm's line must move away from the target to carry what is left.
         implicit none
         real(DP), intent(in)  :: p
            !! Momentum of the arm
         real(DP), intent(out) :: lambda
            !! Distance by which the arm's line is moved away from the target
         real(DP) :: dL, dLr, dLt

         dL = max((p0 - p) * b0, 0.0_DP)
         dLr = 0.0_DP
         dLt = 0.0_DP
         if (lspinup) then
            dLr = largest_spinup(rot_common, I2new, share_runner * dL)
            dLt = largest_spinup(rot1_keep, I1new, dL - dLr)
         end if
         associate(fragments => collider%fragments)
            fragments%rot(:, 1) = rot1_keep(:) + dLt / I1new * Lhat(:)
            fragments%rot(:, 2) = rot_common(:) + dLr / I2new * Lhat(:)
            fragments%rotmag(1:2) = .mag.fragments%rot(:, 1:2)
         end associate
         lambda = (p0 * b0 - dLr - dLt) / p - b0
      end subroutine share_angular_momentum

      function largest_spinup(rot0, inertia, dL) result(dLspin)
         !! author: David A. Minton
         !!
         !! The largest part of the angular momentum dL, along Lhat, that a body spinning at rot0 can take up without passing
         !! the spin limit
         implicit none
         real(DP), dimension(NDIM), intent(in) :: rot0
            !! Spin of the body before
         real(DP),                  intent(in) :: inertia
            !! Moment of inertia of the body
         real(DP),                  intent(in) :: dL
            !! Angular momentum to take up
         real(DP) :: dLspin
            !! The part of it the body takes up
         real(DP) :: lo, hi, mid
         integer(I4B) :: k

         if (.mag.(rot0(:) + dL / inertia * Lhat(:)) <= collider%max_rot) then
            dLspin = dL
            return
         end if
         lo = 0.0_DP
         hi = dL
         do k = 1, 60
            mid = 0.5_DP * (lo + hi)
            if (.mag.(rot0(:) + mid / inertia * Lhat(:)) <= collider%max_rot) then
               lo = mid
            else
               hi = mid
            end if
         end do
         dLspin = lo
      end function largest_spinup

      subroutine place_arm(lambda)
         !! author: David A. Minton
         !!
         !! Places the target and the arm, with the arm's line moved lambda away from the target, slid downrange to clear the
         !! other bodies, and the whole set shifted so that its center of mass is at the origin
         implicit none
         real(DP), intent(in) :: lambda
            !! Distance by which the arm's line is moved away from the target
         real(DP) :: shift
         integer(I4B) :: i, k

         associate(fragments => collider%fragments, impactors => collider%impactors, pl => nbody_system%pl)
            fragments%rc(:, 1) = impactors%rc(:, 1)
            shift = 0.0_DP
            do i = 2, nfrag
               fragments%rc(:, i) = impactors%rc(:, 2) + lambda * nhat(:) + s(i) * uhat(:) + offset(:, i)
               call clear_shift(fragments%rc(:, i) - fragments%rc(:, 1), &
                                rbuffer * (fragments%radius(1) + fragments%radius(i)), shift)
               do k = 1, npl
                  if (any(impactors%id(:) == k)) cycle
                  call clear_shift(fragments%rc(:, i) - (pl%rb(:, k) / collider%dscale - impactors%rbcom(:)), &
                                   rbuffer * (pl%radius(k) / collider%dscale + fragments%radius(i)), shift)
               end do
            end do
            do i = 2, nfrag
               fragments%rc(:, i) = fragments%rc(:, i) + shift * uhat(:)
            end do
            call collision_util_shift_vector_to_origin(fragments%mass, fragments%rc)
            call collider%set_coordinate_system()
            do i = 1, nfrag
               fragments%rb(:, i) = fragments%rc(:, i) + impactors%rbcom(:)
            end do
         end associate
      end subroutine place_arm

      subroutine set_velocities(p, g)
         !! author: David A. Minton
         !!
         !! Sets the target's recoil and the arm's motion along its line, with momentum p and velocity gradient g
         implicit none
         real(DP), intent(in) :: p
            !! Momentum of the arm
         real(DP), intent(in) :: g
            !! Velocity gradient along the arm
         integer(I4B) :: i

         associate(fragments => collider%fragments)
            fragments%vc(:, 1) = -p / fragments%mass(1) * uhat(:)
            do i = 2, nfrag
               fragments%vc(:, i) = (p / mproj + g * ds(i)) * uhat(:)
            end do
            fragments%vmag(:) = .mag.fragments%vc(:,:)
            call fragments%set_coordinate_system()
         end associate
      end subroutine set_velocities

      pure subroutine clear_shift(w, dmin, shift)
         !! author: David A. Minton
         !!
         !! Raises shift to the smallest shift along uhat past which a point at w from a body's center stays at least dmin away.
         !! A point at w clears the body for every shift past the larger root of |w + t uhat| = dmin.
         implicit none
         real(DP), dimension(NDIM), intent(in)    :: w
            !! Position of the point relative to the body's center
         real(DP),                  intent(in)    :: dmin
            !! Smallest allowed distance
         real(DP),                  intent(inout) :: shift
            !! Shift along uhat, raised if needed
         real(DP) :: wu, disc

         wu = dot_product(w, uhat)
         disc = wu**2 - dot_product(w, w) + dmin**2
         if (disc > 0.0_DP) shift = max(shift, -wu + sqrt(disc))
      end subroutine clear_shift

   end subroutine fraggle_generate_hitandrun_arm


   module subroutine fraggle_generate_pos_vec(collider, nbody_system, param, lfailure)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Initializes the position vectors of the fragments around the center of mass based on the collision style. (The fragments
      !! of a hit and run are placed by fraggle_generate_hitandrun_arm instead.)
      !! - Disruption: the largest remnant stays at the target, and the debris is placed in an ejecta cone with its apex at the
      !!   impact point and its axis along the target's surface normal there, opening away from the target. The target blocks
      !!   the other directions.
      !! - Supercatastrophic disruption: all of the fragments are placed in a thin disk through the center of mass whose axis is
      !!   the impact velocity, as seen in SPH simulations of catastrophic impacts.
      !! Bodies are checked for overlap and regenerated if they overlap.
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: collider
         !! Fraggle collision system object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      logical,                      intent(out)   :: lfailure
         !! Did the velocity computation fail?
      ! Internals
      real(DP)  :: dis, rdistance, rmag, cos_alpha, sin_alpha
      real(DP), dimension(NDIM, 2) :: fragment_cloud_center
      real(DP), dimension(NDIM) :: rwalk, e1, e2, dir
      real(DP), dimension(2) :: fragment_cloud_radius
      logical, dimension(collider%fragments%nbody) :: loverlap
      real(DP), dimension(collider%fragments%nbody) :: mass_rscale, phi, theta, u
      integer(I4B) :: i, j, loop, istart, nfrag, npl, ntp
      logical :: lsupercat
      integer(I4B), parameter :: MAXLOOP = 10000
      real(DP), parameter :: rbuffer = 1.1_DP ! Body radii are inflated by this scale factor to prevent secondary collisions
      real(DP), parameter :: pack_density = 0.5236_DP ! packing density of loose spheres
      real(DP), parameter :: DISK_ASPECT = 0.1_DP ! Ratio of the thickness of the supercatastrophic disk to its radius
      real(DP), parameter :: CONE_HALF_ANGLE = 45.0_DP * DEG2RAD ! Half opening angle of the ejecta cone of a disruption
      real(DP) :: min_overlap_distance ! Minimum distance between overlapping pairs of bodies that is used to adjust the
                                         ! fragment cloud radius

      associate(fragments => collider%fragments, impactors => collider%impactors, pl => nbody_system%pl, tp => nbody_system%tp)
         nfrag = collider%fragments%nbody
         npl = nbody_system%pl%nbody
         ntp = nbody_system%tp%nbody
         lsupercat = (impactors%regime == COLLRESOLVE_REGIME_SUPERCATASTROPHIC)

         ! We will treat the first two fragments of the list as special cases.
         ! Place the first two bodies at the centers of the two fragment clouds, but be sure they are sufficiently far apart to
         ! avoid overlap
         if (lsupercat) then
            rdistance = 0.5_DP * sum(impactors%radius(:))
            istart = 1 ! All of the fragments go in the disk
            call fraggle_generate_perpendicular_basis(impactors%v_unit(:), e1, e2)
         else
            rdistance = impactors%radius(2)
            istart = 3
            call fraggle_generate_perpendicular_basis(impactors%y_unit(:), e1, e2)
         end if

         if (istart > 1) mass_rscale(1:istart - 1) = 1.0_DP
         ! Give the fragment positions a random value that is scaled with fragment mass so that the more massive bodies tend to be
         ! closer to the impact point. Later, velocities will be scaled such that the farther away a fragment is placed from the
         ! impact point, the higher will its velocity be.
         call random_number(mass_rscale(istart:nfrag))
         mass_rscale(istart:nfrag) = (mass_rscale(istart:nfrag) + 1.0_DP) / 2
         ! The power of 0.125 in the scaling below is arbitrary. It just gives the velocity a small mass dependence
         mass_rscale(istart:nfrag) = mass_rscale(istart:nfrag) * (sum(fragments%mass(istart:nfrag)) &
                                                                    / fragments%mass(istart:nfrag))**(0.125_DP)
         mass_rscale(istart:nfrag) = mass_rscale(istart:nfrag) / minval(mass_rscale(istart:nfrag))

         loverlap(:) = .true.
         do loop = 1, MAXLOOP
            if (.not.any(loverlap(:))) exit
            ! Keep the first and second bodies at approximately their original location, but so as not to be overlapping
            fragment_cloud_center(:, 1) = impactors%rcimp(:) - rbuffer * max(fragments%radius(1), &
                                                                            impactors%radius(1)) * impactors%y_unit(:)
            fragment_cloud_center(:, 2) = impactors%rcimp(:) + rbuffer * max(fragments%radius(2), &
                                                                            impactors%radius(2)) * impactors%y_unit(:)
            fragment_cloud_radius(:) = rdistance / pack_density
            fragments%rc(:, 1:2) = fragment_cloud_center(:, 1:2)

            do i = 1, nfrag
               if (loverlap(i)) then
                  call random_number(phi(i))
                  call random_number(theta(i))
                  call random_number(u(i))
                  phi(i) = TWOPI * phi(i)
                  theta(i) = PI * theta(i)
               end if
            end do

            ! Compute random angles and radial distance for fragment positioning
            do i = istart, nfrag
               if (.not.loverlap(i)) cycle
               j = fragments%origin_body(i)

               rmag = fragment_cloud_radius(j) * mass_rscale(i) * u(i)**(THIRD)

               if (lsupercat) then
                  ! A thin disk through the center of mass, normal to the impact velocity. The radius is uniform in area.
                  rmag = fragment_cloud_radius(1) * mass_rscale(i) * sqrt(u(i))
                  fragments%rc(:, i) = rmag * (cos(phi(i)) * e1(:) + sin(phi(i)) * e2(:)) &
                                    + DISK_ASPECT * rmag * cos(theta(i)) * impactors%v_unit(:)
               else
                  ! An ejecta cone with its apex at the impact point and its axis along the target's surface normal there. The
                  ! directions are uniform in solid angle within the cone. Every point of the cone is outside the target.
                  cos_alpha = 1.0_DP - (1.0_DP - cos(CONE_HALF_ANGLE)) * theta(i) / PI
                  sin_alpha = sqrt(max(1.0_DP - cos_alpha**2, 0.0_DP))
                  dir(:) = cos_alpha * impactors%y_unit(:) + sin_alpha * (cos(phi(i)) * e1(:) + sin(phi(i)) * e2(:))
                  fragments%rc(:, i) = impactors%rcimp(:) + (rbuffer * fragments%radius(i) + rmag) * dir(:)
               end if
            end do
            fragments%rmag(:) = .mag.fragments%rc(:,:)

            ! Because body 1 and 2 are initialized near the original impactor positions, then if these bodies are still overlapping
            ! when the rest are not, we will randomly walk their position in space so as not to move them too far from their
            ! starting position
            if (all(.not.loverlap(istart:nfrag)) .and. any(loverlap(1:istart-1))) then
               do j = 1, MAXLOOP
                  do i = 1, istart - 1
                     if (loverlap(i)) then
                        dis = 0.1_DP * fragments%radius(i) * u(i)**(THIRD)
                        rwalk(1) = dis * sin(theta(i)) * cos(phi(i))
                        rwalk(2) = dis * sin(theta(i)) * sin(phi(i))
                        rwalk(3) = dis * cos(theta(i))
                        fragments%rc(:, i) = fragments%rc(:, i) + rwalk(:)
                     end if
                  end do
                  if (all(.not.loverlap(1:istart-1))) exit
               end do
            end if

            fragments%rmag(:) = .mag. fragments%rc(:,:)

            ! Check for any overlapping bodies. If there are any overlaps, we will increase the size of the fragment cloud for the
            ! next iteration, so that overlapping bodies are moved further apart. The reason the minimum overlapping distance is
            ! chosen for the adjustment rather than the maximum is so that the fragments can be placed as close together as allowed,
            ! rather than increasing the distance for all overlapping fragments in one go.
            min_overlap_distance = huge(1.0_DP)
            do j = nfrag, 1, -1
               if (.not.loverlap(j)) cycle
               loverlap(j) = .false.
               ! Check for overlaps between fragments
               do i = 1, nfrag
                  if (i == j) cycle
                  dis = .mag.(fragments%rc(:, j) - fragments%rc(:, i))
                  loverlap(j) = (dis <= rbuffer * (fragments%radius(i) + fragments%radius(j)))
                  if (loverlap(j)) then
                     min_overlap_distance = min(rbuffer * (fragments%radius(i) + fragments%radius(j)) - dis, min_overlap_distance)
                     exit
                  end if
               end do
               if (loverlap(j)) cycle
               ! Check for overlaps between fragments and all other massive bodies
               do i = 1, npl
                  if (any(impactors%id(:) == i)) cycle
                  dis = .mag. (fragments%rc(:, j) - (pl%rb(:, i) / collider%dscale - impactors%rbcom(:)))
                  loverlap(j) = (dis <= rbuffer * (pl%radius(i) / collider%dscale + fragments%radius(j)))
                  if (loverlap(j)) then
                     min_overlap_distance = min(rbuffer * (pl%radius(i) / collider%dscale + fragments%radius(j)) &
                                                                                          - dis, min_overlap_distance)
                     exit
                  end if
               end do
            end do
            rdistance = rdistance + min_overlap_distance
         end do

         lfailure = any(loverlap(:))

         call collision_util_shift_vector_to_origin(fragments%mass, fragments%rc)
         call collider%set_coordinate_system()

         do i = 1, nfrag
            fragments%rb(:, i) = fragments%rc(:, i) + impactors%rbcom(:)
         end do

      end associate

      return
   end subroutine fraggle_generate_pos_vec


   pure subroutine fraggle_generate_perpendicular_basis(n, e1, e2)
      !! author: David A. Minton
      !!
      !! Returns two unit vectors that are perpendicular to the unit vector n and to each other
      implicit none
      real(DP), dimension(NDIM), intent(in)  :: n !! Unit vector
      real(DP), dimension(NDIM), intent(out) :: e1, e2 !! Unit vectors perpendicular to n and to each other
      real(DP), dimension(NDIM) :: a

      if (abs(n(1)) < 0.9_DP) then
         a(:) = [1.0_DP, 0.0_DP, 0.0_DP]
      else
         a(:) = [0.0_DP, 1.0_DP, 0.0_DP]
      end if
      e1(:) = .unit. (a(:) - dot_product(a(:), n(:)) * n(:))
      e2(:) = n(:) .cross. e1(:)
      return
   end subroutine fraggle_generate_perpendicular_basis


   module subroutine fraggle_generate_rot_vec(collider, nbody_system, param)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Computes an initial "guess" for the rotation states of fragments based on angular momentum and energy constraints.
      !! These will be adjusted later when the final fragment velocities are computed in fraggle_generate_vel_vec
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: collider
         !! Fraggle collision system object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i
      real(DP), parameter :: FRAG_ROT_FAC = 0.1_DP ! Fraction of projectile rotation magnitude to add as random noise to fragment
                                                   ! rotation
      real(DP) :: mass_fac
      real(DP), dimension(NDIM) :: drot, dL
      integer(I4B), parameter :: MAXLOOP = 10

      associate(fragments => collider%fragments, impactors => collider%impactors)
         nfrag = collider%fragments%nbody

         ! Initialize fragment rotations and velocities to be pre-impact rotation for body 1, and randomized for bodies >1 and
         ! scaled to the original rotation.  This will get updated later when conserving angular momentum
         mass_fac = fragments%mass(1) / impactors%mass(1)

         ! Estimate the angular momentum transfer to the target from the impactor
         dL(:) = impactors%mass(2) * (impactors%rc(:, 2) - impactors%rc(:, 1)) .cross. (impactors%vc(:, 2) - impactors%vc(:, 1))

         ! Estimate the change in rotation (impulsive torque approximation)
         drot(:) = dL(:) / (fragments%mass(1) * fragments%radius(1)**2 * fragments%Ip(3, 1))

         ! Ensure the resulting rotation doesn't exceed the allowed maximum rotation
         do i = 1, MAXLOOP
            if (.mag.(fragments%rot(:, 1) + drot(:)) < collider%max_rot) exit
            if (i == MAXLOOP) drot(:) = 0.0_DP
            where(abs(drot(:)) > TINY(1.0_DP))
               drot(:) = drot(:) / 2
            elsewhere
               drot(:) = 0.0_DP
            endwhere
         end do

         ! Update rotation for body 1 based on impulse
         fragments%rot(:, 1) =impactors%rot(:, 1) + drot(:)

         call random_number(fragments%rot(:, 2:nfrag))
         do i = 2, nfrag
            mass_fac = fragments%mass(i) / impactors%mass(2)
            fragments%rot(:, i) = mass_fac**(5.0_DP/3.0_DP) * impactors%rot(:, 2) +  (2 * fragments%rot(:, i) - 1.0_DP) * &
                                 FRAG_ROT_FAC * (.mag.(impactors%rot(:, 2) - drot(:)))
         end do
         fragments%rotmag(:) = .mag.fragments%rot(:,:)

      end associate

      return
   end subroutine fraggle_generate_rot_vec


   module subroutine fraggle_generate_vel_vec(collider, nbody_system, param, lfailure)
      !! author:  David A. Minton
      !!
      !! Generates an initial velocity distribution for a disruption or a supercatastrophic disruption, starting from speeds
      !! between the escape velocity of the colliding pair and the impact speed. (The velocities of the fragments of a hit and
      !! run are set by fraggle_generate_hitandrun_arm instead.)
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: collider
         !! Fraggle collision system object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      logical,                      intent(out)   :: lfailure
         !! Did the velocity computation fail?
      ! Internals
      real(DP), parameter :: ENERGY_SUCCESS_METRIC = 1.0e-6_DP !! Relative error in the energy loss, |dE + Qloss| / Qloss, to accept
                                                               !! as a success (the solution must also lose energy)
      real(DP), parameter :: ENERGY_CONVERGENCE_TOL = 1e-3_DP !! Relative change in error before giving up on energy convergence
      real(DP)  :: MOMENTUM_SUCCESS_METRIC = 1e-6_DP !! Relative angular momentum error to accept as a success
                                                                !! (should be *much* stricter than energy)
      integer(I4B) :: i, j, loop, try, istart, nfrag, nsteps, nsteps_best, posloop
      logical :: lsupercat
      real(DP), dimension(NDIM) :: vimp_unit, rimp, vrot, L_residual, L_residual_unit, L_residual_best, dL, drot
      real(DP), dimension(NDIM) :: dL_metric
      real(DP) :: vimp, vmag, vesc, dE, E_residual, E_residual_best, E_residual_last, ke_avail, ke_remove, dE_best, fscale
      real(DP) :: dE_metric, mfrag, dE_conv, vumag, L_mag_factor
      integer(I4B), dimension(:), allocatable :: vsign
      real(DP), dimension(:), allocatable :: vscale
      real(DP), dimension(:), allocatable :: dLi_mag
      ! For the initial "guess" of fragment velocities, this is the minimum and maximum velocity relative to escape velocity that
      ! the fragments will have
      real(DP)                :: vmin_guess
      real(DP)                :: vmax_guess
      integer(I4B), parameter :: MAXLOOP = 50
      integer(I4B), parameter :: MAXTRY  = 50
      integer(I4B), parameter :: MAXANGMTM = 1000
      class(collision_fraggle), allocatable :: collider_local
      character(len=STRMAX) :: message

      associate(impactors => collider%impactors)
         nfrag = collider%fragments%nbody
         lsupercat = (impactors%regime == COLLRESOLVE_REGIME_SUPERCATASTROPHIC)

         allocate(collider_local, source=collider)
         istart = 1

         ! The minimum fragment velocity will be set by the escape velocity
         vimp = .mag. (impactors%vc(:, 2) - impactors%vc(:, 1))

         E_residual_best = huge(1.0_DP)
         L_residual_best(:) = 0.0_DP
         lfailure = .false.
         dE_metric = huge(1.0_DP)
         dE_best = huge(1.0_DP)
         nsteps_best = 0
         nsteps = 0
         outer: do try = 1, min(nfrag - istart - 1, MAXTRY)
            associate(fragments => collider_local%fragments)
               if (allocated(vsign)) deallocate(vsign); allocate(vsign(fragments%nbody))
               if (allocated(vscale)) deallocate(vscale); allocate(vscale(fragments%nbody))
               if (allocated(dLi_mag)) deallocate(dLi_mag); allocate(dLi_mag(fragments%nbody))

               vesc = sqrt(2 * sum(impactors%Gmass(:)) / sum(impactors%radius(:)))
               vmin_guess = 1.001_DP * vesc
               vmax_guess = vimp

               ! The fragments will be divided into two "clouds" based on identified origin body.
               ! These clouds will collectively travel like two impactors bouncing off of each other.
               where(fragments%origin_body(:) == 1)
                  vsign(:) = -1
               elsewhere
                  vsign(:) = 1
               end where

               ! Scale the magnitude of the velocity by the distance from the origin body.
               ! This will reduce the chances of fragments colliding with each other immediately, and is more physically correct
               do i = 1, fragments%nbody
                  j = fragments%origin_body(i)
                  rimp(:) = fragments%rc(:, i) - impactors%rc(:, j)
                  vscale(i) = .mag. rimp(:) / sum(impactors%radius(1:2))
               end do

               vscale(:) = vscale(:) / minval(vscale(:))
               fscale = log(vmax_guess - vmin_guess + 1.0_DP) / log(maxval(vscale(:)))
               vscale(:) = vscale(:)**fscale + vmin_guess - 1.0_DP

               ! Set the velocities of all fragments using all of the scale factors determined above
               do i = istart, fragments%nbody
                  j = fragments%origin_body(i)
                  vrot(1) = impactors%rot(2, j) * (fragments%rc(3, i) - impactors%rc(3, j)) &
                          - impactors%rot(3, j) * (fragments%rc(2, i) - impactors%rc(2, j))
                  vrot(2) = impactors%rot(3, j) * (fragments%rc(1, i) - impactors%rc(1, j)) &
                          - impactors%rot(1, j) * (fragments%rc(3, i) - impactors%rc(3, j))
                  vrot(3) = impactors%rot(1, j) * (fragments%rc(2, i) - impactors%rc(2, j)) &
                          - impactors%rot(2, j) * (fragments%rc(1, i) - impactors%rc(1, j))
                  vmag = vscale(i)
                  rimp(:) = fragments%rc(:, i) - impactors%rcimp(:)
                  if (lsupercat) then
                     ! The disk expands away from the center of mass
                     vimp_unit(:) = .unit. fragments%rc(:, i)
                  else if (i > 1) then
                     ! The debris moves out of the ejecta cone, away from the impact point
                     vimp_unit(:) = .unit. rimp(:)
                  else
                     ! The largest remnant of the target recoils from the impact
                     vumag = norm2(rimp(:) + vsign(i) * impactors%bounce_unit(:))
                     vimp_unit(:) = (rimp(:) + vsign(i) * impactors%bounce_unit(:)) / vumag
                  end if
                  fragments%vc(:, i) = vmag * vimp_unit(:) + vrot(:)
               end do
               fragments%vmag(:) = .mag. fragments%vc(:,:)

               ! Every time the collision-frame velocities are altered, we need to be sure to shift everything back to the
               ! center-of-mass frame
               call collision_util_shift_vector_to_origin(fragments%mass, fragments%vc)
               call fragments%set_coordinate_system()

               E_residual = huge(1.0_DP)
               inner: do loop = 1, MAXLOOP
                  nsteps = nsteps + 1
                  mfrag = sum(fragments%mass(istart:fragments%nbody))

                  ! Try to put residual angular momentum into the rotation, but if this would go past the rotation barrier, then put
                  ! it into velocity shear instead
                  call collider_local%get_energy_and_momentum(nbody_system, param, phase="after")
                  L_mag_factor = .mag.(collider_local%L_total(:, 1) + collider_local%L_total(:, 2))
                  L_residual(:) = (collider_local%L_total(:, 2) / L_mag_factor - collider_local%L_total(:, 1) / L_mag_factor)
                  L_residual_unit(:) = .unit. L_residual(:)
                  if (nsteps == 1) L_residual_best(:) = L_residual(:) * L_mag_factor

                  angmtm: do j = 1, MAXANGMTM
                     if (j == MAXANGMTM) exit inner

                     ! First try to put residual momentum into the velocity distribution of the fragments
                     do i = istart, fragments%nbody
                        ! Compute the current residual angular momentum and check if the metric has been met yet
                        call collider_local%get_energy_and_momentum(nbody_system, param, phase="after")
                        L_mag_factor = .mag.(collider_local%L_total(:, 1) + collider_local%L_total(:, 2))
                        L_residual(:) = (collider_local%L_total(:, 2) / L_mag_factor - collider_local%L_total(:, 1)/L_mag_factor)
                        dL_metric(:) = abs(L_residual(:)) / MOMENTUM_SUCCESS_METRIC
                        if (all(dL_metric(:) <= 1.0_DP)) exit angmtm

                        dL(:) = -L_residual(:) * L_mag_factor
                        call collision_util_velocity_torque(dL, fragments%mass(i), fragments%rc(:, i), fragments%vc(:, i))
                        call collision_util_shift_vector_to_origin(fragments%mass, fragments%vc)
                        fragments%vmag(:) = .mag.fragments%vc(:,:)

                        ! Now try to put residual momentum into the rotation of the fragments
                        call collider_local%get_energy_and_momentum(nbody_system, param, phase="after")
                        L_mag_factor = .mag.(collider_local%L_total(:, 1) + collider_local%L_total(:, 2))
                        L_residual(:) = (collider_local%L_total(:, 2) / L_mag_factor - collider_local%L_total(:, 1)/L_mag_factor)
                        dL_metric(:) = abs(L_residual(:)) / MOMENTUM_SUCCESS_METRIC
                        if (all(dL_metric(:) <= 1.0_DP)) exit angmtm

                        if (i == istart) then
                           dL(:) = -L_residual(:) * L_mag_factor
                        else
                           dL(:) = -L_residual(:) * L_mag_factor * fragments%mass(i) / sum(fragments%mass(istart+1:fragments%nbody))
                        end if
                        drot(:) = dL(:) / (fragments%mass(i) * fragments%Ip(3, i) * fragments%radius(i)**2)

                        ! Ensure rotation adjustment doesn't exceed allowed limit
                        if (.mag.(fragments%rot(:, i) + drot(:)) <= collider%max_rot) then
                           fragments%rot(:, i) = fragments%rot(:, i) + drot(:)
                        else if (i > istart) then
                           fragments%rotmag(i) = 0.5_DP * collider%max_rot
                           fragments%rot(:, i) = fragments%rotmag(i) * .unit. fragments%rot(:, i)
                        end if

                        fragments%rotmag(i) = .mag.fragments%rot(:, i)
                     end do
                  end do angmtm

                  call collision_util_shift_vector_to_origin(fragments%mass, fragments%vc)
                  call fragments%set_coordinate_system()
                  call collider_local%get_energy_and_momentum(nbody_system, param, phase="after")

                  dE = collider_local%te(2) - collider_local%te(1)
                  E_residual_last = E_residual
                  E_residual = dE + impactors%Qloss

                  L_mag_factor = .mag.(collider_local%L_total(:, 1) + collider_local%L_total(:, 2))
                  L_residual(:) = (collider_local%L_total(:, 2) / L_mag_factor - collider_local%L_total(:, 1) / L_mag_factor)
                  dL_metric(:) = abs(L_residual(:)) / MOMENTUM_SUCCESS_METRIC
                  dE_conv = abs(E_residual - E_residual_last) / abs(E_residual_last)

                  ! Check if we've converged on our constraints
                  if (all(dL_metric(:) <= 1.0_DP)) then
                     if ((abs(E_residual) < abs(E_residual_best)) .or. ((dE < 0.0_DP) .and. (dE_best >= 0.0_DP))) then
                        ! This is our best case so far. Save it for posterity
                        E_residual_best = E_residual
                        L_residual_best(:) = L_residual(:) * L_mag_factor
                        dE_best = dE
                        nsteps_best = nsteps

                        if (allocated(collider%fragments)) deallocate(collider%fragments)
                        allocate(collider%fragments, source=fragments)
                        dE_metric = abs(E_residual) / impactors%Qloss
                     end if
                     if ((dE_best < 0.0_DP) .and. (dE_metric <= ENERGY_SUCCESS_METRIC)) exit outer
                     if (dE_conv < ENERGY_CONVERGENCE_TOL) exit inner
                  end if

                  ! Remove a constant amount of velocity from the bodies so we don't shift the center of mass and screw up the
                  ! momentum
                  ke_avail = 0.0_DP
                  do i = fragments%nbody, 1, -1
                     ke_avail = ke_avail + 0.5_DP * fragments%mass(i) * max(fragments%vmag(i) - vesc / try, 0.0_DP)**2
                  end do

                  ke_remove = min(E_residual, ke_avail)
                  fscale = sqrt((max(fragments%ke_orbit_tot - ke_remove, 0.0_DP))/fragments%ke_orbit_tot)
                  fragments%vc(:,:) = fscale * fragments%vc(:,:)
                  fragments%vmag(:) = .mag.fragments%vc(:,:)
                  fragments%rc(:,:) = 1.0_DP / fscale * fragments%rc(:,:)
                  fragments%rmag(:) = .mag.fragments%rc(:,:)
                  ! Keep the barycentric positions in step with the collision frame, as the potential energy is computed from them
                  do i = 1, fragments%nbody
                     fragments%rb(:, i) = fragments%rc(:, i) + impactors%rbcom(:)
                  end do

                  ! Update the unit vectors and magnitudes for the fragments based on their new orbits and rotations
                  call collision_util_shift_vector_to_origin(fragments%mass, fragments%vc)
                  call fragments%set_coordinate_system()
               end do inner
            end associate

            do posloop = 1, MAXLOOP
               call collider_local%restructure(nbody_system, param, lfailure)
               if (.not.lfailure) exit
            end do
            if (lfailure) exit outer
         end do outer
         dE_metric = abs(E_residual_best) / impactors%Qloss
         lfailure = lfailure .or. (dE_best > 0.0_DP) .or. (dE_metric > ENERGY_SUCCESS_METRIC)

         write(message, *) nsteps
         if (lfailure) then
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Fraggle velocity calculation failed to converge after " &
                                                               // trim(adjustl(message)) // " steps. The best solution found had:")
         else
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Fraggle velocity calculation converged after " &
                                                              // trim(adjustl(message)) // " steps.")

            ! Remove the angular momentum the solver left, to within its tolerance, exactly
            call fraggle_util_remove_angular_momentum(collider, nbody_system, param, istart)
            nfrag = collider%fragments%nbody

            do i = 1, nfrag
               collider%fragments%rb(:, i) = collider%fragments%rc(:, i) + impactors%rbcom(:)
               collider%fragments%vb(:, i) = collider%fragments%vc(:, i) + impactors%vbcom(:)
            end do

         end if
         write(message, *) "dL/|L0|  = ", (L_residual_best(:))/.mag.collider_local%L_total(:, 1)
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
         write(message, *) "dE/Qloss = ", -dE_best / impactors%Qloss
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
         write(message, *) nsteps_best
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Best solution came after " // trim(adjustl(message)) // " steps.")

      end associate
      return
   end subroutine fraggle_generate_vel_vec


end submodule s_fraggle_generate
