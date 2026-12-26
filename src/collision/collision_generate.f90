
! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(collision) s_collision_generate
   use swiftest
contains

   module subroutine collision_generate_basic(self, nbody_system, param, t)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Merge massive bodies no matter the regime
      !!
      !! Adapted from David E. Kaufmann's Swifter routines symba_merge_pl.f90 and symba_discard_merge_pl.f90
      !!
      !! Adapted from Hal Levison's Swift routines symba5_merge.f and discard_mass_merge.f
      implicit none
      ! Arguments
      class(collision_basic),   intent(inout) :: self
         !! Merge fragment system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! The time of the collision

      call self%merge(nbody_system, param, t)

      return
   end subroutine collision_generate_basic


   module subroutine collision_generate_bounce(self, nbody_system, param, t)
      !! author: David A. Minton
      !!
      !! In this collision model, if the collision would result in a disruption, the bodies are instead "bounced" off
      !! of the center of mass. This is done as a reflection in the 2-body equivalent distance vector direction.
      implicit none
      ! Arguments
      class(collision_bounce),  intent(inout) :: self
         !! Bounce fragment system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! The time of the collision
      ! Internals
      class(swiftest_nbody_system), pointer :: sys

      call swiftest_parts(nbody_system, sys=sys)
      associate(impactors => sys%collider%impactors)
         select case (impactors%regime)
         case (COLLRESOLVE_REGIME_DISRUPTION, COLLRESOLVE_REGIME_SUPERCATASTROPHIC)

            call collision_generate_bounce_pair(self, nbody_system, param)

         case (COLLRESOLVE_REGIME_HIT_AND_RUN)
            call self%hitandrun(nbody_system, param, t)
         case (COLLRESOLVE_REGIME_MERGE, COLLRESOLVE_REGIME_GRAZE_AND_MERGE)
            call self%merge(nbody_system, param, t) ! Use the default collision model, which is merge
         case default
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "Error in swiftest_collision, unrecognized collision regime")
            call base_util_exit(FAILURE, unit=param%display_unit)
         end select
      end associate

      return
   end subroutine collision_generate_bounce


   module subroutine collision_generate_bounce_pair(self, nbody_system, param, Qloss)
      !! author: David A. Minton
      !!
      !! Bounce the impactors off of their center of mass. The component of each body's velocity relative to the center of mass
      !! along its position relative to the center of mass is reversed and multiplied by the coefficient of restitution, and
      !! the tangential component is kept. This conserves mass, momentum, and angular momentum, and removes the fraction
      !! 1 - e**2 of the kinetic energy of the approach along the line of centers. A pair is placed so that the bodies just touch.
      !! The coefficient of restitution e is the run's COEFFICIENT_OF_RESTITUTION, unless an energy loss Qloss is given, in which
      !! case e is chosen to remove that energy, as far as the approach along the line of centers allows.
      !! Used by the bounce collision model, and by Fraggle when the debris of a disruption is too small to be resolved into
      !! fragments.
      implicit none
      ! Arguments
      class(collision_basic),   intent(inout) :: self
         !! Collision system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP), optional,       intent(in)    :: Qloss
         !! Energy to remove in the bounce. If absent, the coefficient of restitution of the run is used.
      ! Internals
      integer(I4B) :: i, j, nimp
      logical, dimension(:), allocatable :: lmask
      real(DP), dimension(NDIM) :: r, v, rrel, vrel, rnorm
      real(DP), dimension(:,:), allocatable :: rb, vb
      real(DP), dimension(:), allocatable :: vn
      real(DP) :: e, ke_normal
      class(swiftest_cb), pointer :: cb
      class(swiftest_pl), pointer :: pl

      call swiftest_parts(nbody_system, cb=cb, pl=pl)
      associate(impactors => self%impactors)
         ! Get the center of mass of the impactors
         call impactors%set_coordinate_system()

         allocate(lmask, mold=pl%lmask)
         lmask(:) = .false.
         lmask(impactors%id(:)) = .true.

         ! Manually save the before/after snapshots because this case doesn't use the mergeaddsub procedure
         select type(before => self%before)
         class is (swiftest_nbody_system)
            allocate(before%pl, mold=pl)
            call pl%spill(before%pl, lmask, ldestructive=.false.)
         end select

         self%status = DISRUPTED
         nimp = size(impactors%id(:))
         allocate(rb(NDIM, nimp), vb(NDIM, nimp), vn(nimp))
         do i = 1, nimp
            j = impactors%id(i)
            if (nimp == 2) then
               ! Start from the consolidated positions, which have been moved apart along the relative velocity so that the
               ! bodies just touch. This keeps the center of mass and the angular momentum, and stops the pair from being
               ! detected as colliding again.
               rb(:, i) = impactors%rb(:, i)
               vb(:, i) = impactors%vb(:, i)
            else
               rb(:, i) = pl%rh(:, j) + cb%rb(:)
               vb(:, i) = pl%vb(:, j)
            end if
            ! Speed toward the center of mass along the line of centers. Only a body moving toward it bounces.
            vn(i) = min(dot_product(vb(:, i) - impactors%vbcom(:), .unit. (rb(:, i) - impactors%rbcom(:))), 0.0_DP)
         end do
         ke_normal = 0.5_DP * sum(pl%mass(impactors%id(:)) * vn(:)**2)

         if (present(Qloss)) then
            if (ke_normal > 0.0_DP) then
               e = sqrt(max(1.0_DP - Qloss / ke_normal, 0.0_DP))
            else
               e = 1.0_DP
            end if
         else
            e = param%restitution
         end if
         impactors%Qloss = (1.0_DP - e**2) * ke_normal

         do i = 1, nimp
            j = impactors%id(i)
            r(:) = rb(:, i)
            rrel(:) = r(:) - impactors%rbcom(:)
            vrel(:) = vb(:, i) - impactors%vbcom(:)
            rnorm(:) = .unit. rrel(:)
            v(:) = impactors%vbcom(:) + vrel(:) - (1.0_DP + e) * vn(i) * rnorm(:)
            if (nimp /= 2) r(:) = r(:) + 0.5_DP * pl%radius(j) * rnorm(:) ! Move the body away from the others
            ! SyMBA advances heliocentric positions and barycentric velocities within a step, so set every representation
            pl%rb(:, j) = r(:)
            pl%rh(:, j) = r(:) - cb%rb(:)
            pl%vb(:, j) = v(:)
            pl%vh(:, j) = v(:) - cb%vb(:)
            pl%status(j) = ACTIVE
            pl%ldiscard(j) = .false.
            pl%lcollision(j) = .false.
         end do

         select type(after => self%after)
         class is (swiftest_nbody_system)
            allocate(after%pl, mold=pl)
            call pl%spill(after%pl, lmask, ldestructive=.false.)
         end select
      end associate

      return
   end subroutine collision_generate_bounce_pair


   module subroutine collision_generate_hitandrun(self, nbody_system, param, t)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Resolve a hit and run that produces no fragments. The two bodies keep their masses and leave each other on the relative
      !! orbit predicted by the model of Cambioni et al. (2019), placed so that they just separate. The change in the angular
      !! momentum of the relative orbit goes into the spins of the two bodies. If there is no predicted orbit, the predicted
      !! orbit is bound, it would gain energy, or the spins would pass the spin limit, the bodies are left as they were.
      implicit none
      ! Arguments
      class(collision_basic),   intent(inout) :: self
         !! Collision system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters with SyMBA additions
      real(DP),                 intent(in)    :: t
         !! Time of collision
      ! Result
      integer(I4B)                            :: status
         !! Status flag assigned to this outcome
      ! Internals
      character(len=STRMAX) :: message
      logical, dimension(:), allocatable :: lmask
      logical :: lorbit
      class(swiftest_nbody_system), pointer :: sys
      class(swiftest_pl), pointer :: pl

      call swiftest_parts(nbody_system, sys=sys, pl=pl)
      associate(impactors => self%impactors)

         allocate(lmask, mold=pl%lmask)
         lmask(:) = .false.
         lmask(impactors%id(:)) = .true.

         message = "Hit and run between"
         call collision_io_collider_message(pl, impactors%id, message)
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, trim(adjustl(message)))

         ! Manually save the before/after snapshots because this case doesn't use the mergeaddsub procedure
         select type(before => self%before)
         class is (swiftest_nbody_system)
            allocate(before%pl, mold=pl)
            call pl%spill(before%pl, lmask, ldestructive=.false.)
         end select

         status = HIT_AND_RUN_PURE
         impactors%Qloss = 0.0_DP ! Unless the bodies leave on the predicted orbit, they are left as they were
         lorbit = .false.
         message = "more than two bodies are involved"
         if (size(impactors%id(:)) == 2) call collision_generate_hitandrun_orbit(self, sys, lorbit, message)
         if (lorbit) then
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                             "The bodies leave on the hit and run orbit of Cambioni et al. (2019).")
         else
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, "The bodies are left as they were: " // trim(message))
         end if
         pl%status(impactors%id(:)) = ACTIVE
         pl%ldiscard(impactors%id(:)) = .false.
         pl%lcollision(impactors%id(:)) = .false.

         select type(after => self%after)
         class is (swiftest_nbody_system)
            allocate(after%pl, mold=pl)
            call pl%spill(after%pl, lmask, ldestructive=.false.)
         end select

      end associate

      return
   end subroutine collision_generate_hitandrun


   subroutine collision_generate_hitandrun_orbit(collider, nbody_system, lorbit, reason)
      !! author: David A. Minton
      !!
      !! Put the two bodies of a hit and run on the relative orbit that the model of Cambioni et al. (2019) predicts. The
      !! orbit's specific energy (in units of half the square of the mutual escape speed) and impact parameter fix the
      !! hyperbola, and its pericenter is the incoming one turned by the predicted shift in the direction of motion, in the
      !! plane of the incoming orbit (as in collresolve_resolve_c2019). The bodies are placed on the outgoing branch where they
      !! just separate, keeping their center of mass and its velocity. The change in the angular momentum of the relative
      !! orbit goes into the spins of the two bodies. In a graze they exchange it through equal and opposite tangential forces
      !! where they touch, whose lever arms are their radii, so each takes the share of it that its radius is of the sum of
      !! the radii. The runner, with the smaller moment of inertia, is spun up much faster than the target, as in SPH
      !! simulations of hit and runs (Asphaug et al. 2006; Asphaug 2010; Emsenhuber & Asphaug 2019). A body that this would
      !! spin past the spin limit is spun up to it, and the rest goes to the other body. If that costs more energy than the
      !! orbit gives up, the angular momentum is shared as a common change in angular velocity, the split that costs the
      !! least energy. The energy lost is recorded in Qloss.
      !!
      !! References:
      !!    Asphaug, E., 2010. Similar-sized collisions and the diversity of planets. Chemie der Erde 70, 199-219.
      !!       https://doi.org/10.1016/j.chemer.2010.01.004
      !!    Asphaug, E., Agnor, C.B., Williams, Q., 2006. Hit-and-run planetary collisions. Nature 439, 155-160.
      !!       https://doi.org/10.1038/nature04311
      !!    Cambioni, S., Asphaug, E., Emsenhuber, A., Gabriel, T.S.J., Furfaro, R., Schwartz, S.R., 2019. Realistic On-the-fly
      !!       Outcomes of Planetary Collisions: Machine Learning Applied to Simulations of Giant Impacts. ApJ 875, 40.
      !!       https://doi.org/10.3847/1538-4357/ab0e8a
      !!    Emsenhuber, A., Asphaug, E., 2019. Fate of the Runner in Hit-and-run Collisions. ApJ 875, 95.
      !!       https://doi.org/10.3847/1538-4357/ab0c1d
      implicit none
      ! Arguments
      class(collision_basic),       intent(inout) :: collider
         !! Collision system object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      logical,                      intent(out)   :: lorbit
         !! True if the bodies were put on the predicted orbit
      character(len=*),             intent(inout) :: reason
         !! Why the bodies were not put on the predicted orbit
      ! Internals
      real(DP), parameter :: DREL = 1.01_DP
         !! Separation at which the bodies are placed, in units of the sum of their radii
      integer(I4B) :: k, isplit
      integer(I4B), dimension(2) :: j
      real(DP), dimension(2) :: mass, Gmass, radius, inertia
      real(DP), dimension(NDIM) :: rcom, vcom, dr, dv, h, h_unit, ecc, maj, q, rrel, vrel, dL, rcm_t, vcm_t
      real(DP), dimension(NDIM, 2) :: rb, vb, rot, domega
      real(DP) :: mtot, mu_red, GM, rsep, E_orb, b_orb, p, e_af, cf, sf, vscale, srot, crot, E_before, E_after, wmax
      logical :: lsplit

      lorbit = .false.
      associate(impactors => collider%impactors, pl => nbody_system%pl, cb => nbody_system%cb)
         E_orb = impactors%hr_orbit(1)
         b_orb = impactors%hr_orbit(2)
         reason = "the predicted orbit is bound"
         if ((E_orb <= 0.0_DP) .or. (b_orb <= 0.0_DP)) return

         ! The target is the more massive body
         j(:) = impactors%id(1:2)
         if (pl%mass(j(2)) > pl%mass(j(1))) j(:) = j([2, 1])
         mass(:) = pl%mass(j(:))
         Gmass(:) = pl%Gmass(j(:))
         radius(:) = pl%radius(j(:))
         inertia(:) = pl%Ip(3, j(:)) * mass(:) * radius(:)**2
         mtot = sum(mass(:))
         mu_red = mass(1) * mass(2) / mtot
         GM = sum(Gmass(:))
         rsep = sum(radius(:))
         do k = 1, 2
            rb(:, k) = pl%rh(:, j(k)) + cb%rb(:)
            vb(:, k) = pl%vb(:, j(k))
            rot(:, k) = pl%rot(:, j(k)) * DEG2RAD
         end do
         rcom(:) = (mass(1) * rb(:, 1) + mass(2) * rb(:, 2)) / mtot
         vcom(:) = (mass(1) * vb(:, 1) + mass(2) * vb(:, 2)) / mtot

         ! Incoming relative orbit of the projectile about the target
         dr(:) = rb(:, 2) - rb(:, 1)
         dv(:) = vb(:, 2) - vb(:, 1)
         h(:) = dr(:) .cross. dv(:)
         reason = "the incoming orbit is head on"
         if (.mag. h(:) <= 0.0_DP) return
         h_unit(:) = .unit. h(:)
         ecc(:) = (dv(:) .cross. h(:)) / GM - dr(:) / .mag. dr(:)
         if (.mag. ecc(:) <= 0.0_DP) return

         ! Turn the direction of the pericenter about the orbit normal by the predicted shift
         srot = sin(impactors%hr_orbit(3))
         crot = cos(impactors%hr_orbit(3))
         maj(:) = .unit. ecc(:)
         maj(:) = crot * maj(:) + srot * (h_unit(:) .cross. maj(:)) + (1.0_DP - crot) * dot_product(h_unit, maj) * h_unit(:)
         maj(:) = .unit. maj(:)
         q(:) = h_unit(:) .cross. maj(:)

         ! The outgoing hyperbola, in units of the sum of the radii: semi-latus rectum and eccentricity
         p = 2 * b_orb**2 * (1.0_DP + E_orb)
         e_af = sqrt(1.0_DP + 4 * b_orb**2 * E_orb * (1.0_DP + E_orb))

         ! Place the bodies where they just separate on the outgoing branch, or at the pericenter if it is farther out
         cf = min((p / DREL - 1.0_DP) / e_af, 1.0_DP)
         sf = sqrt(max(1.0_DP - cf**2, 0.0_DP))
         rrel(:) = (p / (1.0_DP + e_af * cf)) * rsep * (cf * maj(:) + sf * q(:))
         vscale = sqrt(GM / (rsep * p))
         vrel(:) = vscale * (-sf * maj(:) + (e_af + cf) * q(:))

         ! The change in the angular momentum of the relative orbit goes into the spins: first split by the lever arms of the
         ! contact forces, then, if that costs more energy than the orbit gives up, as a common change in angular velocity
         dL(:) = mu_red * ((dr(:) .cross. dv(:)) - (rrel(:) .cross. vrel(:)))
         wmax = collider%max_rot * DEG2RAD
         E_before = 0.5_DP * mu_red * dot_product(dv, dv) - Gmass(1) * mass(2) / .mag. dr(:) &
                  + 0.5_DP * sum(inertia(:) * [dot_product(rot(:, 1), rot(:, 1)), dot_product(rot(:, 2), rot(:, 2))])
         lsplit = .false.
         do isplit = 1, 2
            if (isplit == 1) then
               call split_by_lever_arms(domega)
            else
               domega(:, 1) = dL(:) / sum(inertia(:))
               domega(:, 2) = domega(:, 1)
            end if
            reason = "the spins would pass the spin limit"
            if (any([(.mag. (rot(:, k) + domega(:, k)) > wmax * (1.0_DP + 10 * epsilon(1.0_DP)), k = 1, 2)])) cycle
            E_after = 0.5_DP * mu_red * dot_product(vrel, vrel) - Gmass(1) * mass(2) / .mag. rrel(:) &
                    + 0.5_DP * sum(inertia(:) * [dot_product(rot(:, 1) + domega(:, 1), rot(:, 1) + domega(:, 1)), &
                                                 dot_product(rot(:, 2) + domega(:, 2), rot(:, 2) + domega(:, 2))])
            reason = "the predicted orbit would gain energy"
            if (E_after > E_before) cycle
            lsplit = .true.
            exit
         end do
         if (.not. lsplit) return

         do k = 1, 2
            if (k == 1) then
               rcm_t(:) = rcom(:) - mass(2) / mtot * rrel(:)
               vcm_t(:) = vcom(:) - mass(2) / mtot * vrel(:)
            else
               rcm_t(:) = rcom(:) + mass(1) / mtot * rrel(:)
               vcm_t(:) = vcom(:) + mass(1) / mtot * vrel(:)
            end if
            ! SyMBA advances heliocentric positions and barycentric velocities within a step, so set every representation
            pl%rb(:, j(k)) = rcm_t(:)
            pl%rh(:, j(k)) = rcm_t(:) - cb%rb(:)
            pl%vb(:, j(k)) = vcm_t(:)
            pl%vh(:, j(k)) = vcm_t(:) - cb%vb(:)
            pl%rot(:, j(k)) = (rot(:, k) + domega(:, k)) * RAD2DEG
         end do
         impactors%Qloss = E_before - E_after
         lorbit = .true.
      end associate

      return

   contains

      subroutine split_by_lever_arms(domega)
         !! author: David A. Minton
         !!
         !! Changes in angular velocity that give each body the share of dL that its radius is of the sum of the radii. A body
         !! that this would spin past the spin limit is spun up to it, and the rest of its share goes to the other body.
         implicit none
         real(DP), dimension(NDIM, 2), intent(out) :: domega
            !! Changes in the angular velocities of the two bodies
         integer(I4B) :: k, o
         real(DP) :: a_d, d2, a2, s
         real(DP), dimension(2) :: share

         share(:) = radius(:) / rsep
         do k = 1, 2
            o = 3 - k
            domega(:, k) = share(k) * dL(:) / inertia(k)
            if (.mag. (rot(:, k) + domega(:, k)) <= wmax) cycle
            ! The fraction s of the body's share that brings it to the spin limit: |rot + s domega| = wmax
            a_d = dot_product(rot(:, k), domega(:, k))
            d2 = dot_product(domega(:, k), domega(:, k))
            a2 = dot_product(rot(:, k), rot(:, k))
            if (a2 >= wmax**2) then
               s = 0.0_DP
            else
               s = (-a_d + sqrt(max(a_d**2 - d2 * (a2 - wmax**2), 0.0_DP))) / d2
               s = min(max(s, 0.0_DP), 1.0_DP)
            end if
            domega(:, k) = s * domega(:, k)
            share(o) = share(o) + (1.0_DP - s) * share(k)
            share(k) = s * share(k)
         end do
         ! The share of the first body may have grown after its change was set
         domega(:, 1) = share(1) * dL(:) / inertia(1)

         return
      end subroutine split_by_lever_arms

   end subroutine collision_generate_hitandrun_orbit



   module subroutine collision_generate_merge(self, nbody_system, param, t)
      !! author: Jennifer L.L. Pouplin, Carlisle A. Wishard, and David A. Minton
      !!
      !! Merge massive bodies in any collisional system.
      !!
      !! Adapted from David E. Kaufmann's Swifter routines symba_merge_pl.f90 and symba_discard_merge_pl.f90
      !!
      !! Adapted from Hal Levison's Swift routines symba5_merge.f and discard_mass_merge.f
      implicit none
      ! Arguments
      class(collision_basic),   intent(inout) :: self
         !! Merge fragment system object
      class(base_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(base_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                 intent(in)    :: t
         !! The time of the collision
      ! Internals
      integer(I4B)                              :: i, j, ibiggest
      integer(I8B)                              :: k
      real(DP), dimension(NDIM)                 :: L_rot_new
      real(DP)                                  :: volume, Imerge
      character(len=STRMAX) :: message

      class(swiftest_nbody_system), pointer :: sys
      class(swiftest_pl), pointer :: pl
      call swiftest_parts(nbody_system, sys=sys, pl=pl)
      associate(impactors => self%impactors)
         message = "Merging"
         call collision_io_collider_message(pl, impactors%id, message)
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)

         ! Get coordinate system
         call impactors%set_coordinate_system()

         ! Generate the merged body as a single fragment
         call self%setup_fragments(1)
         associate(fragments => self%fragments)

            ! The new body's metadata will be taken from the largest of the two impactor bodies, so we need
            ! its index in the main pl structure
            ibiggest = impactors%id(maxloc(pl%Gmass(impactors%id(:)), dim=1))
            fragments%id(1) = pl%id(ibiggest)
            if (allocated(fragments%info)) deallocate(fragments%info)
            allocate(fragments%info, source=pl%info(ibiggest:ibiggest))

            ! Compute the physical properties of the new body after the merge.
            volume = 4._DP / 3._DP * PI * sum(impactors%radius(:)**3)
            fragments%mass(1) = sum(impactors%mass(:))
            fragments%Gmass(1) =sum(impactors%Gmass(:))
            fragments%density(1) = fragments%mass(1) / volume
            fragments%radius(1) = (3._DP * volume / (4._DP * PI))**(THIRD)
            do i = 1, NDIM
               fragments%Ip(i, 1) = sum(impactors%mass(:) * impactors%Ip(i, :))
               L_rot_new(i) = sum(impactors%L_orbit(i, :) + impactors%L_rot(i, :))
            end do
            fragments%Ip(:, 1) = fragments%Ip(:, 1) / fragments%mass(1)
            ! The merger happens in the units of the run, where rotation rates are in degrees per unit time. A run without
            ! rotation (one converted from Swifter, say) has no moments of inertia, and its merged body gets no spin
            Imerge = fragments%Ip(3, 1) * fragments%mass(1) * fragments%radius(1)**2
            if (Imerge > 0.0_DP) then
               fragments%rot(:, 1) = L_rot_new(:) / Imerge * RAD2DEG
            else
               fragments%rot(:, 1) = 0.0_DP
            end if

            ! The fragment trajectory will be the barycentric trajectory
            fragments%rb(:, 1) = impactors%rbcom(:)
            fragments%vb(:, 1) = impactors%vbcom(:)
            fragments%rc(:, 1) = 0.0_DP
            fragments%vc(:, 1) = 0.0_DP

            ! The merged body sits at the center of mass of the impactors and its spin carries their angular momentum
            ! about it, so the merger conserves angular momentum without a correction

            ! Update any encounter lists that have the removed bodies in them so that they instead point to the new body
            do k = 1_I8B, sys%plpl_encounter%nenc
               do j = 1, impactors%ncoll
                  i = impactors%id(j)
                  if (i == ibiggest) cycle
                  if (sys%plpl_encounter%id1(k) == pl%id(i)) then
                     sys%plpl_encounter%id1(k) = pl%id(ibiggest)
                     sys%plpl_encounter%index1(k) = i
                  end if
                  if (sys%plpl_encounter%id2(k) == pl%id(i)) then
                     sys%plpl_encounter%id2(k) = pl%id(ibiggest)
                     sys%plpl_encounter%index2(k) = i
                  end if
                  if (sys%plpl_encounter%id1(k) == sys%plpl_encounter%id2(k)) then
                     sys%plpl_encounter%status(k) = INACTIVE
                  end if
               end do
            end do

            self%status = MERGED

            call collision_resolve_mergeaddsub(nbody_system, param, t, self%status)

         end associate
      end associate
      return
   end subroutine collision_generate_merge


end submodule s_collision_generate
