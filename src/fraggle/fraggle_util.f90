! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(fraggle) s_fraggle_util
   use swiftest
contains

   module subroutine fraggle_util_restructure(self, nbody_system, param, lfailure)
      !! author: David A. Minton
      !!
      !! Restructures the fragment distribution after a failure to converge on a solution.
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: self
         !! Fraggle collision system object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      logical,                      intent(out)   :: lfailure
         !! Did the computation fail?
      ! Internals
      class(collision_fragments), allocatable :: new_fragments
      integer(I4B) :: i, nnew, nold
      real(DP) :: volume

      associate(old_fragments => self%fragments)
         lfailure = .false.
         ! Merge the second-largest fragment into the first and shuffle the masses up
         nold = old_fragments%nbody
         if (nold <= 3) then
            lfailure = .true.
            return
         end if
         nnew = nold - 1
         allocate(new_fragments, mold=old_fragments)
         call new_fragments%setup(nnew)

         ! Merge the first and second bodies
         volume = 4._DP / 3._DP * PI * sum(old_fragments%radius(1:2)**3)
         new_fragments%mass(1) = sum(old_fragments%mass(1:2))
         new_fragments%Gmass(1) =sum(old_fragments%Gmass(1:2))
         new_fragments%density(1) = new_fragments%mass(1) / volume
         new_fragments%radius(1) = (3._DP * volume / (4._DP * PI))**(THIRD)
#ifdef DOCONLOC
         do concurrent(i = 1:NDIM) shared(old_fragments, new_fragments)
#else
         do concurrent(i = 1:NDIM)
#endif
            new_fragments%Ip(i, 1) = sum(old_fragments%mass(1:2) * old_fragments%Ip(i, 1:2))
         end do
         new_fragments%Ip(:, 1) = new_fragments%Ip(:, 1) / new_fragments%mass(1)
         new_fragments%origin_body(1) = old_fragments%origin_body(1)

         ! Copy the n>2 old fragments to the n>1 new fragments
         new_fragments%mass(2:nnew) = old_fragments%mass(3:nold)
         new_fragments%Gmass(2:nnew) = old_fragments%Gmass(3:nold)
         new_fragments%density(2:nnew) = old_fragments%density(3:nold)
         new_fragments%radius(2:nnew) = old_fragments%radius(3:nold)
#ifdef DOCONLOC
         do concurrent(i = 1:NDIM) shared(old_fragments, new_fragments)
#else
         do concurrent(i = 1:NDIM)
#endif
            new_fragments%Ip(i, 2:nnew) = old_fragments%Ip(i, 3:nold)
         end do
         new_fragments%origin_body(2:nnew) = old_fragments%origin_body(3:nold)

         new_fragments%mtot = old_fragments%mtot
      end associate

      deallocate(self%fragments)
      call move_alloc(new_fragments, self%fragments)

      call fraggle_generate_pos_vec(self, nbody_system, param, lfailure)
      if (lfailure) return
      call fraggle_generate_rot_vec(self, nbody_system, param)

   end subroutine fraggle_util_restructure

   module subroutine fraggle_util_set_mass_dist(self, param)
      !! author: David A. Minton
      !!
      !! Sets the mass of fragments based on the mass distribution returned by the regime calculation.
      !! This subroutine must be run after the the setup routine has been run on the fragments
      use, intrinsic :: ieee_exceptions
      implicit none
      ! Arguments
      class(collision_fraggle),   intent(inout) :: self
         !! Fraggle collision system object
      class(swiftest_parameters), intent(in)    :: param
         !! Current Swiftest run configuration parameters
      ! Internals
      integer(I4B)              :: i, j, jproj, jtarg, istart, nfragmax
      real(DP), dimension(2)    :: volume
      real(DP), dimension(NDIM) :: Ip_avg
      real(DP) ::  mremaining, mtot, mcumul, G, mass_noise, mdebris
      real(DP), dimension(:), allocatable :: mass
      real(DP)  :: beta
      integer(I4B), parameter :: MASS_NOISE_FACTOR = 5  ! The number of digits of random noise that get added to the minimum mass
                                                        ! value to prevent identical masses from being generated in a single run
      integer(I4B), parameter :: NFRAGMAX_UNSCALED = 100  ! Maximum number of fragments that can be generated
      integer(I4B), dimension(:), allocatable :: ind
      logical :: flipper
      logical, dimension(size(IEEE_ALL))      :: fpe_halting_modes

      call ieee_get_halting_mode(IEEE_ALL, fpe_halting_modes)  ! Save the current halting modes so we can turn them off temporarily
      call ieee_set_halting_mode(IEEE_ALL, .false.)

      associate(impactors => self%impactors, min_mfrag => self%min_mfrag)
         ! Get mass weighted mean of Ip and density
         volume(1:2) = 4._DP / 3._DP * PI * impactors%radius(1:2)**3
         mtot = sum(impactors%mass(:))
         G = impactors%Gmass(1) / impactors%mass(1)
         Ip_avg(:) = (impactors%mass(1) * impactors%Ip(:, 1) + impactors%mass(2) * impactors%Ip(:, 2)) / mtot

         if (impactors%mass(1) >= impactors%mass(2)) then
            jtarg = 1
            jproj = 2
         else
            jtarg = 2
            jproj = 1
         end if

         select case(impactors%regime)
         case(COLLRESOLVE_REGIME_DISRUPTION, COLLRESOLVE_REGIME_SUPERCATASTROPHIC, COLLRESOLVE_REGIME_HIT_AND_RUN)
            ! The first two bins of the mass_dist are the largest and second-largest fragments that came out of collision_regime.
            ! The remainder from the third bin will be distributed among nfrag-2 bodies.

            ! Add a small amount of noise to the last digits of the minimum mass value so that multiple fragments don't get
            ! generated with identical mass values
            call random_number(mass_noise)
            mass_noise = 1.0_DP + mass_noise * epsilon(1.0_DP) * 10**(MASS_NOISE_FACTOR)
            min_mfrag = (param%min_GMfrag / param%GU) * mass_noise

            mremaining = impactors%mass_dist(iMrem)
            nfrag = iMrem - 1
            Mslr = impactors%mass_dist(iMslr)
            nfragmax = ceiling(NFRAGMAX_UNSCALED / param%nfrag_reduction)
            if (param%nfrag_ref_GM > 0.0_DP) then
               ! The number of fragments grows as the cube root of the debris mass, so that large collisions make more
               ! fragments than small ones. The runner of a hit and run is not debris.
               if (impactors%regime == COLLRESOLVE_REGIME_HIT_AND_RUN) then
                  mdebris = mremaining
               else
                  mdebris = mremaining + Mslr
               end if
               Mrat = min(mdebris / (param%nfrag_ref_GM / param%GU), 1.0_DP)
               nfrag = max(min(ceiling(param%nfrag_max * Mrat**(1.0_DP / 3.0_DP)), param%nfrag_max), NFRAGMIN)
            else if (min_mfrag > tiny(1.0_DP)) then
               Mrat = max((mremaining + Mslr) / min_mfrag, 1.0_DP)
               nfrag = max(ceiling(nfragmax * (log(Mrat) + 1.0_DP)), NFRAGMIN)
            else
               Mrat = 1.0_DP
               nfrag = NFRAGMIN
            end if

            ! The remainder is shared among fragments 3 to nfrag in a power law below Mslr. Reduce the number of fragments
            ! until the smallest of them is at least the minimum fragment mass.
            if (abs(Mslr - min_mfrag) < epsilon(min_mfrag) * min_mfrag) Mslr = Mslr + mremaining / nfrag
            Mrat = (mremaining + Mslr) / Mslr
            do while (nfrag > NFRAGMIN)
               if (smallest_fragment(nfrag) >= min_mfrag) exit
               nfrag = nfrag - 1
            end do
            if (smallest_fragment(nfrag) < min_mfrag) then
               ! The debris is too small to resolve into fragments, so the two bodies keep their original masses. A hit and
               ! run becomes a pure hit and run, and a disruption becomes a bounce.
               nfrag = iMslr
            end if

            call self%setup_fragments(nfrag)

         case (COLLRESOLVE_REGIME_MERGE, COLLRESOLVE_REGIME_GRAZE_AND_MERGE)

            call self%setup_fragments(1)
            associate(fragments => self%fragments)
               fragments%mass(1) = impactors%mass_dist(1)
               fragments%Gmass(1) = G * impactors%mass_dist(1)
               fragments%radius(1) = impactors%radius(jtarg)
               fragments%density(1) = impactors%mass_dist(1) / volume(jtarg)
               fragments%Ip(:, 1) = impactors%Ip(:, 1)
            end associate
            call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
            return
         case default
            write(*,*) "fraggle_util_set_mass_dist_fragments error: Unrecognized regime code", impactors%regime
         end select

         associate(fragments => self%fragments)
            fragments%mtot = mtot
            allocate(mass, mold=fragments%mass)

            ! Make the first two bins the same as the Mlr and Mslr values that came from collision_regime
            mass(1) = impactors%mass_dist(iMlr)
            mass(2) = impactors%mass_dist(iMslr)

            ! The mass will be distributed in a power law where N>M=(M/Mslr)**(-beta/3)
            ! Use Brent's method solver to get the logspace slope of the mass function
            if (nfrag >= iMrem) then
               beta = 3.0_DP
               call solve_roots(fraggle_util_sfd_function, beta)
               do i = iMrem, nfrag
                  mass(i) = Mslr * (i-1)**(-beta/3.0_DP)
               end do
            end if

            ! There may still be some small residual due to round-off error. If so, simply add it to the last bin of the mass
            ! distribution.
            mremaining = fragments%mtot - sum(mass(1:nfrag))
            if (mremaining < 0.0_DP) then
               mass(iMlr) = mass(iMlr) + mremaining
            else
               mass(iMslr) = mass(iMslr) + mremaining
            end if

            ! Sort the distribution in descending order by mass so that the largest fragment is always the first
            call util_sort(-mass, ind)
            call util_sort_rearrange(mass, ind, nfrag)
            call move_alloc(mass, fragments%mass)

            fragments%Gmass(:) = G * fragments%mass(:)

            ! Compute physical properties of the new fragments
            select case(impactors%regime)
            case(COLLRESOLVE_REGIME_HIT_AND_RUN)
               ! The hit and run case always preserves the largest body intact, so there is no need to recompute the physical
               ! properties of the first fragment
               fragments%radius(1) = impactors%radius(jtarg)
               fragments%density(1) = impactors%mass_dist(iMlr) / volume(jtarg)
               fragments%Ip(:, 1) = impactors%Ip(:, 1)
               istart = 2
            case default
               istart = 1
            end select

            fragments%density(istart:nfrag) = fragments%mtot / sum(volume(:))
            fragments%radius(istart:nfrag) = (3 * fragments%mass(istart:nfrag) / &
                                             (4 * PI * fragments%density(istart:nfrag)))**(1.0_DP / 3.0_DP)
#ifdef DOCONLOC
            do concurrent(i = istart:nfrag) shared(fragments, Ip_avg)
#else
            do concurrent(i = istart:nfrag)
#endif
               fragments%Ip(:, i) = Ip_avg(:)
            end do

            ! For catastrophic impacts, we will assign each of the n>2 fragments to one of the two original bodies so that the
            ! fragment cloud occupies roughly the same space as both original bodies. For all other disruption cases, we use body 2
            ! as the center of the cloud.
            fragments%origin_body(1) = 1_I1B
            fragments%origin_body(2) = 2_I1B
            if (impactors%regime == COLLRESOLVE_REGIME_SUPERCATASTROPHIC) then
               mcumul = fragments%mass(1)
               flipper = .true.
               j = 2
               do i = 1, nfrag
                  if (flipper .and. (mcumul < impactors%mass(1))) then
                     flipper = .false.
                     j = 1
                  else
                     j = 2
                     flipper = .true.
                  end if
                  fragments%origin_body(i) = j
               end do
            else
               fragments%origin_body(3:nfrag) = 2
            end if
         end associate
      end associate

      call ieee_set_halting_mode(IEEE_ALL, fpe_halting_modes)
      return

      contains

         function smallest_fragment(n) result(mmin)
            !! author: David A. Minton
            !!
            !! Mass of the smallest of fragments 3 to n when the remainder is shared among them in the power law
            implicit none
            integer(I4B), intent(in) :: n
               !! Number of fragments
            real(DP) :: mmin
               !! Mass of the smallest fragment
            real(DP) :: b
            integer(I4B) :: nsave

            nsave = nfrag
            nfrag = n
            b = 3.0_DP
            call solve_roots(fraggle_util_sfd_function, b)
            nfrag = nsave
            mmin = Mslr * min(2.0_DP**(-b / 3.0_DP), real(n - 1, DP)**(-b / 3.0_DP))
         end function smallest_fragment

   end subroutine fraggle_util_set_mass_dist

   module function fraggle_util_sfd_function(x) result(y)
      !! author: David A. Minton
      !!
      !! Function to be used in the Brent's method solver to find the slope of the mass distribution
      implicit none
      ! Arguments
      real(DP), intent(in) :: x
         !! Trial slope (beta) of the cumulative mass distribution, N(>M) = (M/Mslr)**(-beta/3)
      ! Result
      real(DP)             :: y
         !! Mass residual of the distribution; zero at the slope that conserves the remaining mass
      ! Internals
      integer(I4B) :: i

      y = Mrat - 1.0_DP
      do i = iMrem, nfrag
         y = y - (i-1)**(-x/3.0_DP)
      end do
   end function fraggle_util_sfd_function


   module subroutine fraggle_util_remove_angular_momentum(self, nbody_system, param, istart)
      !! author: David A. Minton
      !!
      !! Removes the angular momentum that the velocity solver leaves, within its tolerance, by setting the fragments that may
      !! move into a small rigid rotation about their center of mass, dv_i = w x (r_i - r_com), with I w = -dL, where I is their
      !! inertia tensor as point masses. This changes neither the momentum (sum m_i (r_i - r_com) = 0) nor any position. The
      !! kinetic energy changes slightly, which fraggle_util_refine_energy then removes. When the fragments lie close to a line,
      !! so that I cannot be inverted, the residual goes into the spin of the first of them instead, if the spin limit allows it.
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: self
         !! Fraggle collision object, in the collision frame and system of units
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current Swiftest run configuration parameters
      integer(I4B),                 intent(in)    :: istart
         !! First fragment whose velocity may be changed (2 keeps the target of a hit and run unchanged)
      ! Internals
      integer(I4B) :: i, nfrag
      real(DP), dimension(NDIM) :: dL, rcom, d, w, rot_new
      real(DP), dimension(NDIM, NDIM) :: Iten, Iinv
      real(DP) :: mmove, det, trI

      associate(fragments => self%fragments)
         nfrag = fragments%nbody
         call self%get_energy_and_momentum(nbody_system, param, phase="after")
         dL(:) = -(self%L_total(:, 2) - self%L_total(:, 1))
         if (nfrag < istart) return
         if (all(dL(:) == 0.0_DP)) return

         mmove = sum(fragments%mass(istart:nfrag))
         rcom(:) = 0.0_DP
         do i = istart, nfrag
            rcom(:) = rcom(:) + fragments%mass(i) * fragments%rc(:, i)
         end do
         rcom(:) = rcom(:) / mmove
         Iten(:,:) = 0.0_DP
         do i = istart, nfrag
            d(:) = fragments%rc(:, i) - rcom(:)
            Iten(:,:) = Iten(:,:) - fragments%mass(i) * spread(d, 2, NDIM) * spread(d, 1, NDIM)
            Iten(1, 1) = Iten(1, 1) + fragments%mass(i) * dot_product(d, d)
            Iten(2, 2) = Iten(2, 2) + fragments%mass(i) * dot_product(d, d)
            Iten(3, 3) = Iten(3, 3) + fragments%mass(i) * dot_product(d, d)
         end do
         trI = Iten(1, 1) + Iten(2, 2) + Iten(3, 3)
         det = Iten(1, 1) * (Iten(2, 2) * Iten(3, 3) - Iten(2, 3) * Iten(3, 2)) &
             - Iten(1, 2) * (Iten(2, 1) * Iten(3, 3) - Iten(2, 3) * Iten(3, 1)) &
             + Iten(1, 3) * (Iten(2, 1) * Iten(3, 2) - Iten(2, 2) * Iten(3, 1))

         if ((nfrag - istart >= 2) .and. (det > 1e-6_DP * trI**3)) then
            Iinv(1, 1) =  (Iten(2, 2) * Iten(3, 3) - Iten(2, 3) * Iten(3, 2)) / det
            Iinv(1, 2) = -(Iten(1, 2) * Iten(3, 3) - Iten(1, 3) * Iten(3, 2)) / det
            Iinv(1, 3) =  (Iten(1, 2) * Iten(2, 3) - Iten(1, 3) * Iten(2, 2)) / det
            Iinv(2, 1) = -(Iten(2, 1) * Iten(3, 3) - Iten(2, 3) * Iten(3, 1)) / det
            Iinv(2, 2) =  (Iten(1, 1) * Iten(3, 3) - Iten(1, 3) * Iten(3, 1)) / det
            Iinv(2, 3) = -(Iten(1, 1) * Iten(2, 3) - Iten(1, 3) * Iten(2, 1)) / det
            Iinv(3, 1) =  (Iten(2, 1) * Iten(3, 2) - Iten(2, 2) * Iten(3, 1)) / det
            Iinv(3, 2) = -(Iten(1, 1) * Iten(3, 2) - Iten(1, 2) * Iten(3, 1)) / det
            Iinv(3, 3) =  (Iten(1, 1) * Iten(2, 2) - Iten(1, 2) * Iten(2, 1)) / det
            w(:) = matmul(Iinv, dL)
            do i = istart, nfrag
               d(:) = fragments%rc(:, i) - rcom(:)
               fragments%vc(:, i) = fragments%vc(:, i) + (w(:) .cross. d(:))
            end do
            fragments%vmag(:) = .mag.fragments%vc(:,:)
         else
            rot_new(:) = fragments%rot(:, istart) + dL(:) / (fragments%mass(istart) * fragments%Ip(3, istart) &
                                                             * fragments%radius(istart)**2)
            if (.mag.rot_new(:) > self%max_rot) return
            fragments%rot(:, istart) = rot_new(:)
            fragments%rotmag(istart) = .mag.rot_new(:)
         end if
      end associate

      return
   end subroutine fraggle_util_remove_angular_momentum


   module subroutine fraggle_util_refine_energy(self, nbody_system, param, istart)
      !! author: David A. Minton
      !!
      !! Corrects the fragment velocities so that replacing the colliding bodies with the fragments changes the energy of the
      !! system, as the system counts it, by exactly -Qloss.
      !!
      !! The fragment generator meets its energy constraint for the colliding pair in isolation, about its center of mass. The
      !! system energy also changes through terms outside that budget: the potential of the central body and of the other
      !! bodies at the fragments' positions, the kinetic energy of the central body, and the difference between the bodies as
      !! they were found in contact and the pair that the fragment generator starts from. This computes the part of the system
      !! energy that involves the colliding bodies, before and after, in the same way as
      !! swiftest_util_get_energy_and_momentum_system (the oblateness of the central body is not included), and removes the
      !! residual with a velocity proportional to each
      !! fragment's position about the center of mass of the fragments that may move, dv_i = k (r_i - r_com). This changes
      !! neither the momentum (sum m_i (r_i - r_com) = 0) nor the angular momentum ((r_i - r_com) x (r_i - r_com) = 0) nor any
      !! position, so the kinetic energy is the only term that changes, and it is quadratic in k.
      implicit none
      ! Arguments
      class(collision_fraggle),     intent(inout) :: self
         !! Fraggle collision object, with the fragments in the units of the run
      class(swiftest_nbody_system), target, intent(in)    :: nbody_system
         !! Swiftest nbody system object, still holding the colliding bodies
      class(swiftest_parameters),   intent(in)    :: param
         !! Current Swiftest run configuration parameters
      integer(I4B),                 intent(in)    :: istart
         !! First fragment whose velocity may be changed (2 keeps the target of a hit and run unchanged)
      ! Internals
      integer(I4B) :: i, j, nfrag, nimp, npl
      logical, dimension(:), allocatable :: lother
      real(DP), dimension(:,:), allocatable :: rh_frag, dr
      real(DP), dimension(NDIM) :: rcom, P_imp, P_frag, vcb_after
      real(DP) :: E_before, E_after, E_res, A, B, disc, k, mmove
      character(len=STRMAX) :: message

      associate(fragments => self%fragments, impactors => self%impactors, pl => nbody_system%pl, cb => nbody_system%cb)
         nfrag = fragments%nbody
         nimp = size(impactors%id(:))
         npl = pl%nbody
         if (nfrag < istart + 1) return

         ! The other bodies of the system, which interact with both the colliding bodies and the fragments
         allocate(lother(npl))
         lother(:) = (pl%status(1:npl) /= INACTIVE)
         lother(impactors%id(:)) = .false.

         allocate(rh_frag(NDIM, nfrag))
         do i = 1, nfrag
            rh_frag(:, i) = fragments%rb(:, i) - cb%rb(:)
         end do

         ! The energy of the colliding bodies, as the system holds them
         E_before = 0.0_DP
         P_imp(:) = 0.0_DP
         do i = 1, nimp
            j = impactors%id(i)
            E_before = E_before + body_energy(pl%mass(j), pl%Gmass(j), pl%radius(j), pl%Ip(3, j), pl%rh(:, j), pl%vb(:, j), &
                                              pl%rot(:, j))
            P_imp(:) = P_imp(:) + pl%mass(j) * pl%vb(:, j)
         end do
         E_before = E_before + pair_energy(pl%Gmass(impactors%id(:)), pl%mass(impactors%id(:)), pl%rh(:, impactors%id(:)))

         ! The energy of the fragments
         E_after = 0.0_DP
         P_frag(:) = 0.0_DP
         do i = 1, nfrag
            E_after = E_after + body_energy(fragments%mass(i), fragments%Gmass(i), fragments%radius(i), fragments%Ip(3, i), &
                                            rh_frag(:, i), fragments%vb(:, i), fragments%rot(:, i))
            P_frag(:) = P_frag(:) + fragments%mass(i) * fragments%vb(:, i)
         end do
         E_after = E_after + pair_energy(fragments%Gmass(1:nfrag), fragments%mass(1:nfrag), rh_frag(:, 1:nfrag))

         ! The central body balances the momentum of the other bodies
         vcb_after(:) = cb%vb(:) - (P_frag(:) - P_imp(:)) / cb%mass
         E_after = E_after + 0.5_DP * cb%mass * (dot_product(vcb_after, vcb_after) - dot_product(cb%vb, cb%vb))

         E_res = (E_after - E_before) + impactors%Qloss
         if (abs(E_res) <= 10 * epsilon(1.0_DP) * max(abs(E_before), abs(E_after))) return

         ! Solve 1/2 A k**2 + B k + E_res = 0 for the smallest correction
         mmove = sum(fragments%mass(istart:nfrag))
         rcom(:) = 0.0_DP
         do i = istart, nfrag
            rcom(:) = rcom(:) + fragments%mass(i) * fragments%rb(:, i)
         end do
         rcom(:) = rcom(:) / mmove
         allocate(dr(NDIM, nfrag))
         A = 0.0_DP
         B = 0.0_DP
         do i = istart, nfrag
            dr(:, i) = fragments%rb(:, i) - rcom(:)
            A = A + fragments%mass(i) * dot_product(dr(:, i), dr(:, i))
            B = B + fragments%mass(i) * dot_product(fragments%vb(:, i), dr(:, i))
         end do
         if (A <= 0.0_DP) return
         disc = B**2 - 2 * A * E_res
         if (disc >= 0.0_DP) then
            if (B /= 0.0_DP) then
               k = -2 * E_res / (B + sign(sqrt(disc), B))
            else
               k = sqrt(disc) / A
            end if
         else ! Not enough kinetic energy in the expansion to remove: remove as much as possible
            k = -B / A
         end if
         do i = istart, nfrag
            fragments%vb(:, i) = fragments%vb(:, i) + k * dr(:, i)
            fragments%vc(:, i) = fragments%vc(:, i) + k * dr(:, i)
         end do

         write(message, *) "Energy refinement: system dE/Qloss before correction = ", (E_after - E_before) / impactors%Qloss
         call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
         if (disc < 0.0_DP) then
            write(message, *) "Energy refinement could only remove ", -(B**2 / (2 * A)) / E_res, " of the residual"
            call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
         end if
      end associate

      return

   contains

      function body_energy(mass, Gmass, radius, Ip3, rh, vb, rot) result(E)
         !! author: David A. Minton
         !!
         !! Kinetic, spin and self-binding energy of one body, and its potential energy with the central body and with the
         !! other bodies of the system
         implicit none
         real(DP),                  intent(in) :: mass
            !! Mass of the body
         real(DP),                  intent(in) :: Gmass
            !! G*mass of the body
         real(DP),                  intent(in) :: radius
            !! Radius of the body
         real(DP),                  intent(in) :: Ip3
            !! Polar principal moment of inertia of the body (unitless, I3 / (M R**2))
         real(DP), dimension(NDIM), intent(in) :: rh
            !! Heliocentric position of the body
         real(DP), dimension(NDIM), intent(in) :: vb
            !! Barycentric velocity of the body
         real(DP), dimension(NDIM), intent(in) :: rot
            !! Rotation vector of the body (deg/time)
         real(DP) :: E
            !! Energy of the body
         integer(I4B) :: m

         associate(pl => nbody_system%pl, cb => nbody_system%cb)
            E = 0.5_DP * mass * dot_product(vb, vb) - cb%Gmass * mass / norm2(rh)
            E = E + 0.5_DP * mass * Ip3 * radius**2 * dot_product(rot, rot) * DEG2RAD**2
            if (param%lclose) E = E - 3 * Gmass * mass / (5 * radius)
            do m = 1, pl%nbody
               if (.not. lother(m)) cycle
               if (interacts(Gmass, pl%Gmass(m))) E = E - Gmass * pl%mass(m) / norm2(rh(:) - pl%rh(:, m))
            end do
         end associate
      end function body_energy

      function pair_energy(Gmass, mass, rh) result(E)
         !! author: David A. Minton
         !!
         !! Mutual potential energy of a set of bodies
         implicit none
         real(DP), dimension(:),   intent(in) :: Gmass
            !! G*mass of each body
         real(DP), dimension(:),   intent(in) :: mass
            !! Mass of each body
         real(DP), dimension(:,:), intent(in) :: rh
            !! Heliocentric positions of the bodies
         real(DP) :: E
            !! Mutual potential energy
         integer(I4B) :: m, n

         E = 0.0_DP
         do m = 1, size(mass)
            do n = m + 1, size(mass)
               if (interacts(Gmass(m), Gmass(n))) E = E - Gmass(m) * mass(n) / norm2(rh(:, m) - rh(:, n))
            end do
         end do
      end function pair_energy

      pure function interacts(GM1, GM2) result(l)
         !! author: David A. Minton
         !!
         !! The pair rule of swiftest_util_get_potential_energy: a pair of semi-interacting bodies does not count
         implicit none
         real(DP), intent(in) :: GM1
            !! G*mass of the first body
         real(DP), intent(in) :: GM2
            !! G*mass of the second body
         logical :: l
            !! True if the pair contributes to the potential energy
         real(DP) :: GMf

         GMf = max(nbody_system%pl%GMfull, nbody_system%pl%GMtiny)
         l = .not. ((min(GM1, GM2) < nbody_system%pl%GMtiny) .and. (max(GM1, GM2) < GMf))
      end function interacts

   end subroutine fraggle_util_refine_energy

end submodule s_fraggle_util