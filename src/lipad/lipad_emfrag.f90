! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (lipad) s_lipad_emfrag
   !! author: David A. Minton
   !!
   !! Embryo fragmentation (LIPAD_EMBRYO_FRAGMENTATION; LIPAD's lemfrag): LIPAD's collision model for the bodies that the
   !! N-body integrator resolves, embryos and sub-embryos, and tracers striking them. Without it every such collision is a
   !! merger.
   !!
   !! The outcome of a collision depends on the ratio of the specific impact energy to the disruption threshold Q*_D of the
   !! target, through the same largest-remnant and fragment laws as the collisions between tracers (Levison, Duncan &
   !! Thommes 2012, Section 2.1.2). The mass that does not end in the largest remnant is the ejecta. If the ejecta are less
   !! than a tracer's mass the pair usually merges, but bounces with a probability equal to the ejecta over the tracer
   !! mass. Ejecta of more than a tracer always make the pair bounce. A bound pair, or one with a body above
   !! LIPAD_EMFRAG_GMMAX, always merges. A collision that leaves less than half a tracer mass (a tracer mass, when tracers
   !! are generated) in the largest remnant disrupts both bodies, which become tracers.
   !!
   !! A bounce reverses the relative velocity along the line of centers, with coefficients of restitution along and across
   !! that line. The two bodies keep their masses until they have separated, and the pair does not collide again in the
   !! meantime. Once they are apart, the impactor carries away the ejecta, either as one body or, with
   !! LIPAD_EMFRAG_GENERATE, as new tracers whose planetesimal sizes are drawn from the fragment distribution of the
   !! collision.
   !!
   !! The pending exchanges are kept by the impactors (lipad_pl%emfrag_partner and the rest) and saved with them, so they
   !! survive a restart. Once the exchange is done, the impactor, and any tracers made from the ejecta, keep the target as 
   !! partner (with emfrag_mass < 0) for as long as they recede from it within one step's travel. Swiftest's collision 
   !! check counts a receding pair as having passed through contact during the step if the pericenter of its relative
   !! orbit is inside the collision radius, and after a head-on bounce that pericenter is zero. LIPAD avoids this by
   !! testing whether the pair was approaching in the previous substep (svdotrold in symba6_merge). Random deviates come from the counter-based generator, named by the ids of the pair and the time,
   !! so that they do not depend on the order of the collisions or on the number of threads.
   !!
   !! Adapted from Hal Levison's LIPAD routines discard_mass_merge5_mtiny_nogen, discard_mass_merge5_mtiny, emfrac_bounce,
   !! emfrac_update_nogen, emfrac_update_gen, emfrac_genTr, and emfrac_lchk (swift_lipadBC.f), with these differences:
   !!
   !! - LIPAD reverses the kicks of the outer recursion levels of SyMBA before it bounces a pair and applies them again
   !!   after; here, as in Swiftest's own collision models, the bounce acts on the velocities the bodies have when the
   !!   collision is found.
   !! - LIPAD stores a pending exchange as the final masses of the pair, so a second exchange with the same target
   !!   overwrites the first. Here an exchange is the ejected mass alone, applied to the current masses of the pair, so
   !!   several exchanges with one target add up and conserve mass.
   !! - With generated tracers, LIPAD sets the target's velocity from the number of whole tracers in the ejecta, and its
   !!   mass from the number it generates, which can differ by one. Here both use the number generated, so that
   !!   momentum is conserved.
   !! - A body that is already the impactor of a pending exchange and bounces off a third body keeps its first exchange;
   !!   the second bounce changes the velocities but exchanges no mass (LIPAD has no such limit; the case is rare, since
   !!   exchanges are applied at the start of the next step).
   !! - A generated tracer whose drawn planetesimal is still larger than a tracer after LIPAD's five tries (LIPAD stops
   !!   the run) gets planetesimals of a tracer's mass, and is promoted to a sub-embryo.
   !! - Radii scale as the cube root of the mass, as in LIPAD, but a body that becomes a tracer takes the planetesimal 
   !!   density, as every tracer has. (LIPAD's emfrac_update_gen scales the impactor's radius by the wrong mass ratio.)
   !! - Fragments smaller than LIPAD_RADIUS_FRAG_MIN become dust, as in the collisions between tracers
   !!   (lipad_collide_size_evol). LIPAD has several options here (lsmkeep, lfragconst).
   !! - The mutual Hill radius uses the target's distance from the central body; LIPAD mixes the coordinates of the two
   !!   bodies, which are touching.
   !!
   !! The disruption of both bodies sets their relative velocity to the sign-reversed bounce of the closing velocity,
   !! as LIPAD does, so that they move toward each other (LIPAD's comments say the target "bounces back"); since both
   !! become tracers, which neither attract nor collide with each other, this only sets the direction in which they part.
   !! Their mutual force is dropped from the disruption on, as in LIPAD; until the end of the step they are still 
   !! sub-embryos to the energy, so the work that force would have done on them is left out of the ledger (about 1e-10 of
   !! the total energy in the tests).
   !!
   !! References:
   !!
   !!    Levison, H.F., Duncan, M.J., Thommes, E., 2012. A Lagrangian Integrator for Planetary Accretion and Dynamics (LIPAD).
   !!       AJ 144, 119. https://doi.org/10.1088/0004-6256/144/4/119
   !!
   !!    Walsh, K.J., Levison, H.F., 2016. Terrestrial planet formation from an annulus. AJ 152, 68.
   implicit none

   integer(I4B), parameter :: STREAM_EMFRAG_COLLIDE = 5
      !! Random number stream of the collision outcomes
   integer(I4B), parameter :: STREAM_EMFRAG_UPDATE  = 6
      !! Random number stream of the generated tracers
   integer(I4B), parameter :: DRAW_STRIDE = 16
      !! Counter words reserved for each generated tracer
   real(DP),     parameter :: EMFRAG_TINY = 4.0e-15_DP
      !! Relative offset that keeps a new tracer's mass just below the tracer threshold (LIPAD's TINY)
   real(DP),     parameter :: SEPFAC = 1.01_DP
      !! A bounced pair exchanges mass once it is this many times the sum of the radii apart (LIPAD's SEPFAC)
   real(DP),     parameter :: FXOFF = 1.0e-8_DP
      !! Relative scatter of the position of a generated tracer about its parent (LIPAD's FXOFF)
   integer(I4B), parameter :: NFTRY = 5
      !! Draws of a generated tracer's planetesimal size that may exceed a tracer's mass (LIPAD's NFTRY)
   real(DP),     parameter :: VSHEAR_FAC = 10.0_DP
      !! Square of the multiple of the shear velocity across the pair given to disrupted bodies that were bound (LIPAD)

contains

   module subroutine lipad_emfrag_collide_system(self, param, t, lmerge)
      !! author: David A. Minton
      !!
      !! Decides the outcome of a collision between two bodies under embryo fragmentation, and carries out a bounce or a
      !! disruption. A merger is left to the caller (lipad_util_generate_collision_system).
      !!
      !! The target is the more massive body. Its disruption threshold is Q*_D at its own radius, with the density of the
      !! planetesimals, as in LIPAD. When the impactor is a tracer, the impact is one of its planetesimals, and the ejecta
      !! are those of one impact times the number of planetesimals, as many as there are.
      !!
      !! Adapted from Hal Levison's LIPAD routines discard_mass_merge5_mtiny_nogen and discard_mass_merge5_mtiny
      !! (swift_lipadBC.f)
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Time of the collision
      logical,                    intent(out)   :: lmerge
         !! .true. if the pair is to merge, which the caller then does
      ! Internals
      integer(I4B) :: i1, i2, k, id_lo, id_hi, id, ib
      integer(I4B), dimension(2) :: ipair
      integer(I8B) :: tword
      real(DP) :: Gm1, Gm2, Gmtot, m1, m2, mtot, mtiny, mtr, msmall, mtott, numt, vrel2, rrel, rhmut, energy, rrmax
      real(DP) :: qstar, ratq, deficit, ratmf, mej, mlr, vinf2, po2, vc2, vscale, rtot, rnew, mfrag_tot
      real(DP), dimension(NDIM) :: xr, vr, vrn, ptot, vcom
      logical :: ltr, lbound, lgen, lboom

      lmerge = .false.
      select type(pl => self%pl)
      class is (lipad_pl)
      associate(lp => self%lipad_param, idx => self%collider%impactors%id, cb => self%cb)
         i1 = idx(1)
         i2 = idx(2)
         if (pl%Gmass(i2) > pl%Gmass(i1)) then
            k = i1
            i1 = i2
            i2 = k
         end if

         ! A pair still waiting to exchange mass after a bounce does not collide (lipad_util_collision_radius)
         if ((pl%emfrag_partner(i1) == pl%id(i2)) .or. (pl%emfrag_partner(i2) == pl%id(i1))) then
            call keep_both(HIT_AND_RUN_PURE, .true.)
            return
         end if

         lgen = lp%lemfrag_generate
         mtiny = param%GMTINY / param%GU
         mtr = mtiny * (1.0_DP - EMFRAG_TINY)
         Gm1 = pl%Gmass(i1)
         Gm2 = pl%Gmass(i2)
         Gmtot = Gm1 + Gm2
         m1 = pl%mass(i1)
         m2 = pl%mass(i2)
         mtot = m1 + m2
         ltr = Gm2 < param%GMTINY
         id_lo = min(pl%id(i1), pl%id(i2))
         id_hi = max(pl%id(i1), pl%id(i2))
         tword = time_word(t)

         xr(:) = pl%rh(:, i2) - pl%rh(:, i1)
         vr(:) = pl%vh(:, i2) - pl%vh(:, i1)
         vrel2 = dot_product(vr(:), vr(:))
         rrel = norm2(xr(:))
         ptot(:) = m1 * pl%vh(:, i1) + m2 * pl%vh(:, i2)

         rhmut = norm2(pl%rh(:, i1)) * (Gmtot / (3 * cb%Gmass))**THIRD
         energy = Gm1 * Gm2 * (0.5_DP * vrel2 / Gmtot - 1.0_DP / rrel)
         rrmax = -Gm1 * Gm2 / energy
         qstar = lipad_kernel_qstar_d(pl%radius(i1), lp%density_ps, lp%qstar_Q0, lp%qstar_B, lp%qstar_alpha, &
                                      lp%qstar_beta, lp%qstar_radius_ref)

         lbound = (rrmax < lp%emfrag_rhill * rhmut) .and. (energy < 0.0_DP)
         ratq = 0.0_DP
         ratmf = 0.0_DP
         if (lbound) then
            ! A bound pair merges
            mej = 0.0_DP
            mlr = mtot
         else if (ltr) then
            ! One planetesimal of the tracer strikes the target, and the ejecta scale with the number of planetesimals
            msmall = pl%mass_ps(i2) - pl%mass_ps_comp(i2)
            if (msmall <= 0.0_DP) msmall = m2
            mtott = m1 + msmall
            numt = m2 / msmall
            ratq = 0.5_DP * msmall * vrel2 / mtott / qstar
            call get_fragment(ratq, uniform(0), deficit, ratmf)
            mej = numt * mtott * deficit
            if (.not. lgen) mej = min(mej, mtiny)
            mlr = mtott - mej
         else
            ratq = 0.5_DP * m2 * vrel2 / mtot / qstar
            call get_fragment(ratq, uniform(0), deficit, ratmf)
            mej = mtot * deficit
            mlr = mtot - mej
         end if
         if ((Gm1 > lp%emfrag_gmmax) .or. (Gm2 > lp%emfrag_gmmax)) then
            ratmf = 0.0_DP
            mej = 0.0_DP
            mlr = mtot
         end if

         if (lgen) then
            lboom = mlr <= mtiny
         else
            lboom = mlr <= 0.5_DP * mtiny
         end if

         if (.not. lboom) then
            if ((uniform(1) > mej / mtiny) .or. (ratmf == 0.0_DP)) then
               lmerge = .true.
               return
            end if
         end if

         call save_snapshot("before")
         if (lboom) then
            ! Both bodies are disrupted and become tracers. Without generated tracers, the rest of the mass is lost
            rtot = pl%radius(i1) + pl%radius(i2)
            vinf2 = vrel2 - 2 * Gmtot / rrel
            if (vinf2 < 0.0_DP) then
               po2 = pl%rh(1, i1)**2 + pl%rh(2, i1)**2
               vc2 = cb%Gmass / sqrt(po2)
               vinf2 = VSHEAR_FAC * rtot**2 * vc2 / po2
            end if
            vscale = sqrt(vinf2 / vrel2)
            vrn(:) = lipad_kernel_restitution_bounce(xr, vr, lp%emfrag_restitution(1), lp%emfrag_restitution(2))
            vcom(:) = ptot(:) / mtot
            pl%vh(:, i2) = vcom(:) - 0.5_DP * vscale * vrn(:)
            pl%vh(:, i1) = vcom(:) + 0.5_DP * vscale * vrn(:)

            ipair(:) = [i1, i2]
            do k = 1, 2
               ib = ipair(k)
               pl%mass(ib) = mtr
               pl%Gmass(ib) = param%GU * mtr
               pl%density(ib) = lp%density_ps
               pl%radius(ib) = (3 * mtr / (4 * PI * lp%density_ps))**THIRD
            end do
            ! The planetesimals of the target are a fragment; those of the impactor too, unless it was a tracer whose
            ! planetesimals were smaller
            call set_radius_ps(i1, ps_radius(mtot * ratmf), .false.)
            call get_fragment(ratq, uniform(2), deficit, ratmf)
            call set_radius_ps(i2, ps_radius(mtot * ratmf), ltr)

            if (param%lenergy) then
               id = self%get_ledger_id("embryo_fragmentation")
               call self%book_ledger(id, dGM=2 * param%GU * mtr - Gmtot)
            end if

            if (lgen) then
               ! The rest of the mass becomes tracers at the start of the next step
               if ((pl%emfrag_partner(i2) == 0) .or. (pl%emfrag_mass(i2) < 0.0_DP)) then
                  pl%emfrag_partner(i2) = pl%id(i1)
                  pl%emfrag_mass(i2) = mtot - mtr
                  pl%emfrag_radius_ps(i2) = pl%radius_ps(i2)
                  pl%emfrag_q(i2) = ratq
               else
                  call log_message("Embryo fragmentation: a disrupted body already has an exchange pending; its other " &
                                   // "fragments are lost")
               end if
            end if
            self%lemfrag_reclassify = .true.
            call log_pair("Disruption of", i1, i2)
            ! The pair loses its mutual force for the rest of the step, as in LIPAD, where the bodies are tracers at once
            call keep_both(DISRUPTED, .false.)
         else
            ! The pair bounces, and exchanges mass once it has separated
            vrn(:) = lipad_kernel_restitution_bounce(xr, vr, lp%emfrag_restitution(1), lp%emfrag_restitution(2))
            if (lgen) then
               if (mej <= mtiny) then
                  mej = mtr
               else if (mtot - mej <= mtiny) then
                  mej = mtot - mtr
               end if
            else
               if ((mej <= mtiny) .or. ltr) mej = mtr
               mej = min(mej, 0.5_DP * mtot)
            end if

            if ((.not. ltr) .or. (Gm1 >= lp%GMEMBRYO)) then
               pl%vh(:, i2) = (ptot(:) + m1 * vrn(:)) / mtot
               pl%vh(:, i1) = (ptot(:) - m2 * vrn(:)) / mtot
            else
               ! A sub-embryo struck by a tracer keeps its velocity, as it does when it accretes one
               pl%vh(:, i2) = pl%vh(:, i1) + vrn(:)
            end if

            if ((pl%emfrag_partner(i2) /= 0) .and. (pl%emfrag_mass(i2) >= 0.0_DP)) then
               call log_message("Embryo fragmentation: a body bounced while its earlier exchange of mass was pending; " &
                                // "this bounce exchanges no mass")
            else
               rnew = -1.0_DP
               if (lgen .or. (mej <= mtiny)) then
                  ! The impactor ends as a tracer
                  mfrag_tot = mtot
                  if (ltr) then
                     ! The fragment size follows from the impact of one planetesimal
                     msmall = pl%mass_ps(i2) - pl%mass_ps_comp(i2)
                     if (msmall <= 0.0_DP) msmall = m2
                     mfrag_tot = m1 + msmall
                     ratq = 0.5_DP * msmall * vrel2 / mfrag_tot / qstar
                     call get_fragment(ratq, uniform(2), deficit, ratmf)
                  end if
                  rnew = ps_radius(mfrag_tot * ratmf)
                  ! A tracer's planetesimals do not grow by being broken
                  if (ltr) rnew = min(rnew, pl%radius_ps(i2))
               end if
               pl%emfrag_partner(i2) = pl%id(i1)
               pl%emfrag_mass(i2) = mej
               pl%emfrag_radius_ps(i2) = rnew
               pl%emfrag_q(i2) = ratq
            end if
            call log_pair("Bounce of", i1, i2)
            call keep_both(HIT_AND_RUN_PURE, .true.)
         end if

         call pl%vh2vb(cb)
         self%lfield_current = .false.
         call save_snapshot("after")
      end associate
      end select

      return

   contains

      function uniform(draw) result(u)
         !! author: David A. Minton
         !!
         !! Uniform deviate number draw of this collision
         implicit none
         integer(I4B), intent(in) :: draw
            !! Index of the draw within the random stream of this collision
         real(DP)                 :: u
            !! Uniform deviate in the open interval (0, 1)
         integer(I8B), dimension(4) :: bits

         bits = lipad_kernel_philox4x32([int(id_lo, I8B), int(id_hi, I8B), &
                                         int(STREAM_EMFRAG_COLLIDE, I8B) * 65536_I8B + int(draw, I8B), tword], &
                                         self%lipad_param%rng_key)
         u = lipad_kernel_uniform53(bits(1), bits(2))
      end function uniform

      function ps_radius(mfrag) result(r)
         !! author: David A. Minton
         !!
         !! Planetesimal radius of a fragment of mass mfrag, or the dust radius below the smallest fragment
         implicit none
         real(DP), intent(in) :: mfrag
            !! Mass of the fragment
         real(DP)             :: r
            !! Planetesimal radius
         r = lipad_emfrag_ps_radius(self%lipad_param, mfrag)
      end function ps_radius

      subroutine set_radius_ps(i, r, lkeep_smaller)
         !! author: David A. Minton
         !!
         !! Gives body i planetesimals of radius r, or keeps its own if they are smaller and lkeep_smaller is set
         implicit none
         integer(I4B), intent(in) :: i
            !! Index of the body in `pl`
         real(DP),     intent(in) :: r
            !! Planetesimal radius to give the body
         logical,      intent(in) :: lkeep_smaller
            !! .true. to keep the body's own planetesimals if they are not larger than `r`
         select type(pl => self%pl)
         class is (lipad_pl)
            if (lkeep_smaller .and. (pl%radius_ps(i) > 0.0_DP) .and. (pl%radius_ps(i) <= r)) return
            pl%radius_ps(i) = r
            pl%mass_ps(i) = 4 * PI * pl%density(i) * r**3 / 3
            pl%mass_ps_comp(i) = 0.0_DP
         end select
      end subroutine set_radius_ps

      subroutine keep_both(status, lencounter)
         !! author: David A. Minton
         !!
         !! Both bodies survive the collision. The collision check moved their entry from the encounter list to the list 
         !! of collisions, which ends the kicks between them in the recursion. If lencounter, the entry is put back in the
         !! encounter list, so that a pair that bounces parts under its mutual gravity, as in LIPAD; disrupted bodies lose 
         !! it, as in LIPAD, which removes their encounter
         implicit none
         integer(I4B), intent(in) :: status
            !! Collision status given to the collider (`HIT_AND_RUN_PURE` or `DISRUPTED`)
         logical,      intent(in) :: lencounter
            !! .true. to put the pair back in the encounter list
         integer(I4B) :: j, ia, ib, n0
         integer(I8B) :: k
         logical, dimension(:), allocatable :: lpair
         select type(pl => self%pl)
         class is (lipad_pl)
            do j = 1, 2
               ib = self%collider%impactors%id(j)
               pl%status(ib) = ACTIVE
               pl%ldiscard(ib) = .false.
               pl%lcollision(ib) = .false.
               call pl%info(ib)%set_value(status="ACTIVE")
            end do
            if (lencounter) then
               ia = self%collider%impactors%id(1)
               ib = self%collider%impactors%id(2)
               associate(col => self%plpl_collision, enc => self%plpl_encounter)
                  allocate(lpair(col%nenc))
                  lpair(:) = .false.
                  do k = 1_I8B, col%nenc
                     lpair(k) = ((col%index1(k) == ia) .and. (col%index2(k) == ib)) .or. &
                                ((col%index1(k) == ib) .and. (col%index2(k) == ia))
                  end do
                  if (any(lpair(:))) then
                     n0 = int(enc%nenc, I4B)
                     call enc%append(col, lpair)
                     enc%status(n0 + 1:enc%nenc) = ACTIVE
                  end if
               end associate
            end if
         end select
         self%collider%status = status
      end subroutine keep_both

      subroutine save_snapshot(stage)
         !! author: David A. Minton
         !!
         !! Keeps the states of the pair before and after the collision for the collision history, as the bounce model
         !! of Swiftest does
         implicit none
         character(len=*), intent(in) :: stage
            !! "before" or "after" the collision
         logical, dimension(:), allocatable :: lmask
         select type(pl => self%pl)
         class is (lipad_pl)
            allocate(lmask(pl%nbody))
            lmask(:) = .false.
            lmask(self%collider%impactors%id(:)) = .true.
            if (stage == "before") then
               select type(before => self%collider%before)
               class is (swiftest_nbody_system)
                  if (allocated(before%pl)) deallocate(before%pl)
                  allocate(before%pl, mold=pl)
                  call pl%spill(before%pl, lmask, ldestructive=.false.)
               end select
            else
               select type(after => self%collider%after)
               class is (swiftest_nbody_system)
                  if (allocated(after%pl)) deallocate(after%pl)
                  allocate(after%pl, mold=pl)
                  call pl%spill(after%pl, lmask, ldestructive=.false.)
               end select
            end if
         end select
      end subroutine save_snapshot

      subroutine log_pair(what, ia, ib)
         !! author: David A. Minton
         !!
         !! Writes the outcome to the collision log
         implicit none
         character(len=*), intent(in) :: what
            !! Outcome that starts the message
         integer(I4B),     intent(in) :: ia, ib
            !! Indices of the two bodies in `pl`
         character(len=STRMAX) :: message
         select type(pl => self%pl)
         class is (lipad_pl)
            write(message, '(A," ",A," and ",A," (embryo fragmentation)")') what, trim(adjustl(pl%info(ia)%name)), &
                                                                           trim(adjustl(pl%info(ib)%name))
         end select
         call log_message(message)
      end subroutine log_pair

   end subroutine lipad_emfrag_collide_system


   module subroutine lipad_emfrag_update_system(self, param, t)
      !! author: David A. Minton
      !!
      !! Completes the pending exchanges of mass of bounced pairs that have separated by more than SEPFAC times the sum of
      !! their radii, as LIPAD does at the start of each step (emfrac_update). Momentum is conserved and the relative
      !! velocity is kept.
      !!
      !! Without generated tracers, the impactor's mass becomes the ejecta and the target gets the rest. A body that ends
      !! below the tracer threshold becomes a tracer, whose planetesimals were sized at the bounce.
      !!
      !! With LIPAD_EMFRAG_GENERATE, the ejecta are divided into tracers: the impactor becomes one, and the others are
      !! made next to it, with the same velocity plus a random part of LIPAD_EMFRAG_VFRAG times the circular speed. Each
      !! gets planetesimals of a size drawn from the fragment distribution of the collision. After a disruption the new
      !! tracers are made right away, around either body.
      !!
      !! The changes in energy, angular momentum and mass are booked in the "embryo_fragmentation" ledger entry, along
      !! with those of reclassifying bodies that collisions turned into tracers (lemfrag_reclassify).
      !!
      !! Adapted from Hal Levison's LIPAD routines emfrac_update_nogen, emfrac_update_gen, and emfrac_genTr
      !! (swift_lipadBC.f)
      implicit none
      ! Arguments
      class(lipad_nbody_system),  target, intent(inout) :: self
         !! LIPAD nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      ! Internals
      integer(I4B) :: npl, i, j, k, n, ngen, nadd, id, ip, itry, iapply
      integer(I4B), dimension(:), allocatable :: itarget
      integer(I8B) :: tword
      real(DP) :: GMtiny, mtiny, mtr, mpair, mej, mleft, mtot_frag, E_before, GM_before, GM_after, deficit, ratmf, rnew
      real(DP) :: po, vc
      real(DP), dimension(NDIM) :: ptot, vr, L_before, z, xrel, vrel
      logical, dimension(:), allocatable :: lapply, lsource
      logical :: ldisrupt
      class(lipad_pl), allocatable :: adds
      character(len=NAMELEN) :: newname
      character(*), parameter :: FRAGFMT = '("Newbody",I0.7)'

      if (.not. self%lipad_param%lemfrag) return
      select type(pl => self%pl)
      class is (lipad_pl)
      associate(lp => self%lipad_param, cb => self%cb)
         npl = pl%nbody
         if (npl == 0) return
         GMtiny = param%GMTINY
         mtiny = GMtiny / param%GU
         mtr = mtiny * (1.0_DP - EMFRAG_TINY)
         tword = time_word(t)

         ! Find the exchanges that are due: the pair has separated, or both bodies were disrupted
         allocate(lapply(npl), itarget(npl))
         lapply(:) = .false.
         itarget(:) = 0
         do j = 1, npl
            if (pl%emfrag_partner(j) == 0) cycle
            i = findloc(pl%id(1:npl), pl%emfrag_partner(j), dim=1)
            if (i == 0) then
               ! The target is gone (it merged with another body): the exchange is dropped
               call clear(j)
               cycle
            end if
            if (pl%emfrag_mass(j) < 0.0_DP) then
               ! The exchange is done: the pair may collide again once it no longer recedes within one step's travel
               xrel(:) = pl%rh(:, j) - pl%rh(:, i)
               vrel(:) = pl%vh(:, j) - pl%vh(:, i)
               if ((dot_product(xrel, vrel) <= 0.0_DP) .or. (norm2(xrel) > norm2(vrel) * param%dt)) call clear(j)
               cycle
            end if
            itarget(j) = i
            ldisrupt = lp%lemfrag_generate .and. (pl%Gmass(i) <= GMtiny) .and. (pl%Gmass(j) <= GMtiny)
            lapply(j) = ldisrupt .or. (norm2(pl%rh(:, j) - pl%rh(:, i)) > SEPFAC * (pl%radius(i) + pl%radius(j)))
         end do
         if (.not. (any(lapply(:)) .or. self%lemfrag_reclassify)) return

         if (param%lenergy) then
            call self%get_energy_and_momentum(param)
            E_before = self%te
            L_before(:) = self%L_total(:)
         end if
         GM_before = sum(pl%Gmass(1:npl), pl%status(1:npl) /= INACTIVE)

         allocate(adds, mold=pl)
         call adds%setup(0, param)
         nadd = 0
         do iapply = 1, npl
            if (.not. lapply(iapply)) cycle
            j = iapply
            i = itarget(j)
            ldisrupt = lp%lemfrag_generate .and. (pl%Gmass(i) <= GMtiny) .and. (pl%Gmass(j) <= GMtiny)
            mej = pl%emfrag_mass(j)

            if (.not. lp%lemfrag_generate) then
               call exchange(i, j, mej)
               if (pl%Gmass(j) < GMtiny) call set_radius_ps(j, pl%emfrag_radius_ps(j))
               call log_pair("Exchange of mass after the bounce of", i, j)
               call mark_done(j, pl%id(i))
               cycle
            end if

            ! Count the tracers the ejecta make, as LIPAD does: the impactor becomes one, and more are made while over a
            ! tracer's mass is left
            if (ldisrupt) then
               mleft = mej - pl%mass(j)
               mtot_frag = mej + mtr
            else
               mleft = mej - mtr
               mtot_frag = pl%mass(i) + pl%mass(j)
            end if
            ngen = 0
            do while (mleft > mtiny)
               ngen = ngen + 1
               mleft = mleft - mtr
            end do

            if (.not. ldisrupt) then
               call exchange(i, j, (ngen + 1) * mtr)
               ! The impactor is one of the tracers, and the others are copies of it
               pl%Gmass(j) = param%GU * mtr
               pl%mass(j) = mtr
               call set_tracer(j)
               call set_radius_ps(j, pl%emfrag_radius_ps(j))
            end if
            ! The generated tracers are copies of the impactor, so they keep the target as partner too
            call mark_done(j, pl%id(i))

            if (ngen > 0) then
               allocate(lsource(npl))
               lsource(:) = .false.
               lsource(j) = .true.
               do n = 1, ngen
                  call adds%append(pl, lsource)
                  k = adds%nbody
                  ip = j
                  if (ldisrupt .and. (uniform(n, 0) < 0.5_DP)) ip = i

                  ! Planetesimal size from the fragment distribution, smaller than a tracer
                  do itry = 1, NFTRY
                     call get_fragment(pl%emfrag_q(j), uniform(n, itry), deficit, ratmf)
                     rnew = lipad_emfrag_ps_radius(lp, mtot_frag * ratmf)
                     if (rnew <= lp%radius_ps_max) exit
                  end do
                  rnew = min(rnew, lp%radius_ps_max)

                  z(:) = gaussian(n, 0)
                  adds%rh(:, k) = pl%rh(:, ip) * (1.0_DP + FXOFF * z(:))
                  po = sqrt(pl%rh(1, ip)**2 + pl%rh(2, ip)**2)
                  vc = sqrt(cb%Gmass / po)
                  z(:) = gaussian(n, 1)
                  adds%vh(:, k) = pl%vh(:, ip) + lp%emfrag_vfrag * vc * z(:)
                  adds%Gmass(k) = param%GU * mtr
                  adds%mass(k) = mtr
                  adds%density(k) = lp%density_ps
                  adds%radius(k) = (3 * mtr / (4 * PI * lp%density_ps))**THIRD
                  adds%radius_ps(k) = rnew
                  adds%mass_ps(k) = 4 * PI * lp%density_ps * rnew**3 / 3
                  adds%mass_ps_comp(k) = 0.0_DP
                  adds%migr_count(k) = 0
                  adds%migr_accel(k) = 0.0_DP
                  if (size(adds%migr_dadt, 1) > 0) adds%migr_dadt(:, k) = 0.0_DP
                  self%maxid = self%maxid + 1
                  adds%id(k) = self%maxid
                  adds%status(k) = ACTIVE
                  write(newname, FRAGFMT) adds%id(k)
                  call adds%info(k)%set_value(name=newname, status="ACTIVE", origin_type="Fragmentation", origin_time=t, &
                                              origin_rh=adds%rh(:, k), origin_vh=adds%vh(:, k), parent_id=pl%id(i))
               end do
               deallocate(lsource)
               nadd = nadd + ngen
            end if
            call log_pair("Exchange of mass and generation of tracers after the collision of", i, j)
         end do

         ! Re-sort the bodies, add the generated tracers, and bring the classes and encounter lists up to date
         if (nadd > 0) then
            if (allocated(self%pl_adds)) deallocate(self%pl_adds)
            allocate(self%pl_adds, source=adds)
         end if
         call pl%rearray(self, param)
         if (allocated(self%pl_adds)) call self%pl_adds%setup(0, param)
         call pl%rh2rb(cb)
         call pl%vh2vb(cb)
         call pl%set_rhill(cb)
         call pl%classify(param, lp)
         self%lemfrag_reclassify = .false.
         self%lfield_current = .false.

         GM_after = sum(pl%Gmass(1:pl%nbody), pl%status(1:pl%nbody) /= INACTIVE)
         if (param%lenergy) then
            call self%get_energy_and_momentum(param)
            id = self%get_ledger_id("embryo_fragmentation")
            call self%book_ledger(id, dE=self%te - E_before, dL=self%L_total(:) - L_before(:), dGM=GM_after - GM_before)
         end if
      end associate
      end select

      return

   contains

      subroutine exchange(it, ie, mej_new)
         !! author: David A. Minton
         !!
         !! The impactor ie takes the mass mej_new from the pair and the target it the rest, conserving momentum and keeping
         !! the relative velocity
         implicit none
         integer(I4B), intent(in) :: it, ie
            !! Indices in `pl` of the target and of the impactor
         real(DP),     intent(in) :: mej_new
            !! Mass the impactor ends with
         real(DP) :: mt_new
         select type(pl => self%pl)
         class is (lipad_pl)
            mpair = pl%mass(it) + pl%mass(ie)
            mt_new = mpair - mej_new
            ptot(:) = pl%mass(it) * pl%vh(:, it) + pl%mass(ie) * pl%vh(:, ie)
            vr(:) = pl%vh(:, ie) - pl%vh(:, it)
            pl%vh(:, it) = (ptot(:) - mej_new * vr(:)) / mpair
            pl%vh(:, ie) = vr(:) + pl%vh(:, it)
            ! Radii scale as the cube root of the mass (tracers are then given the planetesimal density by set_tracer)
            pl%radius(it) = pl%radius(it) * (mt_new / pl%mass(it))**THIRD
            pl%radius(ie) = pl%radius(ie) * (mej_new / pl%mass(ie))**THIRD
            pl%mass(it) = mt_new
            pl%Gmass(it) = param%GU * mt_new
            pl%mass(ie) = mej_new
            pl%Gmass(ie) = param%GU * mej_new
            call set_tracer(it)
            call set_tracer(ie)
         end select
      end subroutine exchange

      subroutine set_tracer(ib)
         !! author: David A. Minton
         !!
         !! A body that is now below the tracer threshold gets the density of the planetesimals, as all tracers have
         implicit none
         integer(I4B), intent(in) :: ib
            !! Index of the body in `pl`
         select type(pl => self%pl)
         class is (lipad_pl)
            if (pl%Gmass(ib) < GMtiny) then
               pl%density(ib) = self%lipad_param%density_ps
               pl%radius(ib) = (3 * pl%mass(ib) / (4 * PI * pl%density(ib)))**THIRD
               ! A body that has just become a tracer stands for a single planetesimal until it gets a size
               if (pl%lipad_class(ib) /= LIPAD_CLASS_TRACER .and. pl%lipad_class(ib) /= LIPAD_CLASS_DUST) &
                  call set_radius_ps(ib, pl%radius(ib))
            end if
         end select
      end subroutine set_tracer

      subroutine set_radius_ps(ib, r)
         !! author: David A. Minton
         !!
         !! Gives body ib planetesimals of radius r
         implicit none
         integer(I4B), intent(in) :: ib
            !! Index of the body in `pl`
         real(DP),     intent(in) :: r
            !! Planetesimal radius; nothing changes if it is not positive
         select type(pl => self%pl)
         class is (lipad_pl)
            if (r <= 0.0_DP) return
            pl%radius_ps(ib) = r
            pl%mass_ps(ib) = 4 * PI * pl%density(ib) * r**3 / 3
            pl%mass_ps_comp(ib) = 0.0_DP
         end select
      end subroutine set_radius_ps

      subroutine mark_done(ib, idt)
         !! author: David A. Minton
         !!
         !! The exchange of body ib with target idt is done, but the pair must not collide while it recedes
         implicit none
         integer(I4B), intent(in) :: ib, idt
            !! Index of the impactor in `pl`, and id of its target
         select type(pl => self%pl)
         class is (lipad_pl)
            pl%emfrag_partner(ib) = idt
            pl%emfrag_mass(ib) = -1.0_DP
            pl%emfrag_radius_ps(ib) = -1.0_DP
         end select
      end subroutine mark_done

      subroutine clear(ib)
         !! author: David A. Minton
         !!
         !! Removes the pending exchange of body ib
         implicit none
         integer(I4B), intent(in) :: ib
            !! Index of the body in `pl`
         select type(pl => self%pl)
         class is (lipad_pl)
            pl%emfrag_partner(ib) = 0
            pl%emfrag_mass(ib) = 0.0_DP
            pl%emfrag_radius_ps(ib) = -1.0_DP
            pl%emfrag_q(ib) = 0.0_DP
         end select
      end subroutine clear

      function uniform(n, draw) result(u)
         !! author: David A. Minton
         !!
         !! Uniform deviate number draw for generated tracer n of the current pair
         implicit none
         integer(I4B), intent(in) :: n, draw
            !! Index of the generated tracer, and of the draw
         real(DP)                 :: u
            !! Uniform deviate in the open interval (0, 1)
         integer(I8B), dimension(4) :: bits
         bits = philox(n, draw)
         u = lipad_kernel_uniform53(bits(1), bits(2))
      end function uniform

      function gaussian(n, draw) result(z)
         !! author: David A. Minton
         !!
         !! Three normal deviates for generated tracer n of the current pair (Box-Muller)
         implicit none
         integer(I4B), intent(in) :: n, draw
            !! Index of the generated tracer, and of the pair of draws
         real(DP), dimension(NDIM) :: z
            !! Three standard normal deviates
         integer(I8B), dimension(4) :: bits
         real(DP) :: u1, u2, u3, u4
         bits = philox(n, NFTRY + 1 + 2 * draw)
         u1 = lipad_kernel_uniform53(bits(1), bits(2))
         u2 = lipad_kernel_uniform53(bits(3), bits(4))
         bits = philox(n, NFTRY + 2 + 2 * draw)
         u3 = lipad_kernel_uniform53(bits(1), bits(2))
         u4 = lipad_kernel_uniform53(bits(3), bits(4))
         z(1) = sqrt(-2 * log(u1)) * cos(2 * PI * u2)
         z(2) = sqrt(-2 * log(u1)) * sin(2 * PI * u2)
         z(3) = sqrt(-2 * log(u3)) * cos(2 * PI * u4)
      end function gaussian

      function philox(n, draw) result(bits)
         !! author: David A. Minton
         !!
         !! Random words for deviate draw of generated tracer n of the pair (i, j)
         implicit none
         integer(I4B), intent(in)   :: n, draw
            !! Index of the generated tracer, and of the draw
         integer(I8B), dimension(4) :: bits
            !! Four random words in [0, 2**32)
         select type(pl => self%pl)
         class is (lipad_pl)
            bits = lipad_kernel_philox4x32([int(pl%id(i), I8B), int(pl%id(j), I8B), &
                                            int(STREAM_EMFRAG_UPDATE, I8B) * 65536_I8B + int(draw, I8B), &
                                            ieor(tword, int(n, I8B) * int(DRAW_STRIDE, I8B))], self%lipad_param%rng_key)
         end select
      end function philox

      subroutine log_pair(what, ia, ib)
         !! author: David A. Minton
         !!
         !! Writes the event to the collision log
         implicit none
         character(len=*), intent(in) :: what
            !! Event that starts the message
         integer(I4B),     intent(in) :: ia, ib
            !! Indices of the two bodies in `pl`
         character(len=STRMAX) :: message
         select type(pl => self%pl)
         class is (lipad_pl)
            write(message, '(A," ",A," and ",A," (embryo fragmentation)")') what, trim(adjustl(pl%info(ia)%name)), &
                                                                           trim(adjustl(pl%info(ib)%name))
         end select
         call log_message(message)
      end subroutine log_pair

   end subroutine lipad_emfrag_update_system


   function lipad_emfrag_ps_radius(lp, mfrag) result(r)
      !! author: David A. Minton
      !!
      !! Planetesimal radius of a fragment of mass mfrag, at the density of the planetesimals. Fragments below the smallest
      !! fragment radius become dust, as in the collisions between tracers (lipad_collide_size_evol).
      implicit none
      type(lipad_parameters), intent(in) :: lp
         !! LIPAD run configuration parameters
      real(DP),               intent(in) :: mfrag
         !! Mass of the fragment
      real(DP)                           :: r
         !! Planetesimal radius

      r = (3 * max(mfrag, 0.0_DP) / (4 * PI * lp%density_ps))**THIRD
      if (r < lp%radius_frag_min) r = lp%radius_dust

      return
   end function lipad_emfrag_ps_radius


   subroutine get_fragment(ratq, u, deficit, ratmf)
      !! author: David A. Minton
      !!
      !! The outcome of a collision with Q/Q*_D = ratq: the fraction of the colliding mass that does not end in the largest
      !! remnant (deficit), and the mass fraction of a fragment drawn from the fragment distribution with the uniform
      !! deviate u (ratmf, zero if the distribution is degenerate). Below Q*_D the deficit is found directly as Q / 2 Q*_D,
      !! which keeps it accurate for gentle collisions.
      !!
      !! Adapted from Martin J. Duncan's LIPAD routine size_getfrag (swift_lipadBC.f)
      implicit none
      real(DP), intent(in)  :: ratq
         !! Ratio of the specific impact energy to Q*_D
      real(DP), intent(in)  :: u
         !! Uniform deviate
      real(DP), intent(out) :: deficit
         !! 1 - M_lr / M_tot
      real(DP), intent(out) :: ratmf
         !! Mass fraction of a fragment
      ! Internals
      real(DP) :: mlr, mlf, qpow

      call lipad_kernel_fragment_parameters(ratq, mlr, mlf, qpow)
      if (ratq <= 1.0_DP) then
         deficit = 0.5_DP * ratq
      else
         deficit = 1.0_DP - mlr
      end if
      ratmf = lipad_kernel_fragment_mass_icdf(u, qpow, mlr, mlf)

      return
   end subroutine get_fragment


   pure function time_word(t) result(word)
      !! author: David A. Minton
      !!
      !! A 32-bit counter word that names the time t, from the bits of its floating-point value
      implicit none
      real(DP),     intent(in) :: t
         !! Time
      integer(I8B)             :: word
         !! Counter word in [0, 2**32)
      ! Internals
      integer(I8B), parameter :: MASK32 = 4294967295_I8B
      integer(I8B) :: bits

      bits = transfer(t, bits)
      word = iand(ieor(bits, ishft(bits, -32)), MASK32)

      return
   end function time_word


   subroutine log_message(message)
      !! author: David A. Minton
      !!
      !! Writes a line to the collision log
      implicit none
      character(len=*), intent(in) :: message
         !! The line

      call swiftest_io_log_one_message(COLLISION_LOG_OUT, trim(message))

      return
   end subroutine log_message

end submodule s_lipad_emfrag
