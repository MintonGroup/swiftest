      ! The body of the small-system fast path of Helio (see helio_fast_steps), written once for every lane count: it is
      ! included in one subroutine per count, each of which declares the parameter NL, so that each is compiled for
      ! its own fixed-size arrays. It takes systems of at most NL massive bodies. What does not depend on the
      ! integrator is in the swiftest_fast_*.inc files it includes (see swiftest_fast_decl.inc).
      !
      ! It is the fast path of SyMBA too (see symba_fast_steps), whose steps without close encounters are Helio's, in
      ! the subroutines that declare the parameter LSYMBA true: each step is first checked for encounters as
      ! symba_encounter_check_pl checks it, and one that may have any is undone and left to the normal path; the bodies
      ! of a pair closer than the sum of their radii do not pull each other, and neither do two semi-interacting bodies
      ! (swiftest_kick_getacch_int_all_tri_rad_pl); and the barycentric velocities are kept through the discard pass.
      ! What SyMBA resets after each step its own driver does after the kernel.
      !
      ! It takes test particles along, each in its own lane: Helio's particles have no encounters with the bodies, and in
      ! SyMBA a step in which a particle may come within a body's encounter radius is left to the normal path, as one in
      ! which two bodies may meet.
      ! Arguments
      class(helio_nbody_system),  target, intent(inout) :: self
         !! Helio nbody system object
      class(swiftest_parameters),         intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                       intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                       intent(out)   :: ndone
         !! The number of steps taken
      ! Internals
      logical, parameter :: LBARY = .true.
         !! The kicks are to barycentric velocities
      logical, parameter :: LRAD = LSYMBA
         !! The bodies of a pair closer than the sum of their radii do not pull each other (SyMBA)
      logical, parameter :: LFUSE = .not. LSYMBA
         !! The closing spin half-step of each step is combined with the opening one of the next (not in SyMBA, whose
         !! normal path takes it at the end of the step)
      logical, parameter :: LTP = .true.
         !! The test particles are taken along
      include "../swiftest/swiftest_fast_decl.inc"
      ! The barycentric velocities, carried from one step to the next, and at the start of the step being taken
      real(DP), dimension(NL) :: vbx, vby, vbz, vbx0, vby0, vbz0
      ! The positions of the opening and the closing kick of the step being taken, and of the last step kept, which are
      ! the positions at the ends of the step for the normal path (helio_kick_vb_pl)
      real(DP), dimension(NL) :: rkx, rky, rkz, rqx, rqy, rqz, rex, rey, rez
      ! The G m of the Kepler drift (the central body's) and the factor of GR
      real(DP), dimension(NL) :: muk, cgr
      ! The central body's barycentric velocity, now, at the start of the step, and at the start of the step being taken,
      ! and the momentum of the bodies over the central body's mass in the linear drifts of the step being taken and of
      ! the last step kept
      real(DP), dimension(NDIM) :: cbv, cbv0, cbv_beg, ptb, pte, ptbk, ptek
      ! SyMBA: of each body, its encounter radius from its free fall over a step and its Hill factor, which do not change
      ! from step to step (symba_util_set_rhill_shell), and its encounter radius in the step being taken
      ! (symba_util_shell_radius_pl); and the number of fully interacting bodies, which come first
      real(DP), dimension(NL) :: rff, hfac, renc
      integer(I4B) :: nplm
      ! SyMBA: whether these steps start the qmin bookkeeping
      logical :: lperi0
      ! Whether the discard pass of the test particles takes the barycentric velocities anew from the heliocentric ones
      ! (swiftest_discard_tp), and whether test particles start afresh or the central spin turns
      logical :: ltpbary, ltpfirst, ltpturn, lok_all

      ndone = 0
      lperi0 = .false.

      select type(pl => self%pl)
      class is (helio_pl)
      select type(cb => self%cb)
      class is (helio_cb)
         include "../swiftest/swiftest_fast_setup.inc"

         lfirst = pl%lfirst
         ! SyMBA sets the flags of the bodies and the particles from the run's at the start of each step
         ! (symba_step_reset_system)
         if (LSYMBA) lfirst = lfirst .or. param%lfirstkick
         include "../swiftest/swiftest_fast_load.inc"
         ! The barycentric velocities: taken from the heliocentric ones in the first step of a run or after a restart, or
         ! after the bodies changed (helio_step_pl_begin), and carried otherwise
         cbv(:) = cb%vb(:)
         do j = 1, NL
            if (j <= n) then
               vbx(j) = pl%vb(1, j); vby(j) = pl%vb(2, j); vbz(j) = pl%vb(3, j)
               muk(j) = cb%Gmass
            else
               vbx(j) = 0.0_DP; vby(j) = 0.0_DP; vbz(j) = 0.0_DP
               muk(j) = 1.0_DP
            end if
         end do
         ptbk(:) = cb%ptbeg(:)
         ptek(:) = cb%ptend(:)

         include "../swiftest/swiftest_fast_setup2.inc"


         if (LSYMBA) then
            ! The pericenter pass that starts the qmin bookkeeping (symba_discard_peri_pl) clears the flags before it
            ! advances them, so that no body is taken as just past pericenter
            lperi0 = lqmin .and. self%lfirst_peri
            if (lperi0) isperi(1:n) = 0
            ! The semi-interacting bodies (those after the first nplm) do not pull one another, and no pair pulls when
            ! closer than the sum of their radii
            nplm = pl%nplm
            rlim2(:, :) = 0.0_DP
            do i = 1, NL
               do j = 1, NL
                  if (min(i, j) > nplm) wpair(j, i) = 0.0_DP
                  if ((i <= n) .and. (j <= n)) rlim2(j, i) = (pl%radius(i) + pl%radius(j))**2
               end do
            end do
            ! The free-fall radius of symba_util_shell_radius, and the Hill factor of symba_util_set_rhill_shell
            rff(:) = 0.0_DP
            hfac(:) = 0.0_DP
            do j = 1, n
               rff(j) = max(gm(j), 0.0_DP)**THIRD * (SYMBA_SHELL_G1 * abs(dt))**(2 * THIRD)
               if (gmcb > 0.0_DP) hfac(j) = (max(gm(j), 0.0_DP) / (3 * gmcb))**THIRD
            end do
         end if

         cgr(:) = 2 * (-mu(:)**2 * param%inv_c2) * w(:)
         if (LSYMBA .and. (.not. ltide)) then
            call set_renc()
            if (param%lclose_plpl) then
               if (lencounter()) return
            end if
            if (ntp > 0) then
               if (tp_encounter_raw()) return
            end if
         end if
         ltpbary = .false.
         ltpfirst = .false.
         ltpturn = .false.
         if (ntp > 0) then
            call tp_load()
            ltpbary = ltrmin .or. ltrmax .or. ltrmaxu
            ltpfirst = self%tp%lfirst .or. lfirst
            ltpturn = swiftest_obl_spin_turns(self, param)
         end if

         do k = 1, nmax
            vbx0(:) = vbx(:); vby0(:) = vby(:); vbz0(:) = vbz(:); cbv0(:) = cbv(:)
            if (ntp > 0) call tp_save()
            include "../swiftest/swiftest_fast_open.inc"
            ! The barycentric velocities are taken from the heliocentric ones at the start of every step
            ! (helio_step_pl_begin); SyMBA checks its encounters with those the bodies had, unless the tides changed them
            ! (helio_util_mark_state_changed_system), and takes them anew after
            if (ltide .or. (.not. LSYMBA)) call to_vb()

            ! SyMBA: a step in which a pair of bodies may meet, or a test particle may come within a body's encounter
            ! radius, is left to the normal path (symba_step_orbits)
            if (LSYMBA) then
               if ((k > 1) .or. ltide) then
                  call set_renc()
                  if (param%lclose_plpl) then
                     if (lencounter()) then
                        call undo()
                        exit
                     end if
                  end if
                  if (ntp > 0) then
                     if (tp_encounter()) then
                        call undo()
                        exit
                     end if
                  end if
               end if
               call to_vb()
            end if
            cbv_beg(:) = cbv(:)

            ! The first half of the step (helio_step_pl_begin): the kick at the start-of-step positions (reusing the
            ! previous closing kick's accelerations), the linear drift, the GR position kick and the Kepler drift, each
            ! body's step scaled by its orbital energy (swiftest_drift_all)
            rkx(:) = rx(:); rky(:) = ry(:); rkz(:) = rz(:)
            if ((lfirst .and. (k == 1)) .or. lturn .or. lfresh) call accelerations(tstep)
            if (lobl) call cb_kick(1, tstep)
            do j = 1, NL
               vbx(j) = vbx(j) + ax(j) * dth
               vby(j) = vby(j) + ay(j) * dth
               vbz(j) = vbz(j) + az(j) * dth
            end do
            if (lbook_ext) call book_ext_kick()
            call lin_drift(ptb)
            if (lgr) then
               call p4(dth)
               do j = 1, NL
                  rmag = sqrt(rx(j) * rx(j) + ry(j) * ry(j) + rz(j) * rz(j))
                  vmag2 = vbx(j) * vbx(j) + vby(j) * vby(j) + vbz(j) * vbz(j)
                  energy = 0.5_DP * vmag2 - muk(j) / rmag
                  cdt(j) = dt * (1.0_DP + 3 * inv_c2 * energy)
               end do
            end if
            call kepler_drift_nl(muk, rx, ry, rz, vbx, vby, vbz, dt, cdt, lgr, lok_all)
            if (.not. lok_all) then
               call undo()
               exit
            end if

            ! The second half (helio_step_pl_end): the GR position kick, the linear drift, the closing kick at the
            ! end-of-step positions, and the heliocentric velocities
            if (lgr) call p4(dth)
            call lin_drift(pte)
            lrp = .false.
            call accelerations(tstep + dt)
            rqx(:) = rx(:); rqy(:) = ry(:); rqz(:) = rz(:)
            if (lobl) call cb_kick(2, tstep + dt)
            do j = 1, NL
               vbx(j) = vbx(j) + ax(j) * dth
               vby(j) = vby(j) + ay(j) * dth
               vbz(j) = vbz(j) + az(j) * dth
            end do
            if (lbook_ext) call book_ext_kick()
            call to_vh()

            ! The closing half-step of the tides
            if (ltide) then
               call tides(.false.)
               call to_vb()
            end if

            ! The test particles' step, after the bodies' (whm_step_orbits). One that fails to drift, or might be
            ! discarded, sends the step to the normal path.
            if (ntp > 0) then
               if (.not. tp_step()) then
                  call undo()
                  exit
               end if
            end if

            include "../swiftest/swiftest_fast_close.inc"
            ! The discard pass takes the barycentric state from the heliocentric one when it uses it (swiftest_discard_pl,
            ! and swiftest_discard_tp, which SyMBA's particles take too)
            if ((lrmaxu .and. (.not. LSYMBA)) .or. ltpbary) call to_vb_h2b()
            if (ltpbary) call tp_h2b()
            rbx(:) = rkx(:); rby(:) = rky(:); rbz(:) = rkz(:)
            rex(:) = rqx(:); rey(:) = rqy(:); rez(:) = rqz(:)
            ptbk(:) = ptb(:); ptek(:) = pte(:)
         end do

         if (ndone == 0) return
         pl%lfirst = .false.
         if (LSYMBA .and. lperi0) self%lfirst_peri = .false.

         ! Write back what the normal path keeps between steps
         do j = 1, n
            pl%vb(1, j) = vbx(j); pl%vb(2, j) = vby(j); pl%vb(3, j) = vbz(j)
            rbeg(1, j) = rbx(j); rbeg(2, j) = rby(j); rbeg(3, j) = rbz(j)
            rend(1, j) = rex(j); rend(2, j) = rey(j); rend(3, j) = rez(j)
         end do
         cb%vb(:) = cbv(:)
         cb%ptbeg(:) = ptbk(:)
         cb%ptend(:) = ptek(:)
         include "../swiftest/swiftest_fast_writeback.inc"
         ! The barycentric state, which the discard pass keeps up to date when it uses it (SyMBA's driver keeps its own)
         if (lrmaxu .and. (.not. LSYMBA)) call pl%h2b(cb)
         if (ntp > 0) call tp_writeback()
      end select
      end select

      return

   contains

      include "../swiftest/swiftest_fast_procs.inc"


      include "../swiftest/swiftest_fast_kepler.inc"


      subroutine p4(h)
         !! GR position kick of the heliocentric positions with the barycentric velocities (helio_gr_p4_pl)
         implicit none
         real(DP), intent(in) :: h
         integer(I4B) :: l

         do l = 1, NL
            call p4_one(inv_c2, rx(l), ry(l), rz(l), vbx(l), vby(l), vbz(l), h)
         end do
      end subroutine p4


      subroutine accelerations(tacc)
         !! The accelerations of a kick (helio_kick_getacch_pl): the interactions of the bodies, the central body's zonal
         !! field without its reflex, GR in heliocentric coordinates, and the external perturbers
         implicit none
         real(DP), intent(in) :: tacc
            !! The time of the accelerations
         integer(I4B) :: l

         ax(:) = 0.0_DP; ay(:) = 0.0_DP; az(:) = 0.0_DP
         call add_pairwise()

         ! The zonal field (swiftest_non_spherical_cb_acc_pl with lreflex false)
         if (lobl) then
            call zonal_field()
            call add_zonal(1.0_DP)
         end if

         ! GR (swiftest_gr_kick_getacch_body)
         if (lgr) then
            do l = 1, NL
               call gr_acc_one(cgr(l), rx(l), ry(l), rz(l), agx(l), agy(l), agz(l))
               ax(l) = ax(l) + agx(l)
               ay(l) = ay(l) + agy(l)
               az(l) = az(l) + agz(l)
            end do
         end if

         ! The external perturbers (swiftest_kick_accel_extra_pl, swiftest_ext_pert_acc with lbary)
         if (lext) then
            call ext_accelerations(tacc)
            do l = 1, n
               ax(l) = ax(l) + aex(l)
               ay(l) = ay(l) + aey(l)
               az(l) = az(l) + aez(l)
            end do
         end if
      end subroutine accelerations


      subroutine lin_drift(pt)
         !! The linear drift of the positions by the bodies' momentum over the central body's mass, over half a step
         !! (helio_drift_linear_pl)
         implicit none
         real(DP), dimension(NDIM), intent(out) :: pt
            !! The momentum over the central body's mass
         integer(I4B) :: l

         pt(:) = 0.0_DP
         do l = 1, n
            pt(1) = pt(1) + gm(l) * vbx(l)
            pt(2) = pt(2) + gm(l) * vby(l)
            pt(3) = pt(3) + gm(l) * vbz(l)
         end do
         pt(:) = pt(:) / gmcb
         do l = 1, NL
            rx(l) = rx(l) + pt(1) * dth
            ry(l) = ry(l) + pt(2) * dth
            rz(l) = rz(l) + pt(3) * dth
         end do
         lrp = .false.
      end subroutine lin_drift


      subroutine to_vh()
         !! Barycentric to heliocentric velocities (swiftest_util_coord_vb2vh_pl)
         implicit none
         integer(I4B) :: l

         cbv(:) = 0.0_DP
         do l = n, 1, -1
            cbv(1) = cbv(1) - gm(l) * vbx(l) / gmcb
            cbv(2) = cbv(2) - gm(l) * vby(l) / gmcb
            cbv(3) = cbv(3) - gm(l) * vbz(l) / gmcb
         end do
         do l = 1, NL
            vx(l) = vbx(l) - cbv(1) * w(l)
            vy(l) = vby(l) - cbv(2) * w(l)
            vz(l) = vbz(l) - cbv(3) * w(l)
         end do
      end subroutine to_vh


      subroutine to_vb()
         !! Heliocentric to barycentric velocities (swiftest_util_coord_vh2vb_pl)
         implicit none
         integer(I4B) :: l
         real(DP) :: gsum

         gsum = gmcb + sum(gm(1:n))
         cbv(:) = 0.0_DP
         do l = 1, n
            cbv(1) = cbv(1) - gm(l) * vx(l)
            cbv(2) = cbv(2) - gm(l) * vy(l)
            cbv(3) = cbv(3) - gm(l) * vz(l)
         end do
         cbv(:) = cbv(:) / gsum
         do l = 1, NL
            vbx(l) = vx(l) + cbv(1) * w(l)
            vby(l) = vy(l) + cbv(2) * w(l)
            vbz(l) = vz(l) + cbv(3) * w(l)
         end do
      end subroutine to_vb


      subroutine to_vb_h2b()
         !! The barycentric velocities as the discard pass takes them from the heliocentric ones (swiftest_util_coord_h2b_pl)
         implicit none
         integer(I4B) :: l
         real(DP) :: gsum
         real(DP), dimension(NDIM) :: vtmp

         gsum = gmcb
         vtmp(:) = 0.0_DP
         do l = 1, n
            gsum = gsum + gm(l)
            vtmp(1) = vtmp(1) + gm(l) * vx(l)
            vtmp(2) = vtmp(2) + gm(l) * vy(l)
            vtmp(3) = vtmp(3) + gm(l) * vz(l)
         end do
         cbv(:) = -vtmp(:) / gsum
         do l = 1, NL
            vbx(l) = vx(l) + cbv(1) * w(l)
            vby(l) = vy(l) + cbv(2) * w(l)
            vbz(l) = vz(l) + cbv(3) * w(l)
         end do
      end subroutine to_vb_h2b


      subroutine set_renc()
         !! Compute the SyMBA encounter shell radius renc(1:n) from the current heliocentric positions.
         implicit none
         integer(I4B) :: l

         do l = 1, n
            renc(l) = max(rff(l), SYMBA_RHSCALE * sqrt(rx(l) * rx(l) + ry(l) * ry(l) + rz(l) * rz(l)) * hfac(l))
         end do
      end subroutine set_renc


      function lencounter() result(lany)
         !! Whether a pair of bodies may come within the sum of their encounter radii over the step, as
         !! symba_encounter_check_pl and encounter_check_one find it, with the margin of the discard tests on the radii
         !! (lmeet). Pairs of semi-interacting bodies are not checked.
         implicit none
         logical :: lany
         integer(I4B) :: l, m

         lany = .false.
         do l = 1, min(n, nplm)
            do m = l + 1, n
               lany = lmeet(rx(m) - rx(l), ry(m) - ry(l), rz(m) - rz(l), vbx(m) - vbx(l), vby(m) - vby(l), &
                            vbz(m) - vbz(l), ((renc(l) + renc(m)) * (1.0_DP + MARGIN))**2, tdir, abs(dt))
               if (lany) return
            end do
         end do
      end function lencounter


      subroutine undo()
         !! Restore the state at the start of the step being taken
         implicit none
         call undo_common()
         vbx(:) = vbx0(:); vby(:) = vby0(:); vbz(:) = vbz0(:); cbv(:) = cbv0(:)
         if (ntp > 0) call tp_undo()
      end subroutine undo


      include "../swiftest/swiftest_fast_tp.inc"


      include "../helio/helio_fast_tp.inc"
