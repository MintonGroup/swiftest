      ! The body of the small-system fast path of WHM (see whm_fast_steps) and RMVS (rmvs_fast_steps), written once for
      ! every lane count: it is included in one subroutine per count, each of which declares the parameter NL, so that
      ! each is compiled for its own fixed-size arrays, the logical parameter LRMVS, true for RMVS, and the parameter
      ! RENCSCALE, the encounter radius of RMVS in Hill radii. It takes systems of at most NL massive bodies, and test
      ! particles, each in its own lane. What does not depend on the integrator is in the swiftest_fast_*.inc files it
      ! includes (see swiftest_fast_decl.inc).
      ! Arguments
      class(whm_nbody_system),    target, intent(inout) :: self
         !! WHM nbody system object
      class(swiftest_parameters),         intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                       intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                       intent(out)   :: ndone
         !! The number of steps taken
      logical, dimension(:),              intent(in)    :: tplperi
         !! RMVS: whether pericenter tracking is active for each test particle (empty for WHM)
      integer(I4B), dimension(:),         intent(in)    :: tpplperP
         !! RMVS: index of the body each test particle last passed closest to (empty for WHM)
      ! Internals
      logical, parameter :: LBARY = .false.
         !! The kicks are to heliocentric velocities
      logical, parameter :: LRAD = .false.
         !! The bodies of a pair pull each other however close they are
      logical, parameter :: LFUSE = .not. LRMVS
         !! The closing spin half-step of each step is combined with the opening one of the next (not in RMVS, whose
         !! normal path takes it at the end of the step)
      logical, parameter :: LTP = .true.
         !! The test particles are taken along
      include "../swiftest/swiftest_fast_decl.inc"
      ! The Jacobi positions, carried from one step to the next, and at the start of the step being taken; the Jacobi
      ! velocities; and 1/r**3 in heliocentric and Jacobi coordinates
      real(DP), dimension(NL) :: xjx, xjy, xjz, xjx0, xjy0, xjz0, vjx, vjy, vjz, ir3h, ir3j
      ! Of each body, eta and the Jacobi mu, and the constants of the step, the masses being fixed: 1/eta, Gm/eta, the
      ! factor of the Jacobi term ah2 and of GR
      real(DP), dimension(NL) :: eta, muj, ieta, gmeta, c2, cgr
      ! The heliocentric positions at the start of the orbital step being taken, after the opening half-step of the
      ! tides, which the test particles' kick at the start of the step sees (pl%rbeg); RMVS: the velocities then
      ! (pl%vbeg), and the encounter radius of each body
      real(DP), dimension(NL) :: rsx, rsy, rsz, vsx, vsy, vsz, renc
      ! Whether the central body's spin turns the axis of its field, so that the test particles' accelerations at the
      ! start of each step are computed anew
      logical :: ltpturn, lok_all

      ndone = 0

      select type(pl => self%pl)
      class is (whm_pl)
      associate(cb => self%cb)
         include "../swiftest/swiftest_fast_setup.inc"
         ! RMVS: the encounter radii come from the Hill radii (rmvs_step_orbits)
         if (LRMVS .and. (ntp > 0)) then
            if (.not. allocated(pl%rhill)) return
         end if

         ! A step that starts afresh (the first of a run or after a restart, or after the bodies changed) takes the Jacobi
         ! coordinates from the heliocentric ones and computes the accelerations at its start (whm_kick_vh_pl)
         lfirst = pl%lfirst

         include "../swiftest/swiftest_fast_load.inc"
         include "../swiftest/swiftest_fast_setup2.inc"

         if (LRMVS .and. (ntp > 0)) then
            renc(:) = 0.0_DP
            do j = 1, n
               renc(j) = RENCSCALE * pl%rhill(j)
            end do
            if ((.not. ltide) .and. tp_encounter_raw()) return
         end if

         if (lfirst) call pl%h2j(cb)
         ! The Jacobi coordinates and masses of the bodies
         do j = 1, NL
            if (j <= n) then
               xjx(j) = pl%xj(1, j); xjy(j) = pl%xj(2, j); xjz(j) = pl%xj(3, j)
               eta(j) = pl%eta(j); muj(j) = pl%muj(j)
            else
               xjx(j) = real(j, DP); xjy(j) = 0.0_DP; xjz(j) = 0.0_DP
               eta(j) = 1.0_DP; muj(j) = 1.0_DP
            end if
            vjx(j) = vx(j); vjy(j) = vy(j); vjz(j) = vz(j)
         end do

         ieta(:) = 1.0_DP / eta(:)
         gmeta(:) = gm(:) * ieta(:)
         c2(1) = 0.0_DP
         do j = 2, NL
            c2(j) = gm(j) * cb%Gmass * ieta(j - 1) ! eta(j - 1) is the central body's and inner bodies' mass
         end do
         cgr(:) = 2 * (-muj(:)**2 * param%inv_c2) * w(:)
         if (ntp > 0) then
            call tp_load()
            ltpturn = swiftest_obl_spin_turns(self, param)
         end if

         do k = 1, nmax
            xjx0(:) = xjx(:); xjy0(:) = xjy(:); xjz0(:) = xjz(:)
            if (ntp > 0) call tp_save()
            include "../swiftest/swiftest_fast_open.inc"
            if (ntp > 0) rsx(:) = rx(:); if (ntp > 0) rsy(:) = ry(:); if (ntp > 0) rsz(:) = rz(:)

            ! RMVS: a test particle that may come within the encounter radius of a body over the step sends the step to
            ! the normal path (rmvs_encounter_check_tp)
            if (LRMVS .and. (ntp > 0)) then
               vsx(:) = vx(:); vsy(:) = vy(:); vsz(:) = vz(:)
               if ((k > 1) .or. ltide) then
                  if (tp_encounter()) then
                     call undo()
                     exit
                  end if
               end if
            end if

            ! Opening kick, with the accelerations at the end of the last step, unless the step starts afresh or the
            ! central body's spin turned the axis of its field since; then they are computed anew (whm_kick_vh_pl), so
            ! that a run restarted at any step takes the same steps. The spin takes the reaction to the field's torque.
            ! The Jacobi positions are taken from the heliocentric ones at the start of every step (whm_kick_vh_pl), so
            ! any output cadence takes the same path bit for bit
            call h2j()
            if ((lfirst .and. (k == 1)) .or. lturn .or. lfresh) call accelerations(tstep)
            if (lobl) call cb_kick(1, tstep)
            do j = 1, NL
               vx(j) = vx(j) + ax(j) * dth
               vy(j) = vy(j) + ay(j) * dth
               vz(j) = vz(j) + az(j) * dth
            end do
            if (lbook_ext) call book_ext_kick()

            ! Heliocentric to Jacobi velocities (whm_coord_vh2vj_pl)
            vjx(1) = vx(1); vjy(1) = vy(1); vjz(1) = vz(1)
            s1 = 0.0_DP; s2 = 0.0_DP; s3 = 0.0_DP
            do i = 2, n
               s1 = s1 + gm(i - 1) * vx(i - 1)
               s2 = s2 + gm(i - 1) * vy(i - 1)
               s3 = s3 + gm(i - 1) * vz(i - 1)
               vjx(i) = vx(i) - s1 * ieta(i - 1)
               vjy(i) = vy(i) - s2 * ieta(i - 1)
               vjz(i) = vz(i) - s3 * ieta(i - 1)
            end do

            ! Drift, between the halves of the GR position kick, with each body's step scaled by its orbital energy
            ! (whm_gr_p4_pl, swiftest_drift_all)
            if (lgr) then
               call p4(dth)
               do j = 1, NL
                  rmag = sqrt(xjx(j) * xjx(j) + xjy(j) * xjy(j) + xjz(j) * xjz(j))
                  vmag2 = vjx(j) * vjx(j) + vjy(j) * vjy(j) + vjz(j) * vjz(j)
                  energy = 0.5_DP * vmag2 - muj(j) / rmag
                  cdt(j) = dt * (1.0_DP + 3 * inv_c2 * energy)
               end do
            end if
            call kepler_drift_nl(muj, xjx, xjy, xjz, vjx, vjy, vjz, dt, cdt, lgr, lok_all)
            if (.not. lok_all) then
               call undo()
               exit
            end if
            if (lgr) call p4(dth)

            ! Jacobi to heliocentric (whm_coord_j2h_pl)
            rx(1) = xjx(1); ry(1) = xjy(1); rz(1) = xjz(1)
            vx(1) = vjx(1); vy(1) = vjy(1); vz(1) = vjz(1)
            s1 = 0.0_DP; s2 = 0.0_DP; s3 = 0.0_DP
            u1 = 0.0_DP; u2 = 0.0_DP; u3 = 0.0_DP
            do i = 2, n
               s1 = s1 + gmeta(i - 1) * xjx(i - 1)
               s2 = s2 + gmeta(i - 1) * xjy(i - 1)
               s3 = s3 + gmeta(i - 1) * xjz(i - 1)
               u1 = u1 + gmeta(i - 1) * vjx(i - 1)
               u2 = u2 + gmeta(i - 1) * vjy(i - 1)
               u3 = u3 + gmeta(i - 1) * vjz(i - 1)
               rx(i) = xjx(i) + s1; ry(i) = xjy(i) + s2; rz(i) = xjz(i) + s3
               vx(i) = vjx(i) + u1; vy(i) = vjy(i) + u2; vz(i) = vjz(i) + u3
            end do

            lrp = .false.
            call accelerations(tstep + dt)
            if (lobl) call cb_kick(2, tstep + dt)

            ! Closing kick
            do j = 1, NL
               vx(j) = vx(j) + ax(j) * dth
               vy(j) = vy(j) + ay(j) * dth
               vz(j) = vz(j) + az(j) * dth
            end do
            if (lbook_ext) call book_ext_kick()

            ! The closing half-step of the tides
            if (ltide) call tides(.false.)

            ! The test particles' step, with the bodies where they are at either end of the step. One that fails to
            ! drift, or might be discarded, sends the step to the normal path.
            if (ntp > 0) then
               if (.not. tp_step()) then
                  call undo()
                  exit
               end if
            end if

            include "../swiftest/swiftest_fast_close.inc"
            rbx(:) = rx0(:); rby(:) = ry0(:); rbz(:) = rz0(:)
         end do

         if (ndone == 0) return
         pl%lfirst = .false.

         ! Write back what the normal path keeps between steps
         do j = 1, n
            pl%xj(1, j) = xjx(j); pl%xj(2, j) = xjy(j); pl%xj(3, j) = xjz(j)
            pl%vj(1, j) = vjx(j); pl%vj(2, j) = vjy(j); pl%vj(3, j) = vjz(j)
            pl%ir3h(j) = ir3h(j); pl%ir3j(j) = ir3j(j)
            rbeg(1, j) = rbx(j); rbeg(2, j) = rby(j); rbeg(3, j) = rbz(j)
            rend(1, j) = rx(j); rend(2, j) = ry(j); rend(3, j) = rz(j)
         end do
         include "../swiftest/swiftest_fast_writeback.inc"
         ! The barycentric state, which the discard pass keeps up to date when it uses it
         if (lrmaxu) call pl%h2b(cb)
         if (ntp > 0) then
            call tp_writeback()
            ! RMVS: the bodies' velocities at the start of the last step, which rmvs_step_orbits keeps
            if (LRMVS) call pl%set_beg_end(vbeg=reshape([(vsx(j), vsy(j), vsz(j), j = 1, n)], [NDIM, n]))
         end if
      end associate
      end select

      return

   contains

      include "../swiftest/swiftest_fast_procs.inc"


      include "../swiftest/swiftest_fast_kepler.inc"


      subroutine p4(h)
         !! GR position kick of the Jacobi positions (swiftest_gr_p4_all)
         implicit none
         real(DP), intent(in) :: h
         integer(I4B) :: l

         do l = 1, NL
            call p4_one(inv_c2, xjx(l), xjy(l), xjz(l), vjx(l), vjy(l), vjz(l), h)
         end do
      end subroutine p4


      subroutine accelerations(tacc)
         !! The heliocentric accelerations at the end of the step (whm_kick_getacch_pl): the indirect terms ah0, ah1 and
         !! ah2, the interactions of the bodies, and GR
         implicit none
         real(DP), intent(in) :: tacc
            !! The time of the accelerations
         integer(I4B) :: l
         real(DP) :: q2, a0x, a0y, a0z

         ! 1/r**3 in heliocentric and Jacobi coordinates (whm_util_set_ir3j); first body's Jacobi == heliocentric
         do l = 1, NL
            q2 = rx(l) * rx(l) + ry(l) * ry(l) + rz(l) * rz(l)
            ir3h(l) = 1.0_DP / (q2 * sqrt(q2))
         end do
         ir3j(1) = ir3h(1)
         do l = 2, NL
            q2 = xjx(l) * xjx(l) + xjy(l) * xjy(l) + xjz(l) * xjz(l)
            ir3j(l) = 1.0_DP / (q2 * sqrt(q2))
         end do

         ! ah0: the pull of the central body's reflex to the bodies other than the first, felt by all
         a0x = 0.0_DP; a0y = 0.0_DP; a0z = 0.0_DP
         do l = 2, n
            q2 = gm(l) * ir3h(l)
            a0x = a0x - q2 * rx(l)
            a0y = a0y - q2 * ry(l)
            a0z = a0z - q2 * rz(l)
         end do
         do l = 1, NL
            ax(l) = a0x * w(l)
            ay(l) = a0y * w(l)
            az(l) = a0z * w(l)
         end do

         ! ah1: the central body's pull on each body in Jacobi less that in heliocentric coordinates
         do l = 2, NL
            ax(l) = ax(l) + w(l) * gmcb * (xjx(l) * ir3j(l) - rx(l) * ir3h(l))
            ay(l) = ay(l) + w(l) * gmcb * (xjy(l) * ir3j(l) - ry(l) * ir3h(l))
            az(l) = az(l) + w(l) * gmcb * (xjz(l) * ir3j(l) - rz(l) * ir3h(l))
         end do

         ! ah2, summed outward
         a2x = 0.0_DP; a2y = 0.0_DP; a2z = 0.0_DP
         do l = 2, n
            f = c2(l) * ir3j(l)
            a2x = a2x + f * xjx(l)
            a2y = a2y + f * xjy(l)
            a2z = a2z + f * xjz(l)
            ax(l) = ax(l) + a2x
            ay(l) = ay(l) + a2y
            az(l) = az(l) + a2z
         end do

         ! The bodies' pulls on one another
         call add_pairwise()

         ! The central body's zonal field, less its reflex (swiftest_obl_acc, swiftest_non_spherical_cb_acc_pl)
         if (lobl) then
            call zonal_field()
            call add_zonal(1.0_DP)
         end if

         ! GR, in Jacobi coordinates, with the Jacobi terms summed outward (whm_gr_kick_getacch_pl)
         if (lgr) then
            do l = 1, NL
               call gr_acc_one(cgr(l), xjx(l), xjy(l), xjz(l), agx(l), agy(l), agz(l))
            end do
            ax(1) = ax(1) + agx(1); ay(1) = ay(1) + agy(1); az(1) = az(1) + agz(1)
            a2x = 0.0_DP; a2y = 0.0_DP; a2z = 0.0_DP
            do l = 2, n
               a2x = a2x + gmeta(l) * agx(l)
               a2y = a2y + gmeta(l) * agy(l)
               a2z = a2z + gmeta(l) * agz(l)
               ax(l) = ax(l) + agx(l) + a2x
               ay(l) = ay(l) + agy(l) + a2y
               az(l) = az(l) + agz(l) + a2z
            end do
         end if

         ! The external perturbers (swiftest_kick_accel_extra_pl, swiftest_ext_pert_acc)
         if (lext) then
            call ext_accelerations(tacc)
            do l = 1, n
               ax(l) = ax(l) + aex(l)
               ay(l) = ay(l) + aey(l)
               az(l) = az(l) + aez(l)
            end do
         end if
      end subroutine accelerations


      subroutine h2j()
         !! Heliocentric to Jacobi positions (whm_coord_h2j_pl)
         implicit none
         integer(I4B) :: l
         real(DP) :: q1, q2, q3

         xjx(1) = rx(1); xjy(1) = ry(1); xjz(1) = rz(1)
         q1 = 0.0_DP; q2 = 0.0_DP; q3 = 0.0_DP
         do l = 2, n
            q1 = q1 + gm(l - 1) * rx(l - 1)
            q2 = q2 + gm(l - 1) * ry(l - 1)
            q3 = q3 + gm(l - 1) * rz(l - 1)
            xjx(l) = rx(l) - q1 * ieta(l - 1)
            xjy(l) = ry(l) - q2 * ieta(l - 1)
            xjz(l) = rz(l) - q3 * ieta(l - 1)
         end do
      end subroutine h2j


      subroutine undo()
         !! Restore the state at the start of the step being taken
         implicit none
         call undo_common()
         xjx(:) = xjx0(:); xjy(:) = xjy0(:); xjz(:) = xjz0(:)
         if (ntp > 0) call tp_undo()
      end subroutine undo


      include "../swiftest/swiftest_fast_tp.inc"


      include "../whm/whm_fast_tp.inc"

