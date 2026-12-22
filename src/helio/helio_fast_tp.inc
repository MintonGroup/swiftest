! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The test particles' step in the small-system fast path of Helio and SyMBA: the procedures of helio_fast_kernel.inc,
! included after its contains, that take their step (helio_step_tp), which is SyMBA's too in a step without encounters,
! and, for SyMBA, check them for encounters with the bodies (symba_encounter_check_tp). The rest is in
! swiftest_fast_tp.inc.

      function tp_encounter() result(lany)
         !! SyMBA: whether a test particle may come within the encounter radius of a body over the step, as
         !! symba_encounter_check_tp finds it from the state at its start (the particles have no encounter radius of their
         !! own), with the margin of the discard tests on the radii (lmeet). The bodies' encounter radii are those
         !! lencounter just set.
         implicit none
         logical :: lany
         integer(I4B) :: l, m, nhit
         real(DP) :: q2c

         nhit = 0
         do m = 1, n
            q2c = (renc(m) * (1.0_DP + MARGIN))**2
            do l = 1, ntp
               nhit = nhit + merge(1, 0, lmeet(tx(l) - rx(m), ty(l) - ry(m), tz(l) - rz(m), tbx(l) - vbx(m), &
                                               tby(l) - vby(m), tbz(l) - vbz(m), q2c, tdir, abs(dt)))
            end do
         end do
         lany = (nhit > 0)
      end function tp_encounter


      subroutine tp_accel(px, py, pz, islot)
         !! The test particles' accelerations with the bodies at px, py, pz (helio_kick_getacch_tp): the bodies' pulls,
         !! the central body's zonal field without its reflex, with the axis of the bodies' kick at the same end of the
         !! step (islot 1 at its start, 2 at its end; swiftest_obl_cb_rot_at), and GR
         implicit none
         real(DP), dimension(NL), intent(in) :: px, py, pz
         integer(I4B),            intent(in) :: islot
         integer(I4B) :: l, m
         real(DP) :: q2, fac, dx, dy, dz, phx, phy, phz, aobx, aoby, aobz
         real(DP), dimension(NDIM) :: srad

         ! The bodies' pulls, summed over the bodies in order for each particle, the particles being the inner loop
         ! (swiftest_kick_getacch_int_all_tp)
         tax(:) = 0.0_DP; tay(:) = 0.0_DP; taz(:) = 0.0_DP
         do m = 1, n
            do l = 1, ntp
               dx = tx(l) - px(m); dy = ty(l) - py(m); dz = tz(l) - pz(m)
               q2 = dx * dx + dy * dy + dz * dz
               fac = gm(m) / (q2 * sqrt(q2))
               tax(l) = tax(l) - fac * dx
               tay(l) = tay(l) - fac * dy
               taz(l) = taz(l) - fac * dz
            end do
         end do

         ! The zonal field (swiftest_non_spherical_cb_acc_tp with lreflex false)
         if (lobl) then
            associate(cb => self%cb)
               if ((islot == 1) .and. cb%lkbeg) then
                  srad(:) = cb%rotkbeg(:) * DEG2RAD
               else if ((islot == 2) .and. cb%lkend) then
                  srad(:) = cb%rotkend(:) * DEG2RAD
               else
                  srad(:) = cb%rot(:) * DEG2RAD
               end if
            end associate
            phx = 0.0_DP; phy = 0.0_DP; phz = 1.0_DP
            q2 = dot_product(srad, srad)
            if (q2 > 0.0_DP) then
               phx = srad(1) / sqrt(q2); phy = srad(2) / sqrt(q2); phz = srad(3) / sqrt(q2)
            end if
            do l = 1, ntp
               call obl_acc_one(gmcb, j2rp2, j4rp4, phx, phy, phz, tx(l), ty(l), tz(l), aobx, aoby, aobz)
               tax(l) = tax(l) + aobx
               tay(l) = tay(l) + aoby
               taz(l) = taz(l) + aobz
            end do
         end if

         ! GR (swiftest_gr_kick_getacch_body)
         if (lgr) then
            do l = 1, ntp
               call gr_acc_one(tcgr(l), tx(l), ty(l), tz(l), tagx(l), tagy(l), tagz(l))
               tax(l) = tax(l) + tagx(l)
               tay(l) = tay(l) + tagy(l)
               taz(l) = taz(l) + tagz(l)
            end do
         end if
      end subroutine tp_accel


      subroutine tp_p4(h)
         !! GR position kick of the test particles with their barycentric velocities (helio_gr_p4_tp)
         implicit none
         real(DP), intent(in) :: h
         integer(I4B) :: l

         do l = 1, ntp
            call p4_one(inv_c2, tx(l), ty(l), tz(l), tbx(l), tby(l), tbz(l), h)
         end do
      end subroutine tp_p4


      function tp_step() result(lok)
         !! The test particles' step (helio_step_tp_begin, helio_step_tp_end), with the bodies where their kicks had them
         !! (rk at the start, rq at the end) and the linear drifts of their step (ptb, pte), then their discard tests:
         !! false if a particle fails to drift or might be discarded
         implicit none
         logical :: lok
         integer(I4B) :: l
         real(DP) :: q2, v2, en

         lok = .false.
         ! A step that starts afresh takes the barycentric velocities from the heliocentric ones (tp%vh2vb)
         if (lfirst .and. (k == 1)) then
            do l = 1, ntp
               tbx(l) = tvx(l) + (-ptb(1))
               tby(l) = tvy(l) + (-ptb(2))
               tbz(l) = tvz(l) + (-ptb(3))
            end do
         end if

         ! The first half: the linear drift (helio_drift_linear_tp), the kick, and the GR position kick and the Kepler
         ! drift, each particle's step scaled by its orbital energy (swiftest_drift_all)
         do l = 1, ntp
            tx(l) = tx(l) + ptb(1) * dth
            ty(l) = ty(l) + ptb(2) * dth
            tz(l) = tz(l) + ptb(3) * dth
         end do
         call tp_accel(rkx, rky, rkz, 1)
         do l = 1, ntp
            tbx(l) = tbx(l) + tax(l) * dth
            tby(l) = tby(l) + tay(l) * dth
            tbz(l) = tbz(l) + taz(l) * dth
         end do
         if (lgr) then
            call tp_p4(dth)
            do l = 1, ntp
               q2 = sqrt(tx(l) * tx(l) + ty(l) * ty(l) + tz(l) * tz(l))
               v2 = tbx(l) * tbx(l) + tby(l) * tby(l) + tbz(l) * tbz(l)
               en = 0.5_DP * v2 - tmu(l) / q2
               tcdt(l) = dt * (1.0_DP + 3 * inv_c2 * en)
            end do
         else
            tcdt(:) = dt
         end if
         ! The particles' mu is the central body's G m (swiftest_util_set_mu_tp), with which they drift
         call swiftest_drift_kepler_vec(ntp, tmu, tx, ty, tz, tbx, tby, tbz, tcdt, tiflag)
         if (any(tiflag(:) /= 0)) return

         ! The second half: the GR position kick, the kick, the linear drift, and the heliocentric velocities
         ! (tp%vb2vh)
         if (lgr) call tp_p4(dth)
         call tp_accel(rqx, rqy, rqz, 2)
         do l = 1, ntp
            tbx(l) = tbx(l) + tax(l) * dth
            tby(l) = tby(l) + tay(l) * dth
            tbz(l) = tbz(l) + taz(l) * dth
         end do
         do l = 1, ntp
            tx(l) = tx(l) + pte(1) * dth
            ty(l) = ty(l) + pte(2) * dth
            tz(l) = tz(l) + pte(3) * dth
            tvx(l) = tbx(l) - (-pte(1))
            tvy(l) = tby(l) - (-pte(2))
            tvz(l) = tbz(l) - (-pte(3))
         end do

         lok = .not. tp_discard()
      end function tp_step


      subroutine tp_h2b()
         !! The test particles' barycentric velocities as the discard pass takes them from the heliocentric ones when its
         !! tests use the barycentric state (swiftest_discard_tp, swiftest_util_coord_h2b_tp), the central body's being cbv
         implicit none
         integer(I4B) :: l

         do l = 1, ntp
            tbx(l) = tvx(l) + cbv(1)
            tby(l) = tvy(l) + cbv(2)
            tbz(l) = tvz(l) + cbv(3)
         end do
      end subroutine tp_h2b
