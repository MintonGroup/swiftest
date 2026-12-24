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

      function tp_encounter_raw() result(lany)
         !! SyMBA: fast zero-allocation encounter pre-check directly against self%tp%rh and self%tp%vb before tp_load(),
         !! with an inline 3D step-AABB filter and immediate exit on the first hit.
         implicit none
         logical :: lany
         integer(I4B) :: l, m
         real(DP) :: adt, rpad, p1, pad, pxmin, pxmax, pymin, pymax, pzmin, pzmax, q2c
         real(DP) :: px0, py0, pz0, pvx, pvy, pvz
         real(DP) :: tx0, ty0, tz0, tvx0, tvy0, tvz0, t1, tpad

         lany = .false.
         if (.not. allocated(self%tp%vb)) then
            lany = .true.
            return
         end if
         adt = abs(dt)
         associate(trh => self%tp%rh, tvb => self%tp%vb)
            do m = 1, n
               rpad = renc(m) * (1.0_DP + MARGIN)
               q2c = rpad * rpad
               px0 = rx(m); py0 = ry(m); pz0 = rz(m)
               pvx = vbx(m); pvy = vby(m); pvz = vbz(m)
               p1 = px0 + dt * pvx; pad = rpad + 1.0e-11_DP * (rpad + abs(px0) + abs(p1))
               pxmin = min(px0, p1) - pad; pxmax = max(px0, p1) + pad
               p1 = py0 + dt * pvy; pad = rpad + 1.0e-11_DP * (rpad + abs(py0) + abs(p1))
               pymin = min(py0, p1) - pad; pymax = max(py0, p1) + pad
               p1 = pz0 + dt * pvz; pad = rpad + 1.0e-11_DP * (rpad + abs(pz0) + abs(p1))
               pzmin = min(pz0, p1) - pad; pzmax = max(pz0, p1) + pad
               do l = 1, ntp
                  tx0 = trh(1, l); tvx0 = tvb(1, l); t1 = tx0 + dt * tvx0
                  tpad = 1.0e-11_DP * (abs(tx0) + abs(t1))
                  if ((max(tx0, t1) + tpad < pxmin) .or. (min(tx0, t1) - tpad > pxmax)) cycle
                  ty0 = trh(2, l); tvy0 = tvb(2, l); t1 = ty0 + dt * tvy0
                  tpad = 1.0e-11_DP * (abs(ty0) + abs(t1))
                  if ((max(ty0, t1) + tpad < pymin) .or. (min(ty0, t1) - tpad > pymax)) cycle
                  tz0 = trh(3, l); tvz0 = tvb(3, l); t1 = tz0 + dt * tvz0
                  tpad = 1.0e-11_DP * (abs(tz0) + abs(t1))
                  if ((max(tz0, t1) + tpad < pzmin) .or. (min(tz0, t1) - tpad > pzmax)) cycle
                  if (lmeet(tx0 - px0, ty0 - py0, tz0 - pz0, tvx0 - pvx, tvy0 - pvy, tvz0 - pvz, q2c, tdir, adt)) then
                     lany = .true.
                     return
                  end if
               end do
            end do
         end associate
      end function tp_encounter_raw


      function tp_encounter() result(lany)
         !! SyMBA: whether a test particle may come within the encounter radius of a body over the step, as
         !! symba_encounter_check_tp finds it from the state at its start (the particles have no encounter radius of their
         !! own), with the margin of the discard tests on the radii (lmeet). The bodies' encounter radii are those
         !! lencounter just set.
         implicit none
         logical :: lany
         integer(I4B) :: l, m
         real(DP) :: adt, rpad, p1, pad, pxmin, pxmax, pymin, pymax, pzmin, pzmax, q2c
         real(DP) :: px0, py0, pz0, pvx, pvy, pvz, t1, tpad

         lany = .false.
         adt = abs(dt)
         do m = 1, n
            rpad = renc(m) * (1.0_DP + MARGIN)
            q2c = rpad * rpad
            px0 = rx(m); py0 = ry(m); pz0 = rz(m)
            pvx = vbx(m); pvy = vby(m); pvz = vbz(m)
            p1 = px0 + dt * pvx; pad = rpad + 1.0e-11_DP * (rpad + abs(px0) + abs(p1))
            pxmin = min(px0, p1) - pad; pxmax = max(px0, p1) + pad
            p1 = py0 + dt * pvy; pad = rpad + 1.0e-11_DP * (rpad + abs(py0) + abs(p1))
            pymin = min(py0, p1) - pad; pymax = max(py0, p1) + pad
            p1 = pz0 + dt * pvz; pad = rpad + 1.0e-11_DP * (rpad + abs(pz0) + abs(p1))
            pzmin = min(pz0, p1) - pad; pzmax = max(pz0, p1) + pad
            do l = 1, ntp
               t1 = tx(l) + dt * tbx(l); tpad = 1.0e-11_DP * (abs(tx(l)) + abs(t1))
               if ((max(tx(l), t1) + tpad < pxmin) .or. (min(tx(l), t1) - tpad > pxmax)) cycle
               t1 = ty(l) + dt * tby(l); tpad = 1.0e-11_DP * (abs(ty(l)) + abs(t1))
               if ((max(ty(l), t1) + tpad < pymin) .or. (min(ty(l), t1) - tpad > pymax)) cycle
               t1 = tz(l) + dt * tbz(l); tpad = 1.0e-11_DP * (abs(tz(l)) + abs(t1))
               if ((max(tz(l), t1) + tpad < pzmin) .or. (min(tz(l), t1) - tpad > pzmax)) cycle
               if (lmeet(tx(l) - px0, ty(l) - py0, tz(l) - pz0, tbx(l) - pvx, tby(l) - pvy, tbz(l) - pvz, &
                         q2c, tdir, adt)) then
                  lany = .true.
                  return
               end if
            end do
         end do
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
         ! The barycentric velocities from the heliocentric ones, at the start of every step (tp%vh2vb)
         do l = 1, ntp
            tbx(l) = tvx(l) + cbv_beg(1)
            tby(l) = tvy(l) + cbv_beg(2)
            tbz(l) = tvz(l) + cbv_beg(3)
         end do

         ! The first half: the kick at the start-of-step positions (reusing the previous closing kick's accelerations),
         ! the linear drift (helio_drift_linear_tp), the GR position kick, and the Kepler drift
         if ((ltpfirst .and. (k == 1)) .or. ltpturn) call tp_accel(rkx, rky, rkz, 1)
         do l = 1, ntp
            tbx(l) = tbx(l) + tax(l) * dth
            tby(l) = tby(l) + tay(l) * dth
            tbz(l) = tbz(l) + taz(l) * dth
         end do
         do l = 1, ntp
            tx(l) = tx(l) + ptb(1) * dth
            ty(l) = ty(l) + ptb(2) * dth
            tz(l) = tz(l) + ptb(3) * dth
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

         ! The second half: the GR position kick, the linear drift, the closing kick, and the heliocentric velocities
         ! (tp%vb2vh)
         if (lgr) call tp_p4(dth)
         do l = 1, ntp
            tx(l) = tx(l) + pte(1) * dth
            ty(l) = ty(l) + pte(2) * dth
            tz(l) = tz(l) + pte(3) * dth
         end do
         call tp_accel(rqx, rqy, rqz, 2)
         do l = 1, ntp
            tbx(l) = tbx(l) + tax(l) * dth
            tby(l) = tby(l) + tay(l) * dth
            tbz(l) = tbz(l) + taz(l) * dth
            tvx(l) = tbx(l) - cbv(1)
            tvy(l) = tby(l) - cbv(2)
            tvz(l) = tbz(l) - cbv(3)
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
