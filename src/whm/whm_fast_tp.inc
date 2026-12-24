! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The test particles' step in the small-system fast path of WHM and RMVS: the procedures of whm_fast_kernel.inc,
! included after its contains, that take their step (whm_step_tp), with the discard test of RMVS (rmvs_discard_tp), and
! check them for encounters (rmvs_encounter_check_tp). The rest is in swiftest_fast_tp.inc.

      function tp_encounter_raw() result(lany)
         !! RMVS: fast zero-allocation encounter pre-check directly against self%tp%rh and self%tp%vh before tp_load(),
         !! with an inline 3D step-AABB filter and immediate exit on the first hit.
         implicit none
         logical :: lany
         integer(I4B) :: l, m
         real(DP) :: adt, rpad, p1, pad, pxmin, pxmax, pymin, pymax, pzmin, pzmax, q2c
         real(DP) :: px0, py0, pz0, pvx, pvy, pvz
         real(DP) :: tx0, ty0, tz0, tvx0, tvy0, tvz0, t1, tpad

         lany = .false.
         adt = abs(dt)
         associate(trh => self%tp%rh, tvh => self%tp%vh)
            do m = 1, n
               rpad = renc(m) * (1.0_DP + MARGIN)
               q2c = rpad * rpad
               px0 = rx(m); py0 = ry(m); pz0 = rz(m)
               pvx = vx(m); pvy = vy(m); pvz = vz(m)
               p1 = px0 + dt * pvx; pad = rpad + 1.0e-11_DP * (rpad + abs(px0) + abs(p1))
               pxmin = min(px0, p1) - pad; pxmax = max(px0, p1) + pad
               p1 = py0 + dt * pvy; pad = rpad + 1.0e-11_DP * (rpad + abs(py0) + abs(p1))
               pymin = min(py0, p1) - pad; pymax = max(py0, p1) + pad
               p1 = pz0 + dt * pvz; pad = rpad + 1.0e-11_DP * (rpad + abs(pz0) + abs(p1))
               pzmin = min(pz0, p1) - pad; pzmax = max(pz0, p1) + pad
               do l = 1, ntp
                  tx0 = trh(1, l); tvx0 = tvh(1, l); t1 = tx0 + dt * tvx0
                  tpad = 1.0e-11_DP * (abs(tx0) + abs(t1))
                  if ((max(tx0, t1) + tpad < pxmin) .or. (min(tx0, t1) - tpad > pxmax)) cycle
                  ty0 = trh(2, l); tvy0 = tvh(2, l); t1 = ty0 + dt * tvy0
                  tpad = 1.0e-11_DP * (abs(ty0) + abs(t1))
                  if ((max(ty0, t1) + tpad < pymin) .or. (min(ty0, t1) - tpad > pymax)) cycle
                  tz0 = trh(3, l); tvz0 = tvh(3, l); t1 = tz0 + dt * tvz0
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
         !! RMVS: whether a test particle may come within the encounter radius of a body over the step, as
         !! rmvs_encounter_check_tp finds it from the bodies' state at its start, with the margin of the discard tests on
         !! the radii (lmeet)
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
            px0 = rsx(m); py0 = rsy(m); pz0 = rsz(m)
            pvx = vsx(m); pvy = vsy(m); pvz = vsz(m)
            p1 = px0 + dt * pvx; pad = rpad + 1.0e-11_DP * (rpad + abs(px0) + abs(p1))
            pxmin = min(px0, p1) - pad; pxmax = max(px0, p1) + pad
            p1 = py0 + dt * pvy; pad = rpad + 1.0e-11_DP * (rpad + abs(py0) + abs(p1))
            pymin = min(py0, p1) - pad; pymax = max(py0, p1) + pad
            p1 = pz0 + dt * pvz; pad = rpad + 1.0e-11_DP * (rpad + abs(pz0) + abs(p1))
            pzmin = min(pz0, p1) - pad; pzmax = max(pz0, p1) + pad
            do l = 1, ntp
               t1 = tx(l) + dt * tvx(l); tpad = 1.0e-11_DP * (abs(tx(l)) + abs(t1))
               if ((max(tx(l), t1) + tpad < pxmin) .or. (min(tx(l), t1) - tpad > pxmax)) cycle
               t1 = ty(l) + dt * tvy(l); tpad = 1.0e-11_DP * (abs(ty(l)) + abs(t1))
               if ((max(ty(l), t1) + tpad < pymin) .or. (min(ty(l), t1) - tpad > pymax)) cycle
               t1 = tz(l) + dt * tvz(l); tpad = 1.0e-11_DP * (abs(tz(l)) + abs(t1))
               if ((max(tz(l), t1) + tpad < pzmin) .or. (min(tz(l), t1) - tpad > pzmax)) cycle
               if (lmeet(tx(l) - px0, ty(l) - py0, tz(l) - pz0, tvx(l) - pvx, tvy(l) - pvy, tvz(l) - pvz, &
                         q2c, tdir, adt)) then
                  lany = .true.
                  return
               end if
            end do
         end do
      end function tp_encounter


      subroutine tp_accel(px, py, pz, islot)
         !! The test particles' heliocentric accelerations with the bodies at px, py, pz (whm_kick_getacch_tp): the
         !! indirect term ah0, the bodies' pulls, the central body's zonal field less its reflex, with the axis and the
         !! reflex of the bodies' kick at the same end of the step (islot 1 at its start, 2 at its end;
         !! swiftest_obl_cb_rot_at, swiftest_non_spherical_cb_acc_tp), and GR
         implicit none
         real(DP), dimension(NL), intent(in) :: px, py, pz
         integer(I4B),            intent(in) :: islot
         integer(I4B) :: l, m
         real(DP) :: a0x, a0y, a0z, q2, fac, dx, dy, dz, phx, phy, phz, aobx, aoby, aobz
         real(DP), dimension(NDIM) :: srad, aref

         ! ah0: the pull of the central body's reflex to all the bodies
         a0x = 0.0_DP; a0y = 0.0_DP; a0z = 0.0_DP
         do m = 1, n
            q2 = px(m) * px(m) + py(m) * py(m) + pz(m) * pz(m)
            fac = gm(m) * (1.0_DP / (q2 * sqrt(q2)))
            a0x = a0x - fac * px(m)
            a0y = a0y - fac * py(m)
            a0z = a0z - fac * pz(m)
         end do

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
         do l = 1, ntp
            tax(l) = a0x + tax(l)
            tay(l) = a0y + tay(l)
            taz(l) = a0z + taz(l)
         end do

         if (lobl) then
            associate(cb => self%cb)
               if ((islot == 1) .and. cb%lkbeg) then
                  srad(:) = cb%rotkbeg(:) * DEG2RAD
                  aref(:) = cb%aoblbeg(:)
               else if ((islot == 2) .and. cb%lkend) then
                  srad(:) = cb%rotkend(:) * DEG2RAD
                  aref(:) = cb%aoblend(:)
               else
                  srad(:) = cb%rot(:) * DEG2RAD
                  aref(:) = cb%aobl(:)
               end if
            end associate
            phx = 0.0_DP; phy = 0.0_DP; phz = 1.0_DP
            q2 = dot_product(srad, srad)
            if (q2 > 0.0_DP) then
               phx = srad(1) / sqrt(q2); phy = srad(2) / sqrt(q2); phz = srad(3) / sqrt(q2)
            end if
            do l = 1, ntp
               call obl_acc_one(gmcb, j2rp2, j4rp4, phx, phy, phz, tx(l), ty(l), tz(l), aobx, aoby, aobz)
               tax(l) = tax(l) + aobx - aref(1)
               tay(l) = tay(l) + aoby - aref(2)
               taz(l) = taz(l) + aobz - aref(3)
            end do
         end if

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
         !! GR position kick of the test particles (whm_gr_p4_tp)
         implicit none
         real(DP), intent(in) :: h
         integer(I4B) :: l

         do l = 1, ntp
            call p4_one(inv_c2, tx(l), ty(l), tz(l), tvx(l), tvy(l), tvz(l), h)
         end do
      end subroutine tp_p4


      function tp_step() result(lok)
         !! The test particles' step (whm_step_tp), the bodies being at rsx at its start and at rx at its end, then their
         !! discard tests: false if a particle fails to drift or might be discarded
         implicit none
         logical :: lok
         integer(I4B) :: l
         real(DP) :: q2, v2, en

         lok = .false.
         ! Opening kick, with the accelerations at the end of the last step, unless the step starts afresh or the central
         ! body's spin turns the axis of its field; then they are computed anew (whm_kick_vh_tp)
         if ((lfirst .and. (k == 1)) .or. ltpturn) call tp_accel(rsx, rsy, rsz, 1)
         do l = 1, ntp
            tvx(l) = tvx(l) + tax(l) * dth
            tvy(l) = tvy(l) + tay(l) * dth
            tvz(l) = tvz(l) + taz(l) * dth
         end do

         ! Drift, between the halves of the GR position kick, with each particle's step scaled by its orbital energy
         ! (swiftest_drift_all)
         if (lgr) then
            call tp_p4(dth)
            do l = 1, ntp
               q2 = sqrt(tx(l) * tx(l) + ty(l) * ty(l) + tz(l) * tz(l))
               v2 = tvx(l) * tvx(l) + tvy(l) * tvy(l) + tvz(l) * tvz(l)
               en = 0.5_DP * v2 - tmu(l) / q2
               tcdt(l) = dt * (1.0_DP + 3 * inv_c2 * en)
            end do
         else
            tcdt(:) = dt
         end if
         call swiftest_drift_kepler_vec(ntp, tmu, tx, ty, tz, tvx, tvy, tvz, tcdt, tiflag)
         if (any(tiflag(:) /= 0)) return
         if (lgr) call tp_p4(dth)

         ! Closing kick
         call tp_accel(rx, ry, rz, 2)
         do l = 1, ntp
            tvx(l) = tvx(l) + tax(l) * dth
            tvy(l) = tvy(l) + tay(l) * dth
            tvz(l) = tvz(l) + taz(l) * dth
         end do

         lok = .not. (tp_discard() .or. tp_lperi())
      end function tp_step


      function tp_lperi() result(lfl)
         !! RMVS: whether a test particle might be discarded by its pericenter distance about the body it last passed
         !! closest to in an encounter (rmvs_discard_tp)
         implicit none
         logical :: lfl
         integer(I4B) :: l, ip

         lfl = .false.
         if (.not. LRMVS) return
         if ((size(tplperi) < ntp) .or. (size(tpplperP) < ntp)) return
         if (.not. allocated(self%pl%radius)) return
         do l = 1, ntp
            if (tplperi(l)) then
               ip = tpplperP(l)
               if ((ip >= 1) .and. (ip <= n)) then
                  if (min(tperi0(l), tperi(l)) * (1.0_DP - MARGIN) < self%pl%radius(ip)) then
                     lfl = .true.
                     return
                  end if
               end if
            end if
         end do
      end function tp_lperi
