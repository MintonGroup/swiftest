! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

! The test particles of the small-system fast path, in the kernels that take them (LTP; see swiftest_fast_decl.inc): the
! procedures, included after the kernel's contains, that load them, keep and restore their state at the start of a step,
! run their discard tests (swiftest_discard_tp), and write them back. Their step is the kernel's own.

      subroutine tp_load()
         !! Load the test particles, and set up their discard tests as swiftest_discard_system runs them. The barycentric
         !! velocities carried by the democratic heliocentric integrators (LBARY) are taken as they are; the step that
         !! starts afresh takes them anew.
         implicit none
         integer(I4B) :: l
         logical :: lchk

         allocate(tx(ntp), ty(ntp), tz(ntp), tvx(ntp), tvy(ntp), tvz(ntp), tax(ntp), tay(ntp), taz(ntp))
         allocate(tx0(ntp), ty0(ntp), tz0(ntp), tvx0(ntp), tvy0(ntp), tvz0(ntp), tax0(ntp), tay0(ntp), taz0(ntp))
         allocate(tmu(ntp), tcgr(ntp), tcdt(ntp), tagx(ntp), tagy(ntp), tagz(ntp), tperi(ntp), tatp(ntp), tperi0(ntp), &
                  tatp0(ntp), tiflag(ntp), tisperi(ntp), tisperi0(ntp))
         associate(tp => self%tp)
            do l = 1, ntp
               tx(l) = tp%rh(1, l); ty(l) = tp%rh(2, l); tz(l) = tp%rh(3, l)
               tvx(l) = tp%vh(1, l); tvy(l) = tp%vh(2, l); tvz(l) = tp%vh(3, l)
               tax(l) = tp%ah(1, l); tay(l) = tp%ah(2, l); taz(l) = tp%ah(3, l)
               tmu(l) = tp%mu(l)
            end do
            if (LBARY) then
               allocate(tbx(ntp), tby(ntp), tbz(ntp), tbx0(ntp), tby0(ntp), tbz0(ntp))
               tbx(:) = 0.0_DP; tby(:) = 0.0_DP; tbz(:) = 0.0_DP
               if (allocated(tp%vb)) then
                  do l = 1, ntp
                     tbx(l) = tp%vb(1, l); tby(l) = tp%vb(2, l); tbz(l) = tp%vb(3, l)
                  end do
               end if
            end if
            tisperi(:) = 0; tperi(:) = 0.0_DP; tatp(:) = 0.0_DP
            if (allocated(tp%isperi)) tisperi(:) = tp%isperi(1:ntp)
            if (allocated(tp%peri)) tperi(:) = tp%peri(1:ntp)
            if (allocated(tp%atp)) tatp(:) = tp%atp(1:ntp)
         end associate
         tcgr(:) = 2 * (-tmu(:)**2 * inv_c2)
         tagx(:) = 0.0_DP; tagy(:) = 0.0_DP; tagz(:) = 0.0_DP

         lchk = allocated(self%tp_discards)
         ltrmin = lchk .and. (param%rmin >= 0.0_DP)
         ltrmax = lchk .and. (param%rmax >= 0.0_DP)
         ltrmaxu = lchk .and. (param%rmaxu >= 0.0_DP)
         ltqmin = lchk .and. (param%qmin >= 0.0_DP)
         ! SyMBA resolves the particles' hits on the bodies in its encounter recursion (swiftest_discard_tp)
         ltclose = lchk .and. param%lclose .and. (param%integrator /= INT_SYMBA)
         prad2(:) = 0.0_DP
         if (ltclose) then
            do l = 1, n
               prad2(l) = (self%pl%radius(l) * (1.0_DP + MARGIN))**2
            end do
         end if
      end subroutine tp_load


      subroutine tp_save()
         !! Keep the test particles' state at the start of the step being taken, to undo it
         implicit none
         tx0(:) = tx(:); ty0(:) = ty(:); tz0(:) = tz(:)
         tvx0(:) = tvx(:); tvy0(:) = tvy(:); tvz0(:) = tvz(:)
         tax0(:) = tax(:); tay0(:) = tay(:); taz0(:) = taz(:)
         tisperi0(:) = tisperi(:); tperi0(:) = tperi(:); tatp0(:) = tatp(:)
         if (LBARY) then
            tbx0(:) = tbx(:); tby0(:) = tby(:); tbz0(:) = tbz(:)
         end if
      end subroutine tp_save


      subroutine tp_undo()
         !! Restore the test particles' state at the start of the step being taken
         implicit none
         tx(:) = tx0(:); ty(:) = ty0(:); tz(:) = tz0(:)
         tvx(:) = tvx0(:); tvy(:) = tvy0(:); tvz(:) = tvz0(:)
         tax(:) = tax0(:); tay(:) = tay0(:); taz(:) = taz0(:)
         tisperi(:) = tisperi0(:); tperi(:) = tperi0(:); tatp(:) = tatp0(:)
         if (LBARY) then
            tbx(:) = tbx0(:); tby(:) = tby0(:); tbz(:) = tbz0(:)
         end if
      end subroutine tp_undo


      function tp_discard() result(lfl)
         !! Whether a test particle might be discarded, by the tests of swiftest_discard_tp with the margins of the massive
         !! bodies' tests (swiftest_fast_close.inc), from the heliocentric state at the end of the step
         implicit none
         logical :: lfl
         integer(I4B) :: l, m, ip, nhit
         real(DP) :: q2, ox, oy, oz, ovx, ovy, ovz, qx, qy, qz, en

         lfl = .false.
         if (ltrmin .or. ltrmax) then
            do l = 1, ntp
               q2 = tx(l) * tx(l) + ty(l) * ty(l) + tz(l) * tz(l)
               if (ltrmax .and. (q2 > rmax2)) lfl = .true.
               if (ltrmin .and. (q2 < rmin2)) lfl = .true.
            end do
            if (lfl) return
         end if
         if (ltrmaxu) then
            ! Unbound and beyond rmaxu from the barycenter (swiftest_util_coord_h2b_tp, swiftest_discard_cb_body)
            ox = 0.0_DP; oy = 0.0_DP; oz = 0.0_DP
            ovx = 0.0_DP; ovy = 0.0_DP; ovz = 0.0_DP
            do m = 1, n
               ox = ox - gm(m) * rx(m); oy = oy - gm(m) * ry(m); oz = oz - gm(m) * rz(m)
               ovx = ovx - gm(m) * vx(m); ovy = ovy - gm(m) * vy(m); ovz = ovz - gm(m) * vz(m)
            end do
            ox = ox / gmtot; oy = oy / gmtot; oz = oz / gmtot
            ovx = ovx / gmtot; ovy = ovy / gmtot; ovz = ovz / gmtot
            do l = 1, ntp
               qx = tx(l) + ox; qy = ty(l) + oy; qz = tz(l) + oz
               q2 = qx * qx + qy * qy + qz * qz
               if (q2 > rmaxu2) then
                  qx = tvx(l) + ovx; qy = tvy(l) + ovy; qz = tvz(l) + ovz
                  en = 0.5_DP * (qx * qx + qy * qy + qz * qz) - gmtot / sqrt(q2)
                  if (en > -MARGIN * gmtot / sqrt(q2)) lfl = .true.
               end if
            end do
            if (lfl) return
         end if
         if (ltqmin) then
            ! swiftest_util_peri, then, at a pericenter passage, swiftest_discard_peri_body without its exemption of
            ! particles near a body
            do l = 1, ntp
               ip = tisperi(l)
               call peri_one(tmu(l), tx(l), ty(l), tz(l), tvx(l), tvy(l), tvz(l), tdir, tisperi(l), tatp(l), tperi(l))
               if ((ip == -1) .and. (tisperi(l) == 0)) then
                  if ((tatp(l) >= alo) .and. ((param%qmin_ahi <= 0.0_DP) .or. (tatp(l) <= ahi)) &
                      .and. (tperi(l) <= qlim)) lfl = .true.
               end if
            end do
            if (lfl) return
         end if
         if (ltclose) then
            ! A hit on a body over the next step, along straight lines (swiftest_discard_pl_tp; ltclose is false for SyMBA)
            nhit = 0
            do m = 1, n
               do l = 1, ntp
                  nhit = nhit + merge(1, 0, lmeet(tx(l) - rx(m), ty(l) - ry(m), tz(l) - rz(m), tvx(l) - vx(m), &
                                                  tvy(l) - vy(m), tvz(l) - vz(m), prad2(m), tdir, abs(dt)))
               end do
            end do
            lfl = (nhit > 0)
         end if
      end function tp_discard


      subroutine tp_writeback()
         !! Write the test particles back (their step, swiftest_discard_tp)
         implicit none
         integer(I4B) :: l

         associate(tp => self%tp)
            do l = 1, ntp
               tp%rh(1, l) = tx(l); tp%rh(2, l) = ty(l); tp%rh(3, l) = tz(l)
               tp%vh(1, l) = tvx(l); tp%vh(2, l) = tvy(l); tp%vh(3, l) = tvz(l)
               tp%ah(1, l) = tax(l); tp%ah(2, l) = tay(l); tp%ah(3, l) = taz(l)
            end do
            if (lgr .and. allocated(tp%agr)) then
               do l = 1, ntp
                  tp%agr(1, l) = tagx(l); tp%agr(2, l) = tagy(l); tp%agr(3, l) = tagz(l)
               end do
            end if
            if (ltqmin) then
               tp%isperi(1:ntp) = tisperi(:); tp%peri(1:ntp) = tperi(:); tp%atp(1:ntp) = tatp(:)
            end if
            if (LBARY) then
               do l = 1, ntp
                  tp%vb(1, l) = tbx(l); tp%vb(2, l) = tby(l); tp%vb(3, l) = tbz(l)
               end do
            end if
            tp%lfirst = .false.
            ! The barycentric state, which the discard pass keeps up to date when it uses it
            if (ltrmin .or. ltrmax .or. ltrmaxu) then
               call self%pl%h2b(self%cb)
               call tp%h2b(self%cb)
            end if
         end associate
      end subroutine tp_writeback
