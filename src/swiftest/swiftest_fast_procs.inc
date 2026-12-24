      ! The internal procedures of the small-system fast path that do not depend on the integrator (see
      ! swiftest_fast_decl.inc). The integrator's own (accelerations, undo) follow its include of this file.

      subroutine ext_accelerations(tacc)
         !! The perturbers' part of the accelerations at time tacc (swiftest_ext_pert_acc): their tidal field, and the
         !! reflex of their pull on the central body's figure, less, for kicks to barycentric velocities (LBARY), the
         !! bodies' mass-weighted mean of it
         implicit none
         real(DP), intent(in) :: tacc
         integer(I4B) :: l, m
         real(DP) :: r2p, cfac, gsum, tx, ty, tz, fx, fy, fz
         real(DP), dimension(NDIM) :: reflex, abar, off

         call pert_positions(tacc)
         reflex(:) = 0.0_DP
         if (lobl) then
            call swiftest_obl_acc(npert, gmcb, j2rp2, j4rp4, rpert, lall, afig, self%cb%rot * DEG2RAD)
            do m = 1, npert
               reflex(:) = reflex(:) + (gpert(m) / gmcb) * afig(:, m)
            end do
         end if
         aex(:) = 0.0_DP; aey(:) = 0.0_DP; aez(:) = 0.0_DP
         do l = 1, n
            aex(l) = reflex(1); aey(l) = reflex(2); aez(l) = reflex(3)
         end do
         if (lbook_ext) then
            ! The rate at which the field changes the energy, booked by the kicks that use these accelerations
            ! (swiftest_ext_pert_potential), from the same tidal terms: dU/dt = sum_k V_k . [sum_j m_j a_k(x_j) - m_k
            ! a_fig(R_k)], about the barycenter, which is at off relative to the central body. Relative to the
            ! barycenter, a_k(x) is a_k about the central body less a_k(off) about it, and the central body's own term
            ! about itself is zero, so the mass-weighted sum is sum_l m_l a_k(r_l) - M a_k(off)
            call swiftest_ext_pert_velocity(self%ext_pert, tacc, vpert)
            gsum = gmcb
            off(:) = 0.0_DP
            do l = 1, n
               gsum = gsum + gm(l)
               off(1) = off(1) + gm(l) * rx(l); off(2) = off(2) + gm(l) * ry(l); off(3) = off(3) + gm(l) * rz(l)
            end do
            off(:) = off(:) / gsum
            rext = 0.0_DP
            do m = 1, npert
               r2p = dot_product(rpert(:, m), rpert(:, m))
               cfac = -gpert(m) / (r2p * sqrt(r2p))
               fx = 0.0_DP; fy = 0.0_DP; fz = 0.0_DP
               do l = 1, n
                  ! Each term is rounded before it is added (swiftest_ext_pert_tidal_one.inc), so the accelerations are
                  ! the same as when it is added in place
                  tx = 0.0_DP; ty = 0.0_DP; tz = 0.0_DP
                  call ext_pert_tidal_one(cfac, r2p, rpert(1, m), rpert(2, m), rpert(3, m), rx(l), ry(l), rz(l), &
                                          tx, ty, tz)
                  aex(l) = aex(l) + tx; aey(l) = aey(l) + ty; aez(l) = aez(l) + tz
                  fx = fx + gm(l) * tx; fy = fy + gm(l) * ty; fz = fz + gm(l) * tz
               end do
               tx = 0.0_DP; ty = 0.0_DP; tz = 0.0_DP
               call ext_pert_tidal_one(cfac, r2p, rpert(1, m), rpert(2, m), rpert(3, m), off(1), off(2), off(3), &
                                       tx, ty, tz)
               fx = fx - gsum * tx; fy = fy - gsum * ty; fz = fz - gsum * tz
               rext = rext + (vpert(1, m) * fx + vpert(2, m) * fy + vpert(3, m) * fz)
               if (lobl) rext = rext - gpert(m) * dot_product(vpert(:, m), afig(:, m))
            end do
            rext = rext / param%GU
         else
            do m = 1, npert
               r2p = dot_product(rpert(:, m), rpert(:, m))
               cfac = -gpert(m) / (r2p * sqrt(r2p))
               do l = 1, n
                  call ext_pert_tidal_one(cfac, r2p, rpert(1, m), rpert(2, m), rpert(3, m), rx(l), ry(l), rz(l), &
                                          aex(l), aey(l), aez(l))
               end do
            end do
         end if
         if (LBARY) then
            gsum = gmcb
            abar(:) = 0.0_DP
            do l = 1, n
               gsum = gsum + gm(l)
               abar(1) = abar(1) + gm(l) * aex(l)
               abar(2) = abar(2) + gm(l) * aey(l)
               abar(3) = abar(3) + gm(l) * aez(l)
            end do
            abar(:) = abar(:) / gsum
            do l = 1, n
               aex(l) = aex(l) - abar(1)
               aey(l) = aey(l) - abar(2)
               aez(l) = aez(l) - abar(3)
            end do
         end if
      end subroutine ext_accelerations


      pure elemental subroutine ext_pert_tidal_one(cfac, r2p, px, py, pz, rx, ry, rz, ax, ay, az)
         !! The tidal acceleration of one perturber on one body (ext_pert_tidal_all)
         implicit none
         include "../swiftest/swiftest_ext_pert_tidal_one.inc"
      end subroutine ext_pert_tidal_one


      subroutine pert_positions(t)
         !! The perturbers' positions at time t relative to the central body (swiftest_ext_pert_positions_cb), kept for
         !! as long as the bodies do not move
         implicit none
         real(DP), intent(in) :: t
         if (lrp .and. (t == trp)) return
         call load_rr()
         call swiftest_ext_pert_positions_cb(self%ext_pert, t, gmcb, n, gm(1:n), rr(:, 1:n), rpert)
         trp = t
         lrp = .true.
      end subroutine pert_positions


      subroutine load_rr()
         !! The bodies' positions as vectors, for the routines that take them so
         implicit none
         integer(I4B) :: l

         do l = 1, n
            rr(1, l) = rx(l); rr(2, l) = ry(l); rr(3, l) = rz(l)
         end do
      end subroutine load_rr


      subroutine spin_step(sdt, tsp)
         !! A spin step of length sdt at time tsp (swiftest_spin_step_system): the central body precesses the spins of the
         !! oblate bodies, and the perturbers precess them and torque the central body's figure
         implicit none
         real(DP), intent(in) :: sdt
            !! The length of the spin step
         real(DP), intent(in) :: tsp
            !! The time of the spin step
         integer(I4B) :: l

         ! The perturbers' positions now, relative to the central body (swiftest_ext_pert_positions_cb)
         if (lext) call pert_positions(tsp)
         do l = 1, n
            if (.not. lprec(l)) cycle
            spin = [sx(l), sy(l), sz(l)] * DEG2RAD
            if (.not. all(ieee_is_finite(spin))) cycle
            omega = sqrt(dot_product(spin, spin))
            if (omega <= tiny(omega)) cycle
            call precession_axis([rx(l), ry(l), rz(l)], [vx(l), vy(l), vz(l)], gmcb + gm(l), gmcb, shape(l), &
                                 normal, coef, lvalid)
            if (.not. lvalid) cycle
            oldspin = spin
            spin = precess(spin, normal, coef, sdt)
            dlspin(:) = dlspin(:) + inertia(l) * (spin - oldspin)
            ! The perturbers precess it too, each about its direction from the body (precess_external)
            if (lext) then
               before(:) = spin(:)
               do kp = 1, npert
                  dvec(:) = rpert(:, kp) - [rx(l), ry(l), rz(l)]
                  dn = sqrt(dot_product(dvec, dvec))
                  if (dn <= 0.0_DP) cycle
                  spin = precess(spin, dvec / dn, -3.0_DP * gpert(kp) / dn**3 * shape(l), sdt)
               end do
               dlext(:) = dlext(:) + inertia(l) * (spin - before)
            end if
            sx(l) = spin(1) * RAD2DEG; sy(l) = spin(2) * RAD2DEG; sz(l) = spin(3) * RAD2DEG
         end do
         ! The perturbers' torque on the central body's figure, through its own routine, which reads the bodies'
         ! positions from the system and books its work in the ledger
         if (lext) then
            do l = 1, n
               self%pl%rh(1, l) = rx(l); self%pl%rh(2, l) = ry(l); self%pl%rh(3, l) = rz(l)
            end do
            call swiftest_ext_pert_spin_cb(self, param, sdt, rpert)
            if (lobl) call set_pole()
         end if
      end subroutine spin_step


      subroutine add_pairwise()
         !! The bodies' pulls on one another: for each active source body m, compute interactions with all NL target lanes
         !! using unit-stride vectorization over l = 1..NL.
         implicit none
         integer(I4B) :: l, m
         real(DP) :: ddx, ddy, ddz, q2, qi

         do m = 1, n
            do l = 1, NL
               ddx = rx(m) - rx(l)
               ddy = ry(m) - ry(l)
               ddz = rz(m) - rz(l)
               q2 = ddx * ddx + ddy * ddy + ddz * ddz + selfpair(l, m)
               qi = wpair(l, m) / (q2 * sqrt(q2))
               if (LRAD) qi = merge(qi, 0.0_DP, q2 > rlim2(l, m))
               ax(l) = ax(l) + qi * ddx
               ay(l) = ay(l) + qi * ddy
               az(l) = az(l) + qi * ddz
            end do
         end do
      end subroutine add_pairwise


      subroutine book_ext_kick()
         !! The energy and angular momentum of the perturbers' part of the kick just taken
         !! (swiftest_util_book_ledger_kick_system): the energy by the explicit rate of change of their potential, the
         !! angular momentum by the torque of their accelerations, about the central body for barycentric velocities
         !! (LBARY) and about the barycenter for heliocentric ones
         implicit none
         integer(I4B) :: l
         real(DP) :: gsum
         real(DP), dimension(NDIM) :: csum, cv, dv, rl

         cv(:) = 0.0_DP
         if (.not. LBARY) then
            gsum = 0.0_DP
            csum(:) = 0.0_DP
            do l = 1, n
               gsum = gsum + gm(l)
               csum(:) = csum(:) + gm(l) * [rx(l), ry(l), rz(l)]
            end do
            cv(:) = csum(:) / (gmcb + gsum)
         end if
         do l = 1, n
            dv(:) = [aex(l), aey(l), aez(l)] * dth
            rl(:) = [rx(l), ry(l), rz(l)] - cv(:)
            dlext(1) = dlext(1) + self%pl%mass(l) * (rl(2) * dv(3) - rl(3) * dv(2))
            dlext(2) = dlext(2) + self%pl%mass(l) * (rl(3) * dv(1) - rl(1) * dv(3))
            dlext(3) = dlext(3) + self%pl%mass(l) * (rl(1) * dv(2) - rl(2) * dv(1))
         end do
         dEext = dEext + rext * dth
      end subroutine book_ext_kick


      pure function precess(spin, normal, coefficient, dt) result(updated)
         !! The spin of a body precessed about its orbit normal (spin_precess)
         implicit none
         include "../swiftest/swiftest_spin_precess.inc"
      end function precess


      pure subroutine precession_axis(r, v, mu, gmcb, shape, normal, coefficient, lvalid)
         !! The orbit normal of a body and the constant of the precession of its spin (spin_precession_axis)
         implicit none
         include "../swiftest/swiftest_spin_precession_axis.inc"
      end subroutine precession_axis


      pure elemental subroutine p4_one(inv_c2, rx, ry, rz, vx, vy, vz, dt)
         !! The GR position kick of one body (swiftest_gr_p4_pos_kick)
         implicit none
         include "../swiftest/swiftest_gr_p4_one.inc"
      end subroutine p4_one


      pure elemental subroutine gr_acc_one(c, rx, ry, rz, ax, ay, az)
         !! The GR acceleration of one body (swiftest_gr_kick_getacch)
         implicit none
         include "../swiftest/swiftest_gr_acc_one.inc"
      end subroutine gr_acc_one


      pure elemental subroutine obl_acc_one(gmcb, j2rp2, j4rp4, shx, shy, shz, rx, ry, rz, ax, ay, az)
         !! The zonal acceleration of one body (swiftest_obl_acc)
         implicit none
         include "../swiftest/swiftest_obl_acc_one.inc"
      end subroutine obl_acc_one


      subroutine peri_one(mu, rx, ry, rz, vx, vy, vz, tdir, isperi, atp, q)
         !! One body's pericenter-passage flag (swiftest_util_peri)
         implicit none
         include "../swiftest/swiftest_util_peri_one.inc"
      end subroutine peri_one


      subroutine undo_common()
         !! Restore the state at the start of the step being taken that does not depend on the integrator
         implicit none
         rx(:) = rx0(:); ry(:) = ry0(:); rz(:) = rz0(:)
         lrp = .false.
         vx(:) = vx0(:); vy(:) = vy0(:); vz(:) = vz0(:)
         ax(:) = ax0(:); ay(:) = ay0(:); az(:) = az0(:)
         if (lqmin) then
            isperi(:) = isperi0(:); peri(:) = peri0(:); atp(:) = atp0(:)
         end if
         if (lobl) then
            aox(:) = aox0(:); aoy(:) = aoy0(:); aoz(:) = aoz0(:); aocb(:) = aocb0(:)
         end if
         if (lspinstep) then
            sx(:) = sx0(:); sy(:) = sy0(:); sz(:) = sz0(:); pend = pend0; dlspin(:) = dlspin0(:)
         end if
         if (ltide) theat = theat0
         if (lext) then
            aex(:) = aex0(:); aey(:) = aey0(:); aez(:) = aez0(:); dEext = dEext0; dlext(:) = dlext0(:)
            rext = rext0
            if (lbook_ext) self%ledger(id_ext) = ledext0
         end if
         if (lsave_cb) then
            self%cb%rot(:) = rot0(:); self%cb%dL(:) = dl0(:); self%cb%rotaxis(:) = rotaxis0(:)
            self%cb%dLmag = dlmag0
            self%cb%rotphase = rotphase0; self%cb%rotphase_end = rotphase_end0
            self%cb%rotphase_t = rotphase_t0; self%cb%rotphase_end_t = rotphase_end_t0
            self%cb%rotkbeg(:) = rotkbeg0(:); self%cb%rotkend(:) = rotkend0(:)
            self%cb%tkbeg = tkbeg0; self%cb%tkend = tkend0
            self%cb%lkbeg = lkbeg0; self%cb%lkend = lkend0
            if (lobl) then
               self%cb%aobl(:) = aocb0(:); self%cb%aoblbeg(:) = aoblbeg0(:); self%cb%aoblend(:) = aoblend0(:)
               call set_pole()
            end if
         end if
      end subroutine undo_common


      subroutine save_cb()
         !! Keep the central body's state at the start of the step, to undo it
         implicit none
         rot0(:) = self%cb%rot(:); dl0(:) = self%cb%dL(:); rotaxis0(:) = self%cb%rotaxis(:)
         dlmag0 = self%cb%dLmag
         rotphase0 = self%cb%rotphase; rotphase_end0 = self%cb%rotphase_end
         rotphase_t0 = self%cb%rotphase_t; rotphase_end_t0 = self%cb%rotphase_end_t
         rotkbeg0(:) = self%cb%rotkbeg(:); rotkend0(:) = self%cb%rotkend(:); tkbeg0 = self%cb%tkbeg; tkend0 = self%cb%tkend
         lkbeg0 = self%cb%lkbeg; lkend0 = self%cb%lkend
         aoblbeg0(:) = self%cb%aoblbeg(:); aoblend0(:) = self%cb%aoblend(:)
      end subroutine save_cb


      subroutine set_pole()
         !! The pole of the zonal field: the central body's spin axis, or the z axis if it does not spin
         implicit none
         real(DP), dimension(NDIM) :: srad
         real(DP) :: s2

         shx = 0.0_DP; shy = 0.0_DP; shz = 1.0_DP
         srad(:) = self%cb%rot(:) * DEG2RAD
         s2 = dot_product(srad, srad)
         if (s2 > 0.0_DP) then
            shx = srad(1) / sqrt(s2); shy = srad(2) / sqrt(s2); shz = srad(3) / sqrt(s2)
         end if
      end subroutine set_pole


      subroutine zonal_field()
         !! The central body's zonal field on the bodies, and its reflex (swiftest_obl_acc)
         implicit none
         integer(I4B) :: l

         ! The spare lanes, whose weight w is 0, take no field
         do l = 1, NL
            call obl_acc_one(gmcb, j2rp2, j4rp4, shx, shy, shz, rx(l), ry(l), rz(l), aox(l), aoy(l), aoz(l))
            aox(l) = aox(l) * w(l)
            aoy(l) = aoy(l) * w(l)
            aoz(l) = aoz(l) * w(l)
         end do
         aocb(:) = 0.0_DP
         do l = n, 1, -1
            aocb(1) = aocb(1) - gm(l) * aox(l) / gmcb
            aocb(2) = aocb(2) - gm(l) * aoy(l) / gmcb
            aocb(3) = aocb(3) - gm(l) * aoz(l) / gmcb
         end do
      end subroutine zonal_field


      subroutine add_zonal(sgn)
         !! Add (sgn = 1) or take away (sgn = -1) the zonal field from the accelerations: less its reflex, except for kicks
         !! to barycentric velocities (LBARY), which move the central body by it (swiftest_non_spherical_cb_acc_pl)
         implicit none
         real(DP), intent(in) :: sgn
         integer(I4B) :: l

         if (LBARY) then
            do l = 1, NL
               ax(l) = ax(l) + sgn * aox(l)
               ay(l) = ay(l) + sgn * aoy(l)
               az(l) = az(l) + sgn * aoz(l)
            end do
            return
         end if
         do l = 1, NL
            ax(l) = ax(l) + sgn * (aox(l) - aocb(1) * w(l))
            ay(l) = ay(l) + sgn * (aoy(l) - aocb(2) * w(l))
            az(l) = az(l) + sgn * (aoz(l) - aocb(3) * w(l))
         end do
      end subroutine add_zonal


      function cb_torque(lact) result(torque)
         !! The bodies' torque on the central body's zonal field (swiftest_obl_cb_spin_torque)
         implicit none
         logical, intent(out) :: lact
         real(DP), dimension(NDIM) :: torque
         integer(I4B) :: l

         torque(:) = 0.0_DP
         lact = param%lrotation .and. (dot_product(self%cb%rot(:), self%cb%rot(:)) > 0.0_DP) .and. (icb > 0.0_DP)
         if (.not. lact) return
         do l = 1, n
            torque(1) = torque(1) - self%pl%mass(l) * (ry(l) * aoz(l) - rz(l) * aoy(l))
            torque(2) = torque(2) - self%pl%mass(l) * (rz(l) * aox(l) - rx(l) * aoz(l))
            torque(3) = torque(3) - self%pl%mass(l) * (rx(l) * aoy(l) - ry(l) * aox(l))
         end do
      end function cb_torque


      subroutine cb_kick(islot, tk)
         !! The central body's spin over a half-step kick at time tk, by the implicit midpoint rule, the bodies being kicked
         !! with the field of the axis in the middle of the kick (swiftest_obl_kick_cb_spin)
         implicit none
         integer(I4B), intent(in) :: islot
         real(DP),     intent(in) :: tk
         integer(I4B), parameter :: MAXITER = 20
         real(DP), parameter :: TOL = 4 * epsilon(1.0_DP)
         integer(I4B) :: iter
         real(DP), dimension(NDIM) :: torque, dlb, dlmid, dlnew
         real(DP) :: lscale
         logical :: lact

         torque = cb_torque(lact)
         dlb(:) = self%cb%dL(:)
         dlmid(:) = dlb(:)
         lscale = sqrt(dot_product(self%cb%L0(:) + dlb(:), self%cb%L0(:) + dlb(:)))
         if (lact) then
            do iter = 1, MAXITER
               dlnew(:) = dlb(:) + 0.5_DP * dth * torque(:)
               if (maxval(abs(dlnew(:) - dlmid(:))) <= TOL * lscale) exit
               dlmid(:) = dlnew(:)
               self%cb%dL(:) = dlmid(:)
               call swiftest_obl_set_cb_rot(self%cb)
               call set_pole()
               call add_zonal(-1.0_DP)
               call zonal_field()
               call add_zonal(1.0_DP)
               torque = cb_torque(lact)
            end do
         end if
         self%cb%dL(:) = dlmid(:)
         call swiftest_obl_set_cb_rot(self%cb)
         if (islot == 1) then
            self%cb%rotkbeg(:) = self%cb%rot(:); self%cb%tkbeg = tk; self%cb%lkbeg = .true.
            self%cb%aoblbeg(:) = aocb(:)
         else
            self%cb%rotkend(:) = self%cb%rot(:); self%cb%tkend = tk; self%cb%lkend = .true.
            self%cb%aoblend(:) = aocb(:)
         end if
         self%cb%dL(:) = dlb(:) + dth * torque(:)
         call swiftest_obl_keep_cb_spin_length(self%cb, dlb)
         call set_pole()
      end subroutine cb_kick


      subroutine tides(lbeg)
         !! A half-step of the tides, at the start (lbeg) or the end of the step (swiftest_tides_step_system): each
         !! dissipating body, the central body first at the start and last at the end, takes the tide every other body
         !! raises on it, and the heliocentric frame is restored after the central body took its share of the impulses
         implicit none
         logical, intent(in) :: lbeg
         integer(I4B) :: l, m, first, last, stride
         real(DP), dimension(NDIM, 0:NL) :: pos, vel
         real(DP), dimension(NDIM) :: spn, spn0, dsm

         pos(:, 0) = 0.0_DP
         vel(:, 0) = 0.0_DP
         do l = 1, n
            pos(1, l) = rx(l); pos(2, l) = ry(l); pos(3, l) = rz(l)
            vel(1, l) = vx(l); vel(2, l) = vy(l); vel(3, l) = vz(l)
         end do
         first = merge(0, n, lbeg)
         last = merge(n, 0, lbeg)
         stride = merge(1, -1, lbeg)
         do l = first, last, stride
            if ((.not. lint(l)) .or. (tresp(l) <= 0.0_DP)) cycle
            if (l == 0) then
               spn(:) = self%cb%rot(:) * DEG2RAD
            else
               spn(:) = [sx(l), sy(l), sz(l)] * DEG2RAD
            end if
            spn0(:) = spn(:)
            dsm(:) = 0.0_DP
            if (lconstq) then
               do m = first, last, stride
                  if ((l == m) .or. (.not. lint(m))) cycle
                  if ((l /= 0) .and. (m /= 0)) cycle
                  call swiftest_tides_pair(param, tmass(l), tradius(l), tip(l), tresp(l), tmass(m), dth, pos(:, l), &
                                           pos(:, m), vel(:, l), vel(:, m), spn, dsm, theat)
               end do
            else
               do m = first, last, stride
                  if ((l == m) .or. (.not. lint(m))) cycle
                  call time_lag_pair(pos(:, l), pos(:, m), tinvm(l), tinvm(m), tm2(m), tinvi(l), tcoef(l), dth, &
                                     vel(:, l), vel(:, m), spn, dsm, theat)
               end do
            end if
            if (l == 0) then
               call swiftest_obl_add_cb_spin(self%cb, dsm)
            else
               sx(l) = sx(l) + (spn(1) - spn0(1)) * RAD2DEG
               sy(l) = sy(l) + (spn(2) - spn0(2)) * RAD2DEG
               sz(l) = sz(l) + (spn(3) - spn0(3)) * RAD2DEG
            end if
         end do
         do l = 1, n
            if (.not. lint(l)) cycle
            vx(l) = vel(1, l) - vel(1, 0); vy(l) = vel(2, l) - vel(2, 0); vz(l) = vel(3, l) - vel(3, 0)
            if (lconstq) then
               rx(l) = pos(1, l) - pos(1, 0); ry(l) = pos(2, l) - pos(2, 0); rz(l) = pos(3, l) - pos(3, 0)
            end if
         end do
         ! The constant-Q tides move the bodies, and with them the central body relative to the perturbers
         if (lconstq) lrp = .false.
         if (lobl .and. ltide_cb) call set_pole()
      end subroutine tides


      pure subroutine time_lag_pair(rsource, rtarget, inv_source_mass, inv_target_mass, target_mass2, inv_inertia, &
                                    coefficient, dt, vsource, vtarget, spin, delta_spin_momentum, heat)
         !! The constant-time-lag tide of one pair: swiftest_tides_time_lag_pair, included here to be inlined
         implicit none
         include "../swiftest/swiftest_tides_time_lag_pair.inc"
      end subroutine time_lag_pair


      pure elemental function lmeet(xr, yr, zr, vxr, vyr, vzr, q2crit, tdir, adt) result(lhit)
         !! Whether two bodies, at separation r and relative velocity v, may come within the distance sqrt(q2crit) of each
         !! other over a step of length adt in the direction of time tdir in a straight line: within it now, or approaching
         !! and within it at their closest over the step. It finds every pair that encounter_check_one or the closest-
         !! approach test of swiftest_discard_pl_tp finds, and, of the pairs that barely move relative to each other, also
         !! those within it at the end of the step. Written without branches, so that a loop over pairs vectorizes: a merge
         !! with the division in one of its arms compiles to a branch, which GCC keeps under its default trapping math.
         implicit none
         real(DP), intent(in) :: xr, yr, zr, vxr, vyr, vzr, q2crit, tdir, adt
         logical :: lhit
         real(DP) :: q2, vdotr, v2, tc

         q2 = xr * xr + yr * yr + zr * zr
         vdotr = tdir * (vxr * xr + vyr * yr + vzr * zr)
         v2 = vxr * vxr + vyr * vyr + vzr * vzr
         ! The time of closest approach, clamped to the step: zero when receding, adt when still approaching at its end
         tc = min(max(-vdotr / max(v2, tiny(1.0_DP)), 0.0_DP), adt)
         lhit = (min(q2, q2 + tc * (2 * vdotr + v2 * tc)) <= q2crit)
      end function lmeet
