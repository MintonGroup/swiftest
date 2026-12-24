      ! The close of a step of the small-system fast path, common to the integrators (see swiftest_fast_decl.inc),
      ! after the closing half-step of the tides: the discard pass, and the step is kept. The integrator closes the loop.
            ! The discard pass. A body that might be discarded sends this step back to the normal path.
            lfail = .false.
            if (lrmin .or. lrmax) then
               do j = 1, n
                  r2 = rx(j) * rx(j) + ry(j) * ry(j) + rz(j) * rz(j)
                  if (lrmax .and. (r2 > rmax2)) lfail = .true.
                  if (lrmin .and. (r2 < rmin2)) lfail = .true.
               end do
            end if
            if (lrmaxu) then
               ! Unbound and beyond rmaxu from the barycenter (swiftest_util_coord_h2b_pl, swiftest_discard_cb_body)
               cbx = 0.0_DP; cby = 0.0_DP; cbz = 0.0_DP
               cvx = 0.0_DP; cvy = 0.0_DP; cvz = 0.0_DP
               do j = 1, n
                  cbx = cbx - gm(j) * rx(j); cby = cby - gm(j) * ry(j); cbz = cbz - gm(j) * rz(j)
                  cvx = cvx - gm(j) * vx(j); cvy = cvy - gm(j) * vy(j); cvz = cvz - gm(j) * vz(j)
               end do
               cbx = cbx / gmtot; cby = cby / gmtot; cbz = cbz / gmtot
               cvx = cvx / gmtot; cvy = cvy / gmtot; cvz = cvz / gmtot
               do j = 1, n
                  bx = rx(j) + cbx; by = ry(j) + cby; bz = rz(j) + cbz
                  r2 = bx * bx + by * by + bz * bz
                  if (r2 > rmaxu2) then
                     ux = vx(j) + cvx; uy = vy(j) + cvy; uz = vz(j) + cvz
                     energy = 0.5_DP * (ux * ux + uy * uy + uz * uz) - gmtot / sqrt(r2)
                     if (energy > -MARGIN * gmtot / sqrt(r2)) lfail = .true.
                  end if
               end do
            end if
            if (lqmin) then
               ! swiftest_util_peri, then, at a pericenter passage, swiftest_discard_peri_body without its exemption of
               ! bodies near a planet
               do j = 1, n
                  iperi = isperi(j)
                  call peri_one(mu(j), rx(j), ry(j), rz(j), vx(j), vy(j), vz(j), tdir, isperi(j), atp(j), peri(j))
                  if ((iperi == -1) .and. (isperi(j) == 0)) then
                     if ((atp(j) >= alo) .and. ((param%qmin_ahi <= 0.0_DP) .or. (atp(j) <= ahi)) &
                         .and. (peri(j) <= qlim)) lfail = .true.
                  end if
               end do
            end if
            if (lfail) then
               call undo()
               exit
            end if

            ! The step is kept (swiftest_step_system: the rotation phase and the time, and, for an integrator whose spin
            ! half-steps are not combined, the closing one)
            tlast = self%t
            self%t = t0 + (iloop0 + k - 1) * dt
            if (lrotphase) then
               cb%rotphase = cb%rotphase_end
               cb%rotphase_t = cb%rotphase_end_t
               if ((.not. LFUSE) .and. lspinstep) then
                  call spin_step(pend, self%t)
                  pend = 0.0_DP
               end if
               call cb%rotphase_commit()
            end if
            ndone = k
