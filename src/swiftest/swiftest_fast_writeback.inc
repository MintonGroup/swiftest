      ! The write-back of the small-system fast path that does not depend on the integrator (see swiftest_fast_decl.inc),
      ! after the integrator wrote back its own state and filled rbeg and rend with the positions at the ends of the last
      ! step kept
         do j = 1, n
            pl%rh(1, j) = rx(j); pl%rh(2, j) = ry(j); pl%rh(3, j) = rz(j)
            pl%vh(1, j) = vx(j); pl%vh(2, j) = vy(j); pl%vh(3, j) = vz(j)
            pl%ah(1, j) = ax(j); pl%ah(2, j) = ay(j); pl%ah(3, j) = az(j)
            if (lgr .and. allocated(pl%agr)) then
               pl%agr(1, j) = agx(j); pl%agr(2, j) = agy(j); pl%agr(3, j) = agz(j)
            end if
            if (lqmin) then
               pl%isperi(j) = isperi(j); pl%peri(j) = peri(j); pl%atp(j) = atp(j)
            end if
         end do
         if (lobl) then
            do j = 1, n
               pl%aobl(1, j) = aox(j); pl%aobl(2, j) = aoy(j); pl%aobl(3, j) = aoz(j)
            end do
            cb%aobl(:) = aocb(:)
         end if
         if (lspin .or. ltide) then
            do j = 1, n
               if (lspun(j)) then
                  pl%rot(1, j) = sx(j); pl%rot(2, j) = sy(j); pl%rot(3, j) = sz(j)
               end if
            end do
         end if
         if (ltide .and. param%lenergy) then
            if (self%ledger_id_tides == 0) self%ledger_id_tides = self%get_ledger_id("tides")
            id_tide = self%ledger_id_tides
            if (id_tide > 0) call self%book_ledger(id_tide, dE=-theat)
         end if
         if (lspin) then
            if (param%lenergy) then
               if (self%ledger_id_spin_precession == 0) self%ledger_id_spin_precession = self%get_ledger_id("spin_precession")
               id_prec = self%ledger_id_spin_precession
               if (id_prec > 0) call self%book_ledger(id_prec, dL=dlspin)
            end if
         end if
         if (param%lrotation) self%pending_spin_dt = pend
         if (lbook_ext) then
            call self%book_ledger(id_ext, dE=dEext, dL=dlext)
            ! The perturbers' part of the accelerations at the end of the step, for the normal path's next kick
            if (allocated(self%ledger_accel)) then
               do j = 1, size(self%ledger_accel)
                  if (.not. allocated(self%ledger_accel(j)%ah)) cycle
                  if (size(self%ledger_accel(j)%ah, 2) < n) cycle
                  do i = 1, n
                     self%ledger_accel(j)%ah(1, i) = aex(i)
                     self%ledger_accel(j)%ah(2, i) = aey(i)
                     self%ledger_accel(j)%ah(3, i) = aez(i)
                  end do
                  self%ledger_accel(j)%nbody = n
               end do
            end if
         end if
         call pl%set_beg_end(rbeg=rbeg(:, 1:n), tbeg=tlast, rend=rend(:, 1:n), tend=tlast + dt)
