      ! The set-up of the spins, tides, zonal field, step and discard tests of the small-system fast path, after the
      ! bodies are loaded (see swiftest_fast_decl.inc).
         ! The spins of the oblate bodies, which the central body precesses (swiftest_spin_step_system)
         lprec(:) = .false.
         lspun(:) = .false.
         shape(:) = 0.0_DP
         inertia(:) = 0.0_DP
         sx(:) = 0.0_DP; sy(:) = 0.0_DP; sz(:) = 0.0_DP
         if (param%lrotation) then
            do j = 1, n
               if (.not. all(ieee_is_finite(pl%rot(:, j)))) cycle
               sx(j) = pl%rot(1, j); sy(j) = pl%rot(2, j); sz(j) = pl%rot(3, j)
               lspun(j) = .true.
               if (all(ieee_is_finite(pl%Ip(:, j)))) then
                  if (pl%Ip(3, j) > 0.0_DP) shape(j) = 1.0_DP - 0.5_DP * sum(pl%Ip(:2, j)) / pl%Ip(3, j)
               end if
               if (shape(j) == 0.0_DP) cycle
               lprec(j) = .true.
               if (allocated(pl%radius)) inertia(j) = pl%Ip(3, j) * pl%mass(j) * pl%radius(j)**2
               if (.not. ieee_is_finite(inertia(j))) inertia(j) = 0.0_DP
            end do
         end if
         lspin = any(lprec(:))
         lspinstep = param%lrotation .and. (lspin .or. lext)
         lrotphase = lobl .or. lspinstep .or. param%ltides
         lsave_cb = lrotphase
         omega_cb = sqrt(dot_product(cb%rot, cb%rot))

         ! The tides, set up as swiftest_tides_step_system sets them up. They need rotation (swiftest_io checks it).
         ltide = .false.
         ltide_cb = .false.
         lconstq = .false.
         tresp(:) = 0.0_DP
         tmass(:) = 0.0_DP; tradius(:) = 0.0_DP; tip(:) = 0.0_DP
         lint(:) = .false.
         if (param%ltides) then
            lconstq = (param%itide_model == TIDE_MODEL_CONSTANT_Q)
            tmass(0) = cb%mass; tradius(0) = cb%radius; tip(0) = cb%Ip(3)
            lint(0) = .true.
            do j = 1, n
               tmass(j) = pl%mass(j); tradius(j) = pl%radius(j); tip(j) = pl%Ip(3, j)
               lint(j) = (tmass(j) > 0.0_DP)
            end do
            if (lconstq) then
               if (cb%Q > 0.0_DP) tresp(0) = cb%k2 / cb%Q
               do j = 1, n
                  if (pl%Q(j) > 0.0_DP) tresp(j) = pl%k2(j) / pl%Q(j)
               end do
            else
               tresp(0) = cb%k2 * cb%tlag
               do j = 1, n
                  tresp(j) = pl%k2(j) * pl%tlag(j)
               end do
            end if
            ltide = any(tresp(0:n) > 0.0_DP)
            tinvm(:) = 0.0_DP; tm2(:) = 0.0_DP; tinertia(:) = 0.0_DP; tinvi(:) = 0.0_DP; tcoef(:) = 0.0_DP
            do j = 0, n
               if (.not. lint(j)) cycle
               tinvm(j) = 1.0_DP / tmass(j)
               tm2(j) = tmass(j)**2
               tinertia(j) = tip(j) * tmass(j) * tradius(j)**2
               if (tinertia(j) > 0.0_DP) tinvi(j) = 1.0_DP / tinertia(j)
               tcoef(j) = 6.0_DP * param%GU * tresp(j) * tradius(j)**5
            end do
            ltide_cb = ltide .and. (tresp(0) > 0.0_DP)
            ! A tidal body whose spin is not finite is left to the normal path
            if (ltide) then
               do j = 1, n
                  if ((tresp(j) > 0.0_DP) .and. lint(j) .and. (.not. lspun(j))) return
               end do
            end if
         end if
         theat = 0.0_DP
         ! The constant-Q tides move the bodies (lfresh), so an integrator that carries the accelerations of the last
         ! kick into the next one (WHM) takes them anew at the start of each step, as its mark_state_changed has it.
         ! The tides on the central body turn its spin, and with it the axis of its zonal field (lturn), so the
         ! accelerations are computed anew then too.
         lfresh = ltide .and. lconstq
         if (lobl .and. ltide_cb) lturn = .true.
         pend = self%pending_spin_dt
         dlspin(:) = 0.0_DP

         ! The zonal field of the central body (swiftest_obl_acc)
         aox(:) = 0.0_DP; aoy(:) = 0.0_DP; aoz(:) = 0.0_DP
         aocb(:) = 0.0_DP
         if (lobl) then
            do j = 1, n
               aox(j) = pl%aobl(1, j); aoy(j) = pl%aobl(2, j); aoz(j) = pl%aobl(3, j)
            end do
            aocb(:) = cb%aobl(:)
            j2rp2 = cb%j2rp2
            j4rp4 = cb%j4rp4
            call set_pole()
         end if
         icb = cb%Ip(3) * cb%mass * cb%radius**2

         do i = 1, NL
            do j = 1, NL
               wpair(j, i) = merge(0.0_DP, w(j), i == j) * gm(i)
               selfpair(j, i) = merge(1.0_DP, 0.0_DP, i == j)
            end do
         end do

         dt = param%dt
         dth = 0.5_DP * dt
         tdir = sign(1.0_DP, dt)
         t0 = param%tgrid
         iloop0 = param%iloop
         tlast = self%t
         gmcb = cb%Gmass
         inv_c2 = param%inv_c2
         lgr = param%lgr

         ! The discard tests of swiftest_discard_pl, run only when the discard pass runs (swiftest_discard_system)
         lcheck = allocated(self%pl_discards)
         lrmin = lcheck .and. (param%rmin >= 0.0_DP)
         lrmax = lcheck .and. (param%rmax >= 0.0_DP)
         lrmaxu = lcheck .and. (param%rmaxu >= 0.0_DP)
         lqmin = lcheck .and. (param%qmin >= 0.0_DP)
         rmin2 = max(param%rmin * param%rmin, cb%radius * cb%radius) * (1.0_DP + MARGIN)
         rmax2 = param%rmax**2 * (1.0_DP - MARGIN)
         rmaxu2 = param%rmaxu**2 * (1.0_DP - MARGIN)
         gmtot = self%Gmtot
         qlim = param%qmin * (1.0_DP + MARGIN)
         alo = max(param%qmin_alo, 0.0_DP) * (1.0_DP - MARGIN)
         ahi = param%qmin_ahi * (1.0_DP + MARGIN)

