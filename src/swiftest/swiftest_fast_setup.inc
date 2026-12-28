      ! The checks and set-up of the small-system fast path that do not depend on the integrator (see
      ! swiftest_fast_decl.inc), from inside its select type on the bodies and its associate of the central body cb.
         if (allocated(param%tide_ids)) return
         n = pl%nbody
         if ((n < 1) .or. (n > NL)) return
         if (.not. all(pl%lmask(1:n))) return
         if (any(pl%status(1:n) /= ACTIVE)) return
         ! The test particles, for an integrator whose fast path takes them along (LTP). Those that the normal path
         ! would share out among threads, it is left to take.
         ntp = 0
         if (allocated(self%tp)) ntp = self%tp%nbody
         if (ntp > 0) then
            if (.not. LTP) return
            if (.not. all(self%tp%lmask(1:ntp))) return
            if (any(self%tp%status(1:ntp) /= ACTIVE)) return
            if (param%lclose .and. (.not. allocated(pl%radius))) return
            !$ if (omp_tuning_nthreads(int(ntp, I8B) * int(n, I8B)) > 1) return
         end if
         ! With spins evolving, the central body torques the spins of oblate bodies, which the fast path precesses as
         ! swiftest_spin_step_system does, with the closing half-step of each step left pending for the next. The
         ! central body's rotation phase is committed and advanced as swiftest_step_system does it, through its own
         ! methods, from whatever axis it was last measured from.
         if (param%lrotation) then
            if (.not. allocated(pl%Ip)) return
            if (any(pl%ldiscard(1:n))) return
         end if
         ! The central body's zonal field (J2 and J4), with the reaction of its spin to the bodies' torque on it, which
         ! turns its axis during each kick (swiftest_obl_kick_cb_spin); spherical harmonics are left to the normal path
         lobl = param%lnon_spherical_cb
         lturn = .false.
         if (lobl) then
            if (allocated(cb%c_lm)) return
            if (.not. allocated(pl%aobl)) return
            lturn = swiftest_obl_spin_turns(self, param)
         end if

         ! The external perturbers: their tidal field on the bodies and its reflex through the central body's figure
         ! (swiftest_ext_pert_acc), their torques on the spins of the bodies (swiftest_spin_step_system) and of the
         ! central body (swiftest_ext_pert_spin_cb), and the energy ledger of their work on the kicks
         ! (swiftest_util_book_ledger_kick_system), which this books itself; any other process the ledger records by
         ! its accelerations is left to the normal path
         lext = .false.
         npert = 0
         if (param%lext_pert) then
            if (allocated(self%ext_pert)) npert = self%ext_pert%npert
            lext = (npert > 0)
         end if
         ! The perturbers' pull on the test particles, and the tides, which shift them with the central body, are left
         ! to the normal path
         if ((ntp > 0) .and. (lext .or. param%ltides)) return
         lbook_ext = lext .and. param%lenergy .and. allocated(self%ledger)
         id_ext = 0
         if (lbook_ext) then
            if (self%ledger_id_ext_pert == 0) self%ledger_id_ext_pert = self%get_ledger_id("external_perturbers")
            id_ext = self%ledger_id_ext_pert
            lbook_ext = (id_ext > 0)
         end if
         if (allocated(self%ledger_accel)) then
            do j = 1, size(self%ledger_accel)
               if ((self%ledger_accel(j)%id /= id_ext) .or. (.not. lbook_ext)) return
            end do
         end if
         if (lext) then
            allocate(gpert(npert), rpert(NDIM, npert), afig(NDIM, npert), vpert(NDIM, npert), lall(npert))
            gpert(:) = self%ext_pert%Gmass(1:npert)
            lall(:) = .true.
         end if
         aex(:) = 0.0_DP; aey(:) = 0.0_DP; aez(:) = 0.0_DP
         rext = 0.0_DP
         if (lext) then
            ! The part of the accelerations at the end of the last step that the perturbers gave, which the opening
            ! kick's ledger uses if they are not computed anew
            if (allocated(self%ledger_accel)) then
               do j = 1, size(self%ledger_accel)
                  if (self%ledger_accel(j)%nbody /= n) cycle
                  do i = 1, n
                     aex(i) = self%ledger_accel(j)%ah(1, i)
                     aey(i) = self%ledger_accel(j)%ah(2, i)
                     aez(i) = self%ledger_accel(j)%ah(3, i)
                  end do
                  if (self%ledger_accel(j)%lrate) rext = self%ledger_accel(j)%rate
               end do
            end if
         end if
         dEext = 0.0_DP
         dlext(:) = 0.0_DP
         lrp = .false.
         trp = 0.0_DP
