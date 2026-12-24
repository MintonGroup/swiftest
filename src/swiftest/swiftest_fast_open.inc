      ! The opening of a step of the small-system fast path, common to the integrators (see swiftest_fast_decl.inc):
      ! the state at its start is kept, to undo it, and the spin step, the opening half-step of the tides and the central
      ! body's rotation phase are taken.
            rx0(:) = rx(:); ry0(:) = ry(:); rz0(:) = rz(:)
            vx0(:) = vx(:); vy0(:) = vy(:); vz0(:) = vz(:)
            ax0(:) = ax(:); ay0(:) = ay(:); az0(:) = az(:)
            if (lqmin) then
               isperi0(:) = isperi(:); peri0(:) = peri(:); atp0(:) = atp(:)
            end if
            if (lobl) then
               aox0(:) = aox(:); aoy0(:) = aoy(:); aoz0(:) = aoz(:); aocb0(:) = aocb(:)
            end if
            if (lspinstep) then
               sx0(:) = sx(:); sy0(:) = sy(:); sz0(:) = sz(:); pend0 = pend; dlspin0(:) = dlspin(:)
            end if
            if (ltide) theat0 = theat
            if (lext) then
               aex0(:) = aex(:); aey0(:) = aey(:); aez0(:) = aez(:); dEext0 = dEext; dlext0(:) = dlext(:)
               rext0 = rext
               if (lbook_ext) ledext0 = self%ledger(id_ext)
            end if
            if (lsave_cb) call save_cb()
            tstep = self%t

            ! The spin step that opens the step: its own half and the pending half of the last one
            if (lspinstep) then
               spin_dt = 0.5_DP * dt + pend
               pend = 0.5_DP * dt
               call spin_step(spin_dt, tstep)
            end if

            ! The opening half-step of the tides
            if (ltide) call tides(.true.)

            ! The central body's rotation phase at the end of the step (swiftest_step_system)
            if (lrotphase) then
               call cb%rotphase_commit()
               call cb%rotphase_update(param, tstep, dt)
            end if
