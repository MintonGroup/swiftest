! Copyright 2026 - David Minton
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule (swiftest) s_swiftest_discard
contains

   module subroutine swiftest_discard_system(self, param)
      !! author: David A. Minton
      !!
      !! Calls the discard methods for each body class and then the write method if any discards were detected
      !!
      implicit none
      ! Arguments
      class(swiftest_nbody_system), intent(inout) :: self   
         !! Swiftest nbody_system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters
      ! Internals
      logical :: lpl_check, ltp_check
      logical :: ldiscard_pl, ldiscard_tp

      ldiscard_pl = .false.
      ldiscard_tp = .false.
      lpl_check = allocated(self%pl_discards) .and. self%pl%nbody > 0
      ltp_check = allocated(self%tp_discards) .and. self%tp%nbody > 0

      associate(nbody_system => self,&
                tp => self%tp, &
                pl => self%pl,&
                npl => self%pl%nbody, &
                ntp => self%tp%nbody)
         if (lpl_check .and. npl > 0) then
            call pl%discard(nbody_system, param)
            ldiscard_pl = any(pl%ldiscard(:))
         end if
            
         if (ltp_check .and. ntp > 0) then
            call tp%discard(nbody_system, param)
            ldiscard_tp = any(tp%ldiscard(:)) 
         end if

         if (ldiscard_pl) call pl%rearray(nbody_system, param) 
         if (ldiscard_tp) call tp%rearray(nbody_system, param)
      end associate

      return
   end subroutine swiftest_discard_system


   module subroutine swiftest_discard_pl(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Placeholder method for discarding massive bodies. This method does nothing except to ensure that the discard flag is set 
      !! to false. This method is intended to be overridden by more advanced integrators.
      implicit none
      ! Arguments
      class(swiftest_pl),           intent(inout) :: self   
         !! Swiftest massive body object
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameter

      ! Internals
      logical :: lbary

      if (self%nbody == 0) return
      associate(pl => self, cb => nbody_system%cb)
         pl%ldiscard = pl%status(:) /= ACTIVE
         ! The rmin and rmax checks use heliocentric positions; only the rmaxu (barycentric energy) and barycentric qmin
         ! checks need the barycentric state. Converting every step would cost a sizable fraction of a small system's step.
         lbary = (param%rmaxu >= 0.0_DP) .or. ((param%qmin >= 0.0_DP) .and. (param%qmin_coord == "BARY"))
         if (lbary) call pl%h2b(cb) 

         if ((param%rmin >= 0.0_DP) .or. &
             (param%rmax >= 0.0_DP) .or. & 
             (param%rmaxu >= 0.0_DP)) call swiftest_discard_cb_body(pl, nbody_system, param)
         if (param%qmin >= 0.0_DP) call swiftest_discard_peri_body(pl, nbody_system, param)
         ! Whatever resolves a discard gets an up-to-date barycentric state
         if ((.not. lbary) .and. any(pl%ldiscard(1:pl%nbody))) call pl%h2b(cb)
      end associate

      return
   end subroutine swiftest_discard_pl


   module subroutine swiftest_discard_tp(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Check to see if particles should be discarded based on their positions relative to the massive bodies
      !! 
      !! Adapted from David E. Kaufmann's Swifter routine: discard.f90
      !! Adapted from Hal Levison's Swift routine discard.
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: self   
         !! Swiftest test particle object
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameter

      if (self%nbody == 0) return

      associate(tp => self, cb => nbody_system%cb, pl => nbody_system%pl)
         tp%ldiscard = tp%status(:) /= ACTIVE
         if ((param%rmin >= 0.0_DP) .or. (param%rmax >= 0.0_DP) .or. &
             (param%rmaxu >= 0.0_DP) .or. ((param%qmin >= 0.0_DP) .and. (param%qmin_coord == "BARY"))) then
            call pl%h2b(cb) 
            call tp%h2b(cb) 
         end if

         if ((param%rmin >= 0.0_DP) .or. &
             (param%rmax >= 0.0_DP) .or. & 
             (param%rmaxu >= 0.0_DP)) call swiftest_discard_cb_body(tp, nbody_system, param)
         if (param%qmin >= 0.0_DP) call swiftest_discard_peri_body(tp, nbody_system, param)
         ! SyMBA resolves test particle-planet collisions inside its encounter recursion, so it does not also use the
         ! straight-line closest-approach prediction (which can flag a hit a step early). This follows Swifter's
         ! symba_discard_tp.f90, which passes lclose = .false. to discard.
         if (param%lclose .and. (param%integrator /= INT_SYMBA)) call swiftest_discard_pl_tp(tp, nbody_system, param)
      end associate

      return
   end subroutine swiftest_discard_tp


   subroutine swiftest_discard_cb_body(body, nbody_system, param)
      !! author: David A. Minton
      !!
      !!  Check to see if bodies (massive or test particle) should be discarded based on their positions relative to the Sun or 
      !!  because they are unbound from the nbody_system
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: discard_sun.f90
      !! Adapted from Hal Levison's Swift routine discard_sun.f
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: body   
         !! Swiftest body object
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters
      ! Internals
      integer(I4B)        :: i
      real(DP)            :: energy, vb2, rb2, rh2, rmin2, rmax2, rmaxu2
      character(len=STRMAX) :: idstr, timestr, message
      logical, allocatable, dimension(:) :: ldiscard

      associate(nbody => body%nbody, &
                cb => nbody_system%cb, &
                Gmtot => nbody_system%Gmtot, &
                t => nbody_system%t, &
                collider => nbody_system%collider, &
                impactors => nbody_system%collider%impactors, &
                collision_history => nbody_system%collision_history)

         rmin2 = max(param%rmin * param%rmin, cb%radius * cb%radius)
         rmax2 = param%rmax**2
         rmaxu2 = param%rmaxu**2
         do i = 1, nbody
            if (body%status(i) == ACTIVE) then
               rh2 = dot_product(body%rh(:, i), body%rh(:, i))
               if ((param%rmax >= 0.0_DP) .and. (rh2 > rmax2)) then
                  body%status(i) = DISCARDED_RMAX
                  write(idstr, *) body%id(i)
                  write(timestr, *) t
                  write(message, *) "Body " // trim(adjustl(body%info(i)%name)) // " ("  // trim(adjustl(idstr)) // ")" // &
                              " too far from the central body at t = " // trim(adjustl(timestr))
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                  body%ldiscard(i) = .true.
                  body%lmask(i) = .false.
                  call body%info(i)%set_value(status="DISCARDED_RMAX", discard_time=nbody_system%t, discard_rh=body%rh(:,i), &
                                            discard_vh=body%vh(:,i))
                  impactors%regime = REGIME_EJECTED 
               else if ((param%rmin >= 0.0_DP) .and. (rh2 < rmin2)) then
                  body%status(i) = DISCARDED_RMIN
                  write(idstr, *) body%id(i)
                  write(timestr, *) t
                  write(message, *) "Body " // trim(adjustl(body%info(i)%name)) // " ("  // trim(adjustl(idstr)) // ")" // &
                              " too close to the central body at t = " // trim(adjustl(timestr))
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                  body%ldiscard(i) = .true.
                  body%lmask(i) = .false.
                  call body%info(i)%set_value(status="DISCARDED_RMIN", discard_time=nbody_system%t, discard_rh=body%rh(:,i), &
                                            discard_vh=body%vh(:,i), discard_body_id=cb%id)
                  impactors%regime = REGIME_CB_IMPACT
               else if (param%rmaxu >= 0.0_DP) then
                  rb2 = dot_product(body%rb(:, i),  body%rb(:, i))
                  vb2 = dot_product(body%vb(:, i), body%vb(:, i))
                  energy = 0.5_DP * vb2 - Gmtot / sqrt(rb2)
                  if ((energy > 0.0_DP) .and. (rb2 > rmaxu2)) then
                     body%status(i) = DISCARDED_RMAXU
                     write(idstr, *) body%id(i)
                     write(timestr, *) t
                     write(message, *) "Body " // trim(adjustl(body%info(i)%name)) // " ("  // trim(adjustl(idstr)) // ")" // &
                                 " is unbound and too far from barycenter at t = " // trim(adjustl(timestr))
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                     body%ldiscard(i) = .true.
                     body%lmask(i) = .false.
                     call body%info(i)%set_value(status="DISCARDED_RMAXU", discard_time=nbody_system%t, discard_rh=body%rh(:,i), &
                                               discard_vh=body%vh(:,i))
                     impactors%regime = REGIME_EJECTED
                  end if
               end if

               ! Save the system snapshot
               if (body%ldiscard(i)) then
                  allocate(ldiscard, mold=body%ldiscard(:))
                  ldiscard(:) = .false.
                  ldiscard(i) = .true.
                  call body%save_discard(ldiscard,nbody_system,collider%before)
                  ! The base class doesn't do a before/after comparison, so we just save the before snapshot
                  call collision_history%take_snapshot(param,nbody_system, t, "particle") 
                  call body%info(i)%set_value(discard_collision_id=collider%collision_id)
                  deallocate(ldiscard)
               end if
            end if
         end do
      end associate

      return
   end subroutine swiftest_discard_cb_body


   subroutine swiftest_discard_peri_body(body, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Check to see if a body (massive or test particle) should be discarded because its perihelion distance becomes too small
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: discard_peri.f90
      !! Adapted from Hal Levison's Swift routine discard_peri.f
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: body 
         !! Swiftest body object
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameterss
      ! Internals
      integer(I4B)              :: i, j, ih
      real(DP)                  :: r2
      real(DP), dimension(NDIM) :: dx
      character(len=STRMAX) :: idstr, timestr, message
      logical, allocatable, dimension(:) :: ldiscard
   
      associate(cb => nbody_system%cb, &
                nbody => body%nbody, &
                pl => nbody_system%pl, &
                npl => nbody_system%pl%nbody, &
                t => nbody_system%t, &
                collider => nbody_system%collider, &
                impactors => nbody_system%collider%impactors, &
                collision_history => nbody_system%collision_history)
         call body%get_peri(nbody_system, param)
         do i = 1, nbody
            if (body%status(i) == ACTIVE) then
               if (body%isperi(i) == 0) then
                  ! Check to make sure the body isn't too close to any of the planets, as this case will be handled elsewhere
                  ih = 1
                  do j = 1, npl
                     dx(:) = body%rh(:, i) - pl%rh(:, j)
                     r2 = dot_product(dx(:), dx(:))
                     if (r2 <= (pl%rhill(j))**2) ih = 0
                  end do
                  if (ih == 1) then
                     if ((body%atp(i) >= param%qmin_alo) .and.    &
                        (body%atp(i) <= param%qmin_ahi) .and.    &           
                        (body%peri(i) <= param%qmin)) then
                        body%status(i) = DISCARDED_PERI
                        write(idstr, *) body%id(i)
                        write(timestr, *) nbody_system%t
                        write(message, *) "Body " // trim(adjustl(body%info(i)%name)) // " ("  // trim(adjustl(idstr)) // ")" // &
                                    " perihelion distance too small at t = " // trim(adjustl(timestr))
                        
                        call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                        body%ldiscard(i) = .true.
                        call body%info(i)%set_value(status="DISCARDED_PERI", discard_time=nbody_system%t, discard_rh=body%rh(:,i), &
                                                  discard_vh=body%vh(:,i), discard_body_id=cb%id)

                        ! Save the system snapshot
                        impactors%regime = REGIME_CB_IMPACT
                        allocate(ldiscard, mold=body%ldiscard(:))
                        ldiscard(:) = .false.
                        ldiscard(i) = .true.
                        call body%save_discard(ldiscard,nbody_system,collider%before)
                        deallocate(ldiscard)
                        call collision_history%take_snapshot(param,nbody_system, t, "particle") 
                        call body%info(i)%set_value(discard_collision_id=collider%collision_id)
                     end if
                  end if
               end if
            end if
         end do
      end associate

      return
   end subroutine swiftest_discard_peri_body


   subroutine swiftest_discard_pl_tp(tp, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Check to see if test particles should be discarded based on their positions relative to the massive bodies
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: discard_pl.f90
      !! Adapted from Hal Levison's Swift routine discard_pl.f
      implicit none
      ! Arguments
      class(swiftest_tp),           intent(inout) :: tp     
         !! Swiftest test particle object
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters
      ! Internals 
      integer(I4B)              :: i, j
      integer(I4B), parameter   :: TILE = 512
      integer(I4B)              :: i0, k, nt
      real(DP)                  :: dx, dy, dz, dvx, dvy, dvz, r2, v2, vdotr, r2crit, xp, yp, zp, vxp, vyp, vzp
      real(DP),     dimension(TILE) :: xt, yt, zt, vxt, vyt, vzt
      real(DP),     dimension(TILE) :: jt  !! Index of the massive body hit, kept as a real: the loop then vectorizes
      real(DP)                  :: rj, margin
      integer(I4B), dimension(:), allocatable :: jhit
      character(len=STRMAX) :: idstri, idstrj, timestr, message
      logical, allocatable, dimension(:) :: ldiscard_tp, ldiscard_pl
   
      associate(ntp => tp%nbody, &
                pl => nbody_system%pl, &
                npl => nbody_system%pl%nbody, &
                t => nbody_system%t, &
                dt => param%dt, &
                collider => nbody_system%collider, &
                impactors => nbody_system%collider%impactors, &
                collision_history => nbody_system%collision_history)
         ! Find, for each test particle, the first massive body (lowest index) that it comes within the radius of
         ! during the step, assuming straight-line motion (Swift's discard_pl_close.f, inlined). The test particles go
         ! in tiles small enough to stay in cache, copied into contiguous arrays so that the loop over a tile
         ! vectorizes, and the test is written without division or branches.
         allocate(jhit(ntp))
         do i0 = 1, ntp, TILE
            nt = min(TILE, ntp - i0 + 1)
            xt(1:nt) = tp%rh(1, i0:i0 + nt - 1)
            yt(1:nt) = tp%rh(2, i0:i0 + nt - 1)
            zt(1:nt) = tp%rh(3, i0:i0 + nt - 1)
            vxt(1:nt) = tp%vh(1, i0:i0 + nt - 1)
            vyt(1:nt) = tp%vh(2, i0:i0 + nt - 1)
            vzt(1:nt) = tp%vh(3, i0:i0 + nt - 1)
            jt(1:nt) = 0.0_DP
            ! Visit the massive bodies last to first, so that the first one hit is the one that stays recorded
            do j = npl, 1, -1
               xp = pl%rh(1, j)
               yp = pl%rh(2, j)
               zp = pl%rh(3, j)
               vxp = pl%vh(1, j)
               vyp = pl%vh(2, j)
               vzp = pl%vh(3, j)
               r2crit = pl%radius(j)**2
               rj = real(j, kind=DP)
               !$omp simd private(dx, dy, dz, dvx, dvy, dvz, r2, v2, vdotr, margin)
               do k = 1, nt
                  dx = xt(k) - xp
                  dy = yt(k) - yp
                  dz = zt(k) - zp
                  dvx = vxt(k) - vxp
                  dvy = vyt(k) - vyp
                  dvz = vzt(k) - vzp
                  r2 = dx * dx + dy * dy + dz * dz
                  vdotr = dx * dvx + dy * dvy + dz * dvz
                  v2 = dvx * dvx + dvy * dvy + dvz * dvz
                  ! margin <= 0 means a hit. Approaching (vdotr <= 0): the closest approach is at tmin = -vdotr / v2
                  ! if that is within the step, where r2min = r2 - vdotr**2 / v2 (so r2min <= r2crit is
                  ! (r2 - r2crit) * v2 <= vdotr**2), and otherwise at the end of the step. Receding: no closer than
                  ! now. Already inside r2crit: a hit either way.
                  margin = merge((r2 - r2crit) * v2 - vdotr * vdotr, r2 + 2 * vdotr * dt + v2 * dt**2 - r2crit, &
                                 -vdotr < dt * v2)
                  margin = merge(margin, 1.0_DP, vdotr <= 0.0_DP)
                  margin = min(margin, r2 - r2crit)
                  jt(k) = merge(rj, jt(k), margin <= 0.0_DP)
               end do
            end do
            jhit(i0:i0 + nt - 1) = nint(jt(1:nt))
         end do

         do i = 1, ntp
            if (tp%status(i) == ACTIVE) then
               j = jhit(i)
               if (j > 0) then
                  tp%status(i) = DISCARDED_PLR
                  tp%lmask(i) = .false.
                  pl%ldiscard(j) = .true.
                  write(idstri, *) tp%id(i)
                  write(idstrj, *) pl%id(j)
                  write(timestr, *) nbody_system%t
                  write(message, *) "Particle " // trim(adjustl(tp%info(i)%name)) // " ("  // trim(adjustl(idstri)) // ")" &
                                                // "  too close to massive body " // trim(adjustl(pl%info(j)%name)) // " (" &
                                                // trim(adjustl(idstrj)) // ")" &
                                                // " at t = " // trim(adjustl(timestr))
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                  tp%ldiscard(i) = .true.
                  call tp%info(i)%set_value(status="DISCARDED_PLR", discard_time=nbody_system%t, discard_rh=tp%rh(:,i), &
                                            discard_vh=tp%vh(:,i), discard_body_id=pl%id(j))

                  ! Save the system snapshot
                  impactors%regime = COLLRESOLVE_REGIME_MERGE
                  allocate(ldiscard_tp, mold=tp%ldiscard(:))
                  allocate(ldiscard_pl, mold=pl%ldiscard(:))
                  ldiscard_tp(:) = .false.
                  ldiscard_pl(:) = .false.
                  ldiscard_tp(i) = .true.
                  ldiscard_pl(j) = .true.
                  call tp%save_discard(ldiscard_tp,nbody_system,collider%before)
                  call pl%save_discard(ldiscard_pl,nbody_system,collider%before)
                  call collision_history%take_snapshot(param,nbody_system, t, "before") 
                  call tp%info(i)%set_value(discard_collision_id=collider%collision_id)
                  call pl%save_discard(ldiscard_pl,nbody_system,collider%after)
                  call collision_history%take_snapshot(param,nbody_system, t, "after") 
                  deallocate(ldiscard_tp, ldiscard_pl)
               end if
            end if
         end do
      end associate

      return
   end subroutine swiftest_discard_pl_tp

end submodule s_swiftest_discard
