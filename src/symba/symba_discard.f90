! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (symba) s_symba_discard
   use swiftest
contains

   subroutine symba_discard_cb_pl(pl, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Check to see if planets should be discarded based on their positions relative to the central body.
      !! If a body gets flagged here when it has also been previously flagged for a collision with another massive body,
      !! its collisional status will be revoked. Discards due to colliding with or escaping the central body take precedence
      !! over pl-pl collisions
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_discard_sun.f90
      !! Adapted from Hal Levison's Swift routine discard_massive5.f
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: pl
         !! SyMBA massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i
      real(DP)     :: energy, vb2, rb2, rh2, rmin2, rmax2, rmaxu2
      character(len=STRMAX) :: idstr, timestr, message

      associate(npl => pl%nbody, cb => nbody_system%cb)
         call nbody_system%set_msys()
         ! Within the central body's radius is a hit, unless its shape stands in for it (COLLISION_GEOMETRY)
         if (swiftest_shape_index(nbody_system, 0) > 0) then
            rmin2 = param%rmin**2
         else
            rmin2 = max(param%rmin, cb%radius)**2
         end if
         rmax2 = param%rmax**2
         rmaxu2 = param%rmaxu**2
         do i = 1, npl
            if (pl%status(i) == ACTIVE) then
               rh2 = dot_product(pl%rh(:, i), pl%rh(:, i))
               if ((param%rmax >= 0.0_DP) .and. (rh2 > rmax2)) then
                  pl%ldiscard(i) = .true.
                  pl%lcollision(i) = .false.
                  pl%status(i) = DISCARDED_RMAX
                  write(idstr, *) pl%id(i)
                  write(timestr, *) nbody_system%t
                  write(message, *) trim(adjustl(pl%info(i)%name)) // " (" // trim(adjustl(idstr)) // ")" // &
                                    " too far from the central body at t = " // trim(adjustl(timestr))
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, "")
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                                   "***********************************************************" // &
                                                   "***********************************************************")
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                                   "***********************************************************" // &
                                                   "***********************************************************")
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, "")
                  call pl%info(i)%set_value(status="DISCARDED_RMAX", discard_time=nbody_system%t, discard_rh=pl%rh(:, i), &
                                            discard_vh=pl%vh(:, i))
               else if ((param%rmin >= 0.0_DP) .and. ((rh2 < rmin2) .or. hits_cb_shape(i))) then
                  pl%ldiscard(i) = .true.
                  pl%lcollision(i) = .false.
                  pl%status(i) = DISCARDED_RMIN
                  write(idstr, *) pl%id(i)
                  write(timestr, *) nbody_system%t
                  write(message, *) trim(adjustl(pl%info(i)%name)) // " ("  // trim(adjustl(idstr)) // ")" // &
                                    " too close to the central body at t = " // trim(adjustl(timestr))
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, "")
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                                    "************************************************************" // &
                                                    "************************************************************")
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                                   "************************************************************" // &
                                                   "************************************************************")
                  call swiftest_io_log_one_message(COLLISION_LOG_OUT, "")
                  call pl%info(i)%set_value(status="DISCARDED_RMIN", discard_time=nbody_system%t, discard_rh=pl%rh(:, i), &
                                            discard_vh=pl%vh(:, i), discard_body_id=cb%id)
               else if (param%rmaxu >= 0.0_DP) then
                  rb2 = dot_product(pl%rb(:, i), pl%rb(:, i))
                  vb2 = dot_product(pl%vb(:, i), pl%vb(:, i))
                  energy = 0.5_DP * vb2 - nbody_system%Gmtot / sqrt(rb2)
                  if ((energy > 0.0_DP) .and. (rb2 > rmaxu2)) then
                     pl%ldiscard(i) = .true.
                     pl%lcollision(i) = .false.
                     pl%status(i) = DISCARDED_RMAXU
                     write(idstr, *) pl%id(i)
                     write(timestr, *) nbody_system%t
                     write(message, *) trim(adjustl(pl%info(i)%name)) // " (" // trim(adjustl(idstr)) // ")" // &
                                       " is unbound and too far from barycenter at t = " // trim(adjustl(timestr))
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, "")
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                                      "************************************************************" // &
                                                      "************************************************************")
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, &
                                                      "************************************************************" // &
                                                      "************************************************************")
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, "")
                     call pl%info(i)%set_value(status="DISCARDED_RMAXU", discard_time=nbody_system%t, discard_rh=pl%rh(:, i), &
                                               discard_vh=pl%vh(:, i))
                  end if
               end if
            end if
         end do
      end associate

      return

   contains

      function hits_cb_shape(ipl) result(lhit)
         !! Whether a massive body passed through the central body's shape during the step, when that shape is in use
         !! (COLLISION_GEOMETRY)
         implicit none
         integer(I4B), intent(in) :: ipl !! Index of the massive body
         logical                  :: lhit

         lhit = .false.
         if (swiftest_shape_index(nbody_system, 0) == 0) return
         lhit = swiftest_shape_pair_hit(nbody_system, 0, nbody_system%cb%Gmass + pl%Gmass(ipl), pl%rh(:, ipl), pl%vh(:, ipl), &
                                        0.0_DP, nbody_system%t, param%dt)
      end function hits_cb_shape

   end subroutine symba_discard_cb_pl


   subroutine symba_discard_conserve_energy_and_momentum(pl, nbody_system, param, ipl, lescape_body)
      !! author: David A. Minton
      !!
      !! Conserves nbody_system momentum when a body is lost from the nbody_system or collides with central body
      implicit none
      ! Arguments
      class(symba_pl),           intent(inout) :: pl !! SyMBA massive body object
      class(symba_nbody_system), target, intent(inout) :: nbody_system !! SyMBA nbody system object
      class(swiftest_parameters),   intent(inout) :: param !! Current run configuration parameters
      integer(I4B),              intent(in)    :: ipl !! Index of the body that is lost
      logical,                   intent(in)         :: lescape_body
         !! True if the body escapes the system; false if it collides with the central body
      ! Internals
      real(DP), dimension(NDIM) :: Lpl, L_total, Lcb, xcom, vcom
      real(DP)                  :: pe, be, ke_orbit, ke_rot, GMcb0, Rcb0, dRcb, u, acbrt
      integer(I4B)              :: i, oldstat
      class(symba_cb), pointer  :: cb

      call symba_parts(nbody_system, cb=cb)

      ! Add the potential, binding, and kinetic energy of the lost body to the records
      pe = -cb%Gmass * pl%mass(ipl) / norm2(pl%rb(:, ipl) - cb%rb(:))
      be = -3*pl%Gmass(ipl) * pl%mass(ipl) / (5 * pl%radius(ipl))
      ke_orbit = 0.5_DP * pl%mass(ipl) * dot_product(pl%vb(:, ipl), pl%vb(:, ipl))
      if (param%lrotation) then
         ke_rot = 0.5_DP * pl%mass(ipl) * pl%radius(ipl)**2 * pl%Ip(3, ipl) * dot_product(pl%rot(:, ipl), pl%rot(:, ipl)) &
                                                                                                                  * DEG2RAD**2
      else
         ke_rot = 0.0_DP
      end if

      if (lescape_body) then
         nbody_system%GMescape = nbody_system%GMescape + pl%Gmass(ipl)
         if (param%lenergy) then
            do i = 1, pl%nbody
               if (i == ipl) cycle
               ! Only pairs that interact are part of the nbody_system potential energy
               if (.not. swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(ipl), pl%GMtiny, pl%GMfull)) cycle
               pe = pe - pl%Gmass(i) * pl%mass(ipl) / norm2(pl%rb(:, ipl) - pl%rb(:, i))
            end do

            nbody_system%E_collisions  = nbody_system%E_collisions + ke_orbit + ke_rot + pe + be
            nbody_system%E_untracked  = nbody_system%E_untracked - (ke_orbit + ke_rot + pe + be)

            L_total(:) = 0.0_DP
            do i = 1, pl%nbody
               Lpl(:) = pL%mass(i) * (pl%rb(:, i) .cross. pl%vb(:, i))
               L_total(:) = L_total(:) + Lpl(:)
            end do
            L_total(:) = L_total(:) + cb%mass * (cb%rb(:) .cross. cb%vb(:))
            call pl%b2h(cb)
            oldstat = pl%status(ipl)
            pl%status(ipl) = INACTIVE
            call pl%h2b(cb)
            pl%status(ipl) = oldstat
            do i = 1, pl%nbody
               if (i == ipl) cycle
               Lpl(:) = pl%mass(i) * (pl%rb(:, i) .cross. pl%vb(:, i))
               L_total(:) = L_total(:) - Lpl(:)
            end do
            L_total(:) = L_total(:) - cb%mass * (cb%rb(:) .cross. cb%vb(:))
            nbody_system%L_escape(:) = nbody_system%L_escape(:) + L_total(:)
            if (param%lrotation) then
               nbody_system%L_escape(:) = nbody_system%L_escape + pl%mass(ipl) * pl%radius(ipl)**2 &
                                                                    * pl%Ip(3, ipl) * pl%rot(:, ipl) * DEG2RAD
            end if
         end if

      else
         xcom(:) = (pl%mass(ipl) * pl%rb(:, ipl) + cb%mass * cb%rb(:)) / (cb%mass + pl%mass(ipl))
         vcom(:) = (pl%mass(ipl) * pl%vb(:, ipl) + cb%mass * cb%vb(:)) / (cb%mass + pl%mass(ipl))
         if (param%lrotation) then
            Lpl(:) = (pl%rb(:, ipl) - xcom(:)) .cross. (pL%vb(:, ipl) - vcom(:))
            Lpl(:) = Lpl(:) + pl%radius(ipl)**2 * pl%Ip(3, ipl) * pl%rot(:, ipl) * DEG2RAD
            Lpl(:) = pl%mass(ipl) * Lpl(:)
            Lcb(:) = cb%mass * ((cb%rb(:) - xcom(:)) .cross. (cb%vb(:) - vcom(:)))
         end if

         ke_orbit = ke_orbit + 0.5_DP * cb%mass * dot_product(cb%vb(:), cb%vb(:))
         ! Update mass of central body to be consistent with its total mass
         GMcb0 = cb%Gmass
         Rcb0 = cb%radius
         cb%dGM = cb%dGM + pl%Gmass(ipl)
         ! The merged volume is the sum of the volumes: R_new = R * (1 + u)**(1/3), u = (r/R)**3. With a = (1 + u)**(1/3),
         ! the increment R * (a - 1) is written as R * u / (a**2 + a + 1), which has no cancellation when r << R
         u = (pl%radius(ipl) / cb%radius)**3
         acbrt = (1.0_DP + u)**(1.0_DP / 3.0_DP)
         dRcb = cb%radius * u / (acbrt**2 + acbrt + 1.0_DP)
         cb%dR = cb%dR + dRcb
         cb%Gmass = cb%GM0 + cb%dGM
         cb%mass = cb%Gmass / param%GU
         cb%radius = cb%R0 + cb%dR
         ! rmin follows a central body that grows past it, but a larger rmin set by the user is kept
         ! (unless the central body's shape stands in for it, COLLISION_GEOMETRY)
         if (swiftest_shape_index(nbody_system, 0) == 0) param%rmin = max(param%rmin, cb%radius)

         ! Add planet angular momentum to central body accumulator
         ! Add the planet's angular momentum to the central body's, and set its rotation from it
         if (param%lrotation) call swiftest_obl_add_cb_spin(cb, Lpl(:) + Lcb(:))
         cb%rb(:) = xcom(:)
         cb%vb(:) = vcom(:)
         ke_orbit = ke_orbit - 0.5_DP * cb%mass * dot_product(cb%vb(:), cb%vb(:))

         ! Add the change in central body binding energy to the collision energy tracker
         if (param%lenergy) then
            nbody_system%E_collisions  = nbody_system%E_collisions &
                                       + swiftest_util_binding_energy_change(GMcb0, Rcb0, pl%Gmass(ipl), dRcb, param%GU)
         end if
      end if
      call pl%b2h(cb)

      return
   end subroutine symba_discard_conserve_energy_and_momentum


   subroutine symba_discard_nonplpl(pl, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Check to see if planets should be discarded based on their positions or because they are unbound
      !!
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_discard_pl.f90
      !! Adapted from Hal Levison's Swift routine discard_massive5.f
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: pl
         !! SyMBA test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters

      ! First check for collisions with the central body
      associate(npl => pl%nbody, cb => nbody_system%cb, pl_discards => nbody_system%pl_discards)
         if (npl == 0) return
         if ((param%rmin >= 0.0_DP) .or. (param%rmax >= 0.0_DP) .or.  (param%rmaxu >= 0.0_DP)) then
            call symba_discard_cb_pl(pl, nbody_system, param)
         end if
         if (param%qmin >= 0.0_DP) call symba_discard_peri_pl(pl, nbody_system, param)
      end associate

      return
   end subroutine symba_discard_nonplpl


   subroutine symba_discard_nonplpl_conservation(pl, nbody_system, param)
      !! author: David A. Minton
      !!
      !! If there are any bodies that are removed due to either colliding with the central body or escaping the systme,
      !! we need to track the conserved quantities with the nbody_system bookkeeping terms.
      implicit none
      ! Arguments
      class(symba_pl),           intent(inout) :: pl
         !! SyMBA test particle object
      class(symba_nbody_system), target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B)                            :: i, ndiscard, dstat
      logical                                 :: lescape
      logical, dimension(pl%nbody)            :: discard_l_pl
      integer(I4B), dimension(:), allocatable :: discard_index_list

      associate(npl => pl%nbody)
         discard_l_pl(1:npl) = pl%ldiscard(1:npl) .and. .not. pl%lcollision(1:npl) ! These are bodies that are discarded but not
                                                                                   ! flagged as pl-pl collision
         ndiscard = count(discard_l_pl(:))
         allocate(discard_index_list(ndiscard))
         discard_index_list(:) = pack([(i, i = 1, npl)], discard_l_pl(1:npl))
         do i = 1, ndiscard
            dstat = pl%status(discard_index_list(i))
            if ((dstat == DISCARDED_RMIN) .or. (dstat == DISCARDED_PERI)) then
               lescape = .false.
            else if ((dstat == DISCARDED_RMAX) .or. (dstat == DISCARDED_RMAXU)) then
               lescape = .true.
            else
               cycle
            end if
            ! Conserve all the quantities
            call symba_discard_conserve_energy_and_momentum(pl, nbody_system, param, discard_index_list(i), lescape)
         end do
      end associate

      return
   end subroutine symba_discard_nonplpl_conservation


   subroutine symba_discard_peri_pl(pl, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Check to see if a massive body should be discarded because its perihelion distance becomes too small
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_discard_peri_pl.f90
      !! Adapted from Hal Levison's Swift routine discard_mass_peri.f
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: pl
         !! SyMBA massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      ! Internals
      logical               :: lfirst_orig
      integer(I4B)          :: i
      character(len=STRMAX) :: timestr, idstr, message

      lfirst_orig = pl%lfirst
      pl%lfirst = nbody_system%lfirst_peri
      if (nbody_system%lfirst_peri) then
         call pl%get_peri(nbody_system, param)
         nbody_system%lfirst_peri = .false.
      else
         call pl%get_peri(nbody_system, param)
         do i = 1, pl%nbody
            if (pl%status(i) == ACTIVE) then
               if ((pl%isperi(i) == 0) .and. (pl%nplenc(i)== 0)) then
                  ! An unset (non-positive) bound of CHK_QMIN_RANGE leaves the range open on that side; bound orbits only
                  if ((pl%atp(i) >= max(param%qmin_alo, 0.0_DP)) .and. &
                      ((param%qmin_ahi <= 0.0_DP) .or. (pl%atp(i) <= param%qmin_ahi)) .and. (pl%peri(i) <= param%qmin)) then
                     pl%ldiscard(i) = .true.
                     pl%lcollision(i) = .false.
                     pl%status(i) = DISCARDED_PERI
                     write(timestr, *) nbody_system%t
                     write(idstr, *) pl%id(i)
                     write(message, *) trim(adjustl(pl%info(i)%name)) // " (" // trim(adjustl(idstr)) // &
                                 ") perihelion distance too small at t = " // trim(adjustl(timestr))
                     call swiftest_io_log_one_message(COLLISION_LOG_OUT, message)
                     call pl%info(i)%set_value(status="DISCARDED_PERI", discard_time=nbody_system%t, &
                                               discard_rh=pl%rh(:, i), discard_vh=pl%vh(:, i), discard_body_id=nbody_system%cb%id)
                  end if
               end if
            end if
         end do
      end if
      pl%lfirst = lfirst_orig

      return
   end subroutine symba_discard_peri_pl


   module subroutine symba_discard_pl(self, nbody_system, param)
      !! author: David A. Minton
      !!
      !! Call the various flavors of discards for massive bodies in SyMBA runs, including discards due to colliding with the central
      !! body or escaping the nbody_system
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: self
         !! SyMBA test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: i, j
      real(DP) :: E_orbit_before, E_orbit_after, pe_pairs_after
      logical, dimension(:), allocatable :: ldiscard
      class(symba_nbody_system), pointer :: sys

      call symba_parts(nbody_system, sys=sys)
      associate(nbody_system => sys)
         associate(pl => self, &
                   npl => self%nbody, &
                   t => nbody_system%t, &
                   plpl_encounter => nbody_system%plpl_encounter, &
                   plpl_collision => nbody_system%plpl_collision, &
                   collider => nbody_system%collider, &
                   impactors => nbody_system%collider%impactors, &
                   collision_history => nbody_system%collision_history, &
                   pl_discards => nbody_system%pl_discards)
            call pl%vb2vh(nbody_system%cb)
            call pl%rh2rb(nbody_system%cb)

            call symba_discard_nonplpl(self, nbody_system, param)

            if (.not.any(pl%ldiscard(:))) return

            ! Save the before snapshots
            if (param%lenergy) then
               call nbody_system%get_energy_and_momentum(param)
               E_orbit_before = nbody_system%te
               ! A discard leaves the distances between the other bodies unchanged (the central body may move, but it moves
               ! them all with it), so the pair potential energy after it is this one without the pairs that include a
               ! discarded body. Taking those away costs O(N * ndiscard) instead of a second O(N^2) sum
               pe_pairs_after = nbody_system%pe_pairs
               do i = 1, npl
                  if (.not. pl%ldiscard(i) .or. (pl%status(i) == INACTIVE)) cycle
                  do j = 1, npl
                     if ((j == i) .or. (pl%status(j) == INACTIVE)) cycle
                     if (pl%ldiscard(j) .and. (j < i)) cycle ! A pair of discarded bodies is counted once
                     if (.not. swiftest_util_pair_interacts(pl%Gmass(i), pl%Gmass(j), pl%GMtiny, pl%GMfull)) cycle
                     pe_pairs_after = pe_pairs_after &
                                    + pl%Gmass(min(i, j)) * pl%mass(max(i, j)) / norm2(pl%rh(:, i) - pl%rh(:, j))
                  end do
               end do
            end if

            allocate(ldiscard, source=pl%ldiscard(:))
            if (any(pl%status(:) == DISCARDED_RMIN) .or. any(pl%status(:) == DISCARDED_PERI)) then
               impactors%regime = REGIME_CB_IMPACT
            else
               impactors%regime = REGIME_EJECTED
            end if
            call pl%save_discard(ldiscard, nbody_system, collider%before)
            call collision_history%take_snapshot(param, nbody_system, t, "before")
            do i = 1, pl%nbody
               if (ldiscard(i)) call pl%info(i)%set_value(discard_collision_id=collider%collision_id)
            end do

            call symba_discard_nonplpl_conservation(self, nbody_system, param)

            call pl%rearray(nbody_system, param)

            deallocate(ldiscard)
            allocate(ldiscard(pl%nbody))
            ldiscard(:) = .false.
            call pl%save_discard(ldiscard, nbody_system, collider%after) ! This ensures that the Sun gets saved in the "after" slot
            call collision_history%take_snapshot(param, nbody_system, t, "after")

            deallocate(ldiscard)

            if (param%lenergy) then
               call collision_history%save_energy_snapshot("before", nbody_system, &
                                                           collision_history%iframe, collision_history%iframe)
               call nbody_system%get_energy_and_momentum(param, pe_pairs=pe_pairs_after)
               E_orbit_after = nbody_system%te
               nbody_system%E_collisions = nbody_system%E_collisions + (E_orbit_after - E_orbit_before)
               call collision_history%save_energy_snapshot("after", nbody_system, &
                                                            collision_history%iframe, collision_history%iframe)
            end if
         end associate
      end associate

      return
   end subroutine symba_discard_pl

end submodule s_symba_discard