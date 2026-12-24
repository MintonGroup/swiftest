! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (symba) s_symba_step
   use swiftest
contains

   module subroutine symba_step_orbits(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step planets and active test particles ahead in democratic heliocentric coordinates, descending the recursive
      !!   branch if necessary to handle possible close encounters
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step.f90
      !! Adapted from Hal Levison's Swift routine symba5_step_pl.f
      implicit none
      ! Arguments
      class(symba_nbody_system),  target, intent(inout) :: self
         !! SyMBA nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Current stepsize
      ! Internals
      logical :: lencounter, lplenc, ltpenc
      class(symba_pl), pointer :: pl
      class(symba_tp), pointer :: tp

      call symba_parts(self, pl=pl, tp=tp)
      call self%reset(param)
      ! Both checks build encounter lists, so both must run: Fortran may skip the second operand of .or. once
      ! the first is true (gfortran does), which would leave every pl-tp encounter undetected whenever a pl-pl
      ! encounter exists.
      if (param%lclose_plpl) then
         lplenc = pl%encounter_check(param, self, dt, 0)
      else
         lplenc = .false.
      end if
      ltpenc = tp%encounter_check(param, self, dt, 0)
      lencounter = lplenc .or. ltpenc
      if (lencounter) then
         if (param%lenc_save_trajectory) call self%encounter_history%take_snapshot(param, self, t, "trajectory")
         call self%interp(param, t, dt)
         if (param%lenc_save_trajectory) call self%encounter_history%take_snapshot(param, self, t+dt, "trajectory")
      else
         self%irec = -1
         call pl%step(self, param, t, dt)
         call tp%step(self, param, t, dt)
      end if
      param%lfirstkick = pl%lfirst
      return
   end subroutine symba_step_orbits


   module subroutine symba_step_interp_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step planets and active test particles ahead in democratic heliocentric coordinates, calling the recursive
      !!         subroutine to descend to the appropriate level to handle close encounters
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step_interp.f90
      !! Adapted from Hal Levison's Swift routine symba5_step_interp.f
      implicit none
      ! Arguments
      class(symba_nbody_system),  target, intent(inout) :: self
         !! SyMBA nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Simulation time
      real(DP),                   intent(in)    :: dt
         !! Current stepsize
      ! Internals
      integer(I4B), parameter :: NSTACK = 64
      integer(I4B) :: i, npl
      integer(I4B), dimension(NSTACK)         :: level_pre_s, status_full_s, id_pre_s, inew_s
      logical,      dimension(NSTACK)         :: lpltp_only_s
      real(DP),     dimension(NDIM, NSTACK)   :: rh_pre_s, vb_pre_s, rh_full_s, vb_full_s
      integer(I4B), dimension(:),   allocatable :: level_pre_h, status_full_h, id_pre_h, inew_h
      logical,      dimension(:),   allocatable :: lpltp_only_h
      real(DP),     dimension(:,:), allocatable :: rh_pre_h, vb_pre_h, rh_full_h, vb_full_h
      class(symba_pl), pointer :: pl
      class(symba_tp), pointer :: tp

      call symba_parts(self, pl=pl, tp=tp)
      npl = pl%nbody
      associate(nbody_system => self)
         ! Helio's step with the recursion between its halves. Unlike Helio, the flags lfirst are left as they are.
         nbody_system%irec = -1
         if (npl <= NSTACK) then
            call run_interp(lpltp_only_s, level_pre_s, status_full_s, id_pre_s, inew_s, rh_pre_s, vb_pre_s, &
                            rh_full_s, vb_full_s)
         else
            allocate(lpltp_only_h(npl), level_pre_h(npl), status_full_h(npl), id_pre_h(npl), inew_h(npl), &
                     rh_pre_h(NDIM, npl), vb_pre_h(NDIM, npl), rh_full_h(NDIM, npl), vb_full_h(NDIM, npl))
            call run_interp(lpltp_only_h, level_pre_h, status_full_h, id_pre_h, inew_h, rh_pre_h, vb_pre_h, &
                            rh_full_h, vb_full_h)
         end if
      end associate

      return

   contains

      subroutine run_interp(lpltp_only, level_pre, status_full, id_pre, inew, rh_pre, vb_pre, rh_full, vb_full)
         implicit none
         logical,      dimension(*),       intent(out) :: lpltp_only
         integer(I4B), dimension(*),       intent(out) :: level_pre, status_full, id_pre, inew
         real(DP),     dimension(NDIM, *), intent(out) :: rh_pre, vb_pre, rh_full, vb_full
         logical :: has_pltp_only, lsame
         integer(I4B) :: j, nplnow

         has_pltp_only = .false.
         do i = 1, npl
            lpltp_only(i) = (pl%status(i) /= INACTIVE) .and. (pl%nplenc(i) == 0) .and. (pl%levelg(i) >= 0)
            if (lpltp_only(i)) has_pltp_only = .true.
            id_pre(i) = pl%id(i)
         end do

         if (has_pltp_only) then
            ! Massive bodies that only encounter test particles execute the exact canonical top-level step (kick,
            ! lindrift, full-step GR p4 + Kepler drift) so their trajectories are bit-identical to runs without those
            ! test particles, while recursion sees a substepped copy saved from the pre-drift state.
            call helio_step_pl_begin_kick(pl, self, param, t, dt)
            do i = 1, npl
               if (.not. lpltp_only(i)) cycle
               level_pre(i) = pl%levelg(i)
               rh_pre(:, i) = pl%rh(:, i)
               vb_pre(:, i) = pl%vb(:, i)
               pl%levelg(i) = -1
            end do
            call helio_step_pl_begin_drift(pl, self, param, dt)
            do i = 1, npl
               if (.not. lpltp_only(i)) cycle
               rh_full(:, i) = pl%rh(:, i)
               vb_full(:, i) = pl%vb(:, i)
               status_full(i) = pl%status(i)
               pl%rh(:, i) = rh_pre(:, i)
               pl%vb(:, i) = vb_pre(:, i)
               pl%status(i) = ACTIVE
               pl%levelg(i) = level_pre(i)
            end do
         else
            call helio_step_pl_begin(pl, self, param, t, dt)
         end if

         if (tp%nbody > 0) call helio_step_tp_begin(tp, self, param, t, dt)

         call self%recursive_step(param, t, 0)
         self%irec = -1
         ! A collision in the recursion rearranges the massive bodies (pl%rearray): it removes and adds bodies and sorts
         ! them again, so the body count and indices from before the recursion no longer hold
         nplnow = pl%nbody
         ! Inside the recursion only the bodies in encounters are touched, so the masks of the bodies are set here
         if (nplnow > 0) pl%lmask(1:nplnow) = pl%status(1:nplnow) /= INACTIVE
         if (tp%nbody > 0) tp%lmask(1:tp%nbody) = tp%status(1:tp%nbody) /= INACTIVE

         if (has_pltp_only) then
            ! A body with only pl-tp encounters is in no collision, so it is found again by its id
            lsame = (nplnow == npl)
            if (lsame) lsame = all(pl%id(1:npl) == id_pre(1:npl))
            do i = 1, npl
               inew(i) = 0
               if (.not. lpltp_only(i)) cycle
               if (lsame) then
                  inew(i) = i
               else
                  inew(i) = findloc(pl%id(1:nplnow), id_pre(i), dim=1)
               end if
               j = inew(i)
               if (j == 0) cycle
               pl%rh(:, j) = rh_full(:, i)
               pl%vb(:, j) = vb_full(:, i)
               pl%status(j) = status_full(i)
               pl%lmask(j) = (status_full(i) /= INACTIVE)
               pl%levelg(j) = -1
            end do
         end if

         call helio_step_pl_end(pl, self, param, t, dt)
         if (has_pltp_only) then
            do i = 1, npl
               if (inew(i) > 0) pl%levelg(inew(i)) = level_pre(i)
            end do
         end if
         if (tp%nbody > 0) call helio_step_tp_end(tp, self, param, t, dt)
      end subroutine run_interp

   end subroutine symba_step_interp_system


   module subroutine symba_step_set_recur_levels_system(self, ireci)
      !! author: David A. Minton
      !!
      !! Resets pl, tp,and encounter structures at the start of a new step
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step_recur.f90
      !! Adapted from Hal Levison's Swift routine symba5_step_recur.f
      implicit none
      ! Arguments
      class(symba_nbody_system),  target, intent(inout) :: self
         !! SyMBA nbody system object
      integer(I4B),               intent(in)    :: ireci
         !! Input recursion level
      ! Internals
      integer(I4B), parameter :: NSTACK = 64
      integer(I4B) :: irecp, i, j, m
      integer(I8B) :: k, nmax
      integer(I4B), dimension(NSTACK)         :: plist_s
      integer(I4B), dimension(:), allocatable :: plist_h
      class(symba_pl), pointer :: pl
      class(symba_tp), pointer :: tp

      call symba_parts(self, pl=pl, tp=tp)
      associate(nbody_system => self, plpl_encounter => self%plpl_encounter, pltp_encounter => self%pltp_encounter, &
                npl => pl%nbody, ntp => tp%nbody)

         irecp = ireci + 1

         ! Only massive bodies in the encounter lists can be inside the recursion (irecp >= 1)
         nmax = 2_I8B * plpl_encounter%nenc + pltp_encounter%nenc + nbody_system%npl_deep
         if (nmax > 0_I8B) then
            if (min(nmax, int(npl, kind=I8B)) <= int(NSTACK, kind=I8B)) then
               if (allocated(nbody_system%pl_deep)) then
                  call symba_util_pl_at_level_buf(pl, plpl_encounter, pltp_encounter, nbody_system%pl_deep, &
                                                  nbody_system%npl_deep, irecp, plist_s, m)
               else
                  call symba_util_pl_at_level_buf(pl, plpl_encounter, pltp_encounter, [0], 0, irecp, plist_s, m)
               end if
               do i = 1, m
                  pl%levelg(plist_s(i)) = ireci
               end do
            else
               call symba_util_pl_at_level(pl, plpl_encounter, pltp_encounter, nbody_system%pl_deep, nbody_system%npl_deep, &
                                           irecp, plist_h, m)
               do i = 1, m
                  pl%levelg(plist_h(i)) = ireci
               end do
            end if
         end if
         ! Only test particles in the pl-tp encounter list can be inside the recursion (irecp >= 1)
         if (ntp > 0) then
            do k = 1_I8B, pltp_encounter%nenc
               j = pltp_encounter%index2(k)
               if (j < 1) cycle
               if (tp%levelg(j) == irecp) tp%levelg(j) = ireci
            end do
         end if
         do k = 1_I8B, plpl_encounter%nenc
            if (plpl_encounter%level(k) == irecp) plpl_encounter%level(k) = ireci
         end do
         do k = 1_I8B, pltp_encounter%nenc
            if (pltp_encounter%level(k) == irecp) pltp_encounter%level(k) = ireci
         end do

         nbody_system%irec = ireci

      end associate

      return
   end subroutine symba_step_set_recur_levels_system


   recursive module subroutine symba_step_recur_system(self, param, t, ireci)
      !! author: David A. Minton
      !!
      !! Step interacting planets and active test particles ahead in democratic heliocentric coordinates at the current
      !!         recursion level, if applicable, and descend to the next deeper level if necessarys
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step_recur.f90
      !! Adapted from Hal Levison's Swift routine symba5_step_recur.f
      implicit none
      ! Arguments
      class(symba_nbody_system),  target, intent(inout) :: self
         !! SyMBA nbody system object
      class(swiftest_parameters), intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t
         !! Current simulation time
      integer(I4B),               intent(in)    :: ireci
         !! input recursion level
      ! Internals
      integer(I8B), parameter :: NSTACK = 64_I8B
      integer(I4B) :: j, irecp, nloops
      integer(I8B) :: nplpl_sub, npltp_sub
      real(DP) :: dtl, dth
      logical :: lencounter, lplenc, ltpenc, lhas_plpl, lhas_pltp
      integer(I8B), dimension(NSTACK)         :: plpl_sub_s, pltp_sub_s
      integer(I8B), dimension(:), allocatable :: plpl_sub_h, pltp_sub_h
      class(symba_pl),        pointer :: pl
      class(symba_tp),        pointer :: tp
      class(symba_list_plpl), pointer :: plpl_encounter
      class(symba_list_pltp), pointer :: pltp_encounter

      call symba_parts(self, pl=pl, tp=tp, plpl_encounter=plpl_encounter, pltp_encounter=pltp_encounter)
      associate(nbody_system => self, lplpl_collision => plpl_encounter%lcollision, &
                lpltp_collision => pltp_encounter%lcollision)
         nbody_system%irec = ireci
         dtl = param%dt / (NTENC**ireci)
         dth = 0.5_DP * dtl
         IF (dtl / param%dt < epsilon(1.0_DP)) THEN
            write(*,*) "SWIFTEST Warning:"
            write(*,*) "   In symba_step_recur_system, local time step is too small"
            write(*,*) "   Roundoff error will be important!"
            call base_util_exit(FAILURE, param%display_unit)
         END IF
         irecp = ireci + 1
         if (ireci == 0) then
            nloops = 1
         else
            nloops = NTENC
         end if
         do j = 1, nloops
            ! Evaluate both checks (see symba_step_orbits): each one updates its own encounter list.
            lhas_plpl = (plpl_encounter%nenc > 0_I8B)
            lhas_pltp = (pltp_encounter%nenc > 0_I8B)
            lplenc = .false.
            ltpenc = .false.
            if (lhas_plpl) lplenc = plpl_encounter%encounter_check(param, nbody_system, dtl, irecp)
            if (lhas_pltp) ltpenc = pltp_encounter%encounter_check(param, nbody_system, dtl, irecp)
            lencounter = lplenc .or. ltpenc

            ! The kicks at this level only involve list entries whose bodies are at this level or deeper, often a
            ! small part of the lists, so those entries are found once here instead of by every kick. A deeper
            ! recursion or a collision can rewrite the lists, so the sublists are rebuilt after either.
            nplpl_sub = 0_I8B
            if (lhas_plpl) then
               if (plpl_encounter%nenc <= NSTACK) then
                  call symba_step_sublist_buf(plpl_encounter, pl%levelg, pl%levelg, ireci, plpl_sub_s, nplpl_sub)
                  if (nplpl_sub > 0_I8B) then
                     call plpl_encounter%kick(nbody_system, dth, irecp, 1, plpl_sub_s, nplpl_sub)
                     if (ireci /= 0) call plpl_encounter%kick(nbody_system, dth, irecp, -1, plpl_sub_s, nplpl_sub)
                  end if
               else
                  call symba_step_sublist(plpl_encounter, pl%levelg, pl%levelg, ireci, plpl_sub_h)
                  nplpl_sub = size(plpl_sub_h, kind=I8B)
                  if (nplpl_sub > 0_I8B) then
                     call plpl_encounter%kick(nbody_system, dth, irecp, 1, plpl_sub_h, nplpl_sub)
                     if (ireci /= 0) call plpl_encounter%kick(nbody_system, dth, irecp, -1, plpl_sub_h, nplpl_sub)
                  end if
               end if
            end if

            npltp_sub = 0_I8B
            if (lhas_pltp) then
               if (pltp_encounter%nenc <= NSTACK) then
                  call symba_step_sublist_buf(pltp_encounter, pl%levelg, tp%levelg, ireci, pltp_sub_s, npltp_sub)
                  if (npltp_sub > 0_I8B) then
                     call pltp_encounter%kick(nbody_system, dth, irecp, 1, pltp_sub_s, npltp_sub)
                     if (ireci /= 0) call pltp_encounter%kick(nbody_system, dth, irecp, -1, pltp_sub_s, npltp_sub)
                  end if
               else
                  call symba_step_sublist(pltp_encounter, pl%levelg, tp%levelg, ireci, pltp_sub_h)
                  npltp_sub = size(pltp_sub_h, kind=I8B)
                  if (npltp_sub > 0_I8B) then
                     call pltp_encounter%kick(nbody_system, dth, irecp, 1, pltp_sub_h, npltp_sub)
                     if (ireci /= 0) call pltp_encounter%kick(nbody_system, dth, irecp, -1, pltp_sub_h, npltp_sub)
                  end if
               end if
            end if

            if (param%lgr) then
               call pl%gr_pos_kick(nbody_system, param, dth)
               call tp%gr_pos_kick(nbody_system, param, dth)
            end if

            call pl%drift(nbody_system, param, dtl)
            call tp%drift(nbody_system, param, dtl)

            if (lencounter) then
               call nbody_system%recursive_step(param, t + (j - 1) * dtl, irecp)
               lhas_plpl = (plpl_encounter%nenc > 0_I8B)
               lhas_pltp = (pltp_encounter%nenc > 0_I8B)
               if (lhas_plpl) then
                  if (plpl_encounter%nenc <= NSTACK) then
                     call symba_step_sublist_buf(plpl_encounter, pl%levelg, pl%levelg, ireci, plpl_sub_s, nplpl_sub)
                  else
                     call symba_step_sublist(plpl_encounter, pl%levelg, pl%levelg, ireci, plpl_sub_h)
                     nplpl_sub = size(plpl_sub_h, kind=I8B)
                  end if
               else
                  nplpl_sub = 0_I8B
               end if
               if (lhas_pltp) then
                  if (pltp_encounter%nenc <= NSTACK) then
                     call symba_step_sublist_buf(pltp_encounter, pl%levelg, tp%levelg, ireci, pltp_sub_s, npltp_sub)
                  else
                     call symba_step_sublist(pltp_encounter, pl%levelg, tp%levelg, ireci, pltp_sub_h)
                     npltp_sub = size(pltp_sub_h, kind=I8B)
                  end if
               else
                  npltp_sub = 0_I8B
               end if
            end if
            nbody_system%irec = ireci

            if (param%lgr) then
               call pl%gr_pos_kick(nbody_system, param, dth)
               call tp%gr_pos_kick(nbody_system, param, dth)
            end if

            if (nplpl_sub > 0_I8B) then
               if (plpl_encounter%nenc <= NSTACK) then
                  call plpl_encounter%kick(nbody_system, dth, irecp, 1, plpl_sub_s, nplpl_sub)
                  if (ireci /= 0) call plpl_encounter%kick(nbody_system, dth, irecp, -1, plpl_sub_s, nplpl_sub)
               else
                  call plpl_encounter%kick(nbody_system, dth, irecp, 1, plpl_sub_h, nplpl_sub)
                  if (ireci /= 0) call plpl_encounter%kick(nbody_system, dth, irecp, -1, plpl_sub_h, nplpl_sub)
               end if
            end if
            if (npltp_sub > 0_I8B) then
               if (pltp_encounter%nenc <= NSTACK) then
                  call pltp_encounter%kick(nbody_system, dth, irecp, 1, pltp_sub_s, npltp_sub)
                  if (ireci /= 0) call pltp_encounter%kick(nbody_system, dth, irecp, -1, pltp_sub_s, npltp_sub)
               else
                  call pltp_encounter%kick(nbody_system, dth, irecp, 1, pltp_sub_h, npltp_sub)
                  if (ireci /= 0) call pltp_encounter%kick(nbody_system, dth, irecp, -1, pltp_sub_h, npltp_sub)
               end if
            end if

            if (param%lclose) then
               lplpl_collision = .false.
               lpltp_collision = .false.
               if (lhas_plpl) call plpl_encounter%collision_check(nbody_system, param, t+j*dtl, dtl, ireci, lplpl_collision)
               if (lhas_pltp) call pltp_encounter%collision_check(nbody_system, param, t+j*dtl, dtl, ireci, lpltp_collision)

               if (lplpl_collision) call plpl_encounter%resolve_collision(nbody_system, param, t+j*dtl, dtl, ireci)
               if (lpltp_collision) call pltp_encounter%resolve_collision(nbody_system, param, t+j*dtl, dtl, ireci)
               ! A collision can leave massive bodies inside the recursion that are in no encounter list, and it can
               ! reorder the bodies, so list every body inside the recursion once here (see symba_util_pl_at_level)
               if (lplpl_collision .or. lpltp_collision) call symba_step_list_deep(nbody_system)
            end if
            if (param%lenc_save_trajectory) call self%encounter_history%take_snapshot(param, self, t+j*dtl, "trajectory")

            call self%set_recur_levels(ireci)

         end do
      end associate

      return
   end subroutine symba_step_recur_system


   subroutine symba_step_list_deep(nbody_system)
      !! author: David A. Minton
      !!
      !! List the massive bodies inside the recursion (level >= 0) in nbody_system%pl_deep
      implicit none
      ! Arguments
      class(symba_nbody_system), target, intent(inout) :: nbody_system
         !! SyMBA nbody system object
      ! Internals
      integer(I4B) :: i, npl
      class(symba_pl), pointer :: pl

      nbody_system%npl_deep = 0
      call symba_parts(nbody_system, pl=pl)
      npl = pl%nbody
      if (npl == 0) return
      if (allocated(nbody_system%pl_deep)) then
         if (size(nbody_system%pl_deep) < npl) deallocate(nbody_system%pl_deep)
      end if
      if (.not. allocated(nbody_system%pl_deep)) allocate(nbody_system%pl_deep(npl))
      do i = 1, npl
         if (pl%levelg(i) >= 0) then
            nbody_system%npl_deep = nbody_system%npl_deep + 1
            nbody_system%pl_deep(nbody_system%npl_deep) = i
         end if
      end do

      return
   end subroutine symba_step_list_deep


   subroutine symba_step_sublist(list, levelg1, levelg2, ilev, sub)
      !! author: David A. Minton
      !!
      !! Ascending indices of the active entries of an encounter list whose two bodies are both at recursion level ilev or
      !! deeper. Inside the recursion at level ilev no body rises to ilev from a shallower level and no entry becomes
      !! active again, so these are all the entries that the kicks at that level can use.
      implicit none
      ! Arguments
      class(encounter_list),                   intent(in)    :: list
         !! pl-pl or pl-tp encounter list
      integer(I4B), dimension(:), allocatable, intent(in)    :: levelg1
         !! Recursion levels of the bodies in index1 (massive bodies).
      integer(I4B), dimension(:), allocatable, intent(in)    :: levelg2
         !! Recursion levels of the bodies in index2 (massive bodies or test particles)
      integer(I4B),                            intent(in)    :: ilev
         !! Recursion level
      integer(I8B), dimension(:), allocatable, intent(inout) :: sub
         !! Indices of the entries
      ! Internals
      integer(I8B) :: k, n
      integer(I4B) :: i, j

      n = 0_I8B
      if (list%nenc == 0_I8B) then
         if (allocated(sub)) deallocate(sub)
         allocate(sub(0))
         return
      end if
      do k = 1_I8B, list%nenc
         if (list%status(k) /= ACTIVE) cycle
         i = list%index1(k)
         j = list%index2(k)
         if ((i <= 0) .or. (j <= 0)) cycle
         if ((levelg1(i) >= ilev) .and. (levelg2(j) >= ilev)) n = n + 1_I8B
      end do
      if (allocated(sub)) then
         if (size(sub, kind=I8B) /= n) deallocate(sub)
      end if
      if (.not. allocated(sub)) allocate(sub(n))
      call symba_step_sublist_buf(list, levelg1, levelg2, ilev, sub, n)

      return
   end subroutine symba_step_sublist


   subroutine symba_step_sublist_buf(list, levelg1, levelg2, ilev, sub, n)
      !! author: David A. Minton
      !!
      !! Zero-allocation version of symba_step_sublist filling caller buffer `sub` and setting `n`.
      implicit none
      class(encounter_list),        intent(in)  :: list
      integer(I4B), dimension(:),   intent(in)  :: levelg1
      integer(I4B), dimension(:),   intent(in)  :: levelg2
      integer(I4B),                 intent(in)  :: ilev
      integer(I8B), dimension(:),   intent(out) :: sub
      integer(I8B),                 intent(out) :: n
      integer(I8B) :: k
      integer(I4B) :: i, j

      n = 0_I8B
      do k = 1_I8B, list%nenc
         if (list%status(k) /= ACTIVE) cycle
         i = list%index1(k)
         j = list%index2(k)
         if ((i <= 0) .or. (j <= 0)) cycle
         if ((levelg1(i) >= ilev) .and. (levelg2(j) >= ilev)) then
            n = n + 1_I8B
            sub(n) = k
         end if
      end do

      return
   end subroutine symba_step_sublist_buf


   module subroutine symba_step_reset_system(self, param)
      !! author: David A. Minton
      !!
      !! Resets pl, tp,and encounter structures at the start of a new step
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step.f90
      !! Adapted from Hal Levison's Swift routine symba5_step.f
      implicit none
      ! Arguments
      class(symba_nbody_system), target, intent(inout) :: self
         !! SyMBA nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters with SyMBA additions
      ! Internals
      integer(I4B), parameter :: NSMALL = 64
      integer(I4B) :: i
      integer(I8B) :: nenc_old
      integer(I4B), dimension(NSMALL)         :: idx_s
      integer(I4B), dimension(:), allocatable :: idx_h
      class(symba_pl), pointer :: pl
      class(symba_tp), pointer :: tp

      call symba_parts(self, pl=pl, tp=tp)
      associate(nbody_system => self)
         nbody_system%npl_deep = 0
         associate(npl => pl%nbody, ntp => tp%nbody)
            nenc_old = nbody_system%plpl_encounter%nenc
            nbody_system%plpl_encounter%nenc = 0_I8B
            nbody_system%plpl_encounter%lcollision = .false.
            if (nbody_system%plpl_collision%nenc > 0_I8B) call nbody_system%plpl_collision%setup(0_I8B)
            if (npl > 0) then
               pl%lcollision(1:npl) = .false.
               if (npl <= NSMALL) then
                  do i = 1, npl
                     idx_s(i) = i
                  end do
                  call pl%reset_kinship(idx_s(1:npl))
                  call symba_util_set_rhill_shell(pl, nbody_system%cb, idx_s(1:npl))
               else
                  allocate(idx_h(npl))
                  do i = 1, npl
                     idx_h(i) = i
                  end do
                  call pl%reset_kinship(idx_h)
                  call symba_util_set_rhill_shell(pl, nbody_system%cb, idx_h)
               end if
               pl%nplenc(1:npl) = 0
               pl%ntpenc(1:npl) = 0
               pl%levelg(1:npl) = -1
               pl%levelm(1:npl) = -1
               pl%lencounter(1:npl) = .false.
               pl%lcollision(1:npl) = .false.
               pl%ldiscard(1:npl) = .false.
               pl%lmask(1:npl) = .true.
               pl%dt_shell = param%dt
               call pl%set_renc(0)

               if (allocated(nbody_system%plpl_encounter%status)) then
                  if (nenc_old > 0_I8B) nbody_system%plpl_encounter%status(1:nenc_old) = INACTIVE
               else if (nenc_old > 0_I8B) then
                  call nbody_system%plpl_encounter%setup(nenc_old)
                  nbody_system%plpl_encounter%nenc = 0_I8B
                  nbody_system%plpl_encounter%lcollision = .false.
               end if
            else if (nenc_old > 0_I8B) then
               call nbody_system%plpl_encounter%setup(0_I8B)
            end if

            nenc_old = nbody_system%pltp_encounter%nenc
            nbody_system%pltp_encounter%nenc = 0_I8B
            nbody_system%pltp_encounter%lcollision = .false.
            if (nbody_system%pltp_collision%nenc > 0_I8B) call nbody_system%pltp_collision%setup(0_I8B)
            if (ntp > 0) then
               tp%lcollision(1:ntp) = .false.
               tp%nplenc(1:ntp) = 0
               tp%levelg(1:ntp) = -1
               tp%levelm(1:ntp) = -1
               tp%lmask(1:ntp) = .true.
               tp%ldiscard(1:ntp) = .false.

               if (allocated(nbody_system%pltp_encounter%status)) then
                  if (nenc_old > 0_I8B) nbody_system%pltp_encounter%status(1:nenc_old) = INACTIVE
               else if (nenc_old > 0_I8B) then
                  call nbody_system%pltp_encounter%setup(nenc_old)
                  nbody_system%pltp_encounter%nenc = 0_I8B
                  nbody_system%pltp_encounter%lcollision = .false.
               end if
            else if (nenc_old > 0_I8B) then
               call nbody_system%pltp_encounter%setup(0_I8B)
            end if

            if (nbody_system%pl_adds%nbody > 0) call nbody_system%pl_adds%setup(0, param)
            if (nbody_system%pl_discards%nbody > 0) call nbody_system%pl_discards%setup(0, param)

            tp%lfirst = tp%lfirst .or. param%lfirstkick
            pl%lfirst = pl%lfirst .or. param%lfirstkick

         end associate
      end associate

      return
   end subroutine symba_step_reset_system

end submodule s_symba_step
