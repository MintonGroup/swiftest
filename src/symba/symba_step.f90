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

   module subroutine symba_step_system(self, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step planets and active test particles ahead in democratic heliocentric coordinates, descending the recursive
      !!   branch if necessary to handle possible close encounters
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step.f90
      !! Adapted from Hal Levison's Swift routine symba5_step_pl.f
      implicit none
      ! Arguments
      class(symba_nbody_system),  intent(inout) :: self   
         !! SyMBA nbody system object
      class(swiftest_parameters), intent(inout) :: param  
         !! Current run configuration parameters
      real(DP),                   intent(in)    :: t      
         !! Simulation time
      real(DP),                   intent(in)    :: dt     
         !! Current stepsize
      ! Internals
      logical :: lencounter, lplenc, ltpenc
     
      select type(pl => self%pl)
      class is (symba_pl)
      select type(tp => self%tp)
      class is (symba_tp)
      select type(param)
      class is (swiftest_parameters)
         call self%reset(param)
         ! Both checks build encounter lists, so both must run: Fortran may skip the second operand of .or. once
         ! the first is true (gfortran does), which would leave every pl-tp encounter undetected whenever a pl-pl
         ! encounter exists.
         lplenc = pl%encounter_check(param, self, dt, 0)
         ltpenc = tp%encounter_check(param, self, dt, 0)
         lencounter = lplenc .or. ltpenc
         if (lencounter) then
            if (param%lenc_save_trajectory) call self%encounter_history%take_snapshot(param, self, t, "trajectory")
            ! As in whm_step_system, which the step without encounters goes through: the kicks at the end of the step use
            ! the central body's rotation phase at t + dt
            call self%cb%rotphase_update(param, dt)
            call self%interp(param, t, dt)
            self%cb%rotphase = self%cb%rotphase_end
            if (param%lenc_save_trajectory) call self%encounter_history%take_snapshot(param, self, t+dt, "trajectory") 
         else
            self%irec = -1
            call helio_step_system(self, param, t, dt)
         end if
         param%lfirstkick = pl%lfirst
      end select
      end select
      end select
      return
   end subroutine symba_step_system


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
      class(symba_nbody_system),  intent(inout) :: self  
         !! SyMBA nbody system object
      class(swiftest_parameters), intent(inout) :: param 
         !! Current run configuration parameters 
      real(DP),                   intent(in)    :: t     
         !! Simulation time
      real(DP),                   intent(in)    :: dt    
         !! Current stepsize
      ! Internals
      real(DP)                                  :: dth   
         !! Half step size

      select type(pl => self%pl)
      class is (symba_pl)
      select type(tp => self%tp)
      class is (symba_tp)
      select type(cb => self%cb)
      class is (symba_cb)
         associate(nbody_system => self)
            dth = 0.5_DP * dt
            nbody_system%irec = -1
            if (pl%lfirst) call pl%vh2vb(cb)
            call pl%lindrift(cb, dth, lbeg=.true.)
            call pl%kick(nbody_system, param, t, dth, lbeg=.true.)
            if (param%lgr) call pl%gr_pos_kick(nbody_system, param, dth)
            call pl%drift(nbody_system, param, dt)

            if (tp%nbody > 0) then
               if (tp%lfirst) call tp%vh2vb(vbcb = -cb%ptbeg)
               call tp%lindrift(cb, dth, lbeg=.true.)
               call tp%kick(nbody_system, param, t, dth, lbeg=.true.)
               if (param%lgr) call tp%gr_pos_kick(nbody_system, param, dth)
               call tp%drift(nbody_system, param, dt)
            end if

            call nbody_system%recursive_step(param, t, 0)
            nbody_system%irec = -1
            ! Inside the recursion only the bodies in encounters are touched, so the masks of the bodies are set here
            if (pl%nbody > 0) pl%lmask(1:pl%nbody) = pl%status(1:pl%nbody) /= INACTIVE
            if (tp%nbody > 0) tp%lmask(1:tp%nbody) = tp%status(1:tp%nbody) /= INACTIVE

            if (param%lgr) call pl%gr_pos_kick(nbody_system, param, dth)
            call pl%kick(nbody_system, param, t, dth, lbeg=.false.)
            call pl%lindrift(cb, dth, lbeg=.false.)
            call pl%vb2vh(cb)

            if (tp%nbody > 0) then
               if (param%lgr) call tp%gr_pos_kick(nbody_system, param, dth)
               call tp%kick(nbody_system, param, t, dth, lbeg=.false.)
               call tp%lindrift(cb, dth, lbeg=.false.)
               call tp%vb2vh(vbcb = -cb%ptend)
            end if
         end associate
      end select
      end select
      end select

      return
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
      class(symba_nbody_system),  intent(inout) :: self  
         !! SyMBA nbody system object
      integer(I4B),               intent(in)    :: ireci 
         !! Input recursion level 
      ! Internals
      integer(I4B) :: irecp, i, j, m
      integer(I8B) :: k
      integer(I4B), dimension(:), allocatable :: plist

      select type(pl => self%pl)
      class is (symba_pl)
      select type(tp => self%tp)
      class is (symba_tp)
         associate(nbody_system => self, plpl_encounter => self%plpl_encounter, pltp_encounter => self%pltp_encounter, &
                   npl => self%pl%nbody, ntp => self%tp%nbody)

            irecp = ireci + 1

            ! Only massive bodies in the encounter lists can be inside the recursion (irecp >= 1)
            call symba_util_pl_at_level(pl, plpl_encounter, pltp_encounter, nbody_system%pl_deep, nbody_system%npl_deep, &
                                        irecp, plist, m)
            do i = 1, m
               pl%levelg(plist(i)) = ireci
            end do
            ! Only test particles in the pl-tp encounter list can be inside the recursion (irecp >= 1)
            if (ntp > 0) then
               do k = 1_I8B, pltp_encounter%nenc
                  j = pltp_encounter%index2(k)
                  if (j < 1) cycle
                  if (tp%levelg(j) == irecp) tp%levelg(j) = ireci
               end do
            end if
            if (plpl_encounter%nenc > 0) then
               where(plpl_encounter%level(1:plpl_encounter%nenc) == irecp) 
                  plpl_encounter%level(1:plpl_encounter%nenc) = ireci
               endwhere
            end if
            if (pltp_encounter%nenc > 0) then
               where(pltp_encounter%level(1:pltp_encounter%nenc) == irecp) 
                  pltp_encounter%level(1:pltp_encounter%nenc) = ireci
               endwhere
            end if

            nbody_system%irec = ireci

         end associate
      end select
      end select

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
      class(symba_nbody_system),  intent(inout) :: self  
         !! SyMBA nbody system object
      class(swiftest_parameters), intent(inout) :: param 
         !! Current run configuration parameters 
      real(DP),                   intent(in)    :: t
         !! Current simulation time
      integer(I4B),               intent(in)    :: ireci 
         !! input recursion level
      ! Internals
      integer(I4B) :: j, irecp, nloops
      real(DP) :: dtl, dth
      logical :: lencounter, lplenc, ltpenc
      integer(I8B), dimension(:), allocatable :: plpl_sub, pltp_sub

      select type(param)
      class is (swiftest_parameters)
      select type(pl => self%pl)
      class is (symba_pl)
      select type(tp => self%tp)
      class is (symba_tp)
      select type(plpl_encounter => self%plpl_encounter)
      class is (symba_list_plpl)
      select type(pltp_encounter => self%pltp_encounter)
      class is (symba_list_pltp)
         associate(nbody_system => self, lplpl_collision => plpl_encounter%lcollision, lpltp_collision => pltp_encounter%lcollision)
            nbody_system%irec = ireci
            dtl = param%dt / (NTENC**ireci)
            dth = 0.5_DP * dtl
            IF (dtl / param%dt < epsilon(1.0_DP)) THEN
               write(*,*) "SWIFTEST Warning:"
               write(*,*) "   In symba_step_recur_system, local time step is too small"
               write(*,*) "   Roundoff error will be important!"
               call base_util_exit(FAILURE,param%display_unit)
            END IF
            irecp = ireci + 1
            if (ireci == 0) then
               nloops = 1
            else
               nloops = NTENC
            end if
            do j = 1, nloops
               ! Evaluate both checks (see symba_step_system): each one updates its own encounter list.
               lplenc = plpl_encounter%encounter_check(param, nbody_system, dtl, irecp)
               ltpenc = pltp_encounter%encounter_check(param, nbody_system, dtl, irecp)
               lencounter = lplenc .or. ltpenc

               ! The kicks at this level only involve list entries whose bodies are at this level or deeper, often a
               ! small part of the lists, so those entries are found once here instead of by every kick. A deeper
               ! recursion or a collision can rewrite the lists, so the sublists are rebuilt after either.
               call symba_step_sublist(plpl_encounter, pl%levelg, pl%levelg, ireci, plpl_sub)
               call symba_step_sublist(pltp_encounter, pl%levelg, tp%levelg, ireci, pltp_sub)
               
               call plpl_encounter%kick(nbody_system, dth, irecp, 1, plpl_sub)
               call pltp_encounter%kick(nbody_system, dth, irecp, 1, pltp_sub)
               if (ireci /= 0) then
                  call plpl_encounter%kick(nbody_system, dth, irecp, -1, plpl_sub)
                  call pltp_encounter%kick(nbody_system, dth, irecp, -1, pltp_sub)
               end if

               if (param%lgr) then
                  call pl%gr_pos_kick(nbody_system, param, dth)
                  call tp%gr_pos_kick(nbody_system, param, dth)
               end if

               call pl%drift(nbody_system, param, dtl)
               call tp%drift(nbody_system, param, dtl)

               if (lencounter) then
                  call nbody_system%recursive_step(param, t + (j - 1) * dtl, irecp)
                  call symba_step_sublist(plpl_encounter, pl%levelg, pl%levelg, ireci, plpl_sub)
                  call symba_step_sublist(pltp_encounter, pl%levelg, tp%levelg, ireci, pltp_sub)
               end if
               nbody_system%irec = ireci

               if (param%lgr) then
                  call pl%gr_pos_kick(nbody_system, param, dth)
                  call tp%gr_pos_kick(nbody_system, param, dth)
               end if

               call plpl_encounter%kick(nbody_system, dth, irecp, 1, plpl_sub)
               call pltp_encounter%kick(nbody_system, dth, irecp, 1, pltp_sub)
               if (ireci /= 0) then
                  call plpl_encounter%kick(nbody_system, dth, irecp, -1, plpl_sub)
                  call pltp_encounter%kick(nbody_system, dth, irecp, -1, pltp_sub)
               end if

               if (param%lclose) then
                  call plpl_encounter%collision_check(nbody_system, param, t+j*dtl, dtl, ireci, lplpl_collision) 
                  call pltp_encounter%collision_check(nbody_system, param, t+j*dtl, dtl, ireci, lpltp_collision) 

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
      end select
      end select
      end select
      end select
      end select

      return
   end subroutine symba_step_recur_system


   subroutine symba_step_list_deep(nbody_system)
      !! author: David A. Minton
      !!
      !! List the massive bodies inside the recursion (level >= 0) in nbody_system%pl_deep
      implicit none
      ! Arguments
      class(symba_nbody_system), intent(inout) :: nbody_system
         !! SyMBA nbody system object
      ! Internals
      integer(I4B) :: i, npl

      nbody_system%npl_deep = 0
      select type(pl => nbody_system%pl)
      class is (symba_pl)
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
      end select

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
         !! Recursion levels of the bodies in index1 (massive bodies). Allocatable, as with no test particles the
         !! level array of the test particles may not be allocated; it is not used then, as the list is empty.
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
   end subroutine symba_step_sublist


   module subroutine symba_step_reset_system(self, param)
      !! author: David A. Minton
      !!
      !! Resets pl, tp,and encounter structures at the start of a new step
      !! 
      !! Adapted from David E. Kaufmann's Swifter routine: symba_step.f90
      !! Adapted from Hal Levison's Swift routine symba5_step.f
      implicit none
      ! Arguments
      class(symba_nbody_system), intent(inout) :: self  
         !! SyMBA nbody system object
      class(swiftest_parameters),   intent(in)    :: param 
         !! Current run configuration parameters with SyMBA additions
      ! Internals
      integer(I4B) :: i
      integer(I8B) :: nenc_old

      associate(nbody_system => self)
         nbody_system%npl_deep = 0
      select type(pl => nbody_system%pl)
      class is (symba_pl)
      select type(tp => nbody_system%tp)
      class is (symba_tp)
         associate(npl => pl%nbody, ntp => tp%nbody)
            nenc_old = nbody_system%plpl_encounter%nenc
            call nbody_system%plpl_encounter%setup(0_I8B)
            call nbody_system%plpl_collision%setup(0_I8B)
            if (npl > 0) then
               pl%lcollision(1:npl) = .false.
               call pl%reset_kinship([(i, i=1, npl)])
               pl%nplenc(1:npl) = 0
               pl%ntpenc(1:npl) = 0
               pl%levelg(1:npl) = -1
               pl%levelm(1:npl) = -1
               pl%lencounter(1:npl) = .false.
               pl%lcollision(1:npl) = .false.
               pl%ldiscard(1:npl) = .false.
               pl%lmask(1:npl) = .true.
               pl%dt_shell = param%dt
               call symba_util_set_rhill_shell(pl, nbody_system%cb, [(i, i=1, npl)])
               call pl%set_renc(0)
               
               ! This resizes the pl-pl encounter list to be the same size as it was the last step, to decrease the number of 
               ! potential resize operations that have to be one inside the step
               call nbody_system%plpl_encounter%setup(nenc_old) 
               nbody_system%plpl_encounter%nenc = 0 ! Sets the true number of encounters back to 0 after resizing
               nbody_system%plpl_encounter%lcollision = .false.
            end if
      
            nenc_old = nbody_system%pltp_encounter%nenc
            call nbody_system%pltp_encounter%setup(0_I8B)
            call nbody_system%pltp_collision%setup(0_I8B)
            if (ntp > 0) then
               tp%lcollision(1:ntp) = .false.
               tp%nplenc(1:ntp) = 0 
               tp%levelg(1:ntp) = -1
               tp%levelm(1:ntp) = -1
               tp%lmask(1:ntp) = .true.
               tp%ldiscard(1:ntp) = .false.

               ! This resizes the pl-tp encounter list to be the same size as it was the last step, to decrease the number of 
               ! potential resize operations that have to be one inside the step
               call nbody_system%pltp_encounter%setup(nenc_old)
               nbody_system%pltp_encounter%nenc = 0 ! Sets the true number of encounters back to 0 after resizing
               nbody_system%pltp_encounter%lcollision = .false.
            end if

            call nbody_system%pl_adds%setup(0, param)
            call nbody_system%pl_discards%setup(0, param)

            tp%lfirst = param%lfirstkick
            pl%lfirst = param%lfirstkick

         end associate
      end select
      end select
      end associate

      return
   end subroutine symba_step_reset_system

end submodule s_symba_step
