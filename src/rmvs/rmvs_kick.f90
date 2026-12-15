! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(rmvs) s_rmvs_kick
   use swiftest
contains  

   module subroutine rmvs_kick_getacch_tp(self, nbody_system, param, t, lbeg)
      !! author: David A. Minton
      !!
      !! Compute the oblateness acceleration in the inner encounter region with planets 
      !! 
      !! Performs a similar task as David E. Kaufmann's Swifter routine rmvs_kick_getacch_tp.f90, but 
      !! uses object polymorphism, and so is not directly adapted.
      implicit none
      ! Arguments
      class(rmvs_tp),               intent(inout) :: self   
         !! RMVS test particle data structure
      class(swiftest_nbody_system), intent(inout) :: nbody_system 
         !! Swiftest central body particle data structuree 
      class(swiftest_parameters),   intent(inout) :: param  
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t      
         !! Current time
      logical,                      intent(in)    :: lbeg   
         !! Logical flag that determines whether or not this is the beginning or end of the step
      ! Internals
      logical                                   :: lnon_spherical_cb, lextra_force, lgr
      real(DP), dimension(:, :), allocatable    :: rh_original
      real(DP)                                  :: GMcb_original
      integer(I4B)                              :: i, ntp, inner_index, iext, k

      if (self%nbody == 0) return

      associate(tp => self, ipleP => self%ipleP)
         ntp = self%nbody
         inner_index = self%index
         select type(nbody_system)
         class is (rmvs_nbody_system)
            if (nbody_system%lplanetocentric) then  
               ! This is a close encounter step, so any accelerations requiring heliocentric position values must be handeled 
               ! outside the normal WHM method call
               select type(pl => nbody_system%pl)
               class is (rmvs_pl)
                  select type (cb => nbody_system%cb)
                  class is (rmvs_cb)
                     associate(xpc => pl%rh, xpct => self%rh, apct => self%ah, system_planetocen => nbody_system)
                        system_planetocen%lbeg = lbeg

                        ! Save the original heliocentric position for later
                        allocate(rh_original, source=tp%rh)

                        ! Temporarily turn off the heliocentric-dependent acceleration terms during an inner encounter. The
                        ! flags are saved and restored rather than copying the whole parameter object, which is costly in
                        ! the encounter loop
                        lnon_spherical_cb = param%lnon_spherical_cb
                        lextra_force = param%lextra_force
                        lgr = param%lgr
                        param%lnon_spherical_cb = .false.
                        param%lextra_force = .false.
                        param%lgr = .false.

                        ! Compute the planetocentric values of acceleration
                        call whm_kick_getacch_tp(tp, system_planetocen, param, t, lbeg)
                        param%lnon_spherical_cb = lnon_spherical_cb
                        param%lextra_force = lextra_force
                        param%lgr = lgr

                        ! The external perturbers pull on the test particles and on the planet. Relative to the planet the
                        ! difference of the two pulls is the tidal acceleration about the planet, computed exactly from the
                        ! perturbers' positions relative to it at the start or end of the inner substep
                        if (allocated(cb%Gmext)) then
                           if (lbeg) then
                              iext = inner_index - 1
                           else
                              iext = inner_index
                           end if
                           do i = 1, ntp
                              if (.not. tp%lmask(i)) cycle
                              do k = 1, size(cb%Gmext)
                                 tp%ah(:, i) = tp%ah(:, i) + swiftest_ext_pert_tidal(cb%Gmext(k), cb%inner(iext)%rext(:, k), &
                                                                                     tp%rh(:, i))
                              end do
                           end do
                        end if

                        ! Now compute any heliocentric values of acceleration, with the planet where the kick sees it
                        if (lbeg) then
#ifdef DOCONLOC
                           do concurrent(i = 1:ntp) shared(tp)
#else
                           do concurrent(i = 1:ntp)
#endif
                              if (tp%lmask(i)) then
                                 tp%rheliocentric(:,i) = tp%rh(:,i) + cb%inner(inner_index - 1)%x(:,1)
                              end if
                           end do
                        else
#ifdef DOCONLOC
                           do concurrent(i = 1:ntp) shared(tp)
#else
                           do concurrent(i = 1:ntp)
#endif
                              if (tp%lmask(i)) then
                                 tp%rheliocentric(:,i) = tp%rh(:,i) + cb%inner(inner_index    )%x(:,1)
                              end if
                           end do
                        end if

                        ! Swap the planetocentric and heliocentric position vectors and central body masses
#ifdef DOCONLOC
                        do concurrent(i = 1:ntp) shared(tp)
#else
                        do concurrent(i = 1:ntp)
#endif
                           if (tp%lmask(i)) then
                              tp%rh(:, i) = tp%rheliocentric(:, i)
                           end if
                        end do
                        GMcb_original = cb%Gmass
                        cb%Gmass = tp%cb_heliocentric%Gmass

                        ! If the heliocentric-specifc acceleration terms are requested, compute those now
                        if (param%lnon_spherical_cb) call tp%accel_non_spherical_cb(system_planetocen)
                        if (param%lgr) call tp%accel_gr(param)
                        if (param%lextra_force) call tp%accel_user(system_planetocen, param, t, lbeg)

                        ! Put everything back the way we found it
                        call move_alloc(rh_original, tp%rh)
                        cb%Gmass = GMcb_original

                     end associate
                  end select
               end select
            else ! Not a close encounter, so just proceded with the standard WHM method
               call whm_kick_getacch_tp(tp, nbody_system, param, t, lbeg)
            end if
         end select
      end associate

      return
   end subroutine rmvs_kick_getacch_tp

end submodule s_rmvs_kick