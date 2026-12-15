! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(symba) s_symba_gr
   use swiftest
contains

   pure module subroutine symba_gr_p4_pl(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! Position kick to massive bodies due to p**4 term in the post-Newtonian correction
      !!    Based on Saha & Tremaine (1994) Eq. 28
      !!
      !! Adapted from David A. Minton's Swifter routine routine gr_symba_p4.f90
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: self   
         !! SyMBA massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: dt     
         !! Step size

      ! Internals
      integer(I4B) :: i, j, m
      integer(I4B), dimension(:), allocatable :: plist

      if (self%nbody == 0) return

      associate(pl => self, npl => self%nbody)
         select type(nbody_system)
         class is (symba_nbody_system)
            if (nbody_system%irec < 0) then
               pl%lmask(1:npl) = pl%status(1:npl) /= INACTIVE .and. pl%levelg(1:npl) == nbody_system%irec
               call helio_gr_p4_pl(pl, nbody_system, param, dt)
               pl%lmask(1:npl) = pl%status(1:npl) /= INACTIVE 
               return
            end if
            ! Inside the recursion, only the bodies in the encounter lists can be at this level
            call symba_util_pl_at_level(pl, nbody_system%plpl_encounter, nbody_system%pltp_encounter, nbody_system%pl_deep, &
                                        nbody_system%npl_deep, nbody_system%irec, plist, m)
            do i = 1, m
               j = plist(i)
               if (pl%status(j) == INACTIVE) cycle
               call swiftest_gr_p4_pos_kick(param%inv_c2, pl%rh(1, j), pl%rh(2, j), pl%rh(3, j), &
                                            pl%vb(1, j), pl%vb(2, j), pl%vb(3, j), dt)
            end do
         end select
      end associate

   return
   end subroutine symba_gr_p4_pl


   pure module subroutine symba_gr_p4_tp(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! Position kick to test particles due to p**4 term in the post-Newtonian correction
      !!    Based on Saha & Tremaine (1994) Eq. 28
      !!
      !! Adapted from David A. Minton's Swifter routine routine gr_symba_p4.f90
      implicit none
      ! Arguments
      class(symba_tp),              intent(inout) :: self   
         !! SyMBA test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: dt     
         !! Step size

      ! Internals
      integer(I4B) :: i, j, m, nu
      integer(I8B) :: k
      integer(I4B), dimension(:), allocatable :: jlist

      if (self%nbody == 0) return

      associate(tp => self, ntp => self%nbody)
         select type(nbody_system)
         class is (symba_nbody_system)
            if (nbody_system%irec < 0) then
               tp%lmask(1:ntp) = tp%status(1:ntp) /= INACTIVE .and. tp%levelg(1:ntp) == nbody_system%irec
               call helio_gr_p4_tp(tp, nbody_system, param, dt)
               tp%lmask(1:ntp) = tp%status(1:ntp) /= INACTIVE 
               return
            end if
            ! Inside the recursion, only the test particles in the pl-tp encounter list can be at this level. Each is kicked 
            ! once, even if it is in several entries.
            associate(pltp => nbody_system%pltp_encounter)
               if (pltp%nenc == 0_I8B) return
               allocate(jlist(pltp%nenc))
               m = 0
               do k = 1_I8B, pltp%nenc
                  j = pltp%index2(k)
                  if ((j < 1) .or. (j > ntp)) cycle
                  if ((tp%status(j) == INACTIVE) .or. (tp%levelg(j) /= nbody_system%irec)) cycle
                  m = m + 1
                  jlist(m) = j
               end do
               if (m == 0) return
               call util_sort(jlist(1:m))
               nu = 1
               do i = 2, m
                  if (jlist(i) /= jlist(nu)) then
                     nu = nu + 1
                     jlist(nu) = jlist(i)
                  end if
               end do
               do i = 1, nu
                  j = jlist(i)
                  call swiftest_gr_p4_pos_kick(param%inv_c2, tp%rh(1, j), tp%rh(2, j), tp%rh(3, j), &
                                               tp%vb(1, j), tp%vb(2, j), tp%vb(3, j), dt)
               end do
            end associate
         end select
      end associate

   return
   end subroutine symba_gr_p4_tp

end submodule s_symba_gr
