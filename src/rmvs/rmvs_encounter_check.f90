! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule (rmvs) s_rmvs_encounter_check
   use swiftest
contains

   module function rmvs_encounter_check_tp(self, param, nbody_system, dt) result(lencounter)
      !! author: David A. Minton
      !!
      !! Determine whether a test particle and planet are having or will have an encounter within the next time step
      !!
      !! Adapted from David E. Kaufmann's Swifter routine: rmvs_chk.f90
      !! Adapted from Hal Levison's Swift routine rmvs3_chk.f
      implicit none
      ! Arguments
      class(rmvs_tp),             intent(inout) :: self
         !! RMVS test particle object
      class(swiftest_parameters), intent(inout) :: param
         !! Current swiftest run configuration parameters
      class(rmvs_nbody_system),   target, intent(inout) :: nbody_system
         !! RMVS nbody system object
      real(DP),                   intent(in)    :: dt
         !! step size
      ! Result
      logical                                 :: lencounter
         !! Returns true if there is at least one close encounter
      ! Internals
      integer(I4B), parameter                   :: NSTACK = 64
      integer(I4B)                              :: i, j, nsub, isub
      integer(I8B)                              :: nenc, k
      logical, dimension(:),      allocatable   :: lvdotr
      integer(I4B), dimension(:), allocatable   :: index1, index2
      integer(I4B), dimension(NSTACK)           :: sub_s
      real(DP),     dimension(NDIM, NSTACK)     :: rsub_s, vsub_s
      integer(I4B), dimension(:), allocatable   :: sub_h
      real(DP),     dimension(:,:), allocatable :: rsub_h, vsub_h
      class(rmvs_pl),               pointer     :: pl

      ! The minimization and linear solvers can sometimes lead to floating point exceptions. Rather than halting the code entirely
      ! if this occurs, we can simply fail the attempt and try again. So we need to turn off any floating point exception halting
      ! modes temporarily

      lencounter = .false.
      if (self%nbody == 0) return

      call rmvs_parts(nbody_system, pl=pl)
      associate(tp => self, ntp => self%nbody, npl => pl%nbody, cb => nbody_system%cb)
         tp%plencP(1:ntp) = 0
         pl%nenc(1:npl) = 0
         nsub = count(tp%lmask(1:ntp))
         if (nsub == ntp) then
            call encounter_check_all_pltp(param, npl, ntp, pl%rbeg, pl%vbeg, tp%rh, tp%vh, pl%renc, dt, &
                                          nenc, index1, index2, lvdotr)
         else
            ! Only the active test particles are checked. Within an RMVS outer step these are the few that are
            ! having an encounter (the rest are masked out until they take the whole step at once), as in Swifter's
            ! rmvs_step_out2. The subset keeps the original order, so the encounter list is unchanged.
            if (nsub == 0) return
            if (nsub <= NSTACK) then
               isub = 0
               do j = 1, ntp
                  if (tp%lmask(j)) then
                     isub = isub + 1
                     sub_s(isub) = j
                     rsub_s(1, isub) = tp%rh(1, j); rsub_s(2, isub) = tp%rh(2, j); rsub_s(3, isub) = tp%rh(3, j)
                     vsub_s(1, isub) = tp%vh(1, j); vsub_s(2, isub) = tp%vh(2, j); vsub_s(3, isub) = tp%vh(3, j)
                  end if
               end do
               call encounter_check_all_pltp(param, npl, nsub, pl%rbeg, pl%vbeg, rsub_s(:, 1:nsub), vsub_s(:, 1:nsub), &
                                             pl%renc, dt, nenc, index1, index2, lvdotr, lbrute=.true.)
               if (nenc > 0_I8B) then
                  do k = 1_I8B, nenc
                     index2(k) = sub_s(index2(k))
                  end do
               end if
            else
               allocate(sub_h(nsub), rsub_h(NDIM, nsub), vsub_h(NDIM, nsub))
               isub = 0
               do j = 1, ntp
                  if (tp%lmask(j)) then
                     isub = isub + 1
                     sub_h(isub) = j
                     rsub_h(1, isub) = tp%rh(1, j); rsub_h(2, isub) = tp%rh(2, j); rsub_h(3, isub) = tp%rh(3, j)
                     vsub_h(1, isub) = tp%vh(1, j); vsub_h(2, isub) = tp%vh(2, j); vsub_h(3, isub) = tp%vh(3, j)
                  end if
               end do
               call encounter_check_all_pltp(param, npl, nsub, pl%rbeg, pl%vbeg, rsub_h, vsub_h, pl%renc, dt, &
                                             nenc, index1, index2, lvdotr, lbrute=.true.)
               if (nenc > 0_I8B) index2(1_I8B:nenc) = sub_h(index2(1_I8B:nenc))
            end if
         end if

         lencounter = (nenc > 0_I8B)
         if (lencounter) then
            do k = 1_I8B, nenc
               i = index1(k)
               j = index2(k)
               if (tp%plencP(j) > 0) pl%nenc(tp%plencP(j)) = pl%nenc(tp%plencP(j)) - 1
               tp%plencP(j) = i
               pl%nenc(i) = pl%nenc(i) + 1
            end do
         end if
      end associate

      return
   end function rmvs_encounter_check_tp


end submodule s_rmvs_encounter_check
