! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

  submodule (symba) s_symba_drift
   use swiftest
contains

   module subroutine symba_drift_pl(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! Wrapper function used to call the body drift routine from a symba_pl structure
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: self   
         !! Helio massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: dt     
         !! Stepsize

      ! Internals
      integer(I4B) :: i, m, nact
      integer(I4B), dimension(:),   allocatable :: plist, iflag, iflag_all
      real(DP),     dimension(:),   allocatable :: mu
      real(DP),     dimension(:,:), allocatable :: rh, vb
      logical,      dimension(:),   allocatable :: lmask
      class(symba_nbody_system), pointer :: sys

      if (self%nbody == 0) return
      call symba_parts(nbody_system, sys=sys)
      associate(pl => self, npl => self%nbody)
         associate(nbody_system => sys)
            if (nbody_system%irec < 0) then
               pl%lmask(1:npl) = pl%status(1:npl) /= INACTIVE .and. pl%levelg(1:npl) == nbody_system%irec
               call helio_drift_body(pl, nbody_system, param, dt)
               pl%lmask(1:npl) = pl%status(1:npl) /= INACTIVE 
               return
            end if

            ! Inside the recursion, only the bodies in the encounter lists can be at this level. Drift them on their own, as 
            ! symba_drift_tp does for test particles. A body's drift does not depend on which other bodies are drifted with it.
            call symba_util_pl_at_level(pl, nbody_system%plpl_encounter, nbody_system%pltp_encounter, nbody_system%pl_deep, &
                                        nbody_system%npl_deep, nbody_system%irec, plist, m)
            nact = 0
            do i = 1, m
               if (pl%status(plist(i)) == INACTIVE) cycle
               nact = nact + 1
               plist(nact) = plist(i)
            end do
            if (nact == 0) return

            allocate(mu(nact), rh(NDIM, nact), vb(NDIM, nact), lmask(nact), iflag(nact))
            mu(:) = nbody_system%cb%Gmass
            lmask(:) = .true.
            iflag(:) = 0
            do i = 1, nact
               rh(:, i) = pl%rh(:, plist(i))
               vb(:, i) = pl%vb(:, plist(i))
            end do
            call swiftest_drift_all(mu, rh, vb, nact, param, dt, lmask, iflag)
            do i = 1, nact
               pl%rh(:, plist(i)) = rh(:, i)
               pl%vb(:, plist(i)) = vb(:, i)
            end do
            if (any(iflag(:) /= 0)) then
               allocate(iflag_all(npl))
               iflag_all(:) = 0
               iflag_all(plist(1:nact)) = iflag(:)
               call swiftest_drift_discard_errors(pl, nbody_system, iflag_all)
            end if
         end associate
      end associate

      return
   end subroutine symba_drift_pl


   module subroutine symba_drift_tp(self, nbody_system, param, dt)
      !! author: David A. Minton
      !!
      !! Drift the test particles at the current recursion level. At the top level (irec < 0) that is every test particle
      !! not in an encounter. Inside the recursion only test particles in the pl-tp encounter list can be at the level, so
      !! they are found from the list and drifted on their own, instead of by masks over every test particle: the
      !! recursion takes up to NTENC**irec substeps per step, and each scan of all the test particles costs more than the
      !! few drifts. A body's drift does not depend on which other bodies are drifted with it, so the results are the same.
      implicit none
      ! Arguments
      class(symba_tp),              intent(inout) :: self   !! SyMBA test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  !! Current run configuration parameters 
      real(DP),                     intent(in)    :: dt     !! Stepsize
      ! Internals
      integer(I4B) :: i, j, m, nu
      integer(I8B) :: k
      integer(I4B), dimension(:),   allocatable :: jlist, iflag, iflag_all
      real(DP),     dimension(:),   allocatable :: mu
      real(DP),     dimension(:,:), allocatable :: rh, vb
      logical,      dimension(:),   allocatable :: lmask
      class(symba_nbody_system), pointer :: sys

      if (self%nbody == 0) return
      call symba_parts(nbody_system, sys=sys)
      associate (tp => self, ntp => self%nbody)
         associate(nbody_system => sys)
            if (nbody_system%irec < 0) then
               tp%lmask(1:ntp) = tp%status(1:ntp) /= INACTIVE .and. tp%levelg(1:ntp) == nbody_system%irec
               call helio_drift_body(tp, nbody_system, param, dt)
               tp%lmask(1:ntp) = tp%status(1:ntp) /= INACTIVE 
               return
            end if

            associate(pltp => nbody_system%pltp_encounter)
               if (pltp%nenc == 0_I8B) return
               ! The test particles in the list at this level, each once
               allocate(jlist(pltp%nenc))
               m = 0
               do k = 1_I8B, pltp%nenc
                  j = pltp%index2(k)
                  if (j < 1) cycle
                  tp%lmask(j) = tp%status(j) /= INACTIVE
                  if (tp%lmask(j) .and. (tp%levelg(j) == nbody_system%irec)) then
                     m = m + 1
                     jlist(m) = j
                  end if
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
               m = nu

               allocate(mu(m), rh(NDIM, m), vb(NDIM, m), lmask(m), iflag(m))
               mu(:) = nbody_system%cb%Gmass
               lmask(:) = .true.
               iflag(:) = 0
               do i = 1, m
                  rh(:, i) = tp%rh(:, jlist(i))
                  vb(:, i) = tp%vb(:, jlist(i))
               end do
               call swiftest_drift_all(mu, rh, vb, m, param, dt, lmask, iflag)
               do i = 1, m
                  tp%rh(:, jlist(i)) = rh(:, i)
                  tp%vb(:, jlist(i)) = vb(:, i)
               end do
               if (any(iflag(:) /= 0)) then
                  allocate(iflag_all(ntp))
                  iflag_all(:) = 0
                  iflag_all(jlist(1:m)) = iflag(:)
                  call swiftest_drift_discard_errors(tp, nbody_system, iflag_all)
               end if
            end associate
         end associate
      end associate

      return
   end subroutine symba_drift_tp

end submodule s_symba_drift
