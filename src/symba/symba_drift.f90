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
      !! Drift the massive bodies at the current recursion level. At the top level (irec < 0) that is every massive body not
      !! in an encounter. Inside the recursion only the bodies in the encounter lists can be at the level, so they are found
      !! from the lists and drifted on their own, as symba_drift_tp does for test particles. A body's drift does not depend
      !! on which other bodies are drifted with it.
      implicit none
      ! Arguments
      class(symba_pl),              intent(inout) :: self   
         !! SyMBA massive body object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param  
         !! Current run configuration parameters 
      real(DP),                     intent(in)    :: dt     
         !! Stepsize
      ! Internals
      integer(I4B) :: i, m, nact
      integer(I4B), dimension(:), allocatable :: plist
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

            call symba_util_pl_at_level(pl, nbody_system%plpl_encounter, nbody_system%pltp_encounter, nbody_system%pl_deep, &
                                        nbody_system%npl_deep, nbody_system%irec, plist, m)
            nact = 0
            do i = 1, m
               if (pl%status(plist(i)) == INACTIVE) cycle
               nact = nact + 1
               plist(nact) = plist(i)
            end do
            if (nact == 0) return
            call symba_drift_list(pl, nbody_system, param, dt, plist, nact)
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
      integer(I4B) :: m
      integer(I4B), dimension(:), allocatable :: jlist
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

            call symba_util_tp_at_level(tp, nbody_system%pltp_encounter, nbody_system%irec, .true., jlist, m)
            if (m == 0) return
            call symba_drift_list(tp, nbody_system, param, dt, jlist, m)
         end associate
      end associate

      return
   end subroutine symba_drift_tp


   subroutine symba_drift_list(body, nbody_system, param, dt, list, n)
      !! author: David A. Minton
      !!
      !! Drift the listed bodies in democratic heliocentric coordinates (rh, vb about the central body's G*mass) on their
      !! own: they are gathered into packed arrays, drifted, and scattered back. The bodies whose drift failed are
      !! discarded.
      implicit none
      ! Arguments
      class(swiftest_body),         intent(inout) :: body
         !! SyMBA massive body or test particle object
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(in)    :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      integer(I4B), dimension(:),   intent(in)    :: list
         !! Indices of the bodies to drift. Only list(1:n) is used.
      integer(I4B),                 intent(in)    :: n
         !! Number of bodies to drift
      ! Internals
      integer(I4B) :: i
      integer(I4B), dimension(:),   allocatable :: iflag, iflag_all
      real(DP),     dimension(:),   allocatable :: mu
      real(DP),     dimension(:,:), allocatable :: rh, vb
      logical,      dimension(:),   allocatable :: lmask

      allocate(mu(n), rh(NDIM, n), vb(NDIM, n), lmask(n), iflag(n))
      mu(:) = nbody_system%cb%Gmass
      lmask(:) = .true.
      iflag(:) = 0
      do i = 1, n
         rh(:, i) = body%rh(:, list(i))
         vb(:, i) = body%vb(:, list(i))
      end do
      call swiftest_drift_all(mu, rh, vb, n, param, dt, lmask, iflag)
      do i = 1, n
         body%rh(:, list(i)) = rh(:, i)
         body%vb(:, list(i)) = vb(:, i)
      end do
      if (any(iflag(:) /= 0)) then
         allocate(iflag_all(body%nbody))
         iflag_all(:) = 0
         iflag_all(list(1:n)) = iflag(:)
         call swiftest_drift_discard_errors(body, nbody_system, iflag_all)
      end if

      return
   end subroutine symba_drift_list

end submodule s_symba_drift
