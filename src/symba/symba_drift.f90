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
      integer(I4B), parameter :: NSTACK = 64
      integer(I4B) :: i, m, nact
      integer(I8B) :: nmax
      integer(I4B), dimension(NSTACK)         :: plist_s
      integer(I4B), dimension(:), allocatable :: plist_h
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

            nmax = 2_I8B * nbody_system%plpl_encounter%nenc + nbody_system%pltp_encounter%nenc + nbody_system%npl_deep
            if (nmax == 0_I8B) return
            if (min(nmax, int(npl, kind=I8B)) <= int(NSTACK, kind=I8B)) then
               if (allocated(nbody_system%pl_deep)) then
                  call symba_util_pl_at_level_buf(pl, nbody_system%plpl_encounter, nbody_system%pltp_encounter, &
                                                  nbody_system%pl_deep, nbody_system%npl_deep, nbody_system%irec, plist_s, m)
               else
                  call symba_util_pl_at_level_buf(pl, nbody_system%plpl_encounter, nbody_system%pltp_encounter, &
                                                  [0], 0, nbody_system%irec, plist_s, m)
               end if
               nact = 0
               do i = 1, m
                  if (pl%status(plist_s(i)) == INACTIVE) cycle
                  nact = nact + 1
                  plist_s(nact) = plist_s(i)
               end do
               if (nact == 0) return
               call symba_drift_list(pl, nbody_system, param, dt, plist_s, nact)
            else
               call symba_util_pl_at_level(pl, nbody_system%plpl_encounter, nbody_system%pltp_encounter, nbody_system%pl_deep, &
                                           nbody_system%npl_deep, nbody_system%irec, plist_h, m)
               nact = 0
               do i = 1, m
                  if (pl%status(plist_h(i)) == INACTIVE) cycle
                  nact = nact + 1
                  plist_h(nact) = plist_h(i)
               end do
               if (nact == 0) return
               call symba_drift_list(pl, nbody_system, param, dt, plist_h, nact)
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
      integer(I4B), parameter :: NSTACK = 64
      integer(I4B) :: m
      integer(I4B), dimension(NSTACK)         :: jlist_s
      integer(I4B), dimension(:), allocatable :: jlist_h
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

            if (nbody_system%pltp_encounter%nenc == 0_I8B) return
            if (nbody_system%pltp_encounter%nenc <= int(NSTACK, kind=I8B)) then
               call symba_util_tp_at_level_buf(tp, nbody_system%pltp_encounter, nbody_system%irec, .true., jlist_s, m)
               if (m == 0) return
               call symba_drift_list(tp, nbody_system, param, dt, jlist_s, m)
            else
               call symba_util_tp_at_level(tp, nbody_system%pltp_encounter, nbody_system%irec, .true., jlist_h, m)
               if (m == 0) return
               call symba_drift_list(tp, nbody_system, param, dt, jlist_h, m)
            end if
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
      integer(I4B), parameter :: NSTACK = 64
      integer(I4B), dimension(NSTACK)         :: iflag_s
      real(DP),     dimension(NSTACK)         :: mu_s
      real(DP),     dimension(NDIM, NSTACK)   :: rh_s, vb_s
      logical,      dimension(NSTACK)         :: lmask_s
      integer(I4B), dimension(:),   allocatable :: iflag_h
      real(DP),     dimension(:),   allocatable :: mu_h
      real(DP),     dimension(:,:), allocatable :: rh_h, vb_h
      logical,      dimension(:),   allocatable :: lmask_h

      if (n <= NSTACK) then
         call drift_packed(mu_s, rh_s, vb_s, lmask_s, iflag_s)
      else
         allocate(mu_h(n), rh_h(NDIM, n), vb_h(NDIM, n), lmask_h(n), iflag_h(n))
         call drift_packed(mu_h, rh_h, vb_h, lmask_h, iflag_h)
      end if

      return

   contains

      subroutine drift_packed(mu, rh, vb, lmask, iflag)
         implicit none
         real(DP),     dimension(:),   intent(inout) :: mu
         real(DP),     dimension(:,:), intent(inout) :: rh, vb
         logical,      dimension(:),   intent(inout) :: lmask
         integer(I4B), dimension(:),   intent(inout) :: iflag
         integer(I4B), dimension(:),   allocatable   :: iflag_all
         integer(I4B) :: i

         mu(1:n) = nbody_system%cb%Gmass
         lmask(1:n) = .true.
         iflag(1:n) = 0
         do i = 1, n
            rh(1, i) = body%rh(1, list(i)); rh(2, i) = body%rh(2, list(i)); rh(3, i) = body%rh(3, list(i))
            vb(1, i) = body%vb(1, list(i)); vb(2, i) = body%vb(2, list(i)); vb(3, i) = body%vb(3, list(i))
         end do
         call swiftest_drift_all(mu(1:n), rh(:, 1:n), vb(:, 1:n), n, param, dt, lmask(1:n), iflag(1:n))
         do i = 1, n
            body%rh(1, list(i)) = rh(1, i); body%rh(2, list(i)) = rh(2, i); body%rh(3, list(i)) = rh(3, i)
            body%vb(1, list(i)) = vb(1, i); body%vb(2, list(i)) = vb(2, i); body%vb(3, list(i)) = vb(3, i)
         end do
         if (any(iflag(1:n) /= 0)) then
            allocate(iflag_all(body%nbody))
            iflag_all(:) = 0
            iflag_all(list(1:n)) = iflag(1:n)
            call swiftest_drift_discard_errors(body, nbody_system, iflag_all)
         end if
      end subroutine drift_packed

   end subroutine symba_drift_list

end submodule s_symba_drift
