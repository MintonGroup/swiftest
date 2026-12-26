! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(symba) s_symba_fast
   use swiftest
   !$ use omp_tuning, only: omp_tuning_nthreads
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
contains

   module subroutine symba_fast_steps(self, param, nmax, ndone, lnever)
      !! author: David A. Minton
      !!
      !! The small-system fast path of SyMBA (issue #273). A SyMBA step in which no pair of bodies comes within its
      !! encounter radii is a Helio step (symba_step_orbits), so this takes up to nmax of them with the kernel of Helio's
      !! fast path (helio_fast_kernel.inc, see helio_fast_steps), compiled here with the parameter LSYMBA, which checks
      !! each step for encounters as symba_encounter_check_pl does, with a margin, and undoes and leaves to the normal path
      !! any step that may have one, with its recursion, collisions and encounter output. The bodies interact as SyMBA's
      !! do: the semi-interacting bodies do not pull one another, and the bodies of a pair closer than the sum of their
      !! radii do not pull each other. The test particles are taken along as Helio's are, a step in which one may come
      !! within a body's encounter radius (symba_encounter_check_tp) being left to the normal path too.
      !!
      !! After the steps, the state SyMBA resets at the start of each step (symba_step_reset_system) is reset, and the
      !! barycentric positions its discard pass keeps (symba_discard_pl) are set, as the normal path leaves them after a
      !! step without encounters.
      implicit none
      ! Arguments
      class(symba_nbody_system),  target, intent(inout) :: self
         !! SyMBA nbody system object
      class(swiftest_parameters),         intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                       intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                       intent(out)   :: ndone
         !! The number of steps taken
      logical,                            intent(out)   :: lnever
         !! True if this system can never take the fast path

      ndone = 0
      lnever = (param%integrator /= INT_SYMBA) .or. (self%lshape_collisions .or. param%lyarkovsky .or. param%lyarkovsky_schach .or. param%lyorp .or. param%lrigid_rotation &
                .or. param%lradiation .or. param%lextra_force &
                .or. param%ltp_damping .or. param%lcoarray &
                .or. ((param%qmin >= 0.0_DP) .and. param%lqmin_bary) .or. allocated(self%addons))
      if (lnever .or. (nmax < 1)) return

      select case (self%pl%nbody)
      case (1:2)
         call symba_fast_kernel_2(self, param, nmax, ndone)
      case (3:4)
         call symba_fast_kernel_4(self, param, nmax, ndone)
      case (5:8)
         call symba_fast_kernel_8(self, param, nmax, ndone)
      case (9:16)
         call symba_fast_kernel_16(self, param, nmax, ndone)
      end select
      if (ndone == 0) return

      param%lfirstkick = .false.
      self%irec = -1
      call self%reset(param)
      call self%pl%rh2rb(self%cb)

      return
   end subroutine symba_fast_steps


   subroutine symba_fast_kernel_2(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 2 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 2
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .true.
         !! The steps are SyMBA's
      include "../helio/helio_fast_kernel.inc"
   end subroutine symba_fast_kernel_2


   subroutine symba_fast_kernel_4(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 4 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 4
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .true.
         !! The steps are SyMBA's
      include "../helio/helio_fast_kernel.inc"
   end subroutine symba_fast_kernel_4


   subroutine symba_fast_kernel_8(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 8 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 8
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .true.
         !! The steps are SyMBA's
      include "../helio/helio_fast_kernel.inc"
   end subroutine symba_fast_kernel_8


   subroutine symba_fast_kernel_16(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 16 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 16
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .true.
         !! The steps are SyMBA's
      include "../helio/helio_fast_kernel.inc"
   end subroutine symba_fast_kernel_16

end submodule s_symba_fast
