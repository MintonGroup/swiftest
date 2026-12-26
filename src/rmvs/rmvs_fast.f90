! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(rmvs) s_rmvs_fast
   use swiftest
   !$ use omp_tuning, only: omp_tuning_nthreads
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
contains

   module subroutine rmvs_fast_steps(self, param, nmax, ndone, lnever)
      !! author: David A. Minton
      !!
      !! The small-system fast path of RMVS (issue #273; see whm_fast_steps). A step of RMVS in which no test particle
      !! comes within the encounter radius of a massive body (RHSCALE Hill radii) is a step of WHM (rmvs_step_orbits), so
      !! the fast path of WHM takes it (whm_fast_kernel.inc, compiled here with LRMVS set), after the encounter check of
      !! rmvs_encounter_check_tp, made conservative by the margin of the discard tests. A step that may have an
      !! encounter is undone and left to the normal path, with its substeps about the planets. RMVS takes the spin
      !! half-steps of each step whole, so the fast path takes them so too. The test particles are also tested for their
      !! pericenter distance about the body they last passed closest to in an encounter (rmvs_discard_tp).
      implicit none
      ! Arguments
      class(rmvs_nbody_system),   target, intent(inout) :: self
         !! RMVS nbody system object
      class(swiftest_parameters),         intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                       intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                       intent(out)   :: ndone
         !! The number of steps taken
      logical,                            intent(out)   :: lnever
         !! True if this system can never take the fast path
      ! Internals
      logical,      dimension(0) :: lperi0
      integer(I4B), dimension(0) :: plperP0
      integer(I4B) :: npl, ntp

      ndone = 0
      lnever = (param%integrator /= INT_RMVS) .or. (self%lshape_collisions .or. param%lyarkovsky .or. param%lyarkovsky_schach .or. param%lyorp .or. param%lrigid_rotation &
                .or. param%lradiation .or. param%lextra_force &
                .or. param%ltp_damping .or. param%lcoarray &
                .or. ((param%qmin >= 0.0_DP) .and. param%lqmin_bary) .or. allocated(self%addons))
      if (lnever .or. (nmax < 1)) return

      npl = self%pl%nbody
      ntp = 0
      if (allocated(self%tp)) ntp = self%tp%nbody
      select type(tp => self%tp)
      class is (rmvs_tp)
         if ((ntp > 0) .and. allocated(tp%lperi) .and. allocated(tp%plperP) .and. allocated(self%pl%radius)) then
            call dispatch_kernel(tp%lperi, tp%plperP)
         else
            call dispatch_kernel(lperi0, plperP0)
         end if
      class default
         call dispatch_kernel(lperi0, plperP0)
      end select
      if ((ndone == 0) .or. (ntp == 0)) return

      ! What the encounter check of the last step left (rmvs_step_orbits): the encounter radii, and no encounters
      select type(pl => self%pl)
      class is (rmvs_pl)
         if (allocated(pl%renc)) call pl%set_renc(RHSCALE)
         if (allocated(pl%nenc)) pl%nenc(1:npl) = 0
      end select
      select type(tp => self%tp)
      class is (rmvs_tp)
         if (allocated(tp%plencP)) tp%plencP(1:ntp) = 0
      end select

      return

   contains

      subroutine dispatch_kernel(lperi_arr, plperP_arr)
         implicit none
         logical,      dimension(:), intent(in) :: lperi_arr
         integer(I4B), dimension(:), intent(in) :: plperP_arr

         select case (npl)
         case (1:2)
            call rmvs_fast_kernel_2(self, param, nmax, ndone, lperi_arr, plperP_arr)
         case (3:4)
            call rmvs_fast_kernel_4(self, param, nmax, ndone, lperi_arr, plperP_arr)
         case (5:8)
            call rmvs_fast_kernel_8(self, param, nmax, ndone, lperi_arr, plperP_arr)
         case (9:16)
            call rmvs_fast_kernel_16(self, param, nmax, ndone, lperi_arr, plperP_arr)
         end select
      end subroutine dispatch_kernel

   end subroutine rmvs_fast_steps


   subroutine rmvs_fast_kernel_2(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 2 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 2
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .true.
         !! RMVS: the encounter check, and the spin half-steps taken whole
      real(DP),     parameter :: RENCSCALE = RHSCALE
         !! The encounter radius, in Hill radii
      include "../whm/whm_fast_kernel.inc"
   end subroutine rmvs_fast_kernel_2


   subroutine rmvs_fast_kernel_4(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 4 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 4
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .true.
         !! RMVS: the encounter check, and the spin half-steps taken whole
      real(DP),     parameter :: RENCSCALE = RHSCALE
         !! The encounter radius, in Hill radii
      include "../whm/whm_fast_kernel.inc"
   end subroutine rmvs_fast_kernel_4


   subroutine rmvs_fast_kernel_8(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 8 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 8
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .true.
         !! RMVS: the encounter check, and the spin half-steps taken whole
      real(DP),     parameter :: RENCSCALE = RHSCALE
         !! The encounter radius, in Hill radii
      include "../whm/whm_fast_kernel.inc"
   end subroutine rmvs_fast_kernel_8


   subroutine rmvs_fast_kernel_16(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 16 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 16
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .true.
         !! RMVS: the encounter check, and the spin half-steps taken whole
      real(DP),     parameter :: RENCSCALE = RHSCALE
         !! The encounter radius, in Hill radii
      include "../whm/whm_fast_kernel.inc"
   end subroutine rmvs_fast_kernel_16

end submodule s_rmvs_fast
