! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(whm) s_whm_fast
   use swiftest
   !$ use omp_tuning, only: omp_tuning_nthreads
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
contains

   module subroutine whm_fast_steps(self, param, nmax, ndone, lnever)
      !! author: David A. Minton
      !!
      !! The small-system fast path (issue #273). Takes up to nmax WHM steps of a system of at most 16 massive bodies
      !! and its test particles in one call, on fixed-size local arrays, one per coordinate component, so that the loops
      !! over the bodies become straight vector code and nothing is allocated or dispatched per step. The arrays have 2,
      !! 4, 8 or 16 lanes, the fewest that hold the bodies: the kernel is written once (whm_fast_kernel.inc, with what
      !! does not depend on the integrator in the swiftest_fast_*.inc files it shares with Helio's) and compiled for
      !! each lane count, so that a system of a few bodies does not pay for the lanes of a larger one. The steps are
      !! those of whm_step_pl, with the same kicks, coordinates, GR terms and Kepler solver (swiftest_drift_kepler_vec),
      !! so the results agree with the normal path to roundoff, and the arrays of the bodies are written back at the
      !! end, so that output, restarts and the normal path carry on from them.
      !!
      !! The test particles take the steps of whm_step_tp after the bodies' (whm_fast_tp.inc), each in its own lane of
      !! arrays as long as there are particles, which are allocated once per call: their kicks see the bodies at either
      !! end of the step, as pl%r_at gives them, with GR and the zonal field, and they take the discard tests of
      !! swiftest_discard_tp, conservatively, as the bodies do. A system whose test particles the normal path would share
      !! out among threads (omp_tuning_nthreads), or that has tides or external perturbers as well, is left to it.
      !!
      !! What swiftest_step_system wraps around the orbital step is taken too, where it reduces to a few vectors: the
      !! central body's zonal field (J2, J4) and the reaction of its spin to the bodies' torque on it, solved in each
      !! kick as swiftest_obl_kick_cb_spin does; the precession of the spins of oblate bodies by the central body's
      !! torque, with the spin half-steps of consecutive steps fused; the tides, in the half-steps that bracket the
      !! orbital step, through the tidal kernel of swiftest_tides_step_system (swiftest_tides_pair); the external
      !! perturbers of a nested simulation (their tidal field, its reflex through the central body's figure, and their
      !! torques on the spins), whose own steps the driver takes between calls; and the central body's rotation phase,
      !! through its own methods.
      !!
      !! Each step is followed by the checks of the discard pass (swiftest_discard_pl): the rmin and rmax distances, and
      !! the pericenter-passage bookkeeping and qmin test of swiftest_util_peri and swiftest_discard_peri_body. The tests
      !! are conservative (a small margin, and no Hill-sphere exemption), and so is a failed Kepler solve: if any could
      !! discard a body, that step is undone and the call returns, and the driver takes it with the normal path and its
      !! full discard pass. A step that is kept advances the pericenter-passage flags exactly as the discard pass would.
      !!
      !! Systems this path does not cover return at once with ndone = 0: lnever is set if they never can (a physics
      !! option the path does not implement), and left unset if only the present state is the reason (too many bodies,
      !! many test particles, spherical harmonics). What the path computes does not depend on where a call starts or ends:
      !! the state it carries from step to step is the one it writes back and reads again, so the steps of a run are the
      !! same whatever its output cadence or the frame it was restarted from.
      implicit none
      ! Arguments
      class(whm_nbody_system),    target, intent(inout) :: self
         !! WHM nbody system object
      class(swiftest_parameters),         intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                       intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                       intent(out)   :: ndone
         !! The number of steps taken
      logical,                            intent(out)   :: lnever
         !! True if this system can never take the fast path
      ! Internals
      logical,      dimension(0) :: tplperi
      integer(I4B), dimension(0) :: tpplperP
         !! RMVS's pericenter limits of the test particles, which WHM does not have

      ndone = 0
      ! WHM itself: RMVS, built on it, has its own (rmvs_fast_steps), with its encounter check and unfused spin half-steps
      lnever = (param%integrator /= INT_WHM) .or. (self%lshape_collisions .or. param%lyarkovsky .or. param%lyarkovsky_schach .or. param%lyorp .or. param%lrigid_rotation &
                .or. param%lradiation .or. param%lextra_force &
                .or. param%ltp_damping .or. param%lcoarray &
                .or. ((param%qmin >= 0.0_DP) .and. param%lqmin_bary) .or. allocated(self%addons))
      if (lnever .or. (nmax < 1)) return

      select case (self%pl%nbody)
      case (1:2)
         call whm_fast_kernel_2(self, param, nmax, ndone, tplperi, tpplperP)
      case (3:4)
         call whm_fast_kernel_4(self, param, nmax, ndone, tplperi, tpplperP)
      case (5:8)
         call whm_fast_kernel_8(self, param, nmax, ndone, tplperi, tpplperP)
      case (9:16)
         call whm_fast_kernel_16(self, param, nmax, ndone, tplperi, tpplperP)
      end select

      return
   end subroutine whm_fast_steps


   subroutine whm_fast_kernel_2(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 2 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 2
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .false.
         !! WHM itself, not RMVS
      real(DP),     parameter :: RENCSCALE = 0.0_DP
         !! RMVS's encounter radius, which WHM does not use
      include "whm_fast_kernel.inc"
   end subroutine whm_fast_kernel_2


   subroutine whm_fast_kernel_4(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 4 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 4
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .false.
         !! WHM itself, not RMVS
      real(DP),     parameter :: RENCSCALE = 0.0_DP
         !! RMVS's encounter radius, which WHM does not use
      include "whm_fast_kernel.inc"
   end subroutine whm_fast_kernel_4


   subroutine whm_fast_kernel_8(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 8 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 8
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .false.
         !! WHM itself, not RMVS
      real(DP),     parameter :: RENCSCALE = 0.0_DP
         !! RMVS's encounter radius, which WHM does not use
      include "whm_fast_kernel.inc"
   end subroutine whm_fast_kernel_8


   subroutine whm_fast_kernel_16(self, param, nmax, ndone, tplperi, tpplperP)
      !! author: David A. Minton
      !!
      !! The fast path for at most 16 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 16
         !! Lane count: the most bodies this kernel takes
      logical,      parameter :: LRMVS = .false.
         !! WHM itself, not RMVS
      real(DP),     parameter :: RENCSCALE = 0.0_DP
         !! RMVS's encounter radius, which WHM does not use
      include "whm_fast_kernel.inc"
   end subroutine whm_fast_kernel_16

end submodule s_whm_fast
