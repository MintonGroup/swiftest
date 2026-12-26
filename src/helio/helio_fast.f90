! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(helio) s_helio_fast
   use swiftest
   !$ use omp_tuning, only: omp_tuning_nthreads
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
contains

   module subroutine helio_fast_steps(self, param, nmax, ndone, lnever)
      !! author: David A. Minton
      !!
      !! The small-system fast path of Helio (issue #273): the fast path of WHM (see whm_fast_steps) for the democratic
      !! heliocentric method. Takes up to nmax Helio steps of a system of at most 16 massive bodies and its test particles
      !! in one call, on fixed-size local arrays of 2, 4, 8 or 16 lanes, the kernel being written once
      !! (helio_fast_kernel.inc) and compiled for each lane count. The steps are those of helio_step_pl: the linear
      !! drift of the central body's momentum, the kicks to the barycentric velocities, the GR position kicks and the
      !! Kepler drift about the central body (swiftest_drift_kepler_vec), then those of helio_step_tp for the test
      !! particles, each in its own lane, with the bodies where their kicks had them, so the results agree with the normal
      !! path to roundoff, and the arrays of the bodies are written back at the end, so that output, restarts and the normal path
      !! carry on from them.
      !!
      !! What swiftest_step_system wraps around the orbital step is taken as the WHM fast path takes it, through the same
      !! code (the swiftest_fast_*.inc files): the central body's zonal field and its spin's reaction to the bodies'
      !! torque, here without the reflex of the field in the kicks; the precession of the spins; the tides, after which
      !! the barycentric velocities are taken anew from the heliocentric ones (helio_util_mark_state_changed_system);
      !! the external perturbers, with the bodies' mass-weighted mean of their acceleration taken from each kick; the
      !! central body's rotation phase; and the conservative discard tests, a step that might discard a body being undone
      !! and left to the normal path.
      !!
      !! Systems this path does not cover return at once with ndone = 0, lnever being set if they never can (see
      !! whm_fast_steps).
      implicit none
      ! Arguments
      class(helio_nbody_system),  target, intent(inout) :: self
         !! Helio nbody system object
      class(swiftest_parameters),         intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                       intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                       intent(out)   :: ndone
         !! The number of steps taken
      logical,                            intent(out)   :: lnever
         !! True if this system can never take the fast path

      ndone = 0
      ! Helio itself: the integrators built on it (SyMBA) take their own steps
      lnever = (param%integrator /= INT_HELIO) .or. (self%lshape_collisions .or. param%lyarkovsky .or. param%lyarkovsky_schach .or. param%lyorp .or. param%lrigid_rotation &
                .or. param%lradiation .or. param%lextra_force &
                .or. param%ltp_damping .or. param%lcoarray &
                .or. ((param%qmin >= 0.0_DP) .and. param%lqmin_bary) .or. allocated(self%addons))
      if (lnever .or. (nmax < 1)) return

      select case (self%pl%nbody)
      case (1:2)
         call helio_fast_kernel_2(self, param, nmax, ndone)
      case (3:4)
         call helio_fast_kernel_4(self, param, nmax, ndone)
      case (5:8)
         call helio_fast_kernel_8(self, param, nmax, ndone)
      case (9:16)
         call helio_fast_kernel_16(self, param, nmax, ndone)
      end select

      return
   end subroutine helio_fast_steps


   subroutine helio_fast_kernel_2(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 2 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 2
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .false.
         !! The steps are Helio's
      include "helio_fast_kernel.inc"
   end subroutine helio_fast_kernel_2


   subroutine helio_fast_kernel_4(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 4 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 4
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .false.
         !! The steps are Helio's
      include "helio_fast_kernel.inc"
   end subroutine helio_fast_kernel_4


   subroutine helio_fast_kernel_8(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 8 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 8
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .false.
         !! The steps are Helio's
      include "helio_fast_kernel.inc"
   end subroutine helio_fast_kernel_8


   subroutine helio_fast_kernel_16(self, param, nmax, ndone)
      !! author: David A. Minton
      !!
      !! The fast path for at most 16 massive bodies
      implicit none
      integer(I4B), parameter :: NL = 16
         !! Lane count: the most bodies this kernel takes
      logical, parameter :: LSYMBA = .false.
         !! The steps are Helio's
      include "helio_fast_kernel.inc"
   end subroutine helio_fast_kernel_16

end submodule s_helio_fast
