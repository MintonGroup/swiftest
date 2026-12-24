! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module helio
   !! author: The Purdue Swiftest Team - David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
   !!
   !! Definition of classes and methods specific to the Democratic Heliocentric Method
   !! Adapted from David E. Kaufmann's Swifter routine: module_helio.f90
   use swiftest
   use whm
   implicit none
   public


   type, extends(whm_nbody_system) :: helio_nbody_system
   contains
      procedure :: initialize => helio_util_setup_initialize_system
         !! Performs Helio-specific initilization steps, including converting to DH coordinates
      procedure :: mark_state_changed => helio_util_mark_state_changed_system
         !! Recomputes the barycentric velocities from the changed heliocentric ones
      procedure :: fast_steps => helio_fast_steps
         !! Take many steps of a system of a few massive bodies at once (the small-system fast path)
   end type helio_nbody_system


   !> Helio central body particle class
   type, extends(swiftest_cb) :: helio_cb
      real(DP), dimension(NDIM)  :: ptbeg = 0.0_DP
         !! negative barycentric velocity of the central body at the beginning of time step
      real(DP), dimension(NDIM)  :: ptend = 0.0_DP
         !! negative barycentric velocity of the central body at the end of time step
      real(DP), dimension(NDIM)  :: vbbeg = 0.0_DP
         !! barycentric velocity of the central body at the start of the step, before kicks
   contains
      procedure :: dealloc => helio_util_dealloc_cb
         !! Deallocates all allocatables and resets all values to defaults
   end type helio_cb


   !> Helio massive body particle class
   type, extends(swiftest_pl) :: helio_pl
   contains
      procedure :: drift       => helio_drift_pl
         !! Method for Kepler drift in Democratic Heliocentric coordinates
      procedure :: lindrift    => helio_drift_linear_pl
         !! Method for linear drift of massive bodies due to barycentric momentum of Sun
      procedure :: accel_gr    => helio_gr_kick_getacch_pl
         !! Acceleration term arising from the post-Newtonian correction
      procedure :: gr_pos_kick => helio_gr_p4_pl
         !! Position kick due to p**4 term in the post-Newtonian correction
      procedure :: accel       => helio_kick_getacch_pl
         !! Compute heliocentric accelerations of massive bodies
      procedure :: kick        => helio_kick_vb_pl
         !! Kicks the barycentric velocities
      procedure :: step        => helio_step_pl
         !! Steps the body forward one stepsize
   end type helio_pl


   !> Helio test particle class
   type, extends(swiftest_tp) :: helio_tp
   contains
      procedure :: lindrift    => helio_drift_linear_tp
         !! Method for linear drift of massive bodies due to barycentric momentum of Sun
      procedure :: drift       => helio_drift_tp
         !! Method for Kepler drift in Democratic Heliocentric coordinates
      procedure :: accel_gr    => helio_gr_kick_getacch_tp
         !! Acceleration term arising from the post-Newtonian correction
      procedure :: gr_pos_kick => helio_gr_p4_tp
         !! Position kick due to p**4 term in the post-Newtonian correction
      procedure :: accel       => helio_kick_getacch_tp
         !! Compute heliocentric accelerations of massive bodies
      procedure :: kick        => helio_kick_vb_tp
         !! Kicks the barycentric velocities
      procedure :: step        => helio_step_tp
         !! Steps the body forward one stepsize
   end type helio_tp

   interface
      module subroutine helio_parts(nbody_system, sys, cb, pl, tp)
         implicit none
         class(base_nbody_system), target, intent(inout) :: nbody_system
            !! The system, of any type
         class(helio_nbody_system), pointer, optional, intent(out) :: sys
            !! The system, as its own type
         class(helio_cb),           pointer, optional, intent(out) :: cb
            !! The central body
         class(helio_pl),           pointer, optional, intent(out) :: pl
            !! The massive bodies
         class(helio_tp),           pointer, optional, intent(out) :: tp
            !! The test particles
      end subroutine helio_parts
   end interface

   interface
      module subroutine helio_drift_body(self, nbody_system, param, dt)
         implicit none
         class(swiftest_body),         intent(inout) :: self
            !! Swiftest massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_drift_body

      module subroutine helio_drift_pl(self, nbody_system, param, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_drift_pl

      module subroutine helio_drift_tp(self, nbody_system, param, dt)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Helio massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_drift_tp

      module subroutine helio_drift_linear_pl(self, cb, dt, lbeg)
         implicit none
         class(helio_pl),               intent(inout) :: self
            !! Helio massive body object
         class(helio_cb),               intent(inout) :: cb
            !! Helio central body
         real(DP),                      intent(in)    :: dt
            !! Stepsize
         logical,                       intent(in)    :: lbeg
            !! Argument that determines whether or not this is the beginning or end of the step
      end subroutine helio_drift_linear_pl

      module subroutine helio_drift_linear_tp(self, cb, dt, lbeg)
         implicit none
         class(helio_tp),               intent(inout) :: self
            !! Helio test particle object
         class(helio_cb),               intent(in)    :: cb
            !! Helio central body
         real(DP),                      intent(in)    :: dt
            !! Stepsize
         logical,                       intent(in)    :: lbeg
            !! Argument that determines whether or not this is the beginning or end of the step
      end subroutine helio_drift_linear_tp

      pure module subroutine helio_gr_kick_getacch_pl(self, param)
         implicit none
         class(helio_pl),            intent(inout) :: self
            !! Helio massive body particle data structure
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine helio_gr_kick_getacch_pl

      pure module subroutine helio_gr_kick_getacch_tp(self, param)
         implicit none
         class(helio_tp),            intent(inout) :: self
            !! Helio massive body particle data structure
         class(swiftest_parameters), intent(in)    :: param
            !! Current run configuration parameters
      end subroutine helio_gr_kick_getacch_tp

      pure module subroutine helio_gr_p4_pl(self, nbody_system, param, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Swiftest particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine helio_gr_p4_pl

      pure module subroutine helio_gr_p4_tp(self, nbody_system, param, dt)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Swiftest particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(in)    :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine helio_gr_p4_tp

      module subroutine helio_kick_getacch_pl(self, nbody_system, param, t)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current simulation time
      end subroutine helio_kick_getacch_pl

      module subroutine helio_kick_getacch_tp(self, nbody_system, param, t)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Helio test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
      end subroutine helio_kick_getacch_tp

      module subroutine helio_kick_vb_pl(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         real(DP),                     intent(in)    :: dt
            !! Stepsize
         logical,                      intent(in)    :: lbeg
            !! Logical flag indicating whether this is the beginning of the half step or not.
      end subroutine helio_kick_vb_pl

      module subroutine helio_kick_vb_tp(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Helio test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current time
         real(DP),                     intent(in)    :: dt
            !! Stepsize
         logical,                      intent(in)    :: lbeg
            !! Logical flag indicating whether this is the beginning of the half step or not.
      end subroutine helio_kick_vb_tp

      module subroutine helio_util_dealloc_cb(self)
         !! Deallocates all allocatables of the Helio central body object and resets values to defaults.
         implicit none
         class(helio_cb), intent(inout) :: self
            !! Helio central body object
      end subroutine helio_util_dealloc_cb

      module subroutine helio_util_mark_state_changed_system(self, param, lpositions)
         !! Rebuilds the barycentric velocities after the heliocentric state changes outside a step.
         implicit none
         class(helio_nbody_system), target, intent(inout) :: self
            !! Helio nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         logical, intent(in) :: lpositions
            !! True if the positions changed as well as the velocities
      end subroutine helio_util_mark_state_changed_system

      module subroutine helio_fast_steps(self, param, nmax, ndone, lnever)
         implicit none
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
      end subroutine helio_fast_steps

      module subroutine helio_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(helio_nbody_system),               target, intent(inout) :: self
            !! Helio nbody system object
         class(swiftest_storage),    allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),              intent(inout) :: param
            !! Current run configuration parameters
      end subroutine helio_util_setup_initialize_system

      module subroutine helio_step_pl(self, nbody_system, param, t, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current simulation time
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_pl

      module subroutine helio_step_tp(self, nbody_system, param, t, dt)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Helio test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Current simulation time
         real(DP),                     intent(in)    :: dt
            !! Stepsizee
      end subroutine helio_step_tp

      module subroutine helio_step_pl_begin(self, nbody_system, param, t, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_pl_begin

      module subroutine helio_step_pl_begin_kick(self, nbody_system, param, t, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_pl_begin_kick

      module subroutine helio_step_pl_begin_drift(self, nbody_system, param, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_pl_begin_drift

      module subroutine helio_step_pl_end(self, nbody_system, param, t, dt)
         implicit none
         class(helio_pl),              intent(inout) :: self
            !! Helio massive body particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_pl_end

      module subroutine helio_step_tp_begin(self, nbody_system, param, t, dt)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Helio test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_tp_begin

      module subroutine helio_step_tp_end(self, nbody_system, param, t, dt)
         implicit none
         class(helio_tp),              intent(inout) :: self
            !! Helio test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time at the start of the step
         real(DP),                     intent(in)    :: dt
            !! Stepsize
      end subroutine helio_step_tp_end
   end interface

#ifdef COARRAY
   interface coclone
      module procedure helio_coarray_coclone_tp
   end interface

   interface cocollect
      module procedure helio_coarray_cocollect_tp
   end interface

contains

   subroutine helio_coarray_coclone_tp(tp)
      !! author: David A. Minton
      !!
      !! Broadcasts the image 1 helio_tp object to all other images
      implicit none
      type(helio_tp), intent(inout) :: tp !! Helio test particle object

      call co_broadcast(tp%lfirst, 1)
      call co_broadcast(tp%nbody, 1)
      call coclone(tp%id)
      call coclone(tp%info)
      call coclone(tp%lmask)
      call coclone(tp%status)
      call coclone(tp%ldiscard)
      call coclone(tp%lcollision)
      call coclone(tp%lencounter)
      call coclone(tp%mu)
      call coclone(tp%rh)
      call coclone(tp%vh)
      call coclone(tp%rb)
      call coclone(tp%vb)
      call coclone(tp%ah)
      call coclone(tp%aobl)
      call coclone(tp%agr)
      call coclone(tp%ir3h)
      call coclone(tp%isperi)
      call coclone(tp%peri)
      call coclone(tp%atp)
      call coclone(tp%a)
      call coclone(tp%e)
      call coclone(tp%inc)
      call coclone(tp%capom)
      call coclone(tp%omega)
      call coclone(tp%capm)
      call coclone(tp%radius)
      call coclone(tp%density)
      call coclone(tp%albedo)
      call coclone(tp%emissivity)
      call coclone(tp%rot_k)
      call coclone(tp%gamma)
      call coclone(tp%heat_capacity)
      call coclone(tp%rot)
      call coclone(tp%thermal)
      call coclone(tp%tau_a)
      call coclone(tp%nplenc)
      return
   end subroutine helio_coarray_coclone_tp

   subroutine helio_coarray_cocollect_tp(tp)
      !! author: David A. Minton
      !!
      !! Collects all helio_tp array components from all images into image 1
      implicit none
      type(helio_tp), intent(inout) :: tp !! Helio test particle object

      call co_sum(tp%npltp, 1)
      call cocollect(tp%nplenc)
      call co_sum(tp%nbody, 1)
      call cocollect(tp%id)
      call cocollect(tp%info)
      call cocollect(tp%lmask)
      call cocollect(tp%status)
      call cocollect(tp%ldiscard)
      call cocollect(tp%lcollision)
      call cocollect(tp%lencounter)
      call cocollect(tp%mu)
      call cocollect(tp%rh)
      call cocollect(tp%vh)
      call cocollect(tp%rb)
      call cocollect(tp%vb)
      call cocollect(tp%ah)
      call cocollect(tp%aobl)
      call cocollect(tp%agr)
      call cocollect(tp%ir3h)
      call cocollect(tp%isperi)
      call cocollect(tp%peri)
      call cocollect(tp%atp)
      call cocollect(tp%a)
      call cocollect(tp%e)
      call cocollect(tp%inc)
      call cocollect(tp%capom)
      call cocollect(tp%omega)
      call cocollect(tp%capm)
      call cocollect(tp%radius)
      call cocollect(tp%density)
      call cocollect(tp%albedo)
      call cocollect(tp%emissivity)
      call cocollect(tp%rot_k)
      call cocollect(tp%gamma)
      call cocollect(tp%heat_capacity)
      call cocollect(tp%rot)
      call cocollect(tp%thermal)
      call cocollect(tp%tau_a)
      return
   end subroutine helio_coarray_cocollect_tp
#endif

end module helio
