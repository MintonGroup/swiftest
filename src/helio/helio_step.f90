! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(helio) s_helio_step
   use swiftest
contains

   module subroutine helio_step_pl(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step massive bodies ahead Democratic Heliocentric method
      !!
      !! Adapted from David E. Kaufmann's Swifter helio_step_pl.f90
      !! Adapted from Hal Levison's Swift routine helio_step_pl.f
      implicit none
      ! Arguments
      class(helio_pl),              intent(inout) :: self
         !! Helio massive body particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current simulation time
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      ! Internals
      class(helio_cb), pointer :: cb

      call helio_parts(nbody_system, cb=cb)

      if (self%nbody == 0) then
         cb%ptbeg = 0.0_DP
         cb%ptend = 0.0_DP
         cb%aobl = 0.0_DP
         cb%aoblbeg = 0.0_DP
         cb%aoblend = 0.0_DP
         return
      end if

      call helio_step_pl_begin(self, nbody_system, param, t, dt)
      ! The barycentric velocities are carried from here on (nothing in the step reads the flag)
      self%lfirst = .false.
      call helio_step_pl_end(self, nbody_system, param, t, dt)

      return
   end subroutine helio_step_pl


   module subroutine helio_step_tp(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! Step active test particles ahead using Democratic Heliocentric method
      !!
      !! Adapted from David E. Kaufmann's Swifter routine helio_step_tp.f90
      !! Adapted from Hal Levison's Swift routine helio_step_tp.f
      implicit none
      ! Arguments
      class(helio_tp),              intent(inout) :: self
         !! Helio test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Current simulation time
      real(DP),                     intent(in)    :: dt
         !! Stepsize

      if (self%nbody == 0) return

      call helio_step_tp_begin(self, nbody_system, param, t, dt)
      ! The barycentric velocities are carried from here on (nothing in the step reads the flag)
      self%lfirst = .false.
      call helio_step_tp_end(self, nbody_system, param, t, dt)

      return
   end subroutine helio_step_tp


   module subroutine helio_step_pl_begin(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The first half of the step of the massive bodies, up to and including the Kepler drift: the linear drift and kick of
      !! the first half step, then the drift. SyMBA runs its recursion between the two halves (see symba_step_interp_system).
      !! The caller clears lfirst after this, once the barycentric velocities are set.
      implicit none
      ! Arguments
      class(helio_pl),              intent(inout) :: self
         !! Helio massive body particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time at the start of the step
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      ! Internals
      real(DP) :: dth   !! Half step size
      class(helio_cb), pointer :: cb

      call helio_parts(nbody_system, cb=cb)
      associate(pl => self)
         dth = 0.5_DP * dt
         ! The barycentric velocities are taken from the heliocentric ones at the start of every step, as a restart takes
         ! them, so that a run gives the same steps whatever its output cadence and from whatever frame it restarts
         call pl%vh2vb(cb)
         ! The forces that depend on the velocities take half a step on their own at each end (see
         ! swiftest_radiation_velocity_step_pl)
         if (param%lradiation .or. param%lyarkovsky) &
            call swiftest_radiation_velocity_step_pl(pl, nbody_system, param, t, dth, lbary=.true.)
         call pl%lindrift(cb, dth, lbeg=.true.)
         call pl%kick(nbody_system, param, t, dth, lbeg=.true.)
         if (param%lgr) call pl%gr_pos_kick(nbody_system, param, dth)
         call pl%drift(nbody_system, param, dt)
      end associate

      return
   end subroutine helio_step_pl_begin


   module subroutine helio_step_pl_end(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The second half of the step of the massive bodies, after the Kepler drift: the kick and linear drift of the last
      !! half step, then the heliocentric velocities (see helio_step_pl_begin).
      implicit none
      ! Arguments
      class(helio_pl),              intent(inout) :: self
         !! Helio massive body particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time at the start of the step
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      ! Internals
      real(DP) :: dth   !! Half step size
      class(helio_cb), pointer :: cb

      call helio_parts(nbody_system, cb=cb)
      associate(pl => self)
         dth = 0.5_DP * dt
         if (param%lgr) call pl%gr_pos_kick(nbody_system, param, dth)
         call pl%kick(nbody_system, param, t + dt, dth, lbeg=.false.)
         call pl%lindrift(cb, dth, lbeg=.false.)
         if (param%lradiation .or. param%lyarkovsky) &
            call swiftest_radiation_velocity_step_pl(pl, nbody_system, param, t + dt, dth, lbary=.true.)
         call pl%vb2vh(cb)
      end associate

      return
   end subroutine helio_step_pl_end


   module subroutine helio_step_tp_begin(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The first half of the step of the test particles, up to and including the Kepler drift (see helio_step_pl_begin).
      !! The caller clears lfirst after this, once the barycentric velocities are set.
      implicit none
      ! Arguments
      class(helio_tp),              intent(inout) :: self
         !! Helio test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time at the start of the step
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      ! Internals
      real(DP) :: dth   !! Half step size
      class(helio_cb), pointer :: cb

      call helio_parts(nbody_system, cb=cb)
      associate(tp => self)
         dth = 0.5_DP * dt
         ! As the massive bodies' (helio_step_pl_begin)
         call tp%vh2vb(vbcb = -cb%ptbeg)
         if (param%lradiation .or. param%lyarkovsky .or. param%ltp_migration .or. &
             param%ltp_damping) &
            call swiftest_radiation_velocity_step_tp(tp, nbody_system, param, t, dth, lbary=.true., &
                                                     vbcb=-cb%ptbeg)
         call tp%lindrift(cb, dth, lbeg=.true.)
         call tp%kick(nbody_system, param, t, dth, lbeg=.true.)
         if (param%lgr) call tp%gr_pos_kick(nbody_system, param, dth)
         call tp%drift(nbody_system, param, dt)
      end associate

      return
   end subroutine helio_step_tp_begin


   module subroutine helio_step_tp_end(self, nbody_system, param, t, dt)
      !! author: David A. Minton
      !!
      !! The second half of the step of the test particles, after the Kepler drift (see helio_step_pl_end).
      implicit none
      ! Arguments
      class(helio_tp),              intent(inout) :: self
         !! Helio test particle data structure
      class(swiftest_nbody_system), target, intent(inout) :: nbody_system
         !! Swiftest nbody system
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time at the start of the step
      real(DP),                     intent(in)    :: dt
         !! Stepsize
      ! Internals
      real(DP) :: dth   !! Half step size
      class(helio_cb), pointer :: cb

      call helio_parts(nbody_system, cb=cb)
      associate(tp => self)
         dth = 0.5_DP * dt
         if (param%lgr) call tp%gr_pos_kick(nbody_system, param, dth)
         call tp%kick(nbody_system, param, t + dt, dth, lbeg=.false.)
         call tp%lindrift(cb, dth, lbeg=.false.)
         if (param%lradiation .or. param%lyarkovsky .or. param%ltp_migration .or. &
             param%ltp_damping) &
            call swiftest_radiation_velocity_step_tp(tp, nbody_system, param, t + dt, dth, lbary=.true., &
                                                     vbcb=-cb%ptend)
         call tp%vb2vh(vbcb = -cb%ptend)
      end associate

      return
   end subroutine helio_step_tp_end

end submodule s_helio_step
