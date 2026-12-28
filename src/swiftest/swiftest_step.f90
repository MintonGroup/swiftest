! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(swiftest) s_swiftest_step
   !! The step of an nbody system. Every integrator supplies its orbital step (step_orbits); this wraps it in what they
   !! all share, so that each of them gets it the same way.
   implicit none

contains

   module subroutine swiftest_step_system(self, param, t, dt, lsync)
      !! author: David A. Minton
      !!
      !! Advance the system by one step. The spin evolution and the tides bracket the orbital step in half steps, and the
      !! add-ons bracket it inside them, the last add-on innermost. The central body's rotation phase at the end of the
      !! step is set before the orbital step, whose closing kicks use it, and is kept after it. The time is then that of
      !! the end of the step, t0 + iloop dt (param%iloop is the number of the step being taken), which the closing tides
      !! and spin half-step see.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),   intent(inout) :: param
         !! Current run configuration parameters
      real(DP),                     intent(in)    :: t
         !! Time at the start of the step
      real(DP),                     intent(in)    :: dt
         !! Step size
      logical, optional,            intent(in)    :: lsync
         !! Whether to finish the spin half-step that closes the step (default). False leaves it pending, to be combined
         !! with the opening half-step of the next one. It is finished anyway when a body is about to be discarded.
      ! Internals
      real(DP)     :: spin_dt
      logical      :: lfinish
      integer(I4B) :: i

      if (param%lrotation) then
         spin_dt = 0.5_DP * dt + self%pending_spin_dt
         self%pending_spin_dt = 0.0_DP
         call swiftest_spin_step_system(self, param, spin_dt)
      end if
      if (param%ltides) call swiftest_tides_step_system(self, param, 0.5_DP * dt, lbeg=.true.)
      if (param%lrigid_rotation .and. (.not. self%lrotation_in_orbits)) then
         call swiftest_figure_kick_system(self, param, 0.5_DP * dt)
         ! The friction of a fluid core of the central body brackets the free rotation of its mantle over the step
         if (self%cb%core_inertia > 0.0_DP) call swiftest_figure_cb_core_friction(self, t, 0.5_DP * dt)
      end if

      ! The rotation phase is measured from the node of the spin axis at the start and at the end of the step; within
      ! the step it is measured from that at the start (see swiftest_drift_cb_phase_twist)
      call self%cb%rotphase_commit()
      call self%cb%rotphase_update(param, t, dt)
      if (allocated(self%addons)) then
         do i = 1, size(self%addons)
            call self%addons(i)%item%before_orbits(self, param, t, dt)
         end do
      end if
      call self%step_orbits(param, t, dt)
      ! The bodies with an attitude rotate freely over the step, between the half-steps of their torques, unless the orbital
      ! step integrates their rotation with the orbits
      if (param%lrigid_rotation .and. (.not. self%lrotation_in_orbits)) call swiftest_spin_rigid_drift(self, dt)
      if (allocated(self%addons)) then
         do i = size(self%addons), 1, -1
            call self%addons(i)%item%after_orbits(self, param, t, dt)
         end do
      end if
      self%cb%rotphase = self%cb%rotphase_end
      self%cb%rotphase_t = self%cb%rotphase_end_t
      self%t = param%tgrid + param%iloop * dt
      ! A central body with an attitude rotates freely to the end of the step, before anything changes its spin there
      call self%cb%drift_attitude(self%t)
      if (param%lrigid_rotation .and. (.not. self%lrotation_in_orbits) .and. (self%cb%core_inertia > 0.0_DP)) &
         call swiftest_figure_cb_core_friction(self, self%t, 0.5_DP * dt)
      ! The thermal states of the Yarkovsky force follow the heating at the end of the step
      if (param%lfacet_radiation) call swiftest_facet_radiation(self, param, self%t)
      if (param%lyarkovsky) call swiftest_yarkovsky_thermal_step(self, param)

      if (param%lrigid_rotation .and. (.not. self%lrotation_in_orbits)) &
         call swiftest_figure_kick_system(self, param, 0.5_DP * dt)
      if (param%ltides) call swiftest_tides_step_system(self, param, 0.5_DP * dt, lbeg=.false.)
      if (param%lrotation) then
         self%pending_spin_dt = 0.5_DP * dt
         lfinish = .true.
         if (present(lsync)) lfinish = lsync
         ! A previous encounter or a failed drift may have left flags that the discard pass will clear or use to remove
         ! a body, which needs its spin up to date
         if ((.not. lfinish) .and. (self%pl%nbody > 0)) lfinish = any(self%pl%ldiscard(1:self%pl%nbody))
         if (lfinish) call swiftest_spin_finish_pending(self, param)
      end if
      ! What is saved and output is measured from the node of the spin axis at the end, so a restart, which measures
      ! from the axis it starts with, takes the same steps
      call self%cb%rotphase_commit()

      return
   end subroutine swiftest_step_system


   module subroutine swiftest_step_fast_none(self, param, nmax, ndone, lnever)
      !! author: David A. Minton
      !!
      !! The default of the small-system fast path: there is none, so no steps are taken and the driver is told not to
      !! ask again. Integrators that have one override this (see whm_fast_steps, rmvs_fast_steps,
      !! helio_fast_steps and symba_fast_steps).
      implicit none
      ! Arguments
      class(swiftest_nbody_system), target, intent(inout) :: self
         !! Swiftest nbody system object
      class(swiftest_parameters),           intent(inout) :: param
         !! Current run configuration parameters
      integer(I8B),                         intent(in)    :: nmax
         !! The most steps to take
      integer(I8B),                         intent(out)   :: ndone
         !! The number of steps taken
      logical,                              intent(out)   :: lnever
         !! True if this system can never take the fast path

      ndone = 0
      lnever = .true.

      return
   end subroutine swiftest_step_fast_none

end submodule s_swiftest_step
