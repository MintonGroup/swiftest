! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(ias15) s_ias15_util
   use fraggle
   implicit none
contains

   module subroutine ias15_util_setup_initialize_system(self, system_history, param)
      !! author: David A. Minton
      !!
      !! Initializes an IAS15 system: sorts the massive bodies, sets up the interaction lists, the discard lists, the
      !! collision lists and the collision model, and sets the gravitational parameters used for orbital elements. The
      !! velocities are the bodies' true velocities, also with general relativity: IAS15 does not use the pseudovelocities
      !! of the integrators built on a Kepler drift.
      implicit none
      ! Arguments
      class(ias15_nbody_system),              target, intent(inout) :: self
         !! IAS15 nbody system object
      class(swiftest_storage),    allocatable, intent(inout) :: system_history
         !! Stores the system history between output dumps
      class(swiftest_parameters),             intent(inout) :: param
         !! Current run configuration parameters
      ! Internals
      integer(I4B) :: prev_maxid_collision

      call swiftest_util_setup_initialize_system(self, system_history, param)
      call swiftest_util_sort_pl_canonical(self%pl)
      call self%pl%flatten(param)
      call self%pl_discards%setup(0, param)
      call self%tp_discards%setup(0, param)
      call self%pl_adds%setup(0, param)
      call self%pltp_encounter%setup(0_I8B)
      call self%plpl_encounter%setup(0_I8B)
      call self%plpl_collision%setup(0_I8B)
      call self%pltp_collision%setup(0_I8B)

      ! The collision model, which keeps the number of the last collision of a restarted run
      prev_maxid_collision = 0
      if (allocated(self%collider)) then
         prev_maxid_collision = self%collider%maxid_collision
         deallocate(self%collider)
      end if
      select case(param%collision_model)
      case("BOUNCE")
         allocate(collision_bounce :: self%collider)
      case("FRAGGLE")
         allocate(collision_fraggle :: self%collider)
      case default
         allocate(collision_basic :: self%collider)
      end select
      call self%collider%setup(self, param)
      self%collider%maxid_collision = prev_maxid_collision

      call self%pl%set_mu(self%cb)
      call self%tp%set_mu(self%cb)
      ! The step integrates the external perturbers' torque on the central body's spin with the orbits, unless the
      ! central body has an attitude, whose spin takes its torques in kicks (see ias15_step_orbits)
      self%lext_pert_spin_in_orbits = .not. (param%lrigid_rotation .and. self%cb%is_rigid())
      call self%reset()

      return
   end subroutine ias15_util_setup_initialize_system


   module subroutine ias15_util_frame_taken_system(self)
      !! author: David A. Minton
      !!
      !! Discards the integrator state carried between steps (the sub-step length, the prediction of the next sub-step and
      !! the round-off kept by compensated summation) as each output frame is taken. A run restarted from the frame starts
      !! without that state, so the run that goes on starts without it too, and the two stay the same bit for bit. It is
      !! done at every frame, not when the frames are written to file, so the run does not depend on when that is.
      implicit none
      ! Arguments
      class(ias15_nbody_system), intent(inout) :: self
         !! IAS15 nbody system object

      call self%reset()

      return
   end subroutine ias15_util_frame_taken_system


   module subroutine ias15_util_reset_system(self)
      !! author: David A. Minton
      !!
      !! Discards the integrator state carried between steps, so the next step starts afresh with a sub-step the length of
      !! the step. The pairs of bodies left overlapping by a collision are forgotten too, as a restarted run does not know them.
      implicit none
      ! Arguments
      class(ias15_nbody_system), intent(inout) :: self
         !! IAS15 nbody system object

      self%npl_ias = -1
      self%ntp_ias = -1
      self%dt_proposal = 0.0_DP
      self%dt_last_done = 0.0_DP
      self%noverlap = 0

      return
   end subroutine ias15_util_reset_system

end submodule s_ias15_util
