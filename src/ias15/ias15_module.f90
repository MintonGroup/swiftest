! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module ias15
   !! Definition of classes and methods specific to IAS15, the fifteenth-order integrator with adaptive step-size control of
   !! Rein & Spiegel (2015), after Everhart (1985), with the step-size criterion of Pham, Rein & Spiegel (2024). The port
   !! follows integrator_ias15.c of REBOUND (Copyright (c) 2011-2012 Hanno Rein, Dave Spiegel; (c) 2002-2004 Pasquale
   !! Tricarico; GPL version 3 or later).
   !!
   !! Every body is integrated with the total acceleration of every force (see swiftest_kick_accel_total_system), in
   !! heliocentric coordinates. The step dt of the run is the interval at which IAS15 meets the rest of Swiftest (output,
   !! the evolution of spins and tides, the external perturbers): IAS15 covers it with as many adaptive sub-steps as its
   !! accuracy needs, and carries its choice of sub-step from one step to the next. The central body's spin is integrated
   !! with the orbits, under the torques of its non-spherical field on the orbiting bodies and of the external perturbers
   !! on its figure. The rotation of the bodies with an attitude, central body included, and the response of their figures
   !! are integrated with the orbits too, as first-order quantities in the place of velocities (swiftest_rotation_ode_rates),
   !! with the forces of the figures on the orbits, so IAS15 is as accurate for them as for the orbits, and is the
   !! reference for the splitting of the other integrators. Like REBOUND, it predicts the start of
   !! each sub-step from the last, and keeps the round-off of the positions and velocities with compensated summation. It
   !! starts afresh when the bodies change and at every output frame, so a run restarted from any frame is the same, bit
   !! for bit, as one that was not stopped, however often the frames are written to file.
   !!
   !! The sub-steps grow short during a close encounter, so IAS15 finds collisions after each of them (see
   !! ias15_collision_check): between massive bodies, of test particles with massive bodies, and with the central body.
   !! A collision is resolved at the end of the sub-step in which it happens, and the step goes on with the bodies that
   !! result.
   use swiftest
   implicit none
   private

   public :: ias15_cb, ias15_pl, ias15_tp, ias15_nbody_system

   !> IAS15 central body class
   type, extends(swiftest_cb) :: ias15_cb
   end type ias15_cb


   !> IAS15 massive body class
   type, extends(swiftest_pl) :: ias15_pl
   contains
      procedure :: accel     => ias15_kick_getacch_pl
         !! Total heliocentric accelerations of every body (see swiftest_kick_accel_total_system)
      procedure :: accel_int => ias15_kick_getacch_int_pl
         !! Accelerations of the massive bodies by each other, as point masses also when two of them overlap
      procedure :: kick      => ias15_kick_vh_pl
         !! Kicks the heliocentric velocities of the massive bodies with their last computed accelerations
      procedure :: step      => ias15_step_pl
         !! Not used: every body is integrated at the same time (see ias15_step_orbits)
   end type ias15_pl


   !> IAS15 test particle class
   type, extends(swiftest_tp) :: ias15_tp
   contains
      procedure :: accel => ias15_kick_getacch_tp
         !! Total heliocentric accelerations of every body (see swiftest_kick_accel_total_system)
      procedure :: kick  => ias15_kick_vh_tp
         !! Kicks the heliocentric velocities of the test particles with their last computed accelerations
      procedure :: step  => ias15_step_tp
         !! Not used: every body is integrated at the same time (see ias15_step_orbits)
   end type ias15_tp


   !> IAS15 nbody system class. It carries the integrator's state from one step to the next. The components of its
   !> arrays are the three of each massive body, then of each test particle, then three for the change in the central
   !> body's spin angular momentum (cb%dL), which the torques of its non-spherical field on the massive bodies (see
   !> swiftest_obl_cb_spin_torque) and of the external perturbers on its figure (swiftest_ext_pert_torque_cb) drive. That
   !> change is a velocity whose acceleration is the torque, so IAS15 integrates it with the orbits. One more component is
   !> the central body's rotation phase, a velocity whose acceleration is the spin rate, so the field turns with the spin
   !> as it changes within the step.
   type, extends(swiftest_nbody_system) :: ias15_nbody_system
      integer(I4B)                                 :: npl_ias = -1
         !! Number of massive bodies the state below was built for (-1 if it has not been built)
      integer(I4B)                                 :: ntp_ias = -1
         !! Number of test particles the state below was built for
      integer(I4B), dimension(:),     allocatable  :: id_ias
         !! Ids of the bodies the state below was built for, massive bodies first
      logical,      dimension(:),     allocatable  :: lmask_ias
         !! Which of those bodies were integrated
      real(DP)                                     :: dt_proposal = 0.0_DP
         !! Length of the next sub-step (0 to try the length of the step)
      real(DP)                                     :: dt_last_done = 0.0_DP
         !! Length of the last sub-step completed (0 if none since the state was last built)
      integer(I8B)                                 :: niter_exceeded = 0_I8B
         !! Number of sub-steps whose predictor-corrector iteration did not converge
      real(DP),     dimension(:),     allocatable  :: x0
         !! Positions at the start of the sub-step
      real(DP),     dimension(:),     allocatable  :: v0
         !! Velocities at the start of the sub-step
      real(DP),     dimension(:),     allocatable  :: a0
         !! Accelerations at the start of the sub-step
      real(DP),     dimension(:),     allocatable  :: at
         !! Accelerations at the current Gauss-Radau node
      real(DP),     dimension(:),     allocatable  :: csx
         !! Round-off of the positions, kept by compensated summation
      real(DP),     dimension(:),     allocatable  :: csv
         !! Round-off of the velocities, kept by compensated summation
      real(DP),     dimension(:,:),   allocatable  :: g
         !! Divided differences of the accelerations at the nodes
      real(DP),     dimension(:,:),   allocatable  :: b
         !! Coefficients of the series in time of the accelerations over the sub-step
      real(DP),     dimension(:,:),   allocatable  :: e
         !! Prediction of b at the start of the sub-step
      real(DP),     dimension(:,:),   allocatable  :: br
         !! b of the last sub-step completed
      real(DP),     dimension(:,:),   allocatable  :: er
         !! e of the last sub-step completed
      real(DP),     dimension(:,:),   allocatable  :: csb
         !! Round-off of b, kept by compensated summation
      real(DP),     dimension(:),     allocatable  :: xn
         !! Positions at the current Gauss-Radau node
      real(DP),     dimension(:),     allocatable  :: vn
         !! Velocities at the current Gauss-Radau node
      real(DP),     dimension(:,:),   allocatable  :: ledger_power
         !! Power of each ledger acceleration at each node: (ledger entry, 0:7)
      real(DP),     dimension(:,:,:), allocatable  :: ledger_torque
         !! Torque of each ledger acceleration at each node: (NDIM, ledger entry, 0:7)
      real(DP),     dimension(:),     allocatable  :: xs
         !! Positions at the start of the last sub-step, for the collision check
      real(DP),     dimension(:),     allocatable  :: vs
         !! Velocities at the start of the last sub-step, for the collision check
      logical,      dimension(:),     allocatable  :: lq_ias
         !! The velocities that are the components of the attitude quaternion of a body (see swiftest_rotation_ode_layout):
         !! their rates enter the convergence of the predictor-corrector, and those of each quaternion the choice of the
         !! sub-step, as the accelerations of the bodies do
      logical,      dimension(:),     allocatable  :: lx_ias
         !! The velocities that are the components of a relaxation mode of a figure that responds: their rates enter the
         !! convergence of the predictor-corrector, and those of each mode the choice of the sub-step, so that a mode that
         !! relaxes faster than the bodies move is followed
      integer(I4B)                                 :: noverlap = 0
         !! Number of pairs of massive bodies that a collision left overlapping
      integer(I4B), dimension(:,:),   allocatable  :: id_overlap
         !! Ids of those pairs: (2, pair). A pair is not found colliding again until it has come apart.
   contains
      procedure :: step_orbits => ias15_step_orbits
         !! Advances the orbits of every body by one step, in adaptive sub-steps
      procedure :: initialize  => ias15_util_setup_initialize_system
         !! Performs the IAS15-specific initialization steps
      procedure :: frame_taken => ias15_util_frame_taken_system
         !! Starts IAS15 afresh at each output frame, as a run restarted from the frame does
      procedure :: reset       => ias15_util_reset_system
         !! Discards the integrator state carried between steps
   end type ias15_nbody_system


   interface
      module subroutine ias15_kick_getacch_pl(self, nbody_system, param, t)
         implicit none
         class(ias15_pl),              intent(inout) :: self
            !! IAS15 massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations
      end subroutine ias15_kick_getacch_pl

      module subroutine ias15_kick_getacch_int_pl(self, param)
         implicit none
         class(ias15_pl),            intent(inout) :: self
            !! IAS15 massive body object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ias15_kick_getacch_int_pl

      module subroutine ias15_kick_getacch_tp(self, nbody_system, param, t)
         implicit none
         class(ias15_tp),              intent(inout) :: self
            !! IAS15 test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations
      end subroutine ias15_kick_getacch_tp

      module subroutine ias15_kick_vh_pl(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(ias15_pl),              intent(inout) :: self
            !! IAS15 massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the kick
         real(DP),                     intent(in)    :: dt
            !! Length of the kick, which may be negative
         logical,                      intent(in)    :: lbeg
            !! Not used
      end subroutine ias15_kick_vh_pl

      module subroutine ias15_kick_vh_tp(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(ias15_tp),              intent(inout) :: self
            !! IAS15 test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the kick
         real(DP),                     intent(in)    :: dt
            !! Length of the kick, which may be negative
         logical,                      intent(in)    :: lbeg
            !! Not used
      end subroutine ias15_kick_vh_tp

      module subroutine ias15_step_orbits(self, param, t, dt)
         implicit none
         class(ias15_nbody_system),  target, intent(inout) :: self
            !! IAS15 nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time at the start of the step
         real(DP),                   intent(in)    :: dt
            !! Step size
      end subroutine ias15_step_orbits

      module subroutine ias15_collision_check(self, param, t, dt, lchanged)
         implicit none
         class(ias15_nbody_system),  target, intent(inout) :: self
            !! IAS15 nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Time at the end of the sub-step
         real(DP),                   intent(in)    :: dt
            !! Length of the sub-step
         logical,                    intent(out)   :: lchanged
            !! A body was removed, added or moved
      end subroutine ias15_collision_check

      module subroutine ias15_step_pl(self, nbody_system, param, t, dt)
         implicit none
         class(ias15_pl),              intent(inout) :: self
            !! IAS15 massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Simulation time
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine ias15_step_pl

      module subroutine ias15_step_tp(self, nbody_system, param, t, dt)
         implicit none
         class(ias15_tp),              intent(inout) :: self
            !! IAS15 test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Simulation time
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine ias15_step_tp

      module subroutine ias15_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(ias15_nbody_system),              target, intent(inout) :: self
            !! IAS15 nbody system object
         class(swiftest_storage),    allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),             intent(inout) :: param
            !! Current run configuration parameters
      end subroutine ias15_util_setup_initialize_system

      module subroutine ias15_util_frame_taken_system(self)
         implicit none
         class(ias15_nbody_system), intent(inout) :: self
            !! IAS15 nbody system object
      end subroutine ias15_util_frame_taken_system

      module subroutine ias15_util_reset_system(self)
         implicit none
         class(ias15_nbody_system), intent(inout) :: self
            !! IAS15 nbody system object
      end subroutine ias15_util_reset_system
   end interface

end module ias15
