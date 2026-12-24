! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

module tu4
   !! Definition of classes and methods specific to the T+U integrator: fourth-order symplectic compositions including Omelyan,
   !! Mryglod & Folk (2002; PEFRL, default) and Forest & Ruth (1990) / Candy & Rozmus (1991; FOREST_RUTH), applied to the
   !! Hamiltonian split into its kinetic energy T and its potential energy U, as in the tu4 integrator of Gladman, Duncan &
   !! Candy (1991). Every body drifts along a straight line and is kicked by the total acceleration of every force (see
   !! swiftest_kick_accel_total_system). Unlike the Wisdom-Holman integrators, it does not assume that the central body dominates,
   !! so its step must resolve the shortest orbit.
   use swiftest
   implicit none
   private

   public :: tu4_cb, tu4_pl, tu4_tp, tu4_nbody_system

   real(DP), parameter :: CBRT2 = 1.2599210498948731647672106072782283505702514647015_DP
      !! The cube root of 2
   real(DP), parameter :: FR_D1 = 1.0_DP / (2.0_DP - CBRT2)
      !! Outer Forest-Ruth kick weight
   real(DP), parameter :: FR_D2 = 1.0_DP - 2.0_DP * FR_D1
      !! Inner Forest-Ruth kick weight

   !> T+U central body class
   type, extends(swiftest_cb) :: tu4_cb
   end type tu4_cb


   !> T+U massive body class
   type, extends(swiftest_pl) :: tu4_pl
   contains
      procedure :: accel => tu4_kick_getacch_pl
         !! Total heliocentric accelerations of every body (see swiftest_kick_accel_total_system)
      procedure :: kick  => tu4_kick_vh_pl
         !! Kicks the heliocentric velocities of the massive bodies with their last computed accelerations
      procedure :: step  => tu4_step_pl
         !! Not used: the massive bodies and test particles drift and are kicked together (see tu4_step_orbits)
   end type tu4_pl


   !> T+U test particle class
   type, extends(swiftest_tp) :: tu4_tp
   contains
      procedure :: accel => tu4_kick_getacch_tp
         !! Total heliocentric accelerations of every body (see swiftest_kick_accel_total_system)
      procedure :: kick  => tu4_kick_vh_tp
         !! Kicks the heliocentric velocities of the test particles with their last computed accelerations
      procedure :: step  => tu4_step_tp
         !! Not used: the massive bodies and test particles drift and are kicked together (see tu4_step_orbits)
   end type tu4_tp


   !> T+U nbody system class
   type, extends(swiftest_nbody_system) :: tu4_nbody_system
      real(DP), dimension(:,:), allocatable :: v0_pl
         !! Velocities of the massive bodies before a kick, kept while the kick solves for the velocity-dependent forces
      real(DP), dimension(:,:), allocatable :: a0_pl
         !! Base position-only accelerations of the massive bodies at the start of a kick
      real(DP), dimension(:,:), allocatable :: apos_pl
         !! Non-velocity accelerations of the massive bodies (including the midpoint spin field) during a velocity iteration
      real(DP), dimension(:,:), allocatable :: v0_tp
         !! Velocities of the test particles before a kick
      real(DP), dimension(:,:), allocatable :: a0_tp
         !! Base position-only accelerations of the test particles at the start of a kick
      real(DP), dimension(:,:), allocatable :: apos_tp
         !! Non-velocity accelerations of the test particles (including the midpoint spin field) during a velocity iteration
   contains
      procedure :: step_orbits => tu4_step_orbits
         !! Advances the orbits of every body by one step
      procedure :: initialize  => tu4_util_setup_initialize_system
         !! Performs the T+U-specific initialization steps
   end type tu4_nbody_system


   interface
      module subroutine tu4_kick_getacch_pl(self, nbody_system, param, t)
         implicit none
         class(tu4_pl),                intent(inout) :: self
            !! T+U massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations
      end subroutine tu4_kick_getacch_pl

      module subroutine tu4_kick_getacch_tp(self, nbody_system, param, t)
         implicit none
         class(tu4_tp),                intent(inout) :: self
            !! T+U test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Time of the accelerations
      end subroutine tu4_kick_getacch_tp

      module subroutine tu4_kick_vh_pl(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(tu4_pl),                intent(inout) :: self
            !! T+U massive body object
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
      end subroutine tu4_kick_vh_pl

      module subroutine tu4_kick_vh_tp(self, nbody_system, param, t, dt, lbeg)
         implicit none
         class(tu4_tp),                intent(inout) :: self
            !! T+U test particle object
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
      end subroutine tu4_kick_vh_tp

      module subroutine tu4_kick_system(self, param, t, dt)
         implicit none
         class(tu4_nbody_system),    target, intent(inout) :: self
            !! T+U nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Time of the kick
         real(DP),                   intent(in)    :: dt
            !! Length of the kick, which may be negative
      end subroutine tu4_kick_system

      module subroutine tu4_step_orbits(self, param, t, dt)
         implicit none
         class(tu4_nbody_system),    target, intent(inout) :: self
            !! T+U nbody system object
         class(swiftest_parameters), intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                   intent(in)    :: t
            !! Simulation time at the start of the step
         real(DP),                   intent(in)    :: dt
            !! Step size
      end subroutine tu4_step_orbits

      module subroutine tu4_step_pl(self, nbody_system, param, t, dt)
         implicit none
         class(tu4_pl),                intent(inout) :: self
            !! T+U massive body object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Simulation time
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine tu4_step_pl

      module subroutine tu4_step_tp(self, nbody_system, param, t, dt)
         implicit none
         class(tu4_tp),                intent(inout) :: self
            !! T+U test particle object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current run configuration parameters
         real(DP),                     intent(in)    :: t
            !! Simulation time
         real(DP),                     intent(in)    :: dt
            !! Step size
      end subroutine tu4_step_tp

      module subroutine tu4_util_setup_initialize_system(self, system_history, param)
         implicit none
         class(tu4_nbody_system),                target, intent(inout) :: self
            !! T+U nbody system object
         class(swiftest_storage),    allocatable, intent(inout) :: system_history
            !! Stores the system history between output dumps
         class(swiftest_parameters),             intent(inout) :: param
            !! Current run configuration parameters
      end subroutine tu4_util_setup_initialize_system
   end interface

end module tu4
