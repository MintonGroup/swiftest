! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

module fraggle
   !! author: The Purdue Swiftest Team - David A. Minton, Carlisle A. Wishard, Jennifer L.L. Pouplin, and Jacob R. Elliott
   !!
   !! Definition of classes and methods specific to Fraggle: *Fragment* *g*eneration that conserves angular momentum (*L*) and 
   !! energy (*E*)
   use swiftest
   implicit none
   public

   integer(I4B), parameter :: iMlr = 1
   integer(I4B), parameter :: iMslr = 2
   integer(I4B), parameter :: iMrem = 3
   integer(I4B), parameter :: NFRAGMIN = iMrem + 2
   integer(I4B) :: nfrag
   real(DP) :: Mslr, Mrat

   type, extends(collision_basic) :: collision_fraggle
   contains
      procedure :: generate      => fraggle_generate           
         !! A simple disruption models that does not constrain energy loss in collisions
      procedure :: disrupt       => fraggle_generate_disrupt   
         !! Generates a system of fragments in barycentric coordinates that conserves energy and momentum.
      procedure :: hitandrun     => fraggle_generate_hitandrun 
         !! Generates either a pure hit and run, or one in which the runner is disrupted
      procedure :: merge         => fraggle_generate_merge     
         !! Merges bodies unless the rotation would be too high, then it switches to pure hit and run.
      procedure :: set_mass_dist => fraggle_util_set_mass_dist 
         !! Sets the distribution of mass among the fragments depending on the regime type
      procedure :: restructure   => fraggle_util_restructure   
         !! Restructures the fragment distribution after a failure to converge on a solution
   end type collision_fraggle  

   interface
      module subroutine fraggle_generate(self, nbody_system, param, t)
         implicit none
         class(collision_fraggle), intent(inout) :: self         
            !! Fraggle fragment system object 
         class(base_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(base_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
         real(DP),                 intent(in)    :: t            
            !! The time of the collision
      end subroutine fraggle_generate

      module subroutine fraggle_generate_disrupt(self, nbody_system, param, t, lfailure)
         implicit none
         class(collision_fraggle), intent(inout) :: self         
            !! Fraggle system object
         class(base_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(base_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
         real(DP),                 intent(in)    :: t            
            !! Time of collision 
         logical,                  intent(out)   :: lfailure     
            !! True if Fraggle could not satisfy all constraints.
      end subroutine fraggle_generate_disrupt

      module subroutine fraggle_generate_hitandrun(self, nbody_system, param, t) 
         implicit none
         class(collision_fraggle), intent(inout) :: self         
            !! Fraggle system object
         class(base_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(base_parameters),   intent(inout) :: param        
            !! Current run configuration parameters with SyMBA additions
         real(DP),                 intent(in)    :: t            
            !! Time of collision
      end subroutine fraggle_generate_hitandrun

      module subroutine fraggle_generate_merge(self, nbody_system, param, t)
         implicit none
         class(collision_fraggle), intent(inout) :: self         
            !! Fraggle system object
         class(base_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(base_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
         real(DP),                 intent(in)    :: t            
            !! The time of the collision
      end subroutine fraggle_generate_merge

      module subroutine fraggle_generate_pos_vec(collider, nbody_system, param, lfailure)
         implicit none
         class(collision_fraggle),     intent(inout) :: collider     
            !! Fraggle collision system object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
         logical,                      intent(out)   :: lfailure     
            !! Did the velocity computation fail?
      end subroutine fraggle_generate_pos_vec 

      module subroutine fraggle_generate_rot_vec(collider, nbody_system, param)
         implicit none
         class(collision_fraggle),     intent(inout) :: collider     
            !! Collision system object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
      end subroutine fraggle_generate_rot_vec 

      module subroutine fraggle_generate_vel_vec(collider, nbody_system, param, lfailure)
         implicit none
         class(collision_fraggle),     intent(inout) :: collider     
            !! Fraggle collision system object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
         logical,                      intent(out)   :: lfailure     
            !! Did the velocity computation fail?
      end subroutine fraggle_generate_vel_vec

      module function fraggle_util_sfd_function(x) result(y)
         implicit none
         real(DP), intent(in) :: x
         real(DP)             :: y
         integer(I4B) :: i
      end function fraggle_util_sfd_function

      module subroutine fraggle_util_restructure(self, nbody_system, param, lfailure)
         implicit none
         class(collision_fraggle),     intent(inout) :: self         
            !! Fraggle collision system object
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system 
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param        
            !! Current run configuration parameters 
         logical,                      intent(out)   :: lfailure     
            !! Did the computation fail?
      end subroutine fraggle_util_restructure

      module subroutine fraggle_util_set_mass_dist(self, param)
         implicit none
         class(collision_fraggle), intent(inout) :: self  
            !! Fraggle collision object
         class(swiftest_parameters),   intent(in)    :: param 
            !! Current Swiftest run configuration parameters
      end subroutine fraggle_util_set_mass_dist

      module subroutine fraggle_util_remove_angular_momentum(self, nbody_system, param, istart)
         !! Removes the residual angular momentum of the fragments by adjusting their velocities.
         implicit none
         class(collision_fraggle),     intent(inout) :: self
            !! Fraggle collision object, in the collision frame and system of units
         class(swiftest_nbody_system), target, intent(inout) :: nbody_system
            !! Swiftest nbody system object
         class(swiftest_parameters),   intent(inout) :: param
            !! Current Swiftest run configuration parameters
         integer(I4B),                 intent(in)    :: istart
            !! First fragment whose velocity may be changed (2 keeps the target of a hit and run unchanged)
      end subroutine fraggle_util_remove_angular_momentum

      module subroutine fraggle_util_refine_energy(self, nbody_system, param, istart)
         !! Corrects the fragment velocities so that the system energy changes by exactly -Qloss.
         implicit none
         class(collision_fraggle),     intent(inout) :: self
            !! Fraggle collision object, with the fragments in the units of the run
         class(swiftest_nbody_system), target, intent(in)    :: nbody_system
            !! Swiftest nbody system object, still holding the colliding bodies
         class(swiftest_parameters),   intent(in)    :: param
            !! Current Swiftest run configuration parameters
         integer(I4B),                 intent(in)    :: istart
            !! First fragment whose velocity may be changed (2 keeps the target of a hit and run unchanged)
      end subroutine fraggle_util_refine_energy
   end interface
   
end module fraggle