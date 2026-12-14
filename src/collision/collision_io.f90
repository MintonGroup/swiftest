! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule(collision) s_collision_io
   use swiftest
   use swiftest_arrow_store

contains

   module subroutine collision_io_collider_message(pl, collidx, collider_message)
      !! author: David A. Minton
      !!
      !! Prints a nicely formatted message about which bodies collided, including their names
      !! This subroutine appends the body names and ids to an input message.
      implicit none
      ! Arguments
      class(base_object),            intent(in)    :: pl            !! Swiftest massive body object
      integer(I4B),    dimension(:), intent(in)    :: collidx           !! Index of collisional colliders%idx members
      character(*),                  intent(inout) :: collider_message !! The message to print to the screen.
      ! Internals
      integer(I4B) :: i, n
      character(len=STRMAX) :: idstr

      n = size(collidx)
      if (n == 0) return

      select type(pl)
      class is (swiftest_pl)
         do i = 1, n
            if (i > 1) collider_message = trim(adjustl(collider_message)) // " and "
            collider_message = " " // trim(adjustl(collider_message)) // " " // trim(adjustl(pl%info(collidx(i))%name))
            write(idstr, '(I10)') pl%id(collidx(i))
            collider_message = trim(adjustl(collider_message)) // " (" // trim(adjustl(idstr)) // ") "
         end do

      end select

      return
   end subroutine collision_io_collider_message


   module subroutine collision_io_log_regime(impactors)
      !! author: David A. Minton
      !!
      !! Writes a log of the results of the collisional regime determination
      implicit none
      ! Arguments
      class(collision_impactors), intent(inout) :: impactors  !! Collision system object
      ! Internals
      character(STRMAX) :: errmsg

      open(unit=LUN, file=COLLISION_LOG_OUT, status = 'OLD', position = 'APPEND', form = 'FORMATTED', err = 667, iomsg = errmsg)
      write(LUN, *, err = 667, iomsg = errmsg)
      write(LUN, *) "--------------------------------------------------------------------"
      write(LUN, *) "           Collisional regime determination results"
      write(LUN, *) "--------------------------------------------------------------------"
      write(LUN, *) "True number of impactors : ",impactors%ncoll
      write(LUN, *) "Index list of true impactors  : ",impactors%id(1:impactors%ncoll)
      select case(impactors%regime)
      case(COLLRESOLVE_REGIME_MERGE)
         write(LUN, *) "Regime: Merge"
      case(COLLRESOLVE_REGIME_DISRUPTION)
         write(LUN, *) "Regime: Disruption"
      case(COLLRESOLVE_REGIME_SUPERCATASTROPHIC)
         write(LUN, *) "Regime: Supercatastrophic disruption"
      case(COLLRESOLVE_REGIME_GRAZE_AND_MERGE)
         write(LUN, *) "Regime: Graze and merge"
      case(COLLRESOLVE_REGIME_HIT_AND_RUN)
         write(LUN, *) "Regime: Hit and run"
      end select
      write(LUN, *) "Expected energy change       : ", -impactors%Qloss
      write(LUN, *) "Masses of the bodies         : ", impactors%mass(:)
      write(LUN, *) "Largest remnant mass         : ", impactors%mass_dist(1)
      write(LUN, *) "Second largest remnant mass  : ", impactors%mass_dist(2)
      write(LUN, *) "Mass of the rest of the debris: ", impactors%mass_dist(3)
      write(LUN, *) "--------------------------------------------------------------------"
      close(LUN)

      return
      667 continue
      write(*,*) "Error writing collision regime information to log file: " // trim(adjustl(errmsg))
   end subroutine collision_io_log_regime


   module subroutine collision_io_dump(self, param)
      !! author: David A. Minton
      !!
      !! Dumps the buffered collision history to the Arrow IPC dataset.
      implicit none
      ! Arguments
      class(collision_storage), intent(inout) :: self   !! Collision storage object
      class(base_parameters),   intent(inout) :: param  !! Current run configuration parameters

      select type(param)
      class is (swiftest_parameters)
         call swiftest_arrow_dump_collisions(self, param)
      end select

      return
   end subroutine collision_io_dump

end submodule s_collision_io
