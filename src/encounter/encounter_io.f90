! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

submodule (encounter) s_encounter_io
   use swiftest
   use swiftest_arrow_store
contains

   module subroutine encounter_io_dump(self, param)
      !! author: David A. Minton
      !!
      !! Dumps the buffered encounter history to the Arrow IPC dataset.
      implicit none
      ! Arguments
      class(encounter_storage), intent(inout) :: self   !! Encounter storage object
      class(base_parameters),   intent(inout) :: param  !! Current run configuration parameters

      select type(param)
      class is (swiftest_parameters)
         call swiftest_arrow_dump_encounters(self, param)
      end select

      return
   end subroutine encounter_io_dump

end submodule s_encounter_io
