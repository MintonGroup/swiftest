! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest. 
! If not, see: https://www.gnu.org/licenses. 

program main
   !! author: David A. Minton
   !!
   !! This is used as a wrapper for the swiftest_driver subroutine so that the driver can be used as either
   !! a function call or a standalone executable program.
   use swiftest
   implicit none

   character(len=:), allocatable :: integrator    
         !! Integrator type code (see globals for symbolic names)
   character(len=:), allocatable :: param_file_name 
         !! Name of the file containing user-defined parameters
   character(len=:), allocatable :: display_style 
         !! {"PROGRESS", "CLASSIC", "QUIET", "COMPACT"}). 
         !! Default is "PROGRESS"   
   character(len=STRMAX) :: raw_arg
   integer(I4B) :: i, narg, ierr

   ! Read command-line arguments in the main executable rather than inside libswiftest/swiftest.dll. On Windows with
   ! LLVM Flang, flang-rt is linked statically into each PE image, so ProgramStart populates argc/argv in the
   ! executable's runtime instance, not the DLL's.
   narg = command_argument_count()
   if (narg < 1 .or. narg > 3) call base_util_exit(USAGE)

   integrator = ""
   param_file_name = ""
   display_style = ""
   do i = 1, narg
      raw_arg = ""
      call get_command_argument(i, raw_arg, status=ierr)
      if (ierr /= 0 .or. len_trim(raw_arg) == 0) call base_util_exit(USAGE)
      select case (i)
      case (1)
         integrator = trim(adjustl(raw_arg))
      case (2)
         param_file_name = trim(adjustl(raw_arg))
      case (3)
         display_style = trim(adjustl(raw_arg))
      end select
   end do

   call swiftest_io_get_args(integrator, param_file_name, display_style, from_cli=.false.)
   call swiftest_driver(integrator, param_file_name, display_style)
   call base_util_exit(SUCCESS)

end program main