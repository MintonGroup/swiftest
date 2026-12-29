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
   use iso_c_binding, only: c_char, c_int, c_null_char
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

   character(len=STRMAX+1, kind=c_char), allocatable :: args(:)
   interface
      integer(c_int) function swiftest_cli(argc, width, argv) bind(C)
         import c_int, c_char
         integer(c_int), value :: argc, width
         character(kind=c_char), intent(in) :: argv(*)
      end function
   end interface

   ! Read command-line arguments in the main executable rather than inside libswiftest/swiftest.dll. On Windows with
   ! LLVM Flang, flang-rt is linked statically into each PE image, so ProgramStart populates argc/argv in the
   ! executable's runtime instance, not the DLL's.
   narg = command_argument_count()
   if (narg > 0) then
      call get_command_argument(1, raw_arg)
      if (index(raw_arg, "--") == 1 .and. raw_arg /= "--version" .and. raw_arg /= "--help") then
         allocate(args(0:narg))
         do i = 0, narg
            call get_command_argument(i, raw_arg, status=ierr)
            if (ierr /= 0 .or. len_trim(raw_arg) == 0) error stop "Invalid or overlong CLI argument"
            args(i) = trim(raw_arg) // c_null_char
         end do
         ierr = swiftest_cli(narg+1, STRMAX+1, args)
         if (ierr /= 0) stop 1
         stop
      end if
   end if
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


function swiftest_param_path(key, nkey, path, npath) result(ierr) bind(C)
   !! author: David A. Minton
   !!
   !! The path in param.yaml of a parameter of the classic file, for the native command line (cli.cpp)
   use iso_c_binding, only: c_char, c_int, c_null_char
   use param_yaml, only: param_yaml_path
   implicit none
   ! Arguments
   integer(c_int), value,                         intent(in)  :: nkey  !! Length of the key
   character(kind=c_char), dimension(nkey),       intent(in)  :: key   !! The parameter's key
   integer(c_int), value,                         intent(in)  :: npath !! Room for the path, with its closing null
   character(kind=c_char), dimension(npath),      intent(out) :: path  !! The path, padded with nulls
   integer(c_int)                                             :: ierr  !! 1 if the key is not that of a core setting
   ! Internals
   character(len=nkey) :: name
   character(len=:), allocatable :: found
   integer :: i

   do i = 1, nkey
      name(i:i) = key(i)
   end do
   found = param_yaml_path(name)
   path(:) = c_null_char
   ierr = 1
   if (len(found) == 0 .or. len(found) >= npath) return
   do i = 1, len(found)
      path(i) = found(i:i)
   end do
   ierr = 0

   return
end function swiftest_param_path
