! Copyright 2026 - The Minton Group at Purdue University
! This file is part of Swiftest.
! Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
! Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
! of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
! You should have received a copy of the GNU General Public License along with Swiftest.
! If not, see: https://www.gnu.org/licenses.

submodule(swiftest) s_swiftest_extension
   !! The extension points of Swiftest. A derived code, such as a fork that adds an integrator of its own, replaces the
   !! procedures in this file and leaves the rest of the source alone. Swiftest itself has no extension, so every
   !! procedure here does nothing.
   implicit none

contains

   module function swiftest_extension_owns_param(param_name) result(lowns)
      !! author: David A. Minton
      !!
      !! Says whether a parameter that Swiftest does not recognize belongs to an extension. The reader keeps such a
      !! parameter in ext_param_name and ext_param_value, for the extension to parse, and the writer writes it back out,
      !! so it survives a restart. Swiftest has no extension, so it owns no parameter.
      implicit none
      ! Arguments
      character(len=*), intent(in) :: param_name
         !! Name of a parameter that Swiftest itself does not recognize, in upper case
      ! Result
      logical                      :: lowns
         !! True if the parameter belongs to an extension, which reads it from ext_param_name and ext_param_value

      lowns = .false.

      return
   end function swiftest_extension_owns_param


   module function swiftest_extension_integrator(name, integrator, extension) result(lfound)
      !! author: David A. Minton
      !!
      !! Recognizes the integrator name of an extension, which Swiftest itself does not know. The extension's integrator
      !! runs as the built-in integrator it builds on, such as SyMBA, so every check Swiftest makes of that integrator
      !! applies to it too. The run keeps the built-in integrator in param%integrator and the extension's own name in
      !! param%extension, which it reports and which swiftest_extension_construct_system reads to build the extension's
      !! classes. The extension must recognize the name it gives in extension as well, in upper case, since that is the
      !! name passed on to swiftest_io_set_integrator_param. Swiftest has no extension, so it recognizes no name.
      implicit none
      ! Arguments
      character(len=*),              intent(in)    :: name
         !! Integrator name given on the command line, in upper case
      character(len=:), allocatable, intent(inout) :: integrator
         !! The built-in integrator the extension's integrator runs as (one of the INT_ names), if it is found
      character(len=:), allocatable, intent(inout) :: extension
         !! The extension's own name for its integrator, as the run reports it, if it is found
      ! Result
      logical                                      :: lfound
         !! True if the name is the integrator of an extension

      lfound = .false.

      return
   end function swiftest_extension_integrator


   module subroutine swiftest_extension_construct_system(nbody_system, param, lhandled)
      !! author: David A. Minton
      !!
      !! Builds the nbody system in place of the integrator's own constructor, for an extension that needs classes of its
      !! own for the system or its bodies. It allocates the system, its bodies, encounter and collision lists, and
      !! add-ons, as swiftest_util_setup_construct_system does for each integrator. The extension's integrator, if the
      !! run uses one, is in param%extension. Swiftest has no extension, so it builds nothing.
      implicit none
      ! Arguments
      class(swiftest_nbody_system), allocatable, target, intent(inout) :: nbody_system
         !! Swiftest nbody system object, to be allocated by the extension
      class(swiftest_parameters),                intent(inout) :: param
         !! Current run configuration parameters
      logical,                                   intent(out)   :: lhandled
         !! True if the extension built the system, so the integrator's own constructor is skipped

      lhandled = .false.

      return
   end subroutine swiftest_extension_construct_system

end submodule s_swiftest_extension
