# Copyright 2026 - David Minton
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
#
# Standalone CMake build for SHTOOLS's serial (SHTOOLS) and OpenMP (SHTOOLS-mp) Fortran static libraries on platforms
# without GNU Make / POSIX shell Makefiles (primarily Windows). Copy into an unpacked SHTOOLS source tree and build.

cmake_minimum_required(VERSION 3.23)
project(SHTOOLS LANGUAGES Fortran)

set(CMAKE_INSTALL_LIBDIR "lib" CACHE PATH "Library installation directory")
set(CMAKE_INSTALL_INCLUDEDIR "include" CACHE PATH "Header and module installation directory")

file(GLOB _SHTOOLS_F95 "${CMAKE_CURRENT_SOURCE_DIR}/src/*.f95")
file(GLOB _SHTOOLS_FPP "${CMAKE_CURRENT_SOURCE_DIR}/src/*.F95")
set(SHTOOLS_SOURCES ${_SHTOOLS_F95} ${_SHTOOLS_FPP})
list(REMOVE_DUPLICATES SHTOOLS_SOURCES)
# PythonWrapper.f95 is only used by f2py for pyshtools, not in libSHTOOLS / libSHTOOLS-mp.
list(FILTER SHTOOLS_SOURCES EXCLUDE REGEX "PythonWrapper\\.[fF]95$")

if(_SHTOOLS_FPP)
    set_source_files_properties(${_SHTOOLS_FPP} PROPERTIES Fortran_PREPROCESS ON)
endif()

set(_SHTOOLS_FLAGS "")
set(_SHTOOLS_OMP_FLAGS "")

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    list(APPEND _SHTOOLS_FLAGS -O3 -ffast-math -std=gnu)
    if(NOT WIN32)
        list(APPEND _SHTOOLS_FLAGS -fPIC)
    endif()
    list(APPEND _SHTOOLS_OMP_FLAGS -fopenmp)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Flang")
    list(APPEND _SHTOOLS_FLAGS -O3 -ffast-math)
    if(NOT WIN32)
        list(APPEND _SHTOOLS_FLAGS -fPIC)
    endif()
    list(APPEND _SHTOOLS_OMP_FLAGS -fopenmp)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
    if(WIN32)
        list(APPEND _SHTOOLS_FLAGS /O3 /fp:fast /fpp /free)
        if(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
            list(APPEND _SHTOOLS_OMP_FLAGS /Qiopenmp)
        else()
            list(APPEND _SHTOOLS_OMP_FLAGS /Qopenmp)
        endif()
    else()
        list(APPEND _SHTOOLS_FLAGS -fPIC -O3 -fp-model=fast -fpp -free)
        list(APPEND _SHTOOLS_OMP_FLAGS -qopenmp)
    endif()
endif()

# Serial static library
add_library(SHTOOLS STATIC ${SHTOOLS_SOURCES})
set_target_properties(SHTOOLS PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod_serial"
)
target_compile_options(SHTOOLS PRIVATE ${_SHTOOLS_FLAGS})

# OpenMP parallel static library (separate module directory so parallel Ninja builds never race writing .mod files)
add_library(SHTOOLS-mp STATIC ${SHTOOLS_SOURCES})
set_target_properties(SHTOOLS-mp PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod_mp"
)
target_compile_options(SHTOOLS-mp PRIVATE ${_SHTOOLS_FLAGS} ${_SHTOOLS_OMP_FLAGS})

install(TARGETS SHTOOLS SHTOOLS-mp
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/include/shtools.h"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
)
install(DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod_serial/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    FILES_MATCHING PATTERN "*.mod"
)
