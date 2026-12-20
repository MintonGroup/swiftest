# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest.
# If not, see: https://www.gnu.org/licenses.
INCLUDE(FindPackageHandleStandardArgs)

SET(COARRAY_USES_SHMEM FALSE)

IF (CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
    FIND_PACKAGE(MPI COMPONENTS Fortran)
    # Create a dummy target for Intel compiler
    MESSAGE(STATUS "Using Intel compiler. No external libraries needed")
    IF (NOT TARGET OpenCoarrays::caf_mpi)
        ADD_LIBRARY(OpenCoarrays::caf_mpi INTERFACE IMPORTED GLOBAL)
    ENDIF()
    IF (NOT TARGET OpenCoarrays::caf_mpi_static)
        ADD_LIBRARY(OpenCoarrays::caf_mpi_static INTERFACE IMPORTED GLOBAL)
    ENDIF()
    IF (CMAKE_SYSTEM_NAME STREQUAL "Windows")
        SET(COARRAY_Fortran_FLAGS "/Qcoarray:distributed")
    ELSE()
        SET(COARRAY_Fortran_FLAGS "-coarray=distributed")
    ENDIF()
ELSEIF (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    # GCC 16+ ships a native shared-memory coarray runtime (libcaf_shmem) with a new ABI
    # that is incompatible with OpenCoarrays <= 2.10.x. Check for libcaf_shmem when using
    # GCC >= 16 (or when explicitly requested via -DCOARRAY_BACKEND=SHMEM).
    SET(_TRY_GCC_SHMEM FALSE)
    IF (DEFINED COARRAY_BACKEND AND COARRAY_BACKEND STREQUAL "SHMEM")
        SET(_TRY_GCC_SHMEM TRUE)
    ELSEIF (CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL "16.0")
        SET(_TRY_GCC_SHMEM TRUE)
    ENDIF()

    IF (_TRY_GCC_SHMEM)
        EXECUTE_PROCESS(
            COMMAND "${CMAKE_Fortran_COMPILER}" -print-file-name=libcaf_shmem.a
            OUTPUT_VARIABLE _GCC_CAF_SHMEM
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
        )
        IF (_GCC_CAF_SHMEM AND EXISTS "${_GCC_CAF_SHMEM}")
            SET(COARRAY_LIBRARY "${_GCC_CAF_SHMEM}" CACHE FILEPATH "Coarray runtime library" FORCE)
            SET(COARRAY_USES_SHMEM TRUE)
            IF (NOT TARGET OpenCoarrays::caf_mpi)
                ADD_LIBRARY(OpenCoarrays::caf_mpi UNKNOWN IMPORTED GLOBAL)
                SET_TARGET_PROPERTIES(OpenCoarrays::caf_mpi PROPERTIES
                    IMPORTED_LOCATION "${COARRAY_LIBRARY}"
                )
            ENDIF()
            SET(COARRAY_Fortran_FLAGS "-fcoarray=lib")
            MESSAGE(STATUS "Using GNU ${CMAKE_Fortran_COMPILER_VERSION} native shared-memory Coarray library: ${COARRAY_LIBRARY}")
        ENDIF()
    ENDIF()

    IF (NOT COARRAY_USES_SHMEM)
        FIND_PACKAGE(MPI COMPONENTS Fortran)
        MESSAGE(STATUS "Using GNU compiler. Searching for OpenCoarrays library")
        IF (NOT OpenCoarrays_DIR)
            IF (DEFINED ENV{OpenCoarrays_DIR})
                SET(OpenCoarrays_DIR "$ENV{OpenCoarrays_DIR}" CACHE PATH "Location of provided OpenCoarraysConfig.cmake file")
            ENDIF()
        ENDIF()
        # OpenCoarrays 2.11.0's package links its library to Threads::Threads without finding Threads itself
        FIND_PACKAGE(Threads)
        FIND_PACKAGE(OpenCoarrays CONFIG QUIET)
        IF (NOT TARGET OpenCoarrays::caf_mpi)
            FIND_PATH(COARRAY_INCLUDE_DIR
                NAMES opencoarrays.mod
                HINTS ENV OpenCoarrays_HOME
                PATH_SUFFIXES include
            )
            FIND_LIBRARY(COARRAY_LIBRARY
                NAMES caf_mpi caf_openmpi caf_mpich libcaf_mpi.so libcaf_openmpi.so libcaf_mpi.dylib libcaf_mpi.a libcaf_openmpi.a
                HINTS ENV OpenCoarrays_HOME
                PATHS
                    /usr/lib/${CMAKE_LIBRARY_ARCHITECTURE}/open-coarrays/openmpi
                    /usr/lib/${CMAKE_LIBRARY_ARCHITECTURE}/open-coarrays/mpich
                    /usr/lib/x86_64-linux-gnu/open-coarrays/openmpi
                    /usr/lib/aarch64-linux-gnu/open-coarrays/openmpi
                    /usr/lib/open-coarrays/openmpi
                PATH_SUFFIXES lib lib64
            )
            IF (NOT COARRAY_LIBRARY)
                MESSAGE(FATAL_ERROR "OpenCoarrays library (libcaf_mpi) not found")
            ENDIF()
            ADD_LIBRARY(OpenCoarrays::caf_mpi UNKNOWN IMPORTED GLOBAL)
            SET_TARGET_PROPERTIES(OpenCoarrays::caf_mpi PROPERTIES
                IMPORTED_LOCATION "${COARRAY_LIBRARY}"
            )
            IF (COARRAY_INCLUDE_DIR)
                SET_TARGET_PROPERTIES(OpenCoarrays::caf_mpi PROPERTIES
                    INTERFACE_INCLUDE_DIRECTORIES "${COARRAY_INCLUDE_DIR}"
                )
            ENDIF()
            MESSAGE(STATUS "Coarray library: ${COARRAY_LIBRARY}")
            IF (COARRAY_INCLUDE_DIR)
                MESSAGE(STATUS "Coarray include dir: ${COARRAY_INCLUDE_DIR}")
            ENDIF()
        ELSE()
            MESSAGE(STATUS "Found OpenCoarrays CMake package: ${OpenCoarrays_DIR}")
        ENDIF()

        FIND_PROGRAM(COARRAY_EXECUTABLE
            NAMES cafrun
            HINTS ENV OpenCoarrays_HOME
            PATH_SUFFIXES bin
            DOC "Coarray frontend executable"
        )
        SET(COARRAY_Fortran_FLAGS "-fcoarray=lib")
    ENDIF()

    MARK_AS_ADVANCED(COARRAY_LIBRARY COARRAY_Fortran_FLAGS COARRAY_INCLUDE_DIR COARRAY_EXECUTABLE)
ELSE()
    MESSAGE(FATAL_ERROR "Compiler ${CMAKE_Fortran_COMPILER_ID} not recognized for Coarray builds!")
ENDIF()
