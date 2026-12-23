# Copyright 2026 - The Minton Group at Purdue University
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest. 
# If not, see: https://www.gnu.org/licenses. 

######################################################
# Determine and set the Fortran compiler flags we want 
######################################################

####################################################################
# Make sure that the default build type is RELEASE if not specified.
####################################################################
INCLUDE(SetCompileFlag)

# Make sure the build type is uppercase
STRING(TOUPPER "${CMAKE_BUILD_TYPE}" BT)

SET(BUILD_TYPE_MSG "Choose the type of build, options are DEBUG, RELEASE, PROFILE, or TESTING.")

IF(BT STREQUAL "RELEASE")
    SET(CMAKE_BUILD_TYPE RELEASE CACHE STRING
      ${BUILD_TYPE_MSG}
      FORCE)
ELSEIF(BT STREQUAL "DEBUG")
    SET (CMAKE_BUILD_TYPE DEBUG CACHE STRING
      ${BUILD_TYPE_MSG}
      FORCE)
ELSEIF(BT STREQUAL "TESTING")
    SET (CMAKE_BUILD_TYPE TESTING CACHE STRING
      ${BUILD_TYPE_MSG}
      FORCE)
ELSEIF(BT STREQUAL "PROFILE")
    SET (CMAKE_BUILD_TYPE PROFILE CACHE STRING
      ${BUILD_TYPE_MSG}
      FORCE)
ELSEIF(NOT BT)
    SET(CMAKE_BUILD_TYPE RELEASE CACHE STRING
      ${BUILD_TYPE_MSG}
      FORCE)
    MESSAGE(STATUS "CMAKE_BUILD_TYPE not given, defaulting to RELEASE")
ELSE()
    MESSAGE(FATAL_ERROR "CMAKE_BUILD_TYPE not valid! ${BUILD_TYPE_MSG}")
ENDIF(BT STREQUAL "RELEASE")

#########################################################
# If the compiler flags have already been set, return now
#########################################################

IF(USE_SIMD AND NOT DEFINED MACHINE_CODE_VALUE)
    IF(COMPILER_OPTIONS STREQUAL "Intel")
        SET(MACHINE_CODE_VALUE "Host" CACHE STRING "Tells the compiler which processor features it may target, including which instruction sets and optimizations it may generate.")
    ELSE()
        SET(MACHINE_CODE_VALUE "native" CACHE STRING "Tells the compiler which processor features it may target, including which instruction sets and optimizations it may generate.")
    ENDIF()
ENDIF()

SET(_SWIFTEST_FLAGS_SIGNATURE "${CMAKE_BUILD_TYPE};${COMPILER_OPTIONS};${MACHINE_CODE_VALUE};${USE_OPENMP};${USE_SIMD}")
IF("${_SWIFTEST_FLAGS_CONFIGURED}" STREQUAL "${_SWIFTEST_FLAGS_SIGNATURE}" AND DEFINED SIMDMATH_FLAGS AND DEFINED IEEEMATH_FLAGS)
    RETURN ()
ENDIF()

########################################################################
# Determine the appropriate flags for this compiler for each build type.
# For each option type, a list of possible flags is given that work
# for various compilers.  The first flag that works is chosen.
# If none of the flags work, nothing is added (unless the REQUIRED 
# flag is given in the call).  This way unknown compiles are supported.
#######################################################################

IF (CMAKE_SYSTEM_NAME STREQUAL "Windows")
    SET(WINOPT True)
ELSE ()
    SET(WINOPT False)
ENDIF ()
#####################
### GENERAL FLAGS ###
#####################

# Free form
IF (COMPILER_OPTIONS STREQUAL "GNU")
    SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
        Fortran "-ffree-form" # GNU
        ) 
    # Allows for lines longer than 80 characters without truncation
    SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
        Fortran "-ffree-line-length-512" # GNU (gfortran)
        )
    # Sets the dialect standard but allow for all intrinsics
    SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
        Fortran "-std=gnu"
        )
    SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
        Fortran "-fPIC"
        )
ELSEIF (COMPILER_OPTIONS STREQUAL "LLVMFlang")
    SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
        Fortran "-ffree-form"
        )
    IF (NOT WINOPT)
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran "-fPIC"
            )
    ENDIF ()
ELSEIF (COMPILER_OPTIONS STREQUAL "Intel")
    # Disables right margin wrapping in list-directed output
    IF (WINOPT)
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran  "/wrap-margin-"   # Intel Windows    
        )
        # Aligns a variable to a specified boundary and offset
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran "/align:all /align:array64byte" # Intel Windows
        )
        # Enables changing the variable and array memory layout
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran "/Qpad" # Intel Windows
        )
    ELSE ()
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran  "-no-wrap-margin" # Intel
        )
        # Aligns a variable to a specified boundary and offset
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran "-align all -align array64byte" # Intel
        )
        # Enables changing the variable and array memory layout
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran "-pad" # Intel 
        )
        # Link the Math Kernel Library (-mkl is the old spelling, deprecated in ifx)
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
            Fortran "-qmkl" "-mkl" # Intel
        )
    ENDIF ()
ENDIF ()

IF (NOT WINOPT)
    SET_COMPILE_FLAG(CMAKE_FORTRAN_FLAGS "${CMAKE_FORTRAN_FLAGS}"
        Fortran "-fPIC"
        )
ENDIF()

IF (NOT WINOPT)
    IF (COMPILER_OPTIONS STREQUAL "Intel")
        # Use static Intel libraries (classic ifort only: ifx 2024 leaves the linker in static mode after -static-intel,
        # so every library after it, the system's libm and libdl and any shared library such as FFTW, fails to link, and
        # it does not know -static_mpi)
        IF (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
            SET_COMPILE_FLAG(CMAKE_Fortran_LINK_FLAGS "${CMAKE_Fortran_LINK_FLAGS}"
                Fortran "-static-intel"  # Intel
            )
            # Use static Intel MPI libraries
            SET_COMPILE_FLAG(CMAKE_Fortran_LINK_FLAGS "${CMAKE_Fortran_LINK_FLAGS}"
                Fortran "-static_mpi"  # Intel
            )
        ENDIF ()
        IF (USE_OPENMP)
            SET_COMPILE_FLAG(CMAKE_Fortran_LINK_FLAGS "${CMAKE_Fortran_LINK_FLAGS}"
                Fortran "-qopenmp-link=static"  # Intel
            )
        ENDIF (USE_OPENMP)
    ENDIF ()
ENDIF ()

IF (USE_SIMD)
    IF (COMPILER_OPTIONS STREQUAL "Intel")
        SET(MACHINE_CODE_VALUE "Host" CACHE STRING "Tells the compiler which processor features it may target, including which instruction sets and optimizations it may generate.")

        IF (MACHINE_CODE_VALUE STREQUAL "generic")
            SET(MACHINE_CODE_VALUE "SSE2" CACHE STRING "SSE2 is the safest option when compiling for non-host compatibility" FORCE)
        ENDIF()

        # Enables OpenMP SIMD compilation when OpenMP parallelization is disabled. 
        IF (NOT USE_OPENMP)
            IF (WINOPT) 
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "/Qopenmp- /Qopenmp-simd" # Intel
            )
            ELSE ()
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-qno-openmp -qopenmp-simd" # Intel
            )
            ENDIF ()     
        ENDIF (NOT USE_OPENMP)

        IF (WINOPT)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "/Qx${MACHINE_CODE_VALUE}" # Intel
            )
            # Generate an extended set of vector functions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "/Qvecabi:cmdtarget" # Intel Windows
            )
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "/Qsimd-honor-fp-model" # Intel
            )
        ELSE ()
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-x${MACHINE_CODE_VALUE}" # Intel
            )
            # Generate an extended set of vector functions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-vecabi=cmdtarget" # Intel
            )
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-qsimd-honor-fp-model" # Intel
            )
        ENDIF ()

    ELSEIF (COMPILER_OPTIONS STREQUAL "GNU")
        # Enables OpenMP SIMD compilation when OpenMP parallelization is disabled. 
        IF (NOT USE_OPENMP)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-fno-openmp -fopenmp-simd" # GNU
            )     
        ENDIF (NOT USE_OPENMP)

        SET(MACHINE_CODE_VALUE "native" CACHE STRING "Tells the compiler which processor features it may target, including which instruction sets and optimizations it may generate.")
        IF (MACHINE_CODE_VALUE STREQUAL "Host" OR MACHINE_CODE_VALUE STREQUAL "native")
            SET(MARCH_VALUE "native" CACHE STRING "value passed to -march=")
            SET(MTUNE_VALUE "native" CACHE STRING "value passed to -mtune=")
        ELSEIF (MACHINE_CODE_VALUE STREQUAL "generic")
            IF (CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
                SET(MARCH_VALUE "x86-64" CACHE STRING "value passed to -march=")
                SET(MTUNE_VALUE "generic" CACHE STRING "value passed to -mtune=")
            ELSEIF (CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|ARM64|aarch64)$")
                SET(MARCH_VALUE "armv8-a" CACHE STRING "value passed to -march=")
                SET(MTUNE_VALUE "generic" CACHE STRING "value passed to -mtune=")
            ENDIF ()
        ELSEIF (MACHINE_CODE_VALUE MATCHES "^x86-64(-v[234])?$")
            # An x86-64 ISA level: -march takes it, but -mtune only takes a CPU name, so tune for no CPU in particular
            SET(MARCH_VALUE "${MACHINE_CODE_VALUE}" CACHE STRING "value passed to -march=" )
            SET(MTUNE_VALUE "generic" CACHE STRING "value passed to -mtune=")
        ELSE ()
            SET(MARCH_VALUE "${MACHINE_CODE_VALUE}" CACHE STRING "value passed to -march=" )
            SET(MTUNE_VALUE "${MACHINE_CODE_VALUE}" CACHE STRING "value passed to -mtune=")
        ENDIF ()
        
        IF (APPLE)
            # gfortran for Apple silicon already targets and tunes for the Apple M1, the oldest CPU macOS on arm64 runs on;
            # -mtune=generic would only replace that tuning with one for no CPU in particular.
            IF (NOT MTUNE_VALUE STREQUAL "generic")
                SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                    Fortran "-mtune=${MTUNE_VALUE}" 
                )
            ENDIF ()
        ELSE ()
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-march=${MARCH_VALUE}" 
            )
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-mtune=${MTUNE_VALUE}" 
            )
        ENDIF ()
    ELSEIF (COMPILER_OPTIONS STREQUAL "LLVMFlang")
        IF (NOT USE_OPENMP)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-fopenmp-simd"
            )
        ENDIF ()
        SET(MACHINE_CODE_VALUE "native" CACHE STRING "Tells the compiler which processor features it may target, including which instruction sets and optimizations it may generate.")
        IF (MACHINE_CODE_VALUE STREQUAL "generic")
            IF (CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
                SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                    Fortran "-march=x86-64"
                )
            ENDIF ()
        ELSEIF (MACHINE_CODE_VALUE STREQUAL "Host" OR MACHINE_CODE_VALUE STREQUAL "native")
            IF (NOT APPLE)
                SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                    Fortran "-march=native"
                )
            ENDIF ()
        ELSEIF (NOT APPLE)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS}"
                Fortran "-march=${MACHINE_CODE_VALUE}"
            )
        ENDIF ()
    ENDIF ()
ENDIF (USE_SIMD)    

###################
### DEBUG FLAGS ###
###################
IF (CMAKE_BUILD_TYPE STREQUAL "DEBUG" OR CMAKE_BUILD_TYPE STREQUAL "TESTING" )
    # Disable optimizations
    IF (COMPILER_OPTIONS STREQUAL "Intel")
        IF (WINOPT)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran REQUIRED "/Od" # Intel Windows
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C REQUIRED "/0d"
            )
            # Turn on all warnings 
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/warn:all" # Intel Windows
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "/warn:all" # Intel Windows
            )
            # Tells the compiler to issue compile-time messages for nonstandard language elements (Fortran 2018).    
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/stand:f18"  # Intel Windows
            )  
            # Traceback
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/traceback"   # Intel Windows
            )
            # Check everything
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/check:all"      # Intel Windows
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "/check:all"      # Intel Windows
            )
            # Initializes matrices/arrays with NaN values
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/Qinit:snan,arrays" # Intel Windows
            )
            # Does not generate an interface block for each routine in a source file
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/nogen-interfaces" # Intel Windows
            )
            # Does not set denormal results from floating-point calculations to zero
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/Qftz-"  # Intel Windows
            )
            # Enables floating-point invalid, divide-by-zero, and overflow exceptions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/fpe-all:0"         # Intel Windows
            )
            # Enables floating-point invalid, divide-by-zero, and overflow exceptions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran  "/fpe:0" # Intel Windows
            )
            # Enables debug info
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/debug:all" # Intel Windows
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "/debug:all" # Intel Windows
            )
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/debug-parameters:all"  # Intel Windows
            )
            # Disables additional interprocedural optimizations for a single file compilation
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/Qip-"  # Intel Windows
            )
            # Disables prefetch insertion optimization
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "/Qopt-prefetch-"   # Intel Windows
            )
        ELSE ()
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran REQUIRED "-O0" # All compilers not on Windows
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C REQUIRED "-O0" # All compilers not on Windows
            )
            # Turn on all warnings 
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-warn all" # Intel
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "-Wall" # Intel
            )
            # Tells the compiler to issue compile-time messages for nonstandard language elements (Fortran 2018).    
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-stand f18"  # Intel
            )  
            # Traceback
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-traceback"   # Intel Group
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "-traceback"   # Intel Group
            )
            # Check everything. ifx (IntelLLVM) leaves out the uninitialized-variable check: it is built on MemorySanitizer, and
            # ifx 2024.1 crashes compiling collision_util.f90 with it
            IF (CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
                SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                    Fortran "-check all,nouninit"       # Intel LLVM
                )
            ELSE ()
                SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                    Fortran "-check all"       # Intel
                )
            ENDIF ()
            # Initializes matrices/arrays with NaN values
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-init=snan,arrays"  # Intel
            )
            # Does not generate an interface block for each routine in a source file
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-nogen-interfaces" # Intel
            )
            # Does not generate aposition independent executable
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-no-pie" # Intel
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "-no-pie" # Intel
            )
            # Does not set denormal results from floating-point calculations to zero
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-no-ftz" # Intel
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "-no-ftz" # Intel
            )
            # Enables floating-point invalid, divide-by-zero, and overflow exceptions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-fpe-all=0"         # Intel
            )
            # Enables floating-point invalid, divide-by-zero, and overflow exceptions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-fpe0"  # Intel 
            )
            # Enables debug info
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-debug all" # Intel
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "-debug all" # Intel
            )
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-debug-parameters all"  # Intel
            )
            # Disables additional interprocedural optimizations for a single file compilation
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-no-ip" # Intel
            )
            # Disables prefetch insertion optimization
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-qno-opt-prefetch" # Intel
            )
        ENDIF ()
    ELSEIF (COMPILER_OPTIONS STREQUAL "GNU")
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran REQUIRED "-Og" # GNU (gfortran)
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C REQUIRED "-Og" # GNU (gfortran)
        )
        # Turn on all warnings 
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-Wall"     # GNU
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C "-Wall"     # GNU
        )
        # This enables some extra warning flags that are not enabled by -Wall
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-Wextra" # GNU
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C "-Wextra" # GNU
        )
        # Disable the warning that arrays may be uninitialized, which comes up due to a known bug in gfortran
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-Wno-maybe-uninitialized" # GNU
        )
        # Disable the warning about unused dummy arguments. These primarily occur due to interface rules for type-bound procedures used in extendable types.
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-Wno-unused-dummy-argument" # GNU
        )
        # Traceback
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-fbacktrace"  # GNU (gfortran)
        )
        # # Check everything
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-fcheck=all" # GNU 
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C "-fcheck=all" # GNU 
        )
        # Check that stack growth does not jump over the guard page (replaces the deprecated -fstack-check)
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-fstack-clash-protection" # GNU
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C "-fstack-clash-protection" # GNU
        )
        # Initializes matrices/arrays with NaN values
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-finit-real=snan"   # GNU
        )
        # Generates non position-independent code
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-fno-PIE" # GNU
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C "-fno-PIE" # GNU
        )
        # Traps divide-by-zero and overflow. Not invalid, as the code uses NaN as a deliberate "not set" marker and
        # compares against it; not underflow, as gradual underflow is ordinary and harmless in long integrations.
        # The traps take effect in the swiftest executable, whose Fortran main program enables them.
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-ffpe-trap=zero,overflow" # GNU
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
            C "-ffpe-trap=zero,overflow" # GNU
        )
        # List of floating-point exceptions, whose flag status is printed to ERROR_UNIT when invoking STOP and ERROR STOP
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran "-ffpe-summary=all" # GNU
        )
    ELSEIF (COMPILER_OPTIONS STREQUAL "LLVMFlang")
        IF (WINOPT)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-O0"
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "/Od" "-O0"
            )
        ELSE ()
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran REQUIRED "-O0"
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C REQUIRED "-O0"
            )
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}"
                Fortran "-g"
            )
            SET_COMPILE_FLAG(CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG}"
                C "-Wall"
            )
        ENDIF ()
    ENDIF ()
ENDIF ()

#####################
### TESTING FLAGS ###
#####################

IF (CMAKE_BUILD_TYPE STREQUAL "TESTING" )
    # Optimizations
    IF (WINOPT AND COMPILER_OPTIONS STREQUAL "Intel")
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_TESTING "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran REQUIRED "/O3" # Intel Windows
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_TESTING "${CMAKE_C_FLAGS_DEBUG}"
            C REQUIRED "/O3" # Intel Windows
        )
    ELSE ()
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_TESTING "${CMAKE_Fortran_FLAGS_DEBUG}"
            Fortran REQUIRED "-O3" # All compilers not on Windows
        )
        SET_COMPILE_FLAG(CMAKE_C_FLAGS_TESTING "${CMAKE_C_FLAGS_DEBUG}"
            C REQUIRED "-O3" # All compilers not on Windows
        )
    ENDIF ()
ENDIF ()

#####################
### RELEASE FLAGS ###
#####################
# NOTE: agressive optimizations (-O3) are already turned on by default

IF (CMAKE_BUILD_TYPE STREQUAL "RELEASE" OR CMAKE_BUILD_TYPE STREQUAL "PROFILE")
    IF (COMPILER_OPTIONS STREQUAL "Intel")
        IF (WINOPT)
            # Unroll loops
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/Qunroll"    # Intel Windows
            )
            # Inline functions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/inline"       # Intel Windows
            )
            # Calls the Matrix Multiply library
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/Qopt-matmul" # Intel Windows
            )
            # No floating-point exceptions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/fp:except-"       # Intel Windows
            )
            # Generate fused multiply-add instructions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/Qfma" # Intel Windows
            )
            # Enables additional interprocedural optimizations for a single file compilation
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/Qip" # Intel Windows
            )
        ELSE ()
            # Unroll loops
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "-unroll"    # Intel
            )
            # Inline functions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "-inline"    # Intel
            )

            # Calls the Matrix Multiply library
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "-qopt-matmul" # Intel
            )
            # No floating-point exceptions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "-fp-model no-except" # Intel
            )

            # Generate fused multiply-add instructions
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "-fma"  # Intel
            )
            # Enables additional interprocedural optimizations for a single file compilation (classic ifort; ifx does not
            # support it)
            IF (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
                SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
                    Fortran "-ip"  # Intel
                )
            ENDIF ()
        ENDIF ()

    ELSEIF(COMPILER_OPTIONS STREQUAL "GNU")
        # Unroll loops
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
            Fortran "-funroll-loops" # GNU
        )
    ELSEIF(COMPILER_OPTIONS STREQUAL "LLVMFlang")
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
            Fortran REQUIRED "-O3"
        )
        SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_Fortran_FLAGS_RELEASE}"
            Fortran "-funroll-loops"
        )
    ENDIF ()
ENDIF ()
 
#####################
### MATH FLAGS ###
#####################
IF (COMPILER_OPTIONS STREQUAL "Intel")
    IF (WINOPT)
        # Some subroutines require more strict floating point operation optimizations for repeatability. The precise
        # model also gives precise division and square roots and honours parentheses.
        SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
            Fortran "/fp:precise" # Intel Windows 
        )
        SET_COMPILE_FLAG(IEEEMATH_FLAGS "${IEEEMATH_FLAGS}"
            Fortran "/fp:precise" # Intel Windows 
        )
        # Most subroutines can use aggressive optimization of floating point operations without problems.       
        SET_COMPILE_FLAG(FASTMATH_FLAGS "${FASTMATH_FLAGS}"
            Fortran "/fp:fast"       # Intel Windows
        )
        # Pairwise gravity kernels: allow SIMD associative reductions while preserving IEEE-accurate division and sqrt.
        SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
            Fortran "/fp:fast=1"
        )
        SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
            Fortran "/Qprec-div"
        )
        SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
            Fortran "/Qprec-sqrt"
        )
    ELSE ()
        # Some subroutines require more strict floating point operation optimizations for repeatability. The precise
        # model also gives precise division and square roots and honours parentheses.
        SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
            Fortran "-fp-model=precise" # Intel 
        )
        SET_COMPILE_FLAG(IEEEMATH_FLAGS "${IEEEMATH_FLAGS}"
            Fortran "-fp-model=precise" # Intel 
        )
        # Most subroutines can use aggressive optimization of floating point operations without problems.       
        SET_COMPILE_FLAG(FASTMATH_FLAGS "${FASTMATH_FLAGS}"
            Fortran "-fp-model=fast"       # Intel Windows
        )
        # Pairwise gravity kernels: allow SIMD associative reductions while preserving IEEE-accurate division and sqrt.
        SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
            Fortran "-fp-model=fast=1"
        )
        SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
            Fortran "-prec-div"
        )
        SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
            Fortran "-prec-sqrt"
        )
    ENDIF ()    
ELSEIF (COMPILER_OPTIONS STREQUAL "GNU")
    # Some subroutines require more strict floating point operation optimizations for repeatability: no reordering of
    # their arithmetic (compensated sums), exact division and square roots, NaN and signed zeros kept. This is GCC's
    # default, given explicitly so that a -ffast-math among the general flags (from FFLAGS, say) does not reorder
    # their arithmetic. Code that reads the floating point exception flags keeps GCC's default exception semantics too.
    SET_COMPILE_FLAG(IEEEMATH_FLAGS "${IEEEMATH_FLAGS}"
        Fortran "-fno-unsafe-math-optimizations" # GNU
    )
    # The rest may drop errno and the exception flags, which none of it reads: that lets the compiler inline the math
    # functions and vectorize loops with branches (the test particle checks, for one) without changing any value.
    SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
        Fortran "-fno-unsafe-math-optimizations" # GNU
    )
    SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
        Fortran "-fno-math-errno"
    )
    SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
        Fortran "-fno-trapping-math"
    )
    SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
        Fortran "-fno-signaling-nans"
    )
    # Most subroutines can use aggressive optimization of floating point operations without problems.       
    SET_COMPILE_FLAG(FASTMATH_FLAGS "${FASTMATH_FLAGS}"
        Fortran "-ffast-math"    # GNU
    )
    # Pairwise gravity kernels: allow SIMD vectorization of sqrt, merge, and associative reductions while
    # preserving IEEE-exact division, sqrt, and NaN/Inf handling (no -freciprocal-math or -ffinite-math-only).
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fno-signaling-nans"
    )
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fno-math-errno"
    )
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fno-trapping-math"
    )
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fno-signed-zeros"
    )
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fassociative-math"
    )
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fno-rounding-math"
    )
ELSEIF (COMPILER_OPTIONS STREQUAL "LLVMFlang")
    SET_COMPILE_FLAG(STRICTMATH_FLAGS "${STRICTMATH_FLAGS}"
        Fortran "-fno-fast-math"
    )
    SET_COMPILE_FLAG(IEEEMATH_FLAGS "${IEEEMATH_FLAGS}"
        Fortran "-fno-fast-math"
    )
    SET_COMPILE_FLAG(FASTMATH_FLAGS "${FASTMATH_FLAGS}"
        Fortran "-ffast-math"
    )
    # LLVM Flang auto-vectorizes !$omp simd reductions cleanly even under -fno-fast-math, keeping IEEE div/sqrt.
    SET_COMPILE_FLAG(SIMDMATH_FLAGS "${SIMDMATH_FLAGS}"
        Fortran "-fno-fast-math"
    )
ENDIF ()

# Debug mode always uses strict math, with the exception semantics its floating point traps need: STRICTMATH_FLAGS lets
# GCC assume no operation traps, so it could move one out of a region that turns the traps off
SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}" 
    Fortran ${IEEEMATH_FLAGS}
)

#####################
### PROFILE FLAGS ###
#####################
IF (CMAKE_BUILD_TYPE STREQUAL "PROFILE")
    IF (COMPILER_OPTIONS STREQUAL "Intel")
    # Omit -qopt-report=5 (/Qopt-report:5): Intel ifort 19.1.3 (fortcom) hits a heap-corruption ICE
    # on quad-precision norm2 in operator_mag.f90 when -qopenmp and -qopt-report >= 3 are combined.
        IF (WINOPT)
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "/O2 /traceback /Z7"    # Intel Windows
            )
        ELSE ()
            SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE}"
                Fortran "-O2 -pg -traceback -p -g3" # Intel
            )
        ENDIF ()
    ELSEIF (COMPILER_OPTIONS STREQUAL "GNU" OR COMPILER_OPTIONS STREQUAL "LLVMFlang")
    # Enables the optimization reports to be generated
    SET_COMPILE_FLAG(CMAKE_Fortran_FLAGS_PROFILE "${CMAKE_Fortran_FLAGS_RELEASE}"
        Fortran "-O2 -g -pg -fbacktrace" "-O2 -g"
        )
    ENDIF ()
ENDIF ()

SET(_SWIFTEST_FLAGS_SIGNATURE "${CMAKE_BUILD_TYPE};${COMPILER_OPTIONS};${MACHINE_CODE_VALUE};${USE_OPENMP};${USE_SIMD}")
SET(_SWIFTEST_FLAGS_CONFIGURED "${_SWIFTEST_FLAGS_SIGNATURE}" CACHE INTERNAL "Configured Swiftest compiler flag signature")
