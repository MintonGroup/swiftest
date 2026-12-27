# Copyright 2026 - David Minton
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest. 
# If not, see: https://www.gnu.org/licenses. 

# Communicate the version number and other build values to the source code. The template is the only file to edit: the
# module is generated into the build directory, so no generated file sits in src/ next to the sources.
set(BUILD_INFO_MODULE_IN ${SRC}/globals/build_info_module.f90.in)
set(BUILD_INFO_MODULE_OUT ${CMAKE_CURRENT_BINARY_DIR}/generated/build_info_module.f90)
CONFIGURE_FILE(${BUILD_INFO_MODULE_IN} ${BUILD_INFO_MODULE_OUT})

# Add the source files
SET(STRICT_MATH_FILES
            ${SRC}/arrow_io/arrow_io_module.f90
            ${SRC}/collision/collision_generate.f90
            ${SRC}/collision/collision_io.f90     
            ${SRC}/collision/collision_util.f90
            ${SRC}/fraggle/fraggle_generate.f90
            ${SRC}/fraggle/fraggle_util.f90
            ${SRC}/fraggle/fraggle_module.f90
            ${SRC}/helio/helio_drift.f90
            ${SRC}/helio/helio_fast.f90
            ${SRC}/helio/helio_gr.f90
            ${SRC}/helio/helio_kick.f90
            ${SRC}/helio/helio_step.f90
            ${SRC}/misc/lambda_function_module.f90
            ${SRC}/misc/param_yaml_module.f90
            ${SRC}/misc/laplace_coefficient_module.f90
            ${SRC}/misc/elliptic_module.f90
            ${SRC}/misc/rigid_body_module.f90
            ${SRC}/operator/operator_module.f90
            ${SRC}/operator/operator_cross.f90
            ${SRC}/operator/operator_mag.f90
            ${SRC}/operator/operator_unit.f90
            ${SRC}/rmvs/rmvs_kick.f90
            ${SRC}/rmvs/rmvs_step.f90
            ${SRC}/shgrav/shgrav_accel.f90
            ${SRC}/shgrav/shgrav_pot.f90
            ${SRC}/body_shape/body_shape_ellipsoid.f90
            ${SRC}/body_shape/body_shape_field.f90
            ${SRC}/body_shape/body_shape_mesh.f90
            ${SRC}/body_shape/body_shape_path.f90
            ${SRC}/swiftest/swiftest_shape.f90
            ${SRC}/swiftest/swiftest_arrow_store.f90
            ${SRC}/swiftest/swiftest_drift.f90    
            ${SRC}/swiftest/swiftest_gr.f90       
            ${SRC}/swiftest/swiftest_io.f90         
            ${SRC}/swiftest/swiftest_obl.f90    
            ${SRC}/swiftest/swiftest_orbel.f90
            ${SRC}/swiftest/swiftest_radiation.f90
            ${SRC}/swiftest/swiftest_damping.f90
            ${SRC}/swiftest/swiftest_figure.f90
            ${SRC}/swiftest/swiftest_spin.f90
            ${SRC}/swiftest/swiftest_step.f90
            ${SRC}/swiftest/swiftest_addon.f90
            ${SRC}/swiftest/swiftest_extension.f90
            ${SRC}/swiftest/swiftest_tides.f90
            ${SRC}/swiftest/swiftest_ext_pert.f90
            ${SRC}/symba/symba_drift.f90
            ${SRC}/symba/symba_fast.f90
            ${SRC}/symba/symba_gr.f90
            ${SRC}/symba/symba_kick.f90
            ${SRC}/symba/symba_step.f90
            ${SRC}/tu4/tu4_kick.f90
            ${SRC}/tu4/tu4_step.f90
            ${SRC}/ias15/ias15_kick.f90
            ${SRC}/ias15/ias15_step.f90
            ${SRC}/whm/whm_coord.f90
            ${SRC}/whm/whm_drift.f90
            ${SRC}/whm/whm_fast.f90
            ${SRC}/whm/whm_gr.f90
            ${SRC}/whm/whm_kick.f90
            ${SRC}/whm/whm_step.f90
            ${SRC}/ringmoons/ringmoons_step.f90
            ${SRC}/ringmoons/ringmoons_torque.f90
            ${SRC}/bindings/bindings_module.f90
)

SET(FAST_MATH_FILES
            ${BUILD_INFO_MODULE_OUT}
            ${SRC}/globals/globals_module.f90
            ${SRC}/base/base_module.f90
            ${SRC}/misc/io_progress_bar_module.f90
            ${SRC}/misc/omp_tuning_module.f90
            ${SRC}/encounter/encounter_module.f90
            ${SRC}/collision/collision_module.f90
            ${SRC}/walltime/walltime_module.f90
            ${SRC}/swiftest/swiftest_module.f90
            ${SRC}/whm/whm_module.f90
            ${SRC}/rmvs/rmvs_module.f90
            ${SRC}/helio/helio_module.f90
            ${SRC}/symba/symba_module.f90
            ${SRC}/tu4/tu4_module.f90
            ${SRC}/ias15/ias15_module.f90
            ${SRC}/shgrav/shgrav_module.f90
            ${SRC}/body_shape/body_shape_module.f90
            # ${SRC}/dust/dust_module.f90
            ${SRC}/ringmoons/ringmoons_module.f90
            ${SRC}/collision/collision_check.f90  
            ${SRC}/collision/collision_regime.f90   
            ${SRC}/collision/collision_resolve.f90  
            ${SRC}/encounter/encounter_check.f90
            ${SRC}/encounter/encounter_io.f90
            ${SRC}/encounter/encounter_util.f90
            ${SRC}/helio/helio_util.f90
            ${SRC}/rmvs/rmvs_discard.f90
            ${SRC}/rmvs/rmvs_encounter_check.f90
            ${SRC}/rmvs/rmvs_fast.f90
            ${SRC}/rmvs/rmvs_util.f90
            ${SRC}/swiftest/swiftest_discard.f90  
            ${SRC}/swiftest/swiftest_util.f90
            ${SRC}/swiftest/swiftest_driver.f90
            ${SRC}/symba/symba_discard.f90
            ${SRC}/symba/symba_encounter_check.f90
            ${SRC}/symba/symba_util.f90
            ${SRC}/walltime/walltime_implementations.f90
            ${SRC}/whm/whm_util.f90
            ${SRC}/tu4/tu4_util.f90
            ${SRC}/ias15/ias15_util.f90
            ${SRC}/ias15/ias15_collision.f90
            ${SRC}/ringmoons/ringmoons_util.f90
            ${SRC}/ringmoons/ringmoons_io.f90
)

# Code that reads the floating point exception flags
SET(IEEE_MATH_FILES
            ${SRC}/misc/solver_module.f90
)

SET(SIMD_MATH_FILES
            ${SRC}/swiftest/swiftest_kick.f90
)

SET(COARRAY_FILES
            ${SRC}/coarray/coarray_module.f90
            ${SRC}/coarray/coarray_clone.f90
            ${SRC}/coarray/coarray_collect.f90
            ${SRC}/coarray/coarray_scatter.f90
            ${SRC}/swiftest/swiftest_coarray.f90
)

SET(DRIVER_src ${SRC}/main/main.f90)

# Look for user-defined source file and replace the stub with it if it exists
SET(SWIFTEST_USER_FILE "${SWIFTEST_USER_DIR}/swiftest_user.f90")
SET(SWIFTEST_DEFAULT_USER_FILE "${CMAKE_SOURCE_DIR}/src/swiftest/swiftest_user.f90")
IF(EXISTS "${SWIFTEST_USER_FILE}")
  MESSAGE(STATUS "Using user-defined ${SWIFTEST_USER_FILE}")
  LIST(APPEND STRICT_MATH_FILES "${SWIFTEST_USER_FILE}")
ELSE()
  MESSAGE(STATUS "Using default ${SWIFTEST_DEFAULT_USER_FILE}")
  LIST(APPEND STRICT_MATH_FILES "${SWIFTEST_DEFAULT_USER_FILE}")
ENDIF()

# Combine all source files 
set(SWIFTEST_src ${FAST_MATH_FILES} ${STRICT_MATH_FILES} ${IEEE_MATH_FILES} ${SIMD_MATH_FILES})

STRING(TOUPPER "${CMAKE_BUILD_TYPE}" BT)

# Turn preprocessor on for all files
SET_SOURCE_FILES_PROPERTIES(${SWIFTEST_src} ${DRIVER_src} PROPERTIES Fortran_PREPROCESS ON)

#Set strict vs fast vs SIMD math flags
IF(BT STREQUAL "RELEASE" OR BT STREQUAL "PROFILE")
   SET_PROPERTY(SOURCE ${STRICT_MATH_FILES} APPEND_STRING PROPERTY COMPILE_FLAGS "${STRICTMATH_FLAGS}")
   SET_PROPERTY(SOURCE ${IEEE_MATH_FILES} APPEND_STRING PROPERTY COMPILE_FLAGS "${IEEEMATH_FLAGS}")
   SET_PROPERTY(SOURCE ${FAST_MATH_FILES} APPEND_STRING PROPERTY COMPILE_FLAGS "${FASTMATH_FLAGS}")
   SET_PROPERTY(SOURCE ${SIMD_MATH_FILES} APPEND_STRING PROPERTY COMPILE_FLAGS "${SIMDMATH_FLAGS}")
ENDIF()

IF(BT STREQUAL "DEBUG")
   ADD_DEFINITIONS(-DDEBUG)
ELSEIF(BT STREQUAL "PROFILE")
   ADD_DEFINITIONS(-DPROFILE)
ENDIF()

# Define the executable name
SET(SWIFTEST_EXE swiftest_exe)
ADD_EXECUTABLE(${SWIFTEST_EXE} ${DRIVER_src})
SET_PROPERTY(TARGET ${SWIFTEST_EXE} PROPERTY OUTPUT_NAME swiftest)

IF (USE_COARRAY)
    SET(SWIFTEST_EXE_CAF swiftest_exe_caf)
    ADD_EXECUTABLE(${SWIFTEST_EXE_CAF} ${DRIVER_src})
    SET_PROPERTY(TARGET ${SWIFTEST_EXE_CAF} PROPERTY OUTPUT_NAME swiftest_caf)
ENDIF()

IF (SWIFTEST_BUILD_V3)
    SET(SWIFTEST_EXE_V3 swiftest_exe_x86_64_v3)
    ADD_EXECUTABLE(${SWIFTEST_EXE_V3} ${DRIVER_src})
    SET_PROPERTY(TARGET ${SWIFTEST_EXE_V3} PROPERTY OUTPUT_NAME swiftest_x86_64_v3)
ENDIF()

#####################################################
# Add the needed libraries 
#####################################################
# Compile portable C fenv helpers in an isolated OBJECT library so Fortran-specific flags and preprocessors are not
# applied to C sources (especially important when C=MSVC and Fortran=Flang/ifx on Windows).
ADD_LIBRARY(swiftest_fenv_compat OBJECT ${SRC}/misc/fenv_compat.c ${SRC}/misc/swiftest_cwd.c)
SET_TARGET_PROPERTIES(swiftest_fenv_compat PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    C_STANDARD 99
    C_STANDARD_REQUIRED ON
)

# Machine-learned collision models of Cambioni et al. (2019) and Emsenhuber et al. (2020), vendored from collresolve
ADD_LIBRARY(swiftest_collresolve_c OBJECT
    ${SRC}/collision/vendor/collresolve/cambioni2019/accretion_efficiency.c
    ${SRC}/collision/vendor/collresolve/cambioni2019/collision_classifier.c
    ${SRC}/collision/vendor/collresolve/cambioni2019/orbital_hnr.c
)
SET_TARGET_PROPERTIES(swiftest_collresolve_c PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    C_STANDARD 99
    C_STANDARD_REQUIRED ON
)
# Apple Clang's SLP vectorizer pairs the two output divisions of the accretion efficiency into one two-lane divide whose
# unused lane divides by zero. The result is discarded, but IEEE_DIVIDE_BY_ZERO stays raised and the solver reports it at
# exit (#240). Turning that vectorizer off for this one file leaves the results bit-identical.
IF (CMAKE_C_COMPILER_ID STREQUAL "AppleClang")
    SET_PROPERTY(SOURCE ${SRC}/collision/vendor/collresolve/cambioni2019/accretion_efficiency.c
                 APPEND PROPERTY COMPILE_OPTIONS -fno-slp-vectorize)
ENDIF ()

ADD_LIBRARY(swiftest_arrow_c OBJECT
    ${SRC}/arrow_io/swiftest_arrow_c.c
    ${SRC}/arrow_io/vendor/nanoarrow.c
    ${SRC}/arrow_io/vendor/nanoarrow_ipc.c
    ${SRC}/arrow_io/vendor/flatcc.c
)
TARGET_INCLUDE_DIRECTORIES(swiftest_arrow_c PRIVATE ${SRC}/arrow_io ${SRC}/arrow_io/vendor)
SET_TARGET_PROPERTIES(swiftest_arrow_c PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    C_STANDARD 99
    C_STANDARD_REQUIRED ON
)
IF (MSVC)
    TARGET_COMPILE_DEFINITIONS(swiftest_arrow_c PRIVATE _CRT_SECURE_NO_WARNINGS)
ENDIF ()

# Create a library from the source files, except the driver
ADD_LIBRARY(${SWIFTEST_LIBRARY} ${SWIFTEST_src} $<TARGET_OBJECTS:swiftest_fenv_compat> $<TARGET_OBJECTS:swiftest_arrow_c> $<TARGET_OBJECTS:swiftest_collresolve_c>)
IF (USE_COARRAY)
    ADD_LIBRARY(${SWIFTEST_LIBRARY_CAF} ${SWIFTEST_src} ${COARRAY_FILES} $<TARGET_OBJECTS:swiftest_fenv_compat> $<TARGET_OBJECTS:swiftest_arrow_c> $<TARGET_OBJECTS:swiftest_collresolve_c>)
    TARGET_COMPILE_DEFINITIONS(${SWIFTEST_LIBRARY_CAF} PUBLIC -DCOARRAY)
    TARGET_COMPILE_DEFINITIONS(${SWIFTEST_EXE_CAF} PUBLIC -DCOARRAY)
    SET_PROPERTY(TARGET ${SWIFTEST_LIBRARY_CAF} PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_caf)
    SET_PROPERTY(TARGET ${SWIFTEST_EXE_CAF} PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_caf)
    TARGET_INCLUDE_DIRECTORIES(${SWIFTEST_LIBRARY_CAF} PUBLIC ${CMAKE_BINARY_DIR}/mod_caf)
ENDIF()

IF (SWIFTEST_BUILD_V3)
    ADD_LIBRARY(${SWIFTEST_LIBRARY_V3} ${SWIFTEST_src} $<TARGET_OBJECTS:swiftest_fenv_compat> $<TARGET_OBJECTS:swiftest_arrow_c> $<TARGET_OBJECTS:swiftest_collresolve_c>)
    # The same sources compiled again for x86-64-v3: this -march comes after the generic one among the flags, so it wins.
    # The C sources are shared with the generic library.
    FOREACH (t ${SWIFTEST_LIBRARY_V3} ${SWIFTEST_EXE_V3})
        TARGET_COMPILE_OPTIONS(${t} PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:-march=x86-64-v3>)
        SET_PROPERTY(TARGET ${t} PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_x86_64_v3)
    ENDFOREACH ()
    TARGET_INCLUDE_DIRECTORIES(${SWIFTEST_LIBRARY_V3} PUBLIC ${CMAKE_BINARY_DIR}/mod_x86_64_v3)
ENDIF()

# Every library built from the Swiftest sources (generic, x86-64-v3, coarray) and every executable, which the settings
# below apply to alike
SET(SWIFTEST_LIBRARIES ${SWIFTEST_LIBRARY})
SET(SWIFTEST_EXES ${SWIFTEST_EXE})
IF (SWIFTEST_BUILD_V3)
    LIST(APPEND SWIFTEST_LIBRARIES ${SWIFTEST_LIBRARY_V3})
    LIST(APPEND SWIFTEST_EXES ${SWIFTEST_EXE_V3})
ENDIF ()
IF (USE_COARRAY)
    LIST(APPEND SWIFTEST_LIBRARIES ${SWIFTEST_LIBRARY_CAF})
    LIST(APPEND SWIFTEST_EXES ${SWIFTEST_EXE_CAF})
ENDIF ()

FOREACH (t ${SWIFTEST_LIBRARIES} ${SWIFTEST_EXES})
    IF(USE_OPENMP OR USE_SIMD)
        TARGET_LINK_LIBRARIES(${t} PUBLIC SHTOOLS::parallel)
        SET_PROPERTY(TARGET ${t} APPEND_STRING PROPERTY COMPILE_FLAGS "${OpenMP_Fortran_FLAGS} ")
        # On Windows with LLVMFlang, CMake invokes lld-link.exe directly (CMAKE_Fortran_LINK_MODE=LINKER), which rejects
        # compiler driver flags like -fopenmp; link the discovered OpenMP import library instead.
        IF (OpenMP_Fortran_LIBRARIES)
            TARGET_LINK_LIBRARIES(${t} PUBLIC ${OpenMP_Fortran_LIBRARIES})
        ENDIF ()
        IF (NOT (WIN32 AND COMPILER_OPTIONS STREQUAL "LLVMFlang"))
            SET_PROPERTY(TARGET ${t} APPEND_STRING PROPERTY LINK_FLAGS "${OpenMP_Fortran_FLAGS} ")
        ENDIF ()
    ELSE ()
        TARGET_LINK_LIBRARIES(${t} PUBLIC SHTOOLS::serial)
    ENDIF()
ENDFOREACH ()

FOREACH (t ${SWIFTEST_LIBRARIES})
    TARGET_LINK_LIBRARIES(${t} PUBLIC BLAS::BLAS LAPACK::LAPACK FFTW3::FFTW3)
ENDFOREACH ()

IF(USE_COARRAY)
    SET_PROPERTY(TARGET ${SWIFTEST_LIBRARY_CAF} ${SWIFTEST_EXE_CAF} APPEND_STRING PROPERTY COMPILE_FLAGS "${COARRAY_Fortran_FLAGS} ")
    SET_PROPERTY(TARGET ${SWIFTEST_LIBRARY_CAF} ${SWIFTEST_EXE_CAF} APPEND_STRING PROPERTY LINK_FLAGS "${COARRAY_Fortran_FLAGS} ")
    TARGET_LINK_LIBRARIES(${SWIFTEST_LIBRARY_CAF} PUBLIC OpenCoarrays::caf_mpi)
    IF (TARGET MPI::MPI_Fortran AND NOT COARRAY_USES_SHMEM)
        TARGET_LINK_LIBRARIES(${SWIFTEST_LIBRARY_CAF} PUBLIC MPI::MPI_Fortran)
    ENDIF()
ENDIF(USE_COARRAY)

TARGET_LINK_LIBRARIES(${SWIFTEST_EXE} PUBLIC ${SWIFTEST_LIBRARY})
IF (SWIFTEST_BUILD_V3)
    TARGET_LINK_LIBRARIES(${SWIFTEST_EXE_V3} PUBLIC ${SWIFTEST_LIBRARY_V3})
ENDIF()
IF (USE_COARRAY)
    TARGET_LINK_LIBRARIES(${SWIFTEST_EXE_CAF} PUBLIC ${SWIFTEST_LIBRARY_CAF})
ENDIF()


# Check to see if the compiler allows for local-spec in do concurrent statements. Set a preprocessor variable if it does
SET(TESTFILE "${CMAKE_BINARY_DIR}/${CMAKE_FILES_DIRECTORY}")
SET(TESTFILE "${TESTFILE}/CMakeTmp/testFortranDoConcurrentLoc.f90")
FILE(WRITE "${TESTFILE}"
"
program TestDoConcurrentLoc
integer :: i
real,dimension(10) :: a
do concurrent(i = 1:10) shared(a)
   a(i) = i 
end do
end program TestDoConcurrentLoc
")
IF (NOT DEFINED DOCONLOC_WORKS)
    TRY_COMPILE(DOCONLOC_WORKS ${CMAKE_BINARY_DIR} ${TESTFILE} COMPILE_DEFINITIONS "${CMAKE_Fortran_FLAGS}" OUTPUT_VARIABLE OUTPUT)
ENDIF ()

IF (DOCONLOC_WORKS)
    MESSAGE(STATUS "DO CONCURRENT supports locality-spec")
    FOREACH (t ${SWIFTEST_LIBRARIES} ${SWIFTEST_EXES})
        TARGET_COMPILE_DEFINITIONS(${t} PRIVATE -DDOCONLOC)
    ENDFOREACH ()
ELSE ()
    MESSAGE(STATUS "DO CONCURRENT does not support locality-spec")
ENDIF (DOCONLOC_WORKS)

# Check to see if quad precision is supported
SET(TESTFILE "${CMAKE_BINARY_DIR}/${CMAKE_FILES_DIRECTORY}")
SET(TESTFILE "${TESTFILE}/CMakeTmp/testFortranQuadPrecisionReal.f90")
FILE(WRITE "${TESTFILE}"
"
module TestQuadPrecisionReal
  use, intrinsic :: iso_c_binding 
  use, intrinsic :: iso_fortran_env, only: real128
  integer, parameter :: DP = c_double  
  integer, parameter :: QP = real128
  interface foo
    module procedure foo_DP
    module procedure foo_QP
  end interface foo
  contains
   subroutine foo_DP(x)
    implicit none
    real(DP), intent(in) :: x
    write(*,*) 'double', x
    return
  end subroutine foo_DP
  subroutine foo_QP(x)
    implicit none
    real(QP), intent(in) :: x
    write(*,*) 'quad', x
    return
  end subroutine foo_QP
end module TestQuadPrecisionReal

program test
   use TestQuadPrecisionReal
   real(QP) :: v(2) = [1.0_QP, 1.0_QP]
   real(QP) :: x
   x = norm2(v)
   call foo(x)
end program test

")
IF (NOT DEFINED QUADPREC)
    TRY_COMPILE(QUADPREC ${CMAKE_BINARY_DIR} ${TESTFILE} COMPILE_DEFINITIONS "${CMAKE_Fortran_FLAGS}" OUTPUT_VARIABLE OUTPUT)
ENDIF ()
IF (QUADPREC)
    MESSAGE(STATUS "Quad precision real is supported")
    FOREACH (t ${SWIFTEST_LIBRARIES} ${SWIFTEST_EXES})
        TARGET_COMPILE_DEFINITIONS(${t} PRIVATE -DQUADPREC)
    ENDFOREACH ()
ELSE ()
    MESSAGE(STATUS "Quad precision real is not supported")
ENDIF ()

IF (CMAKE_SYSTEM_NAME STREQUAL "Linux")
    SET_PROPERTY(TARGET ${SWIFTEST_LIBRARIES} APPEND_STRING PROPERTY LINK_FLAGS  "-Wl,-z,noexecstack")
    IF (USE_COARRAY)
        SET_PROPERTY(TARGET ${SWIFTEST_LIBRARY_CAF} PROPERTY POSITION_INDEPENDENT_CODE TRUE)
    ENDIF()
ENDIF()


# Define the install locations
INSTALL(TARGETS ${SWIFTEST_EXES} ${SWIFTEST_LIBRARIES}
    RUNTIME DESTINATION ${INSTALL_BINDIR}
    LIBRARY DESTINATION ${INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${INSTALL_LIBDIR}
    INCLUDES DESTINATION ${INSTALL_INCLUDEDIR}
)
