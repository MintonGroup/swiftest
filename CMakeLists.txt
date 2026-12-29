# Copyright 2026 - David Minton
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest. 
# If not, see: https://www.gnu.org/licenses. 

# CMake project file for Swiftest
##################################################
# Define the project and the depencies that it has
##################################################
CMAKE_MINIMUM_REQUIRED(VERSION 3.23.1...3.30.2)
IF (SKBUILD)
    SET(VERSION ${SKBUILD_PROJECT_VERSION})
    SET(PROJECT_NAME ${SKBUILD_PROJECT_NAME})
ELSE ()
    SET(VERSION "0.0.0")
    STRING(TIMESTAMP DATESTR "%Y%m%d-%s")
    SET(SKBUILD_PROJECT_VERSION_FULL "CUSTOM BUILD ${DATESTR}")
    SET(PROJECT_NAME "swiftest" CACHE STRING "Name of project")
ENDIF()
MESSAGE(STATUS "Building ${PROJECT_NAME} version ${SKBUILD_PROJECT_VERSION_FULL}")

SET(SKBUILD_SCRIPTS_DIR "${CMAKE_SOURCE_DIR}/bin" CACHE STRING "Install location of binary executable")

IF (SKBUILD)
    set(ENV_PREFIX "$ENV{PREFIX}")
    string(REPLACE "<ENV_PREFIX>" "${ENV_PREFIX}" CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}")
ENDIF ()

IF(DEFINED ENV{CIBUILDWHEEL})
    SET(CIBUILDWHEEL ON)
ENDIF()

# Check for a Fortran compiler 
IF(DEFINED ENV{FC})
    SET(CMAKE_Fortran_COMPILER $ENV{FC} CACHE STRING "Fortran compiler")
    MESSAGE(STATUS "Using Fortran compiler defined by FC: ${CMAKE_Fortran_COMPILER}")
ELSEIF(NOT CMAKE_Fortran_COMPILER)
    # If FC is not set, search for the Fortran compilers in the specified order.
    FIND_PROGRAM(Fortran_COMPILER
               NAMES gfortran gfortran-16 gfortran-15 gfortran-14 gfortran-13 ifx ifort flang flang-new mpiifort
               DOC "Fortran compiler")

    # If a compiler is found, set it as the Fortran compiler.
    IF(Fortran_COMPILER)
        SET(CMAKE_Fortran_COMPILER ${Fortran_COMPILER} CACHE STRING "Fortran compiler")
    ELSE()
        MESSAGE(FATAL_ERROR "No suitable Fortran compiler was found.")
    ENDIF()
ENDIF()
MESSAGE(STATUS "Using Fortran compiler: ${CMAKE_Fortran_COMPILER}")

IF(DEFINED ENV{CC})
    SET(CMAKE_C_COMPILER $ENV{CC} CACHE STRING "C compiler")
ELSEIF(NOT CMAKE_C_COMPILER AND (APPLE OR UNIX))
    # If CC is not set, search for the C compilers in the specified order on Unix/macOS.
    # On Windows, let PROJECT(...) detect MSVC cl.exe automatically.
    IF (APPLE)
        FIND_PROGRAM(C_COMPILER
               NAMES clang gcc
               DOC "C compiler")
    ELSEIF(UNIX)
        FIND_PROGRAM(C_COMPILER
               NAMES gcc clang icc mpiicc
               DOC "C compiler")
    ENDIF()
    # If a compiler is found, set it as the C compiler.
    IF(C_COMPILER)
        SET(CMAKE_C_COMPILER ${C_COMPILER} CACHE STRING "C compiler")

    ELSE()
        MESSAGE(FATAL_ERROR "No suitable C compiler was found.")
    ENDIF()
ENDIF()
MESSAGE(STATUS "Using C compiler: ${CMAKE_C_COMPILER}")

IF(DEFINED ENV{CXX})
    SET(CMAKE_CXX_COMPILER $ENV{CXX} CACHE STRING "C++ compiler")
ELSEIF(NOT CMAKE_CXX_COMPILER AND (APPLE OR UNIX))
    # If CXX is not set, search for the C++ compilers in the specified order on Unix/macOS.
    # On Windows, let PROJECT(...) detect MSVC cl.exe automatically.
    IF (APPLE)
        FIND_PROGRAM(CXX_COMPILER
               NAMES clang++ g++
               DOC "C++ compiler")
    ELSEIF(UNIX)
        FIND_PROGRAM(CXX_COMPILER
               NAMES g++ clang++ icpc mpiicpc
               DOC "C++ compiler")
    ENDIF()
    # If a compiler is found, set it as the C++ compiler.
    IF(CXX_COMPILER)
        SET(CMAKE_CXX_COMPILER ${CXX_COMPILER} CACHE STRING "C++ compiler")
    ELSE()
        MESSAGE(FATAL_ERROR "No suitable C++ compiler was found.")
    ENDIF()
ENDIF()
MESSAGE(STATUS "Using C++ compiler: ${CMAKE_CXX_COMPILER}")

PROJECT(${PROJECT_NAME} LANGUAGES C CXX Fortran VERSION ${VERSION})

# The following section is modified from Numpy f2py documentation
IF(PROJECT_SOURCE_DIR STREQUAL PROJECT_BINARY_DIR)
    MESSAGE(FATAL_ERROR "In-source builds not allowed. Please make a new directory (called a build directory) and run CMake from there.\n")
ENDIF()

OPTION(SWIFTEST_BUILD_PYTHON "Build the Python extension" ON)
IF(SWIFTEST_BUILD_PYTHON)
    # Query whether the active Python interpreter is a free-threaded build (Py_GIL_DISABLED=1).
    # Do not cache PY_GIL_DISABLED so shared SKBUILD_BUILD_DIR builds switch cleanly between
    # Stable ABI (cp311-abi3) and free-threaded (cp314t, cp315t) interpreters.
    IF(Python_EXECUTABLE)
        EXECUTE_PROCESS(
            COMMAND "${Python_EXECUTABLE}" -c "import sysconfig; print(1 if sysconfig.get_config_var('Py_GIL_DISABLED') else 0)"
            OUTPUT_VARIABLE PY_GIL_DISABLED
            OUTPUT_STRIP_TRAILING_WHITESPACE
        )
    ENDIF()

    IF(NOT PY_GIL_DISABLED AND NOT "${SKBUILD_SABI_VERSION}" STREQUAL "")
        UNSET(Python_LIBRARY CACHE)
        UNSET(Python3_LIBRARY CACHE)
        UNSET(PYTHON_LIBRARY CACHE)
        UNSET(Python_FIND_ABI CACHE)
        UNSET(Python3_FIND_ABI CACHE)
        FIND_PACKAGE(Python COMPONENTS Interpreter Development.SABIModule REQUIRED)
    ELSE()
        UNSET(Python_SABI_LIBRARY CACHE)
        UNSET(Python3_SABI_LIBRARY CACHE)
        FIND_PACKAGE(Python COMPONENTS Interpreter Development.Module REQUIRED)
    ENDIF()

    EXECUTE_PROCESS(
        COMMAND "${Python_EXECUTABLE}" -c "import sysconfig; print(1 if sysconfig.get_config_var('Py_GIL_DISABLED') else 0)"
        OUTPUT_VARIABLE PY_GIL_DISABLED
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
ENDIF()

# Set some options the user may choose
OPTION(USE_COARRAY "Use Coarray Fortran for parallelization of test particles" OFF)
OPTION(USE_OPENMP "Use OpenMP for parallelization" ON)
OPTION(USE_SIMD "Use SIMD vectorization" ON)
OPTION(BUILD_SHARED_LIBS "Build using shared libraries" ON)
SET(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Define the paths to the source code and python files
SET(SRC "${CMAKE_SOURCE_DIR}/src")
SET(PY "${CMAKE_SOURCE_DIR}/swiftest")

# Make sure paths are correct for Unix or Windows style
FILE(TO_CMAKE_PATH ${SRC} SRC)
FILE(TO_CMAKE_PATH ${PY} PY)

INCLUDE(GNUInstallDirs)
IF (SKBUILD)
    SET(CMAKE_LIBRARY_PATH "${CMAKE_CURRENT_BINARY_DIR}/deps/usr/lib")
    SET(INSTALL_INCLUDEDIR ${SKBUILD_HEADERS_DIR}) 
    SET(INSTALL_PYPROJ ${SKBUILD_PLATLIB_DIR}/${PROJECT_NAME}) 
    SET(INSTALL_BINDIR ${INSTALL_PYPROJ})
    # The following is needed so that the shared libraries get installed into the correct place. cibuildwheel behaves differently 
    # than just running pip install directly. When running pip install directly, the libraries will be installed to the environment's
    # lib directory by specifing ${SKBUILD_DATA_DIR}/lib as the library directory. 
    # However, when running cibuildwheel, the libraries are repaired and placed in a special directory of all libraries
    # that are packed up into the wheel. Currently, cibuildwheel cannot find the compiled libraries if they are installed to there,
    # so we need to make sure the rpath is set to the original build directory so that the library repair step can reset the rpaths
    # when running cibuildwheel.
    IF (CIBUILDWHEEL)
        SET(INSTALL_LIBDIR ${CMAKE_BINARY_DIR}/lib)
        SET(CMAKE_INSTALL_RPATH "${INSTALL_LIBDIR}")
    ELSE()
        SET(INSTALL_LIBDIR ${INSTALL_BINDIR})
        IF (APPLE)
            SET(CMAKE_INSTALL_RPATH "@loader_path;${INSTALL_LIBDIR}")
        ELSEIF (LINUX)
            SET(CMAKE_INSTALL_RPATH "$ORIGIN;${INSTALL_LIBDIR}")
        ENDIF ()
    ENDIF()
ELSE ()
    SET(INSTALL_INCLUDEDIR ${CMAKE_INSTALL_INCLUDEDIR})
    SET(INSTALL_PYPROJ ${PY})
    SET(INSTALL_BINDIR ${CMAKE_INSTALL_BINDIR})
    SET(INSTALL_LIBDIR ${CMAKE_INSTALL_LIBDIR})
ENDIF ()

IF (CMAKE_SYSTEM_NAME STREQUAL "Windows")
    # Export all Fortran module symbols and bind(C) entrypoints from swiftest.dll so CMake generates swiftest.lib
    # for swiftest.exe and swiftest.core without requiring compiler-specific DLLEXPORT directives in Fortran sources.
    SET(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
    IF (NOT CIBUILDWHEEL)
        SET(INSTALL_LIBDIR ${INSTALL_BINDIR})
    ENDIF()
ENDIF()

IF (APPLE)
    # Reserve Mach-O header padding so install_name_tool / delocate can rewrite @rpath load commands cleanly.
    ADD_LINK_OPTIONS(-Wl,-headerpad_max_install_names)
ENDIF()

MESSAGE(STATUS "INSTALL_BINDIR: ${INSTALL_BINDIR}")
MESSAGE(STATUS "INSTALL_LIBDIR: ${INSTALL_LIBDIR}")
MESSAGE(STATUS "INSTALL_INCLUDEDIR: ${INSTALL_INCLUDEDIR}")
MESSAGE(STATUS "INSTALL_PYPROJ: ${INSTALL_PYPROJ}")
MESSAGE(STATUS "CMAKE_INSTALL_RPATH: ${CMAKE_INSTALL_RPATH}")
SET(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# Have the .mod files placed in the include folder
SET(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)

# Add our local CMake modules to the module ldpath
FILE(TO_CMAKE_PATH "${CMAKE_SOURCE_DIR}/cmake/Modules" LOCAL_MODULE_PATH)
LIST(APPEND CMAKE_MODULE_PATH ${LOCAL_MODULE_PATH})

# Add in the external dependency libraries 
IF (CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
    SET(COMPILER_OPTIONS "Intel" CACHE STRING "Compiler identified as Intel")
ELSEIF (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    # gfortran 12 and older stop with internal compiler errors on Swiftest's object-oriented code
    IF (CMAKE_Fortran_COMPILER_VERSION VERSION_LESS 13)
        MESSAGE(FATAL_ERROR "gfortran ${CMAKE_Fortran_COMPILER_VERSION} is too old: Swiftest needs gfortran 13 or newer. "
                            "Point FC at a newer gfortran (for example FC=gfortran-14) and use a new build directory.")
    ENDIF ()
    SET(COMPILER_OPTIONS "GNU" CACHE STRING "Compiler identified as gfortran")
ELSEIF (CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang" OR CMAKE_Fortran_COMPILER_ID STREQUAL "Flang")
    SET(COMPILER_OPTIONS "LLVMFlang" CACHE STRING "Compiler identified as LLVM Flang")
ELSE ()
    MESSAGE(FATAL_ERROR "Compiler ${CMAKE_Fortran_COMPILER_ID} not recognized!") 
ENDIF ()

IF (COMPILER_OPTIONS STREQUAL "GNU" OR COMPILER_OPTIONS STREQUAL "LLVMFlang")
    IF (APPLE)
        SET(BLA_VENDOR "Apple" CACHE STRING "BLAS vendor")
    ELSE ()
        SET(BLA_VENDOR "OpenBLAS" CACHE STRING "BLAS vendor")
    ENDIF ()
ELSEIF (COMPILER_OPTIONS STREQUAL "Intel")
    SET(BLA_VENDOR "Intel10_64lp" CACHE STRING "BLAS vendor")
ENDIF()
SET(BLA_STATIC OFF)
FIND_PACKAGE(BLAS REQUIRED)
FIND_PACKAGE(LAPACK REQUIRED)
FIND_PACKAGE(FFTW3 REQUIRED)

FIND_PACKAGE(SHTOOLS REQUIRED)
IF (USE_COARRAY)
    MESSAGE(STATUS "Building with Coarray support")
    FIND_PACKAGE(Coarray_Fortran REQUIRED)
ENDIF()

MESSAGE(STATUS "CMAKE_SYSTEM_PROCESSOR: " ${CMAKE_SYSTEM_PROCESSOR})
#####################################
# Tell how to install this executable
#####################################
IF(MSVC)
    SET(CMAKE_INSTALL_PREFIX "C:\\Program Files\\swiftest")
    FILE(TO_CMAKE_PATH ${CMAKE_INSTALL_PREFIX} CMAKE_INSTALL_PREFIX)
    SET(CMAKE_INSTALL_PREFIX ${CMAKE_INSTALL_PREFIX} CACHE PATH "Path for install")
ELSE()
    SET(CMAKE_INSTALL_PREFIX /usr/local CACHE PATH "Path for install")
ENDIF()

# Set the name of the swiftest library
SET(SWIFTEST_LIBRARY ${PROJECT_NAME})
IF (USE_COARRAY)
    SET(SWIFTEST_LIBRARY_CAF ${SWIFTEST_LIBRARY}_caf)
ENDIF()

# Wheels are built for any CPU of their architecture (MACHINE_CODE_VALUE=generic). On x86-64 they also carry a copy of
# the library and executable built for x86-64-v3 (AVX2, FMA and BMI2, which Intel CPUs have had since Haswell and AMD
# CPUs since Excavator), which the Python package runs instead on CPUs that have those instructions (swiftest/_cpu.py).
OPTION(SWIFTEST_X86_64_V3 "Also build an x86-64-v3 copy of the library and executable (x86-64 Linux and Windows)" OFF)
SET(SWIFTEST_BUILD_V3 FALSE)
IF (SWIFTEST_X86_64_V3)
    IF (APPLE OR NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
        MESSAGE(STATUS "SWIFTEST_X86_64_V3 is for x86-64 Linux and Windows: no x86-64-v3 copy is built")
    ELSEIF (NOT COMPILER_OPTIONS MATCHES "^(GNU|LLVMFlang)$")
        MESSAGE(STATUS "SWIFTEST_X86_64_V3 needs gfortran or LLVM Flang: no x86-64-v3 copy is built")
    ELSE ()
        SET(SWIFTEST_BUILD_V3 TRUE)
        SET(SWIFTEST_LIBRARY_V3 ${SWIFTEST_LIBRARY}_x86_64_v3)
        MESSAGE(STATUS "Also building an x86-64-v3 copy of the library and executable")
    ENDIF ()
ENDIF ()

INCLUDE(SetParallelizationLibrary)

INCLUDE(SetSwiftestFlags) 

SET(SWIFTEST_USER_DIR "${CMAKE_SOURCE_DIR}/src/user" CACHE PATH "Path to user-defined source directory")

# The source for the SWIFTEST binary and have it placed in the bin folder
ADD_SUBDIRECTORY(${SRC} ${CMAKE_INSTALL_BINDIR})
IF(SWIFTEST_BUILD_PYTHON)
    ADD_SUBDIRECTORY(${PY})
ENDIF()
IF(UNIX AND NOT SKBUILD)
    INSTALL(FILES docs/swiftest.1 DESTINATION ${CMAKE_INSTALL_MANDIR}/man1)
ENDIF()

# Add a distclean target to the Makefile
ADD_CUSTOM_TARGET(distclean 
    COMMAND ${CMAKE_COMMAND} -P "${CMAKE_SOURCE_DIR}/distclean.cmake"
)
