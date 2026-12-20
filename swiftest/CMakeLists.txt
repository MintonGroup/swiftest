# Copyright 2026 - David Minton
# This file is part of Swiftest.
# Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License 
# as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
# Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty 
# of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
# You should have received a copy of the GNU General Public License along with Swiftest. 
# If not, see: https://www.gnu.org/licenses. 

SET(CORE core)

# Find the Cython executable, but don't look in the cmake root directory (due how cmake and cython are installed on the RCAC system)
# NO_CACHE: each wheel build gets Cython from its own temporary build environment, and the cibuildwheel builds share one
# build directory, so a cached path would point at the previous build's environment, which no longer exists.
UNSET(CYTHON CACHE)
FIND_PROGRAM(CYTHON
            NAMES "cython"
            NO_CACHE
            NO_CMAKE_PATH
            NO_CMAKE_ENVIRONMENT_PATH
            NO_CMAKE_SYSTEM_PATH
            NO_CMAKE_FIND_ROOT_PATH
            )
IF (NOT CYTHON)
   MESSAGE(STATUS "Cython not found. Skipping Cython build")
   RETURN()
ENDIF()

MESSAGE(STATUS "Cython executable path: ${CYTHON}")
SET(CYTHON_ARGS "${CMAKE_CURRENT_SOURCE_DIR}/${CORE}.pyx" "--output-file" "${CMAKE_CURRENT_BINARY_DIR}/${CORE}.c")
STRING(TOUPPER "${CMAKE_BUILD_TYPE}" BT)
IF (BT STREQUAL "DEBUG")
    LIST(APPEND CYTHON_ARGS "--gdb")
endif ()
ADD_CUSTOM_COMMAND(
    OUTPUT "${CORE}.c"
    DEPENDS "${CORE}.pyx"
    VERBATIM
    COMMAND "${CYTHON}" ${CYTHON_ARGS} )

# The extension, linked to the library. Where an x86-64-v3 copy of the library is built, a second copy of the extension
# is built from the same C source and linked to it: it keeps the module name "core" (PyInit_core) and is installed as
# core_x86_64_v3, and swiftest/_cpu.py imports it as swiftest.core on CPUs that run x86-64-v3 code. In-process runs
# (swiftest.core.driver) then use the same build as the swiftest executable that Simulation.run starts.
SET(CORE_TARGETS ${CORE})
SET(CORE_LIBRARY_${CORE} ${SWIFTEST_LIBRARY})
IF (SWIFTEST_BUILD_V3)
    SET(CORE_V3 ${CORE}_x86_64_v3)
    LIST(APPEND CORE_TARGETS ${CORE_V3})
    SET(CORE_LIBRARY_${CORE_V3} ${SWIFTEST_LIBRARY_V3})
ENDIF ()

FOREACH (t ${CORE_TARGETS})
    IF(NOT PY_GIL_DISABLED AND NOT "${SKBUILD_SABI_VERSION}" STREQUAL "")
        MESSAGE(STATUS "Building ${t} targeting Python Stable ABI ${SKBUILD_SABI_VERSION}")
        PYTHON_ADD_LIBRARY(${t} MODULE "${CMAKE_CURRENT_BINARY_DIR}/${CORE}.c" USE_SABI ${SKBUILD_SABI_VERSION} WITH_SOABI)
    ELSE()
        IF(PY_GIL_DISABLED)
            MESSAGE(STATUS "Building ${t} for free-threaded Python (Py_GIL_DISABLED=1)")
        ENDIF()
        PYTHON_ADD_LIBRARY(${t} MODULE "${CMAKE_CURRENT_BINARY_DIR}/${CORE}.c" WITH_SOABI)
        IF(WIN32 AND PY_GIL_DISABLED)
            # Windows pyconfig.h is shared between GIL and free-threaded builds and gates python3XXt.lib on Py_GIL_DISABLED.
            TARGET_COMPILE_DEFINITIONS(${t} PRIVATE Py_GIL_DISABLED=1)
        ENDIF()
    ENDIF()

    TARGET_LINK_LIBRARIES(${t} PUBLIC ${CORE_LIBRARY_${t}})

    IF(USE_OPENMP OR USE_SIMD)
        TARGET_LINK_LIBRARIES(${t} PUBLIC SHTOOLS::parallel)
    ELSE()
        TARGET_LINK_LIBRARIES(${t} PUBLIC SHTOOLS::serial)
    ENDIF ()

    TARGET_INCLUDE_DIRECTORIES(${t} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
ENDFOREACH ()

# Define the install locations
INSTALL(TARGETS ${CORE_TARGETS}
    LIBRARY DESTINATION ${INSTALL_PYPROJ}
    RUNTIME DESTINATION ${INSTALL_PYPROJ}
)