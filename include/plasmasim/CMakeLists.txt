# Copyright 2013-2024 Axel Huebl, Benjamin Schneider, Felix Schmitt, Heiko Burau,
#                     Rene Widera, Alexander Grund, Alexander Matthes,
#                     Franz Poeschel, Richard Pausch
#
# This file is part of PlasmaSim.
#
# PlasmaSim is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# PlasmaSim is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with PlasmaSim.
# If not, see <http://www.gnu.org/licenses/>.
#

################################################################################
# Required cmake version
################################################################################

cmake_minimum_required(VERSION 3.28.0)

################################################################################
# Project
################################################################################

project(PlasmaSimApp CXX C)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}" CACHE PATH "install prefix" FORCE)
endif(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)

# set helper pathes to find libraries and packages
# Add specific hints
list(APPEND CMAKE_PREFIX_PATH "$ENV{MPI_ROOT}")
list(APPEND CMAKE_PREFIX_PATH "$ENV{CUDA_ROOT}")
list(APPEND CMAKE_PREFIX_PATH "$ENV{BOOST_ROOT}")
list(APPEND CMAKE_PREFIX_PATH "$ENV{HDF5_ROOT}")
list(APPEND CMAKE_PREFIX_PATH "$ENV{OPENPMD_ROOT}")
list(APPEND CMAKE_PREFIX_PATH "$ENV{FFTW3_ROOT}")
# Add from environment after specific env vars
list(APPEND CMAKE_PREFIX_PATH "$ENV{CMAKE_PREFIX_PATH}")

###############################################################################
# Misc
###############################################################################

# Create options to configure the usage of a dependency
#
# The status of the dependency must be set by calling 'CODE_dependency_set_status'.
#
# Creates a variable named 'CODE_SEARCH_<name>' which is true if 'CODE_USE_<name>' is AUTO or ON.
# Creates a list 'CODE_DEPENDENCY_LIST' with all dependencies to create a status report at the end of the CMake script.
# Creates a variable 'CODE_HAVE_<name>' with the status TRUE means dependency is found else FALSE/empty.
#
#   name        - dependency name
#   description - description for the created option named 'CODE_USE_<name>'
#   default     - default value of the option: ON,OFF, or AUTO
function(CODE_dependency name description default)
    set(CODE_DEPENDENCY_LIST ${CODE_DEPENDENCY_LIST} ${name} PARENT_SCOPE)

    set(CODE_USE_${name} ${default} CACHE STRING "${description}")
    set_property(CACHE CODE_USE_${name} PROPERTY STRINGS "AUTO;ON;OFF")

    if(CODE_USE_${name} STREQUAL AUTO OR CODE_USE_${name} STREQUAL ON)
        set(CODE_SEARCH_${name} TRUE PARENT_SCOPE)
    else()
        set(CODE_SEARCH_${name} FALSE PARENT_SCOPE)
    endif()
    set(CODE_HAVE_${name} PARENT_SCOPE)
endfunction()

# Set status of a dependency
#
# If function is called twice the second call will have no effect.
# Set the variable 'CODE_HAVE_<name>' depending on the optional parameter '...'.
#
#   name - dependency name
#   ...  - TRUE/FALSE or content of a variable (can be empty)
function(CODE_dependency_set_status name)
    # handle optional arguments to support passing not existing <project>_FOUND variables
    if(ARGC EQUAL 2)
        set(value ${ARGN})
    else()
        set(value FALSE)
    endif()
    if(${value} AND NOT CODE_HAVE_${name}_LOCKED AND CODE_SEARCH_${name})
        set(CODE_HAVE_${name} TRUE PARENT_SCOPE)
    else()
        set(CODE_HAVE_${name} FALSE PARENT_SCOPE)
        if(CODE_USE_${name} STREQUAL ON)
            message(
                FATAL_ERROR
                "Optional dependency '${name}' not found but explicitly requested with 'CODE_USE_${name}=ON'."
            )
        endif()
    endif()
    # guard to set the value only once
    set(CODE_HAVE_${name}_LOCKED TRUE PARENT_SCOPE)
endfunction()

################################################################################
# CMake policies
#
# Set the Cmake policy version. This sets the behaviour of the following policies
# Search in <PackageName>_ROOT:
#   https://cmake.org/cmake/help/latest/policy/CMP0074.html
# Search in <PACKAGENAME>_ROOT:
#   https://cmake.org/cmake/help/latest/policy/CMP0144.html
################################################################################
cmake_policy(VERSION 3.28.0)

###############################################################################
# Language Flags
###############################################################################

# enforce C++20
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 20)

################################################################################
# Disallow in-source build
################################################################################

get_filename_component(SOURCE_DIR_ROOT ${PlasmaSimApp_SOURCE_DIR}/../.. ABSOLUTE)
string(FIND "${PlasmaSimApp_BINARY_DIR}" "${SOURCE_DIR_ROOT}/" IN_SRC_POS)
if(IN_SRC_POS GREATER -1)
    message(
        FATAL_ERROR
        "PlasmaSim requires an out of source build. "
        "Please remove \n"
        "  - CMakeCache.txt\n"
        "  - CMakeFiles/\n"
        "and create a separate build directory. "
        "See: INSTALL.rst"
    )
endif()

unset(IN_SRC_POS)

################################################################################
# Find AccLib
################################################################################

find_package(AccLib REQUIRED CONFIG PATHS "${PlasmaSimApp_SOURCE_DIR}/../acclib")

################################################################################
# Find MPI
################################################################################

find_package(MPI REQUIRED)
list(PREPEND HOST_LIBS MPI::MPI_CXX)

################################################################################
# Find PThreads
################################################################################

if(NOT THREADS_PREFER_PTHREAD_FLAG)
    set(THREADS_PREFER_PTHREAD_FLAG TRUE)
endif()
find_package(Threads REQUIRED)
list(PREPEND HOST_LIBS Threads::Threads)

################################################################################
# Find math from stdlib
################################################################################

if(NOT WIN32 AND NOT "${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
    # automatically added on windows
    # should not be added for Intel compiler as it has an optimized lib included
    list(PREPEND HOST_LIBS m)
endif()

################################################################################
# Find Boost
################################################################################

find_package(Boost 1.74.0 REQUIRED CONFIG COMPONENTS program_options)
if(TARGET Boost::boost)
    list(PREPEND HOST_LIBS Boost::boost Boost::program_options)
else()
    include_directories(SYSTEM ${Boost_INCLUDE_DIRS})
    list(PREPEND HOST_LIBS ${Boost_LIBRARIES})
endif()

################################################################################
# PARAM (overwrite) defines
################################################################################

if(PARAM_OVERWRITES)
    foreach(param ${PARAM_OVERWRITES})
        add_definitions(${param})
    endforeach(param)
endif(PARAM_OVERWRITES)

################################################################################
# PlasmaSim options
################################################################################

set(CODE_VERBOSE "1" CACHE STRING "Set verbosity level for PlasmaSim (default is only physics output)")
add_definitions(-DCODE_VERBOSE_LVL=${CODE_VERBOSE})

set(CODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES
    "0"
    CACHE STRING
    "Set the maximum number of MPI ranks that create a file with trace information."
)
add_definitions(-DCODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES=${CODE_OPENPMD_TIMETRACE_NUMBER_OF_FILES})

option(CODE_ADD_RPATH "Add RPATH's to binaries." ON)

################################################################################
# Additional defines for PlasmaSim outputs
################################################################################

# CMake
add_definitions(-DCMAKE_VERSION=${CMAKE_VERSION})
add_definitions(-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE})

add_definitions(-DPLASMASIM_GIT_COMMIT="unknown")

# OS & Host Architecture
add_definitions(-DCMAKE_SYSTEM=${CMAKE_SYSTEM})
add_definitions(-DCMAKE_SYSTEM_PROCESSOR=${CMAKE_SYSTEM_PROCESSOR})

# Compiler
add_definitions(-DCMAKE_CXX_COMPILER_ID=${CMAKE_CXX_COMPILER_ID})
add_definitions(-DCMAKE_CXX_COMPILER_VERSION=${CMAKE_CXX_COMPILER_VERSION})

################################################################################
# Warnings
################################################################################

option(CODE_CI_COMPILE "Enable strict error checking." OFF)
if(CODE_CI_COMPILE)
    # GNU
    if(CMAKE_COMPILER_IS_GNUCXX)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-unknown-pragmas")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wextra")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-unused-parameter")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-unused-local-typedefs")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Werror")
        # ICC
    elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")
        # PGI
    elseif("${CMAKE_CXX_COMPILER_ID}" STREQUAL "PGI")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Minform=inform")
        # MSVS
    elseif(MSVC)
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /bigobj")
        # Required for MSVS 15.8+ due to alignment change
        # https://devblogs.microsoft.com/cppblog/stl-features-and-fixes-in-vs-2017-15-8/
        if(MSVC_VERSION GREATER_EQUAL 1916)
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /D _ENABLE_EXTENDED_ALIGNED_STORAGE")
        endif()
    endif()
endif()

################################################################################
# openPMD
################################################################################

code_dependency(openPMD "API for IO" AUTO)

if(CODE_SEARCH_openPMD)
    # find openPMD installation
    find_package(openPMD 0.17 CONFIG COMPONENTS MPI)
    if(openPMD_FOUND)
        # HDF5 and ADIOS require linking against C libraries but this is not correctly
        # exposed.
        list(PREPEND HOST_LIBS MPI::MPI_C)

        if(openPMD_HAVE_ADIOS2 OR openPMD_HAVE_HDF5)
            message(STATUS "Found openPMD: ${openPMD_DIR}")
            add_definitions(-DENABLE_PARTICLE_MESH_DATA=1)
            # TOML
            set(CODE_toml11_PROVIDER "intern" CACHE STRING "Use internally shipped or external toml11 library.")
            set_property(CACHE CODE_toml11_PROVIDER PROPERTY STRINGS "intern;extern")
            mark_as_advanced(CODE_toml11_PROVIDER)
            if(${CODE_toml11_PROVIDER} STREQUAL "intern")
                add_subdirectory(
                    "${PlasmaSimApp_SOURCE_DIR}/../../thirdParty/toml11"
                    "${CMAKE_CURRENT_BINARY_DIR}/build_toml11"
                    # EXCLUDE_FROM_ALL ensures that toml11 is not part of
                    # make install.
                    # The library is header-only and linking it against
                    # PlasmaSim targets is sufficient.
                    # It needs not be part of any build or install targets
                    # explicitly.
                    EXCLUDE_FROM_ALL
                )
            else()
                # Since toml11 4.0 was a breaking change,
                # it needs separate find_package() calls
                find_package(toml11 3.7.0 CONFIG QUIET)
                if(NOT toml11_FOUND)
                    find_package(toml11 4.0 CONFIG REQUIRED)
                endif()
                message(STATUS "toml11: Found version '${toml11_VERSION}'")
            endif()
            list(PREPEND HOST_LIBS openPMD::openPMD)
        else()
            message(
                STATUS
                "Found openPMD at ${openPMD_DIR}, but PlasmaSim requires"
                " availability of either its ADIOS2 or HDF5 backend - "
                "NOT BUILDING the openPMD plugin"
            )
            code_dependency_set_status(openPMD FALSE)
        endif()
    else(openPMD_FOUND)
        message(STATUS "Could NOT find openPMD - set openPMD_DIR or check your CMAKE_PREFIX_PATH")
    endif(openPMD_FOUND)
endif()

code_dependency_set_status(openPMD ${openPMD_FOUND})

################################################################################
# JSON
################################################################################

# none of these should appear in cmake-gui, so make them internal
set(JSON_BuildTests OFF CACHE INTERNAL "")
set(JSON_MultipleHeaders OFF CACHE INTERNAL "")
set(JSON_ImplicitConversions OFF CACHE INTERNAL "")
set(JSON_Install OFF CACHE INTERNAL "") # only used PRIVATE

# allow using externally installed nlohmann_json
set(CODE_nlohmann_json_PROVIDER "intern" CACHE STRING "Use internally shipped or external nlohmann_json library.")
set_property(CACHE CODE_nlohmann_json_PROVIDER PROPERTY STRINGS "intern;extern")
mark_as_advanced(CODE_nlohmann_json_PROVIDER)
if(${CODE_nlohmann_json_PROVIDER} STREQUAL "intern")
    add_subdirectory(
        "${PlasmaSimApp_SOURCE_DIR}/../../thirdParty/nlohmann_json"
        "${CMAKE_CURRENT_BINARY_DIR}/build_nlohmann_json"
    )
else()
    find_package(nlohmann_json 3.9.1 CONFIG REQUIRED)
    message(STATUS "nlohmann-json: Found version '${nlohmann_json_VERSION}'")
endif()

################################################################################
# PlasmaSim Workarounds
################################################################################

set(CODE_COMPUTE_CURRENT_THREAD_LIMITER_DEFAULT OFF)
if(ALPAKA_ACC_GPU_HIP_ENABLE)
    set(CODE_COMPUTE_CURRENT_THREAD_LIMITER_DEFAULT ON)
endif()
option(
    CODE_COMPUTE_CURRENT_THREAD_LIMITER
    "Compute current results with HIP alpaka backend are wrong when more threads than particles in a frame will be used (possible compiler BUG).\
 ON means the number of threads will be limited to number of particles in a frame."
    ${CODE_COMPUTE_CURRENT_THREAD_LIMITER_DEFAULT}
)

if(CODE_COMPUTE_CURRENT_THREAD_LIMITER)
    add_definitions(-DCODE_COMPUTE_CURRENT_THREAD_LIMITER=1)
endif()

################################################################################
# Check if CODE_EXTENSION_PATH is relative or absolute
################################################################################

find_path(
    CODE_EXTENSION_PATH
    NAMES include/plasmasim/param/precision_param.hpp
    PATHS "${PlasmaSimApp_SOURCE_DIR}"
    DOC "search PATH to extension folder"
    NO_DEFAULT_PATH
    NO_CMAKE_ENVIRONMENT_PATH
    NO_CMAKE_SYSTEM_PATH
)

# enforce that all plasmasim includes must be prefixed with `plasmasim/`
include_directories(..)
include_directories(BEFORE ${CODE_EXTENSION_PATH}/include)

################################################################################
# Compile & Link PlasmaSim
################################################################################

# files with accelerator code (kernel and API calls)
file(GLOB_RECURSE ACCSRCFILES "*.x.cpp")

# host-only sources
file(GLOB_RECURSE SRCFILES "*.cpp")
list(REMOVE_ITEM SRCFILES ${ACCSRCFILES})

add_library(plasmasim-hostonly STATIC ${SRCFILES})
target_link_libraries(plasmasim-hostonly PUBLIC ${HOST_LIBS})

alpaka_add_executable(plasmasim
     ${ACCSRCFILES}
)

target_link_libraries(plasmasim PUBLIC ${LIBS} ${HOST_LIBS} plasmasim-hostonly)
target_link_libraries(plasmasim PRIVATE acclib::acclib)

# Including <nlohmann/json.hpp> will throw loads of warnings. Quiet them.
# (Doesn't work for nvcc??)
target_include_directories(
    plasmasim-hostonly
    SYSTEM
    PRIVATE $<TARGET_PROPERTY:nlohmann_json::nlohmann_json,INTERFACE_INCLUDE_DIRECTORIES>
)
target_link_libraries(plasmasim-hostonly PRIVATE nlohmann_json::nlohmann_json)

target_include_directories(
    plasmasim
    SYSTEM
    PRIVATE $<TARGET_PROPERTY:nlohmann_json::nlohmann_json,INTERFACE_INCLUDE_DIRECTORIES>
)
target_link_libraries(plasmasim PRIVATE nlohmann_json::nlohmann_json)

if(CODE_HAVE_openPMD)
    # same tricks for toml11
    target_include_directories(
        plasmasim-hostonly
        SYSTEM
        PRIVATE $<TARGET_PROPERTY:toml11::toml11,INTERFACE_INCLUDE_DIRECTORIES>
    )
    target_link_libraries(plasmasim-hostonly PRIVATE toml11::toml11)
endif()

foreach(target plasmasim plasmasim-hostonly)
    # This is a workaround for a missing API call in the openPMD-api,
    # which currently does not re-export backend version information.
    # https://github.com/openPMD/openPMD-api/issues/1563
    if(CODE_HAVE_openPMD AND openPMD_HAVE_ADIOS2)
        target_compile_definitions(
            ${target}
            PRIVATE
                ADIOS2_VERSION_MAJOR=${ADIOS2_VERSION_MAJOR}
                ADIOS2_VERSION_MINOR=${ADIOS2_VERSION_MINOR}
                ADIOS2_VERSION_PATCH=${ADIOS2_VERSION_PATCH}
        )
    endif()

    # Workaround for this bug https://github.com/nlohmann/json/issues/3907
    # We don't need ranges in <nlohmann/json.hpp>
    target_compile_definitions(${target} PRIVATE JSON_HAS_RANGES=0)

    # Automatic detection of std::source_location availability fails
    # on Clang 12 through 14
    target_compile_definitions(${target} PRIVATE TOML11_DISABLE_SOURCE_LOCATION)
endforeach()

## annotate with RPATH's
if(CODE_ADD_RPATH)
    if(NOT DEFINED CMAKE_INSTALL_RPATH)
        if(APPLE)
            set_target_properties(plasmasim PROPERTIES INSTALL_RPATH "@loader_path")
        elseif(CMAKE_SYSTEM_NAME MATCHES "Linux")
            set_target_properties(plasmasim PROPERTIES INSTALL_RPATH "$ORIGIN")
        endif()
    endif()
    if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
        set_target_properties(plasmasim PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
    endif()
endif()

################################################################################
# Install PlasmaSim
################################################################################

install(TARGETS plasmasim RUNTIME DESTINATION bin)

message("")
message("Optional Dependencies:")
foreach(dep IN LISTS CODE_DEPENDENCY_LIST)
    if(CODE_HAVE_${dep})
        message("  ${dep}: ON")
    else()
        message("  ${dep}: OFF")
    endif()
endforeach()
message("")
