cmake_minimum_required(VERSION 3.20)

project(
    PB3D
    VERSION 1.2
    DESCRIPTION "Pseudo-nail model for timber buildings"
    LANGUAGES CXX
)

# The original analysis core is fixed-form Fortran 77.  Keep it optional so
# that a machine without a Fortran compiler can still build the C++ core.
include(CheckLanguage)
check_language(Fortran)
if(CMAKE_Fortran_COMPILER)
    enable_language(Fortran)
endif()

option(PB3D_BUILD_FORTRAN "Build the original Fortran 77 analysis core" ON)
option(PB3D_BUILD_CPP "Build the C++20 analysis core" ON)
option(PB3D_STATIC "Link the analysis cores statically" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# ---------------------------------------------------------------------------
# Eigen, from the core/cpp/extern/eigen submodule (tracking upstream master).
# A system installation is used as a fallback when the submodule has not been
# cloned.
# ---------------------------------------------------------------------------
set(PB3D_EIGEN_DIR ""
    CACHE PATH "Eigen source tree (default: core/cpp/extern/eigen)"
)

if(PB3D_EIGEN_DIR)
    set(_pb3d_eigen "${PB3D_EIGEN_DIR}")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/core/cpp/extern/eigen/Eigen/Dense")
    set(_pb3d_eigen "${CMAKE_CURRENT_SOURCE_DIR}/core/cpp/extern/eigen")
endif()

if(_pb3d_eigen)
    add_library(PB3D_Eigen INTERFACE)
    target_include_directories(PB3D_Eigen INTERFACE "${_pb3d_eigen}")
    add_library(PB3D::Eigen ALIAS PB3D_Eigen)
    message(STATUS "PB3D: Eigen from ${_pb3d_eigen}")
else()
    find_package(Eigen3 3.3 QUIET NO_MODULE)
    if(TARGET Eigen3::Eigen)
        add_library(PB3D::Eigen ALIAS Eigen3::Eigen)
        message(STATUS "PB3D: Eigen from the system installation")
    else()
        message(
            FATAL_ERROR
                [[Eigen was not found.
Initialise the submodule with
  git submodule update --init
or configure with -DPB3D_EIGEN_DIR=<path to an Eigen source tree>.]]
        )
    endif()
endif()

# ---------------------------------------------------------------------------
# Smoke tests: run a short example deck and check that it completes.
# ---------------------------------------------------------------------------
include(CTest)

function(pb3d_add_deck_test name target deck)
    set(dir "${CMAKE_CURRENT_BINARY_DIR}/test-${name}")
    file(MAKE_DIRECTORY "${dir}")
    file(
        COPY
        "${PROJECT_SOURCE_DIR}/example/${deck}"
        "${PROJECT_SOURCE_DIR}/example/CMHS71.ACC"
        "${PROJECT_SOURCE_DIR}/example/KOBEEW.ACC"
        "${PROJECT_SOURCE_DIR}/example/KOBENS.ACC"
        DESTINATION
        "${dir}"
    )
    add_test(
        NAME "${name}"
        COMMAND "$<TARGET_FILE:${target}>" "${deck}"
        WORKING_DIRECTORY "${dir}"
    )
    set_tests_properties("${name}" PROPERTIES TIMEOUT 120)
endfunction()

# ---------------------------------------------------------------------------
# Analysis cores.  The sub-projects produce pb3d-solver-fortran and
# pb3d-solver-cpp in build/core/fortran and build/core/cpp respectively,
# mirroring the source layout.
# ---------------------------------------------------------------------------
if(PB3D_BUILD_FORTRAN)
    if(CMAKE_Fortran_COMPILER)
        add_subdirectory(core/fortran)
    else()
        message(
            WARNING
                "PB3D_BUILD_FORTRAN is ON but no Fortran compiler was found; skipping core/fortran/"
        )
    endif()
endif()

if(PB3D_BUILD_CPP)
    add_subdirectory(core/cpp)
endif()
