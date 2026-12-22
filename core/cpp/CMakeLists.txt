#
# The C++20 translation of the analysis core.
#
option(PB3D_OPENMP "Enable OpenMP parallelisation in the C++ analysis core" ON)

add_executable(
    pb3d-cpp
    src/main.cpp
    src/analysis.cpp
    src/wall.cpp
    src/analysis.hpp
    src/format.hpp
    src/linalg.hpp
    src/model.hpp
    src/shape.hpp
)

set_target_properties(pb3d-cpp PROPERTIES OUTPUT_NAME pb3d-solver-cpp)
target_compile_features(pb3d-cpp PRIVATE cxx_std_20)
target_include_directories(pb3d-cpp PRIVATE src)
target_link_libraries(pb3d-cpp PRIVATE PB3D::Eigen)

if(PB3D_OPENMP)
    find_package(OpenMP QUIET COMPONENTS CXX)
    if(OpenMP_CXX_FOUND)
        if(PB3D_STATIC AND NOT MSVC)
            # CMake's OpenMP imported target records the shared libgomp path,
            # which conflicts with the `-static` link option.  Let the compiler
            # driver select its static OpenMP runtime instead, and fall back
            # to a serial build if no static runtime is available.
            include(CheckCXXSourceCompiles)
            include(CMakePushCheckState)
            cmake_push_check_state()
            set(CMAKE_REQUIRED_FLAGS "${OpenMP_CXX_FLAGS}")
            set(CMAKE_REQUIRED_LINK_OPTIONS "${OpenMP_CXX_FLAGS};-static")
            check_cxx_source_compiles(
                "#include <omp.h>
int main() {
    int x = 0;
#pragma omp parallel
    {
#pragma omp atomic
        ++x;
    }
    return x > 0 ? 0 : 1;
}"
                PB3D_OPENMP_STATIC_WORKS
            )
            cmake_pop_check_state()
            if(PB3D_OPENMP_STATIC_WORKS)
                target_compile_options(pb3d-cpp PRIVATE ${OpenMP_CXX_FLAGS})
                target_link_options(pb3d-cpp PRIVATE ${OpenMP_CXX_FLAGS})
                message(STATUS "PB3D: OpenMP enabled for the C++ core (static)")
            else()
                message(
                    STATUS
                        "PB3D: no static OpenMP runtime; the C++ core will run serially"
                )
            endif()
        else()
            target_link_libraries(pb3d-cpp PRIVATE OpenMP::OpenMP_CXX)
            message(STATUS "PB3D: OpenMP enabled for the C++ core")
        endif()
    else()
        message(STATUS "PB3D: OpenMP not found; the C++ core will run serially")
    endif()
endif()

if(MSVC)
    target_compile_options(pb3d-cpp PRIVATE /W4 /permissive- /utf-8)
else()
    target_compile_options(pb3d-cpp PRIVATE -Wall -Wextra -Wpedantic)
    if(PB3D_STATIC)
        target_link_options(pb3d-cpp PRIVATE -static)
    endif()
endif()

if(BUILD_TESTING)
    pb3d_add_deck_test(cpp-boxhouse pb3d-cpp NEW.BOXHOUSE.IN)
endif()
