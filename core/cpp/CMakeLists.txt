#
# The C++20 translation of the analysis core.
#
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
