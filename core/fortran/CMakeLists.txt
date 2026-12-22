#
# The original fixed-form Fortran 77 analysis core.
#
add_executable(pb3d-fortran PB3D.CORE.for)
set_target_properties(pb3d-fortran PROPERTIES OUTPUT_NAME pb3d-solver-fortran)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    # The source has statements past column 72. Without the extended line
    # length the wall tangent stiffness is cut into "...*FAC1*F" and the
    # wall bending stiffness becomes zero, which aborts the analysis.
    target_compile_options(
        pb3d-fortran
        PRIVATE -std=legacy -ffixed-line-length-none
    )
    target_compile_options(pb3d-fortran PRIVATE $<$<CONFIG:Release>:-O2>)
    if(PB3D_STATIC)
        target_link_options(pb3d-fortran PRIVATE -static)
    endif()
endif()

if(BUILD_TESTING)
    pb3d_add_deck_test(fortran-boxhouse pb3d-fortran NEW.BOXHOUSE.IN)
endif()
