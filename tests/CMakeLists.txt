# TODO Add individual tests as executables in separate directories
# add_subirectory(<testcase>)

find_package(Catch2 3.8 REQUIRED)
slic3r_remap_configs(Catch2::Catch2 RelWithDebInfo Release)
slic3r_remap_configs(Catch2::Catch2WithMain RelWithDebInfo Release)

include(Catch)

set(TEST_DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/data)
file(TO_NATIVE_PATH "${TEST_DATA_DIR}" TEST_DATA_DIR)

set(CATCH_EXTRA_ARGS "" CACHE STRING "Extra arguments for catch2 test suites.")

add_library(test_common INTERFACE)
target_include_directories(test_common INTERFACE ${CMAKE_CURRENT_LIST_DIR})
target_compile_definitions(test_common INTERFACE TEST_DATA_DIR=R"\(${TEST_DATA_DIR}\)" CATCH_CONFIG_FAST_COMPILE)
target_link_libraries(test_common INTERFACE Catch2::Catch2WithMain)

if (APPLE)
    target_link_libraries(test_common INTERFACE "-liconv -framework IOKit" "-framework CoreFoundation" -lc++)
endif()

set_property(GLOBAL PROPERTY USE_FOLDERS ON)

add_subdirectory(arrange)
add_subdirectory(thumbnails)
add_subdirectory(libslic3r)
add_subdirectory(fff_print)
add_subdirectory(sla_print)
add_subdirectory(cpp17 EXCLUDE_FROM_ALL)    # does not have to be built all the time

add_executable(mesh_edge_finish_tests libslic3r/test_mesh_edge_finish.cpp)
target_link_libraries(mesh_edge_finish_tests PRIVATE libslic3r)
target_compile_definitions(mesh_edge_finish_tests PRIVATE EDGE_FINISH_TEST_PRINT_CONFIG)
if (WIN32)
    prusaslicer_copy_dlls(mesh_edge_finish_tests)
endif ()
add_test(NAME mesh_edge_finish_tests COMMAND mesh_edge_finish_tests)

add_executable(mesh_face_edit_tests libslic3r/test_mesh_face_edit.cpp)
target_link_libraries(mesh_face_edit_tests PRIVATE libslic3r)
if (WIN32)
    prusaslicer_copy_dlls(mesh_face_edit_tests)
endif ()
add_test(NAME mesh_face_edit_tests COMMAND mesh_face_edit_tests)

add_executable(view_transparency_tests libslic3r/test_view_transparency.cpp)
target_link_libraries(view_transparency_tests PRIVATE libslic3r)
if (WIN32)
    prusaslicer_copy_dlls(view_transparency_tests)
endif ()
add_test(NAME view_transparency_tests COMMAND view_transparency_tests)

add_executable(measure_reference_tests libslic3r/test_measure_references.cpp)
target_link_libraries(measure_reference_tests PRIVATE libslic3r)
if (WIN32)
    prusaslicer_copy_dlls(measure_reference_tests)
endif ()
add_test(NAME measure_reference_tests COMMAND measure_reference_tests)

add_executable(pinned_measurement_tests libslic3r/test_pinned_measurement.cpp)
target_link_libraries(pinned_measurement_tests PRIVATE libslic3r)
if (WIN32)
    prusaslicer_copy_dlls(pinned_measurement_tests)
endif ()
add_test(NAME pinned_measurement_tests COMMAND pinned_measurement_tests)

add_executable(hole_manager_datum_tests libslic3r/test_hole_manager_datum.cpp)
target_link_libraries(hole_manager_datum_tests PRIVATE libslic3r)
if (WIN32)
    prusaslicer_copy_dlls(hole_manager_datum_tests)
endif ()
add_test(NAME hole_manager_datum_tests COMMAND hole_manager_datum_tests)

# OpenCASCADE-based STEP & recipe replay tests (mesh_edit_recipe_tests synthesizes its own STEP fixtures;
# only step0_gate_tests requires the external local review evidence directory).
set(STEP0_VALIDATION_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../../PrusaSlicer-validation" CACHE PATH "Step 0 validation directory")
if (WIN32)
    find_package(OpenCASCADE 7.6.1 REQUIRED)
    set(STEP0_GATE_OCCT_LIBS
        TKSTEP
        TKSTEP209
        TKSTEPAttr
        TKSTEPBase
        TKXSBase
        TKBO
        TKPrim
        TKShHealing
        TKTopAlgo
        TKGeomAlgo
        TKBRep
        TKGeomBase
        TKG3d
        TKG2d
        TKMath
        TKernel
    )
    slic3r_remap_configs("${STEP0_GATE_OCCT_LIBS}" RelWithDebInfo Release)

    if (EXISTS "${STEP0_VALIDATION_ROOT}/step0-gate/evidence")
        add_executable(step0_gate_tests libslic3r/test_step0_gate.cpp)
        target_include_directories(step0_gate_tests PRIVATE ${OpenCASCADE_INCLUDE_DIR})
        target_link_libraries(step0_gate_tests PRIVATE libslic3r ${STEP0_GATE_OCCT_LIBS})
        add_dependencies(step0_gate_tests OCCTWrapper)
        prusaslicer_copy_dlls(step0_gate_tests)
        add_test(NAME step0_gate_tests COMMAND step0_gate_tests "${STEP0_VALIDATION_ROOT}")
    endif()

    add_executable(mesh_edit_recipe_tests libslic3r/test_mesh_edit_recipe.cpp)
    target_include_directories(mesh_edit_recipe_tests PRIVATE ${OpenCASCADE_INCLUDE_DIR})
    target_link_libraries(mesh_edit_recipe_tests PRIVATE libslic3r ${STEP0_GATE_OCCT_LIBS})
    add_dependencies(mesh_edit_recipe_tests OCCTWrapper)
    prusaslicer_copy_dlls(mesh_edit_recipe_tests)
    add_test(NAME mesh_edit_recipe_tests COMMAND mesh_edit_recipe_tests)
endif()

if (SLIC3R_GUI)
    add_subdirectory(slic3rutils)
endif()


# add_subdirectory(example)
