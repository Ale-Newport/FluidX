add_executable(fluidx_tests
  test_core.cpp
  test_geometry.cpp
  test_scene.cpp
  test_sph.cpp
  test_pbf.cpp
  test_mac_grid.cpp
  test_grid_liquids.cpp
  test_smoke.cpp
  test_euler.cpp
  test_mpm.cpp
  test_lbm.cpp
  test_app_core.cpp
  test_document.cpp
)
target_link_libraries(fluidx_tests PRIVATE fluidx_app_core fx_warnings Catch2::Catch2WithMain)
target_compile_definitions(fluidx_tests PRIVATE FLUIDX_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
include(Catch)
catch_discover_tests(fluidx_tests PROPERTIES TIMEOUT 600 SKIP_RETURN_CODE 4)

add_test(NAME cli_runs_dam_break COMMAND fluidx-cli run ${PROJECT_SOURCE_DIR}/scenes/dam_break_2d.json --frames 5 --quiet)
add_test(NAME cli_rejects_bad_scene COMMAND fluidx-cli run ${PROJECT_SOURCE_DIR}/tests/data/bad_scene.json)
set_tests_properties(cli_rejects_bad_scene PROPERTIES WILL_FAIL TRUE)
add_test(NAME cli_rejects_non_finite_numbers COMMAND fluidx-cli run ${PROJECT_SOURCE_DIR}/scenes/dam_break_2d.json --frames nan)
set_tests_properties(cli_rejects_non_finite_numbers PROPERTIES WILL_FAIL TRUE)
