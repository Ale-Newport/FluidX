add_executable(fluidx_tests
  src/fluidx/core/parallel.cpp
  src/fluidx/geometry/mesh.cpp
  src/fluidx/geometry/shape.cpp
)
target_link_libraries(fluidx_tests PRIVATE fluidx_core fx_warnings Catch2::Catch2WithMain)
target_compile_definitions(fluidx_tests PRIVATE FLUIDX_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
include(Catch)
catch_discover_tests(fluidx_tests PROPERTIES TIMEOUT 600)

