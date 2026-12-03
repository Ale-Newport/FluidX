cmake_minimum_required(VERSION 3.24)
# Must precede project(). The app bundle declares the same minimum in its Info.plist.
set(CMAKE_OSX_DEPLOYMENT_TARGET "13.0" CACHE STRING "Oldest macOS the binaries run on")
project(FluidX VERSION 0.1.0 DESCRIPTION "Physics and fluid simulation laboratory" LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)  # no C++20 modules here; the scanner breaks with some toolchains (no sysroot)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

option(FLUIDX_BUILD_APP "Build the desktop laboratory (GLFW + OpenGL + Dear ImGui)" OFF)
option(FLUIDX_BUILD_TESTS "Build the test suite" ON)
option(FLUIDX_BUILD_PYTHON "Build the Python module" OFF)
option(FLUIDX_METAL "Enable the Metal compute backend (Apple only)" ${APPLE})
option(FLUIDX_WERROR "Treat warnings as errors" OFF)
set(FLUIDX_SANITIZE "" CACHE STRING "Sanitizers to enable, e.g. address;undefined or thread")

if(NOT APPLE)
  set(FLUIDX_METAL OFF)
endif()

if(APPLE)
  # Before any subdirectory is added, or its build rules miss them: GLFW's Cocoa backend is Objective-C,
  # the Metal bridge Objective-C++.
  enable_language(OBJC OBJCXX)
endif()

include(cmake/Dependencies.cmake)

# Warnings for our own code only.
add_library(fx_warnings INTERFACE)
if(MSVC)
  # Real is float: double->float (C4244, C4305) and size_t->int (C4267) narrowing is deliberate throughout,
  # and C4127 flags `if constexpr`-style dimension checks. GCC/Clang keep their full warning set.
  target_compile_options(fx_warnings INTERFACE /W4 /wd4244 /wd4267 /wd4305 /wd4127 /permissive- /bigobj
    $<$<BOOL:${FLUIDX_WERROR}>:/WX>)
  target_compile_definitions(fx_warnings INTERFACE _USE_MATH_DEFINES NOMINMAX _CRT_SECURE_NO_WARNINGS)
else()
  target_compile_options(fx_warnings INTERFACE -Wall -Wextra -Wpedantic -Wshadow -Wno-unused-parameter
                         $<$<BOOL:${FLUIDX_WERROR}>:-Werror>)
endif()

if(FLUIDX_SANITIZE AND NOT MSVC)
  string(REPLACE ";" "," _san "${FLUIDX_SANITIZE}")
  add_compile_options(-fsanitize=${_san} -fno-omit-frame-pointer -g)
  add_link_options(-fsanitize=${_san})
endif()

set(FX_CORE_SOURCES
  src/fluidx/core/parallel.cpp
  src/fluidx/solver.cpp
  src/fluidx/geometry/mesh.cpp
  src/fluidx/geometry/shape.cpp
  src/fluidx/solvers/rigid.cpp
  src/fluidx/solvers/registry.cpp
  src/fluidx/solvers/sph.cpp
  src/fluidx/solvers/pbf.cpp
  src/fluidx/solvers/flip.cpp
  src/fluidx/solvers/eulerian.cpp
  src/fluidx/solvers/smoke.cpp
  src/fluidx/solvers/euler.cpp
  src/fluidx/solvers/mpm.cpp
  src/fluidx/solvers/lbm.cpp
  src/fluidx/scene/scene.cpp
  src/fluidx/io/export.cpp
)

add_library(fluidx_core STATIC ${FX_CORE_SOURCES})
target_include_directories(fluidx_core PUBLIC src)
target_link_libraries(fluidx_core PUBLIC nlohmann_json::nlohmann_json PRIVATE fx_cgltf fx_stb fx_warnings)
target_compile_definitions(fluidx_core PUBLIC FLUIDX_VERSION="${PROJECT_VERSION}")
set_target_properties(fluidx_core PROPERTIES POSITION_INDEPENDENT_CODE ON)
find_package(Threads REQUIRED)
target_link_libraries(fluidx_core PUBLIC Threads::Threads)

if(FLUIDX_METAL)
  # Objective-C++ bridge to Metal; shaders are compiled at run time from source embedded in the .mm file.
  target_sources(fluidx_core PRIVATE src/fluidx/backends/metal/lbm_metal.mm)
  set_source_files_properties(src/fluidx/backends/metal/lbm_metal.mm PROPERTIES COMPILE_OPTIONS "-fobjc-arc")
  target_link_libraries(fluidx_core PUBLIC "-framework Metal" "-framework Foundation")
  target_compile_definitions(fluidx_core PUBLIC FLUIDX_HAS_METAL=1)
endif()

# GUI-independent parts of the desktop lab (simulation thread, editor model, recording); unit-tested headless.
add_library(fluidx_app_core STATIC app/core/sim_runner.cpp app/core/document.cpp app/core/image_io.cpp app/core/recording.cpp)
target_include_directories(fluidx_app_core PUBLIC ${PROJECT_SOURCE_DIR})
target_link_libraries(fluidx_app_core PUBLIC fluidx_core PRIVATE fx_stb fx_warnings)

if(FLUIDX_BUILD_APP)
  add_library(fx_glad STATIC third_party/glad/src/gl.c)
  target_include_directories(fx_glad SYSTEM PUBLIC third_party/glad/include)
  add_executable(fluidx-lab app/main.cpp app/ui/lab.cpp app/ui/panels.cpp app/ui/editor.cpp app/ui/measure.cpp app/ui/output.cpp app/ui/renderer.cpp app/ui/gl.cpp)
  target_link_libraries(fluidx-lab PRIVATE fluidx_app_core fx_imgui fx_glad fx_warnings)
  # Fallback location of the bundled scenes when running from the build tree.
  target_compile_definitions(fluidx-lab PRIVATE FLUIDX_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
  install(TARGETS fluidx-lab RUNTIME DESTINATION bin)
endif()

add_executable(fluidx-cli cli/main.cpp)
target_link_libraries(fluidx-cli PRIVATE fluidx_core fx_warnings)
set_target_properties(fluidx-cli PROPERTIES OUTPUT_NAME fluidx)

if(FLUIDX_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

if(FLUIDX_BUILD_PYTHON)
  pybind11_add_module(_fluidx python/fluidx_py.cpp)
  target_link_libraries(_fluidx PRIVATE fluidx_core fx_warnings)
  # In-tree package (build/<preset>/python/fluidx) so tests and notebooks can import it without installing.
  set_target_properties(_fluidx PROPERTIES LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/python/fluidx)
  configure_file(python/fluidx/__init__.py ${PROJECT_BINARY_DIR}/python/fluidx/__init__.py COPYONLY)
  if(FLUIDX_BUILD_TESTS)
    add_test(NAME python_bindings COMMAND ${Python_EXECUTABLE} -m pytest -q -p no:cacheprovider ${PROJECT_SOURCE_DIR}/python/tests)
    set_tests_properties(python_bindings PROPERTIES ENVIRONMENT "PYTHONPATH=${PROJECT_BINARY_DIR}/python" TIMEOUT 600)
  endif()
  if(SKBUILD)  # pip install . (scikit-build-core): the module goes next to python/fluidx/__init__.py
    install(TARGETS _fluidx LIBRARY DESTINATION fluidx)
  endif()
endif()

install(TARGETS fluidx-cli RUNTIME DESTINATION bin)
install(DIRECTORY scenes/ DESTINATION share/fluidx/scenes)
install(DIRECTORY prefabs/ DESTINATION share/fluidx/prefabs)
