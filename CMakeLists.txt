cmake_minimum_required(VERSION 3.24)
project(wolfsymb VERSION 0.5.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(WOLFSYMB_BUILD_TESTS "Build the Catch2 C++ tests" ON)
option(WOLFSYMB_BUILD_PYTHON "Build the nanobind Python module" OFF)
option(WOLFSYMB_SANITIZE "Build with address and undefined-behaviour sanitizers" OFF)
option(WOLFSYMB_TSAN "Build with the thread sanitizer" OFF)
option(WOLFSYMB_WITH_NEURAL "Build the neural simplifier runtime (wolf_neural_module/cpp)" OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
find_package(FLINT REQUIRED)

file(GLOB_RECURSE WOLFSYMB_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/cpp/*.cpp")
add_library(wolfsymb_core STATIC ${WOLFSYMB_SOURCES})
# The one version string of the kernel (LibraryLink wolfsymb_version, Python _core.version); keep pyproject.toml equal.
target_compile_definitions(wolfsymb_core PUBLIC WOLFSYMB_VERSION="${PROJECT_VERSION}")
target_include_directories(wolfsymb_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/cpp")
target_link_libraries(wolfsymb_core PUBLIC FLINT::FLINT)
target_compile_options(wolfsymb_core PRIVATE -Wall -Wextra -Wno-unused-parameter)
if(WOLFSYMB_SANITIZE)
  target_compile_options(wolfsymb_core PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(wolfsymb_core PUBLIC -fsanitize=address,undefined)
endif()
if(WOLFSYMB_TSAN)
  target_compile_options(wolfsymb_core PUBLIC -fsanitize=thread -fno-omit-frame-pointer)
  target_link_options(wolfsymb_core PUBLIC -fsanitize=thread)
endif()

# Optional neural simplifier runtime, owned by wolf_neural_module. It is compiled
# into wolfsymb._core (one kernel instance, so Expr pointers are shared).
if(WOLFSYMB_WITH_NEURAL)
  if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/wolf_neural_module/cpp/CMakeLists.txt")
    message(FATAL_ERROR "WOLFSYMB_WITH_NEURAL=ON needs wolf_neural_module/cpp/CMakeLists.txt")
  endif()
  add_subdirectory(wolf_neural_module/cpp)   # defines wolfsymb_neural_rt (static; links wolfsymb_core)
endif()

if(WOLFSYMB_BUILD_TESTS)
  find_package(Catch2 3 QUIET)
  if(Catch2_FOUND)
    enable_testing()
    file(GLOB WOLFSYMB_TEST_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/*.cpp")
    add_executable(wolfsymb_tests ${WOLFSYMB_TEST_SOURCES})
    target_link_libraries(wolfsymb_tests PRIVATE wolfsymb_core Catch2::Catch2WithMain)
    include(Catch)
    catch_discover_tests(wolfsymb_tests)
  else()
    message(STATUS "Catch2 not found: C++ tests disabled")
  endif()
endif()

# LibraryLink bridge (Mathematica calls WolfSymb in-process), built when the
# Wolfram Library headers are found.
find_path(WOLFRAM_LIBRARY_INCLUDE WolframLibrary.h
  HINTS ENV WOLFRAM_INCLUDE
  PATHS "/Applications/Wolfram.app/Contents/SystemFiles/IncludeFiles/C"
        "/Applications/Mathematica.app/Contents/SystemFiles/IncludeFiles/C"
        "/usr/local/Wolfram/Mathematica/15.0/SystemFiles/IncludeFiles/C")
option(WOLFSYMB_BUILD_LIBRARYLINK "Build the LibraryLink bridge" ON)
if(WOLFSYMB_BUILD_LIBRARYLINK AND WOLFRAM_LIBRARY_INCLUDE)
  add_library(wolfsymb_librarylink SHARED librarylink/wolfsymb_librarylink.cpp)
  target_include_directories(wolfsymb_librarylink PRIVATE "${WOLFRAM_LIBRARY_INCLUDE}")
  target_link_libraries(wolfsymb_librarylink PRIVATE wolfsymb_core)
  set_target_properties(wolfsymb_librarylink PROPERTIES PREFIX "" OUTPUT_NAME "WolfSymbLink")
endif()

if(WOLFSYMB_BUILD_PYTHON)
  find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
  find_package(nanobind CONFIG REQUIRED)
  nanobind_add_module(_core NB_STATIC bindings/module.cpp bindings/algebra.cpp bindings/polylog.cpp bindings/numbertheory.cpp bindings/polytools.cpp bindings/algebraic.cpp bindings/numberfield.cpp bindings/rewrite.cpp bindings/lambertw.cpp bindings/calcium.cpp bindings/numeric_interpolation.cpp bindings/numeric_roots.cpp bindings/numeric_linear.cpp bindings/numeric_spectra.cpp bindings/cad.cpp bindings/zerotest.cpp bindings/simplify_pipeline.cpp)
  target_sources(_core PRIVATE bindings/gruntz.cpp)  # W10-4: C++ Gruntz driver
  target_sources(_core PRIVATE bindings/risch.cpp)  # W10-3: C++ Risch core
  target_sources(_core PRIVATE bindings/eta_packet.cpp)  # eta-series packets, MZV-layer controls
  target_sources(_core PRIVATE bindings/hep.cpp)  # IBP reduction, symbols, intersection numbers, Feynman DEs
  target_sources(_core PRIVATE bindings/modular.cpp)  # Modulus -> p linear algebra, BernoulliB
  target_sources(_core PRIVATE bindings/dataio.cpp)  # data import/export codecs (IO1)
  target_link_libraries(_core PRIVATE wolfsymb_core)
  if(APPLE)
    target_link_libraries(_core PRIVATE "-framework Accelerate")
    target_compile_definitions(_core PRIVATE WOLFSYMB_ACCELERATE)
  endif()
  if(WOLFSYMB_WITH_NEURAL)
    target_link_libraries(_core PRIVATE wolfsymb_neural_rt)
    target_sources(_core PRIVATE wolf_neural_module/cpp/neural/bind.cpp)
    target_compile_definitions(_core PRIVATE WOLFSYMB_WITH_NEURAL)
  endif()
  install(TARGETS _core LIBRARY DESTINATION wolfsymb)
  add_subdirectory(cpp/math_layout)
endif()
