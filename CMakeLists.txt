cmake_minimum_required(VERSION 3.20)
project(topotcad VERSION 0.1.0 LANGUAGES CXX)

option(TOPOTCAD_BUILD_PYTHON "Build the Python extension module" ON)
option(TOPOTCAD_BUILD_TESTS "Build the C++ unit tests (GoogleTest)" ${PROJECT_IS_TOP_LEVEL})
option(TOPOTCAD_USE_OPENMP "Parallelise the core with OpenMP when available" ON)
option(TOPOTCAD_SANITIZE "Build with AddressSanitizer + UndefinedBehaviorSanitizer" OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(TOPOTCAD_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -g)
  add_link_options(-fsanitize=address,undefined)
endif()

# ---- core library -------------------------------------------------------------------
add_library(topotcad STATIC
  src/advection.cpp
  src/fast_marching.cpp
  src/geometry.cpp
  src/io.cpp
  src/level_set.cpp
)
add_library(topotcad::topotcad ALIAS topotcad)
target_include_directories(topotcad PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_compile_features(topotcad PUBLIC cxx_std_17)
target_compile_definitions(topotcad PUBLIC TOPOTCAD_VERSION="${PROJECT_VERSION}")
set_target_properties(topotcad PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(topotcad PRIVATE
  $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion>
  $<$<CXX_COMPILER_ID:MSVC>:/W4>
)

if(TOPOTCAD_USE_OPENMP)
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(topotcad PUBLIC OpenMP::OpenMP_CXX)
    message(STATUS "topotcad: OpenMP enabled")
  else()
    message(STATUS "topotcad: OpenMP not found, building serial core")
  endif()
endif()

# ---- Python extension ---------------------------------------------------------------
if(TOPOTCAD_BUILD_PYTHON)
  set(PYBIND11_FINDPYTHON ON)
  find_package(Python 3.9 COMPONENTS Interpreter Development.Module REQUIRED)

  find_package(pybind11 CONFIG QUIET)
  if(NOT pybind11_FOUND)
    # Fall back to the pybind11 installed in the Python environment (pip install pybind11).
    execute_process(
      COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
      OUTPUT_VARIABLE pybind11_DIR OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    find_package(pybind11 CONFIG QUIET)
  endif()
  if(NOT pybind11_FOUND)
    message(STATUS "topotcad: pybind11 not found, fetching it")
    include(FetchContent)
    FetchContent_Declare(pybind11
      GIT_REPOSITORY https://github.com/pybind/pybind11.git
      GIT_TAG v2.13.6
      GIT_SHALLOW TRUE)
    FetchContent_MakeAvailable(pybind11)
  endif()

  pybind11_add_module(_core MODULE src/bindings.cpp)
  target_link_libraries(_core PRIVATE topotcad::topotcad)

  if(SKBUILD)
    # pip / scikit-build-core: install next to python/topotcad/__init__.py
    install(TARGETS _core LIBRARY DESTINATION ${SKBUILD_PROJECT_NAME})
  else()
    # Plain CMake build: assemble an importable package under build/python/topotcad
    set(_pkg_dir "${CMAKE_BINARY_DIR}/python/topotcad")
    set_target_properties(_core PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${_pkg_dir}")
    file(GLOB _py_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/python/topotcad/*.py")
    foreach(_f IN LISTS _py_sources)
      get_filename_component(_name "${_f}" NAME)
      configure_file("${_f}" "${_pkg_dir}/${_name}" COPYONLY)
    endforeach()
    message(STATUS "topotcad: Python package will be assembled in ${CMAKE_BINARY_DIR}/python")
  endif()
endif()

# ---- tests ------------------------------------------------------------------------------
if(TOPOTCAD_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests/cpp)
  if(TOPOTCAD_BUILD_PYTHON AND NOT SKBUILD)
    add_test(NAME pytest
      COMMAND "${Python_EXECUTABLE}" -m pytest -q "${CMAKE_CURRENT_SOURCE_DIR}/tests/python")
    set_tests_properties(pytest PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
  endif()
endif()
