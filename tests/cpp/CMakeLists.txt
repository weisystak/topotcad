include(FetchContent)
FetchContent_Declare(googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG v1.15.2
  GIT_SHALLOW TRUE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_executable(topotcad_tests
  test_grid.cpp
  test_level_set.cpp
  test_advection.cpp
  test_fast_marching.cpp
  test_geometry.cpp
  test_io.cpp
)
target_link_libraries(topotcad_tests PRIVATE topotcad::topotcad GTest::gtest_main)
target_compile_options(topotcad_tests PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall -Wextra>)

include(GoogleTest)
gtest_discover_tests(topotcad_tests)
