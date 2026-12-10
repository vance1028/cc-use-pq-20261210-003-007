cmake_minimum_required(VERSION 3.16)
project(comfort_plate LANGUAGES CXX)
option(ENABLE_ASAN "Enable address sanitizer" OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(ENABLE_ASAN)
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address -no-pie)
endif()
add_compile_options(-Wall -Wextra -Wpedantic -Werror)
add_library(comfort
  src/config/problem.cpp
  src/config/law.cpp
  src/mesh/grid.cpp
  src/numerics/stencil.cpp
  src/numerics/integrator.cpp
  src/numerics/nonlinear.cpp
  src/review/audit.cpp
  src/review/nonlinear_ref.cpp
  src/io/archive.cpp
  src/review/study.cpp
  src/review/series.cpp)
target_include_directories(comfort PUBLIC include)
add_executable(comfort_plate src/main.cpp)
target_link_libraries(comfort_plate PRIVATE comfort)
enable_testing()
add_executable(test_comfort tests/main.cpp tests/config_tests.cpp tests/numeric_tests.cpp tests/io_tests.cpp tests/nonlinear_tests.cpp)
target_link_libraries(test_comfort PRIVATE comfort)
target_include_directories(test_comfort PRIVATE tests)
target_compile_definitions(test_comfort PRIVATE
  COMFORT_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/fixtures")
add_test(NAME comfort_core COMMAND test_comfort)
add_test(NAME comfort_demo COMMAND comfort_plate study ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/demo.plate 8 16 32)
set_tests_properties(comfort_demo PROPERTIES PASS_REGULAR_EXPRESSION "convergence_pass=yes")
add_test(NAME comfort_nonlinear_smooth_check
  COMMAND comfort_plate nlcheck
    ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/nonlinear_smooth.plate
    ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/nonlinear_smooth.ref.csv
    16 32 64)
set_tests_properties(comfort_nonlinear_smooth_check PROPERTIES
  PASS_REGULAR_EXPRESSION "nl_check_pass=yes")
add_test(NAME comfort_nonlinear_segmented
  COMMAND comfort_plate solve ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/nonlinear_segmented.plate)
set_tests_properties(comfort_nonlinear_segmented PROPERTIES
  PASS_REGULAR_EXPRESSION "nonlinear_balance_pass=yes")
add_test(NAME comfort_nonlinear_asan_cross
  COMMAND comfort_plate solve ${CMAKE_CURRENT_SOURCE_DIR}/fixtures/nonlinear_asan_cross.plate)
set_tests_properties(comfort_nonlinear_asan_cross PROPERTIES
  PASS_REGULAR_EXPRESSION "segment_crossings=[1-9][0-9]* .*nonlinear_balance_pass=yes")
