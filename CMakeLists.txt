cmake_minimum_required(VERSION 3.20)
project(HwyFFTL VERSION 0.1.0 LANGUAGES CXX)

option(HWYFFTL_BUILD_TESTS "Build HwyFFTL CTest suite and oracle runner" ON)
option(HWYFFTL_NO_EXCEPTIONS "Build library without C++ exceptions or RTTI" OFF)
option(HWYFFTL_ENABLE_SANITIZERS "Enable ASan + UBSan for tests" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(hwy QUIET)
if(NOT TARGET hwy)
  include(FetchContent)
  set(HWY_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
  set(HWY_ENABLE_EXAMPLES OFF CACHE BOOL "" FORCE)
  set(HWY_ENABLE_CONTRIB OFF CACHE BOOL "" FORCE)
  set(HWY_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(
    highway
    GIT_REPOSITORY https://github.com/google/highway.git
    GIT_TAG 1.4.0
    GIT_SHALLOW TRUE
  )
  FetchContent_MakeAvailable(highway)
endif()

add_library(hwyfftl STATIC
  src/planner.cpp
  src/kernels_f32.cpp
  src/kernels_f64.cpp
)
add_library(hwyfftl::hwyfftl ALIAS hwyfftl)

target_include_directories(hwyfftl
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)

target_link_libraries(hwyfftl PRIVATE hwy)

if(MSVC)
  target_compile_options(hwyfftl PRIVATE /W4 /fp:precise)
else()
  target_compile_options(hwyfftl PRIVATE
    -Wall
    -Wextra
    -Wpedantic
    -fno-math-errno
  )
  if(HWYFFTL_NO_EXCEPTIONS)
    target_compile_options(hwyfftl PRIVATE -fno-exceptions -fno-rtti)
  endif()
  if(HWYFFTL_ENABLE_SANITIZERS)
    target_compile_options(hwyfftl PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(hwyfftl PUBLIC -fsanitize=address,undefined)
  endif()
endif()

if(HWYFFTL_BUILD_TESTS)
  enable_testing()

  add_executable(test_hwyfftl tests/test_hwyfftl.cpp)
  target_link_libraries(test_hwyfftl PRIVATE hwyfftl)
  if(NOT MSVC)
    target_compile_options(test_hwyfftl PRIVATE -Wall -Wextra -Wpedantic)
    if(HWYFFTL_NO_EXCEPTIONS)
      target_compile_options(test_hwyfftl PRIVATE -fno-exceptions -fno-rtti)
    endif()
  endif()
  add_test(NAME test_hwyfftl COMMAND test_hwyfftl)

  add_executable(hwyfftl_oracle_runner tools/hwyfftl_oracle_runner.cpp)
  target_link_libraries(hwyfftl_oracle_runner PRIVATE hwyfftl)
  if(NOT MSVC)
    target_compile_options(hwyfftl_oracle_runner PRIVATE -Wall -Wextra -Wpedantic)
    if(HWYFFTL_NO_EXCEPTIONS)
      target_compile_options(hwyfftl_oracle_runner PRIVATE -fno-exceptions -fno-rtti)
    endif()
  endif()
endif()
