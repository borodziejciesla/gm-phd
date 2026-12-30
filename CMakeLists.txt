cmake_minimum_required (VERSION 3.22)

project("gm-phd" VERSION 0.0.1
  DESCRIPTION "C++ implementation of GM-PHD Multiple Object Tracker"
  HOMEPAGE_URL "https://github.com/borodziejciesla/gm-phd")

set(TEST_PROJECT_NAME ${PROJECT_NAME}_tests)
set(EXAMPLE_PROJECT_NAME ${PROJECT_NAME}_example)

option(BUILD_TESTS "Build tests" ON)
option(BUILD_EXAMPLE "Build example" OFF)
option(ENABLE_COVERAGE "Enable compiler coverage instrumentation" OFF)

###############################################
################## Library ####################
###############################################
include(GNUInstallDirs)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(TBB REQUIRED)

add_library(${PROJECT_NAME} INTERFACE)

if(CMAKE_VERSION VERSION_LESS "3.25")
    target_compile_options(${PROJECT_NAME} INTERFACE -std=c++2c)
else()
    target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_26)
endif()

target_include_directories(${PROJECT_NAME}
  INTERFACE
    include
    include/birth
    include/filters
    include/partitioning
    utils
    ${EIGEN_INCLUDE_DIR}
)

target_link_libraries(${PROJECT_NAME}
  INTERFACE
    Eigen3::Eigen
    TBB::tbb
)

if(ENABLE_COVERAGE)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    message(FATAL_ERROR "ENABLE_COVERAGE requires GCC or Clang")
  endif()

  target_compile_options(${PROJECT_NAME} INTERFACE --coverage -O0 -g)
  target_link_options(${PROJECT_NAME} INTERFACE --coverage)
endif()

###############################################
################# Examples ####################
###############################################
if(BUILD_EXAMPLE)    
    add_subdirectory(example)
endif() # BUILD_EXAMPLE

# ###############################################
# ################ Unit Tests ###################
# ###############################################
if(BUILD_TESTS)    
    add_subdirectory(tests)    
    enable_testing()
    add_test(NAME ${TEST_PROJECT_NAME} COMMAND $<TARGET_FILE:${TEST_PROJECT_NAME}>)

    if(ENABLE_COVERAGE)
      target_compile_options(${TEST_PROJECT_NAME} PRIVATE --coverage -O0 -g)
      target_link_options(${TEST_PROJECT_NAME} PRIVATE --coverage)
    endif()
endif() #   BUILD_TESTS