################################
# GTest
################################
project(googletest-git NONE)

include(FetchContent)
FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG        52eb810 # release-1.17.0
)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

################################
# Tests
################################
add_executable(${TEST_PROJECT_NAME}
    ../example/cv_gm_phd.cpp
    birth_model_base_test.cpp
    calibrated_object_test.cpp
    distance_partitioner_test.cpp
    filter_factory_test.cpp
    gm_phd_test.cpp
    ggiw_phd_test.cpp
    phd_sensor_movement_test.cpp
)

target_include_directories(${TEST_PROJECT_NAME} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../example)

target_link_libraries(${TEST_PROJECT_NAME}
    gtest 
    gtest_main
        
    gm-phd
)