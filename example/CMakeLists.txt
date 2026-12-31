##########################################################
##################### GN-PHD Example #####################
##########################################################
find_package(Python3 COMPONENTS Interpreter Development NumPy REQUIRED)

add_executable(${EXAMPLE_PROJECT_NAME}
  cv_gm_phd.cpp
  example.cpp
  trajectory_generation.cpp
)

target_include_directories(${EXAMPLE_PROJECT_NAME}
  PUBLIC
  $<TARGET_PROPERTY:gm-phd,INTERFACE_INCLUDE_DIRECTORIES>
  ${Python3_INCLUDE_DIRS}
  ${Python3_NumPy_INCLUDE_DIRS}
  utils
)

target_link_libraries(${EXAMPLE_PROJECT_NAME}
  gm-phd
  Python3::Python
)

set(MOVING_SENSOR_EXAMPLE_TARGET ${EXAMPLE_PROJECT_NAME}_moving_sensor)
add_executable(${MOVING_SENSOR_EXAMPLE_TARGET}
  cv_gm_phd.cpp
  moving_sensor_example.cpp
)

target_include_directories(${MOVING_SENSOR_EXAMPLE_TARGET}
  PUBLIC
  $<TARGET_PROPERTY:gm-phd,INTERFACE_INCLUDE_DIRECTORIES>
  ${Python3_INCLUDE_DIRS}
  ${Python3_NumPy_INCLUDE_DIRS}
  utils
)

target_link_libraries(${MOVING_SENSOR_EXAMPLE_TARGET}
  gm-phd
  Python3::Python
)

set(GGIW_EXAMPLE_TARGET ${EXAMPLE_PROJECT_NAME}_ggiw)
add_executable(${GGIW_EXAMPLE_TARGET}
  cv_gm_phd.cpp
  ggiw_extended_objects_example.cpp
)

target_include_directories(${GGIW_EXAMPLE_TARGET}
  PUBLIC
  $<TARGET_PROPERTY:gm-phd,INTERFACE_INCLUDE_DIRECTORIES>
  ${Python3_INCLUDE_DIRS}
  ${Python3_NumPy_INCLUDE_DIRS}
  utils
)

target_link_libraries(${GGIW_EXAMPLE_TARGET}
  gm-phd
  Python3::Python
)
