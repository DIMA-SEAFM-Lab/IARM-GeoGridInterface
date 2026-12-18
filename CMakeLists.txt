cmake_minimum_required(VERSION 3.10)

project(IARM-GeoGridInterface VERSION 1.0.0 LANGUAGES CXX)

# Default to an optimised build when no build type is given on the command line.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Optional placeholder executable for 2D airfoil grids (not implemented yet).
option(IARM_BUILD_AIRFOIL_GRID "Also build the IARM_AirfoilGrid placeholder" OFF)

# -----------------------------------------------------------------------------
# Sources
# -----------------------------------------------------------------------------
# The mesher writes a Gmsh .geo script and then calls the `gmsh` executable at
# run time, so no Gmsh library is needed to compile it.
file(GLOB IARM_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)

function(iarm_add_executable name grid_type)
  add_executable(${name} ${IARM_SOURCES})
  target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
  # grid_type selects the tool at compile time: 1 = rotor (turbomachinery), 2 = airfoil
  target_compile_definitions(${name} PRIVATE grid_type=${grid_type}
                                             IARM_VERSION="${PROJECT_VERSION}")
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(${name} PRIVATE -Wall)
  endif()
  install(TARGETS ${name} RUNTIME DESTINATION bin)
endfunction()

iarm_add_executable(IARM_TurbGrid 1)
if(IARM_BUILD_AIRFOIL_GRID)
  iarm_add_executable(IARM_AirfoilGrid 2)
endif()
