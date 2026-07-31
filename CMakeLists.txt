cmake_minimum_required(VERSION 3.16)
project(FluidSimulation)

# Set C++ standard
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED True)

# Enable optimizations
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Add compiler optimization flags
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  if(MSVC)
    add_compile_options(/O2)
  else()
    add_compile_options(-O3 -march=native)
  endif()
endif()

# Pull in VGL (2D/3D OpenGL rendering layer)
include(FetchContent)
FetchContent_Declare(
  vgl
  GIT_REPOSITORY https://github.com/vcampos4545/VGL.git
  GIT_TAG main
)
set(VGL_BUILD_EXAMPLE OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(vgl)

# Add executable
add_executable(smoke_simulation src/main.cpp src/FluidSolver.cpp)

# Link libraries
target_link_libraries(smoke_simulation vgl)

# On macOS, we need to link against the CoreFoundation framework
if (APPLE)
    target_link_libraries(smoke_simulation "-framework CoreFoundation")
endif()
