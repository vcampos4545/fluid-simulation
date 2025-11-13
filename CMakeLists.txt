cmake_minimum_required(VERSION 3.10)
project(FluidSimulation)

# Set C++ standard
set(CMAKE_CXX_STANDARD 17)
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

# Find GLEW
find_package(GLEW REQUIRED)

# Find GLFW
find_package(glfw3 REQUIRED)

# Find OpenGL
find_package(OpenGL REQUIRED)

# Find GLM
find_package(glm REQUIRED)

# Add executable
add_executable(fluid_simulation src/main.cpp src/Shader.cpp src/FluidSolver.cpp)

# Link libraries
target_link_libraries(fluid_simulation
    GLEW::GLEW
    glfw
    ${OPENGL_LIBRARIES}
    glm::glm
)

# On macOS, we need to link against the CoreFoundation framework
if (APPLE)
    target_link_libraries(fluid_simulation "-framework CoreFoundation")
endif()

# Copy shaders to build directory
file(COPY shaders DESTINATION ${CMAKE_BINARY_DIR})
