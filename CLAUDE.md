# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Real-time smoke/fluid simulation using C++ and OpenGL. The project implements incompressible fluid dynamics using a staggered grid (MAC grid) approach where velocities are stored on cell edges and pressures at cell centers.

**Tech Stack:**
- C++ 17
- OpenGL 3.3 Core Profile
- GLFW (windowing), GLEW (OpenGL extensions), GLM (math), FreeType (text rendering)
- CMake build system

## Build Commands

```bash
# Build the project
mkdir -p build
cd build
cmake ..
make

# Run the simulation
./smoke_simulation
```

The build process automatically copies the `shaders/` directory to the build directory.

## Code Architecture

### Fluid Simulation

**FluidSolver** - Located in `FluidSolver.h/cpp`, used by `main.cpp`
- Staggered grid (MAC grid) implementation
- Uses flat 1D arrays indexed as `[i * n + j]` for performance
- Fields: `u` (horizontal velocities), `v` (vertical velocities), `p` (pressure), `s` (solid mask), `m` (smoke density)
- Key methods:
  - `integrate()` - Add gravity to vertical velocities
  - `solveIncompressibility()` - Enforce incompressibility constraint
  - `extrapolate()` - Extrapolate velocities to boundaries
  - `advectVel()` - Semi-Lagrangian velocity advection
  - `advectSmoke()` - Semi-Lagrangian smoke advection
  - `simulate()` - Main simulation step
- Scene system with different scenarios:
  - Scene 0: Tank with gravity
  - Scene 1/3: Vortex shedding with obstacle
  - Scene 2: Paint mode

### Rendering System

- **Shader class** (`Shader.h/cpp`): Wrapper for loading and using GLSL shaders
- **TextRenderer class** (`TextRenderer.h/cpp`): FreeType-based text rendering for displaying pressure values
- **Shaders**:
  - `grid.vs/fs` - Grid visualization
  - `arrow.fs` - Velocity field arrows
  - `circle.fs` - Mouse interaction circle
  - `text.vs/fs` - Text rendering

### Coordinate Systems

- Screen space: Origin at bottom-left (OpenGL convention)
- Grid indexing: `[row][col]` where row increases upward, column increases rightward
- Staggered grid (v1):
  - X-velocities live on vertical edges between cells
  - Y-velocities live on horizontal edges between cells
  - Pressures live at cell centers

### Key Implementation Details

**FluidSolver v1 (main.cpp):**
- Uses `CELL_WIDTH` to divide screen into grid cells
- Interactive: Space bar triggers pressure solve iterations
- Mouse down draws circle and can add forces
- Visualizes velocities as arrows and displays pressure values as text

**FluidSolver v2 (main2.cpp):**
- Uses `Scene` struct to manage simulation parameters
- Scene types: 0=tank with gravity, 1/3=vortex shedding with inflow, 2=paint
- Simulation parameters: `dt`, `numIters`, `overRelaxation`, gravity
- More complete physics: gravity integration, incompressibility solving, advection

### Development Notes

- macOS compatibility: CoreFoundation framework linked in CMakeLists.txt
- Font path hardcoded to `/System/Library/Fonts/Supplemental/Arial.ttf` (macOS-specific)
- Both implementations use double-buffering: `new*` arrays for updating velocities without self-interference
- Boundary conditions: Solid cells have zero velocity, enforced via `solidMap` or `s` field
