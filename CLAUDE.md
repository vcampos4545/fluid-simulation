# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Real-time smoke/fluid simulation using C++ and OpenGL, rendered with [VGL](https://github.com/vcampos4545/VGL) (`vcampos4545/VGL`, pulled in via CMake `FetchContent`). The simulation is a port of Matthias Muller's "Euler Fluid" reference implementation (Ten Minute Physics), using a staggered grid (MAC grid) approach where velocities are stored on cell edges and pressures at cell centers.

**Tech Stack:**
- C++ 20
- VGL (`GUI` window/input, `Renderer2D` for scalar-field + batched line/point rendering) — wraps GLFW/GLEW/GLM
- CMake build system (VGL fetched via `FetchContent` from GitHub, `main` branch)

## Build Commands

```bash
mkdir -p build
cd build
cmake ..
make

./smoke_simulation
```

## Code Architecture

### Fluid Simulation

**FluidSolver** (`src/FluidSolver.h/.cpp`), driven by `src/main.cpp`
- Staggered grid (MAC grid) implementation
- Flat 1D arrays indexed as `[i * numY + j]`
- Fields: `u`/`v` (edge velocities), `p` (pressure), `s` (solid mask: 0=solid, 1=fluid), `m` (smoke density)
- Key methods: `integrate()`, `solveIncompressibility()`, `extrapolate()`, `sampleField()` (bilinear, takes float x/y), `advectVel()`, `advectSmoke()`, `simulate()`
- `sampleField` must take float coordinates — it's called with sub-cell positions during semi-Lagrangian advection; a previous bug had it truncate to int, and `simulate()` had a second bug where pressure was reset via `p.resize(numCells, 0)`, which is a no-op once the vector is already that size (fixed via `std::fill`).

### Rendering (`src/main.cpp`)

Built on VGL's `GUI` (window/input) + `Renderer2D` (orthographic 2D renderer):
- Domain is simulated in world-space meters (`domainHeight = 1.0`, width from window aspect), mapped to screen via `Renderer2D::camera` (a `Camera2D`).
- Pressure/smoke fields are uploaded each frame as `DataTexture` (R32F) and drawn with `drawScalarField()`, composited against a solid-mask `DataTexture` (derived from `1 - s`) for obstacle/boundary visualization.
- Velocity arrows and streamlines use `drawLine`/`drawPolyline` (batched).
- Obstacle outlines use `drawCircleOutline` or `drawPolyline` (airfoil).

### Scene System

Ported from the reference HTML (`setupScene`, `setObstacle`):
- Scene 0: Tank with gravity, pressure view
- Scene 1: Wind tunnel, vortex shedding around an obstacle
- Scene 2: Paint mode (draw obstacle, smoke colored by time)
- Scene 3: Hires wind tunnel (finer grid, more solver iterations)

Keys `1`-`4` switch scenes; see the controls printed to stdout on launch (`P` pause, `N` step, `V`/`L`/`G`/`K` toggle velocity/streamlines/pressure/smoke, `O` overrelax, `A` toggle obstacle shape, `[`/`]` airfoil angle of attack). Left-drag places/moves the obstacle.

### Obstacle Shapes

`ObstacleShape` in `main.cpp` supports:
- **Circle** — distance test against `obstacleRadius`.
- **Airfoil** — NACA 4-digit symmetric (NACA00xx) profile (`airfoilHalfThickness`, `insideAirfoil`, `airfoilOutline`), with `obstacleRadius` reused as chord length, plus `airfoilAngle` (angle of attack, standard convention: positive = nose up) and `airfoilThickness` (thickness ratio). Geometry functions take a chord-direction angle internally, which is `-airfoilAngle` — see the comment above `insideAirfoil()` before touching angle math.

### Airfoil Aerodynamic Metrics (`computeAirfoilAero()` in `main.cpp`)

Only active for the airfoil obstacle. Integrates sampled surface pressure (`FluidSolver::sampleField(..., FieldType::P_FIELD)`, probed just outside the surface along the outward normal) around the airfoil outline each frame to get:
- Net lift/drag (world-frame force components; freestream is along +x), moment about the leading edge and quarter-chord.
- **Center of pressure** — solved from `x_cp = M_le / N` (N = force normal to chord), drawn as a point; undefined (not drawn) when the normal force is ~0.
- Quarter-chord point drawn as a fixed marker — the theoretical aerodynamic center for a thin symmetric airfoil, *not* solved from the live flow (that would need an AoA sweep with a separately converged flow per angle, too expensive to do live).
- `Cl`, `Cd`, `Cm_c4` non-dimensionalized against dynamic pressure sampled from the actual inlet velocity (`f->u[1][*]`, which stays fixed for the scene's lifetime since its left neighbor cell is solid).
- **Caveat:** the solver has no explicit viscosity term, so this is pressure/form drag only — no skin friction — meaning `Cd` reads low versus a real wind tunnel.

Toggle with `C`; printed to stdout every 30 frames when enabled.

### Development Notes

- macOS: CoreFoundation framework linked in `CMakeLists.txt` (required by VGL's dependencies).
- No text/HUD rendering — controls and scene info are printed to stdout at startup.
