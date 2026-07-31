#include <vector>

enum class FieldType
{
  U_FIELD, // Horizontal Velo field
  V_FIELD, // Vertical Velo field
  S_FIELD, // Smoke field
  P_FIELD  // Pressure field
};

class FluidSolver
{

public:
  FluidSolver(float density, int numX, int numY, float h);

  float density; // Fluid density
  int numX;      // Number of cells in each row
  int numY;      // Number of cells in each column
  int numCells;  // Total number of cells
  float h;       // Cell size in simulation units

  std::vector<float> u;    // Horizontal edge velocities
  std::vector<float> v;    // Vertical edge velocities
  std::vector<float> newU; // Temp buffer for velocity advection
  std::vector<float> newV; // Temp buffer for velocity advection
  std::vector<float> p;    // Cell pressures
  std::vector<float> s;    // Solid cell mapping (0.0 = solid, 1.0 = fluid)
  std::vector<float> m;    // Smoke density
  std::vector<float> newM; // Temp buffer for smoke advection

  void integrate(float dt, float gravity);                                   // Add gravity to vertical velocities
  void solveIncompressibility(int numIters, float dt, float overRelaxation); // Solve for incompressibility
  void extrapolate();                                                        // Extrapolate velocities to boundaries
  float sampleField(float x, float y, FieldType fieldType);                 // Sample field value at position
  float avgU(int i, int j);                                                  // Average horizontal velocity at cell
  float avgV(int i, int j);                                                  // Average vertical velocity at cell
  void advectVel(float dt);                                                  // Advect velocity field
  void advectSmoke(float dt);                                                // Advect smoke field
  void simulate(float dt, float gravity, int numIters, float overRelaxation); // Run one simulation step

private:
};