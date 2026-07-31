#include "FluidSolver.h"
#include <iostream>
#include <algorithm>

FluidSolver::FluidSolver(float density, int numX, int numY, float h)
    : density(density), numX(numX + 2), numY(numY + 2), numCells((numX + 2) * (numY + 2)), h(h)
{
  u.resize(numCells, 0.0f);
  v.resize(numCells, 0.0f);
  newU.resize(numCells, 0.0f);
  newV.resize(numCells, 0.0f);
  p.resize(numCells, 0.0f);
  s.resize(numCells, 0.0f);
  m.resize(numCells, 1.0f);
  newM.resize(numCells, 1.0f);
}

// integrate adds gravity to vertical velocities
void FluidSolver::integrate(float dt, float gravity)
{
  int n = numY;
  for (int i = 1; i < numX; ++i)
  {
    for (int j = 1; j < numY - 1; ++j)
    {
      if (s[i * n + j] != 0.0f && s[i * n + j - 1] != 0.0f)
      {
        v[i * n + j] += gravity * dt;
      }
    }
  }
}

// solveIncompressibility updates the pressure in the cell based on divergence and updates velocities to
// ensure incompressibility
void FluidSolver::solveIncompressibility(int numIters, float dt, float overRelaxation)
{
  int n = numY;
  float cp = density * h / dt; // constant

  for (int iter = 0; iter < numIters; ++iter)
  {
    for (int i = 1; i < numX - 1; ++i)
    {
      for (int j = 1; j < numY - 1; ++j)
      {
        if (s[i * n + j] == 0.0f)
          continue;

        // Get how many sides are solid
        float sx0 = s[(i - 1) * n + j];
        float sx1 = s[(i + 1) * n + j];
        float sy0 = s[i * n + j - 1];
        float sy1 = s[i * n + j + 1];
        float numFluid = sx0 + sx1 + sy0 + sy1;
        if (numFluid == 0.0f)
          continue;

        // calculate total divergence of cell (right - left) + (top - bottom)
        float div = u[(i + 1) * n + j] - u[i * n + j] + v[i * n + j + 1] - v[i * n + j];

        // average divergence
        float pVal = -div / numFluid;
        pVal *= overRelaxation;

        // Update pressure in cell
        p[i * n + j] += cp * pVal;

        // Update velocities
        u[i * n + j] -= sx0 * pVal;
        u[(i + 1) * n + j] += sx1 * pVal;
        v[i * n + j] -= sy0 * pVal;
        v[i * n + j + 1] += sy1 * pVal;
      }
    }
  }
}

void FluidSolver::extrapolate()
{
  int n = numY;
  for (int i = 0; i < numX; ++i)
  {
    u[i * n + 0] = u[i * n + 1];
    u[i * n + numY - 1] = u[i * n + numY - 2];
  }
  for (int j = 0; j < numY; ++j)
  {
    v[0 * n + j] = v[1 * n + j];
    v[(numX - 1) * n + j] = v[(numX - 2) * n + j];
  }
}

float FluidSolver::sampleField(float x, float y, FieldType fieldType)
{
  int n = numY;
  float h1 = 1.0f / h;
  float h2 = 0.5f * h;

  x = std::max(std::min(x, numX * h), h);
  y = std::max(std::min(y, numY * h), h);

  float dx = 0.0f;
  float dy = 0.0f;

  const std::vector<float> *f;

  switch (fieldType)
  {
  case FieldType::U_FIELD:
    f = &u;
    dy = h2;
    break;
  case FieldType::V_FIELD:
    f = &v;
    dx = h2;
    break;
  case FieldType::S_FIELD:
    f = &m;
    dx = h2;
    dy = h2;
    break;
  case FieldType::P_FIELD:
    f = &p;
    dx = h2;
    dy = h2;
    break;
  }

  float x0 = std::min((float)floor((x - dx) * h1), (float)(numX - 1));
  float tx = ((x - dx) - x0 * h) * h1;
  float x1 = std::min(x0 + 1.0f, (float)(numX - 1));

  float y0 = std::min((float)std::floor((y - dy) * h1), (float)(numY - 1));
  float ty = ((y - dy) - y0 * h) * h1;
  float y1 = std::min(y0 + 1.0f, (float)(numY - 1));

  float sx = 1.0f - tx;
  float sy = 1.0f - ty;

  float val = sx * sy * (*f)[x0 * n + y0] +
              tx * sy * (*f)[x1 * n + y0] +
              tx * ty * (*f)[x1 * n + y1] +
              sx * ty * (*f)[x0 * n + y1];

  return val;
}

float FluidSolver::avgU(int i, int j)
{
  int n = numY;
  float avgU = (u[i * n + j - 1] + u[i * n + j] +
                u[(i + 1) * n + j - 1] + u[(i + 1) * n + j]) *
               0.25f;
  return avgU;
}

float FluidSolver::avgV(int i, int j)
{
  int n = numY;
  float avgV = (v[(i - 1) * n + j] + v[i * n + j] +
                v[(i - 1) * n + j + 1] + v[i * n + j + 1]) *
               0.25f;
  return avgV;
}

void FluidSolver::advectVel(float dt)
{
  newU = u;
  newV = v;

  int n = numY;
  float h2 = 0.5f * h;

  for (int i = 1; i < numX; ++i)
  {
    for (int j = 1; j < numY; ++j)
    {

      // cnt++;

      // u component
      // if not solid, left not solid, and not boundary
      if (s[i * n + j] != 0.0f && s[(i - 1) * n + j] != 0.0f && j < numY - 1)
      {
        float x = i * h;
        float y = j * h + h2;
        float uVal = u[i * n + j];
        float vVal = avgV(i, j);
        //						var v = this.sampleField(x,y, V_FIELD);
        x = x - dt * uVal;
        y = y - dt * vVal;
        uVal = sampleField(x, y, FieldType::U_FIELD);
        newU[i * n + j] = uVal;
      }
      // v component
      if (s[i * n + j] != 0.0f && s[i * n + j - 1] != 0.0f && i < numX - 1)
      {
        float x = i * h + h2;
        float y = j * h;
        float uVal = avgU(i, j);
        //						var u = this.sampleField(x,y, U_FIELD);
        float vVal = v[i * n + j];
        x = x - dt * uVal;
        y = y - dt * vVal;
        vVal = sampleField(x, y, FieldType::V_FIELD);
        newV[i * n + j] = vVal;
      }
    }
  }

  u = newU;
  v = newV;
}

void FluidSolver::advectSmoke(float dt)
{
  newM = m;

  int n = numY;
  float h2 = 0.5f * h;

  for (int i = 1; i < numX - 1; ++i)
  {
    for (int j = 1; j < numY - 1; ++j)
    {

      if (s[i * n + j] != 0.0f)
      {
        float uVal = (u[i * n + j] + u[(i + 1) * n + j]) * 0.5f;
        float vVal = (v[i * n + j] + v[i * n + j + 1]) * 0.5f;
        float x = i * h + h2 - dt * uVal;
        float y = j * h + h2 - dt * vVal;

        newM[i * n + j] = sampleField(x, y, FieldType::S_FIELD);
      }
    }
  }
  m = newM;
}

void FluidSolver::simulate(float dt, float gravity, int numIters, float overRelaxation)
{
  integrate(dt, gravity);

  std::fill(p.begin(), p.end(), 0.0f);
  solveIncompressibility(numIters, dt, overRelaxation);

  extrapolate();
  advectVel(dt);
  advectSmoke(dt);
}