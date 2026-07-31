// Real-time smoke/fluid simulation, rendered with VGL.
// Simulation and scene setup are a port of Matthias Muller's "Euler Fluid"
// reference (fluid_sim_mac.html / Ten Minute Physics), adapted to VGL's
// Renderer2D scalar-field + batched-line/point rendering.
#include <vgl/vgl.h>
#include "FluidSolver.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

enum class ObstacleShape
{
  Circle,
  Airfoil
};

struct Scene
{
  float gravity = -9.81f;
  float dt = 1.0f / 60.0f;
  int numIters = 40;
  int frameNr = 0;
  float overRelaxation = 1.9f;

  float obstacleX = 0.0f;
  float obstacleY = 0.0f;
  float obstacleRadius = 0.15f; // circle radius, or airfoil chord length
  ObstacleShape obstacleShape = ObstacleShape::Airfoil;
  float airfoilAngle = 0.15f;     // angle of attack, radians
  float airfoilThickness = 0.12f; // NACA00xx thickness ratio (e.g. 0.12 = NACA0012)

  bool paused = false;
  int sceneNr = 0;
  bool showObstacle = false;
  bool showStreamlines = false;
  bool showVelocities = false;
  bool showPressure = false;
  bool showSmoke = true;
  bool showAero = true;

  FluidSolver *fluid = nullptr;
};

// ----------------------------------------------------------------------
// NACA 00xx symmetric airfoil geometry
// ----------------------------------------------------------------------

// Half-thickness of a NACA00xx airfoil at chordwise station xc in [0, 1].
float airfoilHalfThickness(float xc, float thickness)
{
  xc = std::clamp(xc, 0.0f, 1.0f);
  return 5.0f * thickness *
         (0.2969f * std::sqrt(xc) - 0.1260f * xc - 0.3516f * xc * xc +
          0.2843f * xc * xc * xc - 0.1015f * xc * xc * xc * xc);
}

// `angle` here is the raw chord-direction angle (leading edge -> trailing
// edge), not the aerodynamic angle of attack. Scene::airfoilAngle is stored
// in the standard AoA convention (positive = nose up = more lift), which is
// the negative of this chord-direction angle — callers pass -scene.airfoilAngle.
//
// Is world-space point (px,py) inside the airfoil centered at (cx,cy) with
// the given chord length, chord-direction angle, and thickness ratio?
bool insideAirfoil(float px, float py, float cx, float cy, float chord, float angle, float thickness)
{
  float dx = px - cx;
  float dy = py - cy;
  float ca = std::cos(-angle), sa = std::sin(-angle);
  float lx = dx * ca - dy * sa; // local frame: chord runs along +x
  float ly = dx * sa + dy * ca;
  lx += chord * 0.5f; // leading edge at local x = 0
  if (lx < 0.0f || lx > chord)
    return false;
  float halfT = airfoilHalfThickness(lx / chord, thickness) * chord;
  return std::fabs(ly) < halfT;
}

std::vector<glm::vec2> airfoilOutline(float cx, float cy, float chord, float angle, float thickness, int n = 40)
{
  std::vector<glm::vec2> pts;
  pts.reserve(2 * n + 2);
  float ca = std::cos(angle), sa = std::sin(angle);
  auto toWorld = [&](float lx, float ly)
  {
    float wx = lx * ca - ly * sa;
    float wy = lx * sa + ly * ca;
    return glm::vec2(cx + wx, cy + wy);
  };
  for (int i = 0; i <= n; ++i)
  { // upper surface, leading -> trailing edge
    float xc = (float)i / n;
    pts.push_back(toWorld(xc * chord - chord * 0.5f, airfoilHalfThickness(xc, thickness) * chord));
  }
  for (int i = n; i >= 0; --i)
  { // lower surface, trailing -> leading edge
    float xc = (float)i / n;
    pts.push_back(toWorld(xc * chord - chord * 0.5f, -airfoilHalfThickness(xc, thickness) * chord));
  }
  return pts;
}

// ----------------------------------------------------------------------
// Airfoil aerodynamic metrics — surface pressure integration
// ----------------------------------------------------------------------
//
// Force on the body is F = -∮ p·n̂ dA over the surface (n̂ outward). Since
// there's no explicit viscosity term in this solver, this captures form
// (pressure) drag and lift only — no skin-friction drag, so Cd here reads
// low vs. a real wind-tunnel Cd; numerical dissipation is the only stand-in
// for viscosity. Cl/Cm are still meaningful for a coarse, real-time picture.
//
// Moments are taken about the leading edge and quarter-chord; center of
// pressure is solved from the standard thin-airfoil relation x_cp = M_le/N
// (N = force component normal to the chord), which assumes the axial force
// contributes no moment about points on the chord line. The quarter-chord
// point is drawn as a fixed reference: for thin symmetric airfoils in
// potential flow it's the theoretical aerodynamic center (where Cm is ~
// independent of angle of attack); the true AC would need an AoA sweep,
// which isn't cheap to do live since each angle needs its own converged flow.
struct AeroMetrics
{
  bool valid = false;
  float lift = 0.0f;     // net pressure force, world +y (N per unit span)
  float drag = 0.0f;     // net pressure force, world +x (freestream is +x)
  float momentLE = 0.0f; // moment about leading edge, +CCW
  float momentC4 = 0.0f; // moment about quarter-chord
  glm::vec2 cp{0.0f, 0.0f};
  bool cpValid = false;
  float Cl = 0.0f, Cd = 0.0f, Cm_c4 = 0.0f;
  float Vinf = 0.0f;
};

AeroMetrics computeAirfoilAero(const Scene &scene)
{
  AeroMetrics out;
  if (scene.obstacleShape != ObstacleShape::Airfoil || !scene.fluid)
    return out;

  FluidSolver *f = scene.fluid;
  int n = f->numY;
  float chord = scene.obstacleRadius;
  // scene.airfoilAngle is the displayed angle of attack in the standard
  // aerodynamic convention (positive = leading edge pitched up = more lift).
  // The chord direction (LE -> TE) for that convention is the negative of
  // the stored angle — see the comment above insideAirfoil().
  float angle = -scene.airfoilAngle;
  glm::vec2 chordDir{std::cos(angle), std::sin(angle)};
  glm::vec2 normalDir{-chordDir.y, chordDir.x};
  glm::vec2 center{scene.obstacleX, scene.obstacleY};
  glm::vec2 leadingEdge = center - chordDir * (chord * 0.5f);
  glm::vec2 quarterChord = leadingEdge + chordDir * (chord * 0.25f);

  // Free-stream speed: the inlet column (i=1) keeps its inflow velocity for
  // the lifetime of the scene since its left neighbor is solid (see
  // solveIncompressibility — sx0=0 there means u[1][j] is never corrected).
  float vsum = 0.0f;
  int vcount = 0;
  for (int j = 1; j < f->numY - 1; ++j)
  {
    if (f->s[1 * n + j] != 0.0f)
    {
      vsum += f->u[1 * n + j];
      vcount++;
    }
  }
  out.Vinf = vcount > 0 ? vsum / vcount : 0.0f;

  auto outline = airfoilOutline(center.x, center.y, chord, angle, scene.airfoilThickness, 80);
  int segCount = (int)outline.size();
  float probeDist = 1.5f * f->h; // sample just outside the surface, in a fluid cell

  float Fx = 0.0f, Fy = 0.0f, Mle = 0.0f, Mc4 = 0.0f;
  for (int i = 0; i < segCount; ++i)
  {
    glm::vec2 a = outline[i];
    glm::vec2 b = outline[(i + 1) % segCount];
    glm::vec2 mid = 0.5f * (a + b);
    glm::vec2 tangent = b - a;
    float segLen = glm::length(tangent);
    if (segLen < 1e-6f)
      continue;
    tangent /= segLen;
    glm::vec2 normal{-tangent.y, tangent.x};
    if (glm::dot(normal, mid - center) < 0.0f)
      normal = -normal; // orient outward

    glm::vec2 probe = mid + normal * probeDist;
    float p = f->sampleField(probe.x, probe.y, FieldType::P_FIELD);

    glm::vec2 dF = -p * normal * segLen;
    Fx += dF.x;
    Fy += dF.y;

    glm::vec2 rLE = mid - leadingEdge;
    Mle += rLE.x * dF.y - rLE.y * dF.x;
    glm::vec2 rC4 = mid - quarterChord;
    Mc4 += rC4.x * dF.y - rC4.y * dF.x;
  }

  out.lift = Fy;
  out.drag = Fx;
  out.momentLE = Mle;
  out.momentC4 = Mc4;

  float N_chord = Fx * normalDir.x + Fy * normalDir.y;
  if (std::fabs(N_chord) > 1e-6f)
  {
    float xcp = Mle / N_chord; // distance from LE along the chord
    if (xcp > -0.5f * chord && xcp < 1.5f * chord)
    {
      out.cp = leadingEdge + chordDir * xcp;
      out.cpValid = true;
    }
  }

  float q = 0.5f * f->density * out.Vinf * out.Vinf;
  if (q > 1e-6f && chord > 1e-6f)
  {
    out.Cl = out.lift / (q * chord);
    out.Cd = out.drag / (q * chord);
    out.Cm_c4 = out.momentC4 / (q * chord * chord);
  }

  out.valid = true;
  return out;
}

// ----------------------------------------------------------------------
// Obstacle placement — stamps the solid mask / smoke / velocity fields
// ----------------------------------------------------------------------

void setObstacle(float x, float y, bool reset, Scene &scene)
{
  float vx = 0.0f, vy = 0.0f;
  if (!reset)
  {
    vx = (x - scene.obstacleX) / scene.dt;
    vy = (y - scene.obstacleY) / scene.dt;
  }
  scene.obstacleX = x;
  scene.obstacleY = y;

  FluidSolver *f = scene.fluid;
  int n = f->numY;
  float r = scene.obstacleRadius;

  for (int i = 1; i < f->numX - 2; ++i)
  {
    for (int j = 1; j < f->numY - 2; ++j)
    {
      f->s[i * n + j] = 1.0f;

      float cx = (i + 0.5f) * f->h;
      float cy = (j + 0.5f) * f->h;

      bool inside = (scene.obstacleShape == ObstacleShape::Circle)
                        ? ((cx - x) * (cx - x) + (cy - y) * (cy - y) < r * r)
                        : insideAirfoil(cx, cy, x, y, r, -scene.airfoilAngle, scene.airfoilThickness);

      if (inside)
      {
        f->s[i * n + j] = 0.0f;
        if (scene.sceneNr == 2)
          f->m[i * n + j] = 0.5f + 0.5f * std::sin(0.1f * scene.frameNr);
        else
          f->m[i * n + j] = 1.0f;
        f->u[i * n + j] = vx;
        f->u[(i + 1) * n + j] = vx;
        f->v[i * n + j] = vy;
        f->v[i * n + j + 1] = vy;
      }
    }
  }

  scene.showObstacle = true;
}

// ----------------------------------------------------------------------
// Scene setup — ports setupScene() from the reference implementation
// ----------------------------------------------------------------------

void setupScene(Scene &scene, int sceneNr, float domainWidth, float domainHeight)
{
  scene.sceneNr = sceneNr;
  scene.overRelaxation = 1.9f;
  scene.dt = 1.0f / 60.0f;
  scene.numIters = 40;
  scene.frameNr = 0;
  scene.showObstacle = false;

  int res = 400;
  if (sceneNr == 0)
    res = 50;
  else if (sceneNr == 3)
    res = 200;

  float h = domainHeight / res;
  int numX = (int)std::floor(domainWidth / h);
  int numY = (int)std::floor(domainHeight / h);
  float density = 1000.0f;

  delete scene.fluid;
  scene.fluid = new FluidSolver(density, numX, numY, h);
  FluidSolver *f = scene.fluid;
  int n = f->numY;

  if (sceneNr == 0)
  {
    // Tank
    scene.obstacleRadius = 0.15f;
    for (int i = 0; i < f->numX; ++i)
    {
      for (int j = 0; j < f->numY; ++j)
      {
        float s = 1.0f;
        if (i == 0 || i == f->numX - 1 || j == 0)
          s = 0.0f;
        f->s[i * n + j] = s;
      }
    }
    scene.gravity = -9.81f;
    scene.showPressure = true;
    scene.showSmoke = false;
    scene.showStreamlines = false;
    scene.showVelocities = false;
  }
  else if (sceneNr == 1 || sceneNr == 3)
  {
    // Wind tunnel / hires wind tunnel — vortex shedding
    scene.obstacleRadius = 0.15f;
    float inVel = 1.0f;
    for (int i = 0; i < f->numX; ++i)
    {
      for (int j = 0; j < f->numY; ++j)
      {
        float s = 1.0f;
        if (i == 0 || j == 0 || j == f->numY - 1)
          s = 0.0f;
        f->s[i * n + j] = s;
        if (i == 1)
          f->u[i * n + j] = inVel;
      }
    }

    int pipeH = (int)(0.1f * f->numY);
    int minJ = (int)std::floor(0.5f * f->numY - 0.5f * pipeH);
    int maxJ = (int)std::floor(0.5f * f->numY + 0.5f * pipeH);
    for (int j = minJ; j < maxJ; ++j)
      f->m[j] = 0.0f;

    setObstacle(domainWidth * 0.4f, domainHeight * 0.5f, true, scene);

    scene.gravity = 0.0f;
    scene.showPressure = false;
    scene.showSmoke = true;
    scene.showStreamlines = false;
    scene.showVelocities = false;

    if (sceneNr == 3)
    {
      scene.dt = 1.0f / 120.0f;
      scene.numIters = 100;
      scene.showPressure = true;
    }
  }
  else if (sceneNr == 2)
  {
    // Paint
    scene.obstacleRadius = 0.1f;
    scene.gravity = 0.0f;
    scene.overRelaxation = 1.0f;
    scene.showPressure = false;
    scene.showSmoke = true;
    scene.showStreamlines = false;
    scene.showVelocities = false;
  }
}

int main()
{
  GUI gui(900, 700, "Smoke Simulation");
  glfwSwapInterval(1);
  Renderer2D renderer(gui);

  float domainHeight = 1.0f;
  float domainWidth = domainHeight * renderer.getAspect();
  renderer.camera.setCenter({domainWidth * 0.5f, domainHeight * 0.5f}).setViewHeight(domainHeight * 1.1f);

  Scene scene;
  setupScene(scene, 1, domainWidth, domainHeight);

  std::cout << "Controls:\n"
            << "  1/2/3/4  Wind Tunnel / Hires Tunnel / Tank / Paint\n"
            << "  Left drag  move obstacle\n"
            << "  A  toggle circle/airfoil obstacle    [ ]  airfoil angle of attack\n"
            << "  V  velocities   L  streamlines   G  pressure   K  smoke   O  overrelax\n"
            << "  C  toggle aero overlay (Cl/Cd/Cm, center of pressure, force vectors)\n"
            << "  P  pause   N  step one frame while paused\n";

  std::vector<float> fieldBuf, maskBuf;
  DataTexture fieldTex, maskTex;

  bool mouseDown = false;

  while (!gui.shouldClose())
  {
    // ---- input ----
    if (gui.isKeyJustPressed(GLFW_KEY_1))
      setupScene(scene, 1, domainWidth, domainHeight);
    if (gui.isKeyJustPressed(GLFW_KEY_2))
      setupScene(scene, 3, domainWidth, domainHeight);
    if (gui.isKeyJustPressed(GLFW_KEY_3))
      setupScene(scene, 0, domainWidth, domainHeight);
    if (gui.isKeyJustPressed(GLFW_KEY_4))
      setupScene(scene, 2, domainWidth, domainHeight);

    if (gui.isKeyJustPressed(GLFW_KEY_P))
      scene.paused = !scene.paused;
    if (gui.isKeyJustPressed(GLFW_KEY_N))
    {
      scene.paused = false;
      scene.fluid->simulate(scene.dt, scene.gravity, scene.numIters, scene.overRelaxation);
      scene.frameNr++;
      scene.paused = true;
    }

    if (gui.isKeyJustPressed(GLFW_KEY_V))
      scene.showVelocities = !scene.showVelocities;
    if (gui.isKeyJustPressed(GLFW_KEY_L))
      scene.showStreamlines = !scene.showStreamlines;
    if (gui.isKeyJustPressed(GLFW_KEY_G))
      scene.showPressure = !scene.showPressure;
    if (gui.isKeyJustPressed(GLFW_KEY_K))
      scene.showSmoke = !scene.showSmoke;
    if (gui.isKeyJustPressed(GLFW_KEY_O))
      scene.overRelaxation = (scene.overRelaxation == 1.0f) ? 1.9f : 1.0f;
    if (gui.isKeyJustPressed(GLFW_KEY_C))
      scene.showAero = !scene.showAero;

    bool obstacleGeometryDirty = false;
    if (gui.isKeyJustPressed(GLFW_KEY_A))
    {
      scene.obstacleShape = (scene.obstacleShape == ObstacleShape::Circle) ? ObstacleShape::Airfoil : ObstacleShape::Circle;
      obstacleGeometryDirty = true;
    }
    if (gui.isKeyPressed(GLFW_KEY_LEFT_BRACKET))
    {
      scene.airfoilAngle -= 0.02f;
      obstacleGeometryDirty = true;
    }
    if (gui.isKeyPressed(GLFW_KEY_RIGHT_BRACKET))
    {
      scene.airfoilAngle += 0.02f;
      obstacleGeometryDirty = true;
    }
    // Re-stamp the solid mask so it reflects the new shape/angle immediately
    // (otherwise it's stale until the next mouse drag).
    if (obstacleGeometryDirty)
      setObstacle(scene.obstacleX, scene.obstacleY, true, scene);

    glm::vec2 worldMouse = renderer.screenToWorld(gui.getMousePosition());
    if (gui.isMouseButtonJustPressed(GLFW_MOUSE_BUTTON_LEFT))
    {
      mouseDown = true;
      setObstacle(worldMouse.x, worldMouse.y, true, scene);
    }
    else if (mouseDown && gui.isMouseButtonPressed(GLFW_MOUSE_BUTTON_LEFT))
    {
      setObstacle(worldMouse.x, worldMouse.y, false, scene);
    }
    if (gui.isMouseButtonJustReleased(GLFW_MOUSE_BUTTON_LEFT))
      mouseDown = false;

    // ---- simulate ----
    if (!scene.paused)
    {
      scene.fluid->simulate(scene.dt, scene.gravity, scene.numIters, scene.overRelaxation);
      scene.frameNr++;
    }

    AeroMetrics aero = computeAirfoilAero(scene);
    if (scene.showAero && aero.valid && scene.frameNr % 30 == 0)
    {
      std::cout << std::fixed << std::setprecision(3)
                << "AoA=" << glm::degrees(scene.airfoilAngle) << "deg"
                << "  Cl=" << aero.Cl << "  Cd=" << aero.Cd << "  Cm_c/4=" << aero.Cm_c4
                << "  L/D=" << (std::fabs(aero.Cd) > 1e-6f ? aero.Cl / aero.Cd : 0.0f)
                << "  Vinf=" << aero.Vinf << "m/s"
                << (aero.cpValid ? "" : "  [CP undefined: normal force ~0]") << "\n";
    }

    // ---- draw ----
    renderer.beginFrame({0.1f, 0.1f, 0.1f});

    FluidSolver *f = scene.fluid;
    int n = f->numY;
    glm::vec2 fieldOrigin{0.0f, 0.0f};
    glm::vec2 fieldSize{f->numX * f->h, f->numY * f->h};

    maskBuf.assign((size_t)f->numX * f->numY, 0.0f);
    for (int i = 0; i < f->numX; ++i)
      for (int j = 0; j < f->numY; ++j)
        maskBuf[(size_t)j * f->numX + i] = 1.0f - f->s[i * n + j];
    maskTex.uploadR32F(maskBuf.data(), f->numX, f->numY);

    if (scene.showPressure)
    {
      float minP = f->p[0], maxP = f->p[0];
      for (float pv : f->p)
      {
        minP = std::min(minP, pv);
        maxP = std::max(maxP, pv);
      }
      fieldBuf.assign((size_t)f->numX * f->numY, 0.0f);
      for (int i = 0; i < f->numX; ++i)
        for (int j = 0; j < f->numY; ++j)
          fieldBuf[(size_t)j * f->numX + i] = f->p[i * n + j];
      fieldTex.uploadR32F(fieldBuf.data(), f->numX, f->numY);
      renderer.drawScalarField(fieldTex, fieldOrigin, fieldSize, minP, maxP, Colormap::Jet, &maskTex);
    }
    else if (scene.showSmoke)
    {
      fieldBuf.assign((size_t)f->numX * f->numY, 0.0f);
      for (int i = 0; i < f->numX; ++i)
        for (int j = 0; j < f->numY; ++j)
          fieldBuf[(size_t)j * f->numX + i] = f->m[i * n + j];
      fieldTex.uploadR32F(fieldBuf.data(), f->numX, f->numY);
      Colormap map = (scene.sceneNr == 2) ? Colormap::Jet : Colormap::Grayscale;
      renderer.drawScalarField(fieldTex, fieldOrigin, fieldSize, 0.0f, 1.0f, map, &maskTex);
    }
    else
    {
      renderer.drawScalarField(maskTex, fieldOrigin, fieldSize, 0.0f, 1.0f, Colormap::Grayscale);
    }

    if (scene.showVelocities)
    {
      glm::vec3 color{0.0f, 0.0f, 0.0f};
      float scale = 0.02f;
      for (int i = 0; i < f->numX; ++i)
      {
        for (int j = 0; j < f->numY; ++j)
        {
          float u = f->u[i * n + j];
          float v = f->v[i * n + j];

          float x0 = i * f->h;
          float x1 = i * f->h + u * scale;
          float y = (j + 0.5f) * f->h;
          renderer.drawLine({x0, y}, {x1, y}, color);

          float x = (i + 0.5f) * f->h;
          float y0 = j * f->h;
          float y1 = j * f->h + v * scale;
          renderer.drawLine({x, y0}, {x, y1}, color);
        }
      }
    }

    if (scene.showStreamlines)
    {
      glm::vec3 color{0.0f, 0.0f, 0.0f};
      int numSegs = 15;
      for (int i = 1; i < f->numX - 1; i += 5)
      {
        for (int j = 1; j < f->numY - 1; j += 5)
        {
          float x = (i + 0.5f) * f->h;
          float y = (j + 0.5f) * f->h;
          std::vector<glm::vec2> pts{{x, y}};
          for (int s = 0; s < numSegs; ++s)
          {
            float u = f->sampleField(x, y, FieldType::U_FIELD);
            float v = f->sampleField(x, y, FieldType::V_FIELD);
            x += u * 0.01f;
            y += v * 0.01f;
            if (x > f->numX * f->h)
              break;
            pts.push_back({x, y});
          }
          renderer.drawPolyline(pts, color);
        }
      }
    }

    if (scene.showObstacle)
    {
      glm::vec3 color = scene.showPressure ? glm::vec3(0.0f, 0.0f, 0.0f) : glm::vec3(0.85f, 0.85f, 0.85f);
      if (scene.obstacleShape == ObstacleShape::Circle)
      {
        renderer.drawCircleOutline({scene.obstacleX, scene.obstacleY}, scene.obstacleRadius + f->h, color, 2.0f);
      }
      else
      {
        auto outline = airfoilOutline(scene.obstacleX, scene.obstacleY, scene.obstacleRadius, -scene.airfoilAngle, scene.airfoilThickness);
        renderer.drawPolyline(outline, color, 2.0f, true);
      }
    }

    if (scene.showAero && scene.obstacleShape == ObstacleShape::Airfoil && aero.valid)
    {
      glm::vec2 chordDir{std::cos(-scene.airfoilAngle), std::sin(-scene.airfoilAngle)};
      glm::vec2 leadingEdge{scene.obstacleX - chordDir.x * scene.obstacleRadius * 0.5f,
                            scene.obstacleY - chordDir.y * scene.obstacleRadius * 0.5f};
      glm::vec2 quarterChord = leadingEdge + chordDir * (scene.obstacleRadius * 0.25f);

      // Quarter-chord: theoretical aerodynamic center for a thin symmetric
      // airfoil (fixed reference, not solved from the live flow).
      renderer.addPoint(quarterChord, 0.008f, {0.3f, 0.6f, 1.0f});

      if (aero.cpValid)
      {
        renderer.addPoint(aero.cp, 0.012f, {1.0f, 0.85f, 0.1f});

        float maxForce = std::max(1e-3f, std::max(std::fabs(aero.lift), std::fabs(aero.drag)));
        float vecScale = 0.08f / maxForce;
        renderer.drawArrow(aero.cp, aero.cp + glm::vec2(0.0f, aero.lift) * vecScale, {0.2f, 1.0f, 0.3f}, 2.0f);
        renderer.drawArrow(aero.cp, aero.cp + glm::vec2(aero.drag, 0.0f) * vecScale, {1.0f, 0.3f, 0.2f}, 2.0f);
      }
    }

    renderer.endFrame();
  }

  delete scene.fluid;
  return 0;
}
