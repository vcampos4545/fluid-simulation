#include <GL/glew.h>
#include <GLFW/glfw3.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>

#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>

#include "Shader.h"
#include "FluidSolver.h"

// Screen dimensions
const unsigned int SCREEN_WIDTH = 800;
const unsigned int SCREEN_HEIGHT = 600;
float OBSTACLE_RADIUS = 50;

// Helper function to generate circle vertices
void createCircleVertices(std::vector<float> &vertices, float centerX, float centerY, float radius, int numSegments)
{
  vertices.clear();

  // Center point
  vertices.push_back(centerX);
  vertices.push_back(centerY);

  // Circle points
  for (int i = 0; i <= numSegments; ++i)
  {
    float angle = i * (2.0f * 3.14159265359f / numSegments);
    vertices.push_back(centerX + radius * std::cos(angle));
    vertices.push_back(centerY + radius * std::sin(angle));
  }
}

// Helper function to convert scalar value to scientific color (blue -> cyan -> green -> yellow -> red)
void getSciColor(float val, float minVal, float maxVal, unsigned char *r, unsigned char *g, unsigned char *b)
{
  val = std::min(std::max(val, minVal), maxVal);
  float d = maxVal - minVal;
  val = d == 0.0f ? 0.5f : (val - minVal) / d;

  float m = 0.25f;
  int num = (int)std::floor(val / m);
  float s = (val - num * m) / m;

  switch (num)
  {
  case 0:
    *r = 0;
    *g = (unsigned char)(255 * s);
    *b = 255;
    break;
  case 1:
    *r = 0;
    *g = 255;
    *b = (unsigned char)(255 * (1.0f - s));
    break;
  case 2:
    *r = (unsigned char)(255 * s);
    *g = 255;
    *b = 0;
    break;
  case 3:
    *r = 255;
    *g = (unsigned char)(255 * (1.0f - s));
    *b = 0;
    break;
  default:
    *r = 255;
    *g = 0;
    *b = 0;
    break;
  }
}

struct Scene
{
  float gravity;
  float dt;
  int numIters;
  int frameNr;
  float overRelaxation;
  float obstacleX;
  float obstacleY;
  float obstacleRadius;
  bool paused;
  int sceneNr;
  bool showObstacle;
  bool showStreamlines;
  bool showVelocities;
  bool showPressure;
  bool showSmoke;
  FluidSolver *fluid;
};

void setObstacle(float x, float y, bool reset, Scene &scene)
{
  float vx = 0.0f;
  float vy = 0.0f;

  if (!reset)
  {
    vx = (x - scene.obstacleX) / scene.dt;
    vy = (y - scene.obstacleY) / scene.dt;
  }

  scene.obstacleX = x;
  scene.obstacleY = y;
  float r = scene.obstacleRadius;
  FluidSolver *f = scene.fluid;
  int n = f->numY;
  float cd = std::sqrt(2.0f) * f->h;

  for (int i = 1; i < f->numX - 2; ++i)
  {
    for (int j = 1; j < f->numY - 2; ++j)
    {
      f->s[i * n + j] = 1.0f;

      float dx = (i + 0.5f) * f->h - x;
      float dy = (j + 0.5f) * f->h - y;

      if (dx * dx + dy * dy < r * r)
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

void setupScene(Scene &scene, int sceneNr = 0)
{
  scene.sceneNr = sceneNr;
  scene.obstacleRadius = OBSTACLE_RADIUS;
  scene.overRelaxation = 1.9f;

  scene.dt = 1.0f / 60.0f;
  scene.numIters = 100;

  int res = 100;

  if (sceneNr == 0)
    res = 50;
  else if (sceneNr == 3)
    res = 200;

  float h = SCREEN_HEIGHT / res;

  float numX = floor(SCREEN_WIDTH / h);
  float numY = floor(SCREEN_HEIGHT / h);

  float density = 1000.0f;

  scene.fluid = new FluidSolver(density, numX, numY, h);
  FluidSolver *f = scene.fluid;
  int n = f->numY;

  if (sceneNr == 0)
  {
    // make walls solid
    for (int i = 0; i < f->numX; ++i)
    {
      for (int j = 0; j < f->numY; ++j)
      {
        float s = 1.0f; // fluid
        if (i == 0 || i == f->numX - 1 || j == 0)
          s = 0.0f; // solid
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
  { // vortex shedding

    // init velocity left to right
    float inVel = 2.0f;
    for (int i = 0; i < f->numX; ++i)
    {
      for (int j = 0; j < f->numY; ++j)
      {
        float s = 1.0f; // fluid
        if (i == 0 || j == 0 || j == f->numY - 1)
          s = 0.0f; // solid
        f->s[i * n + j] = s;

        if (i == 1)
        {
          f->u[i * n + j] = inVel;
        }
      }
    }

    float pipeH = 0.1 * f->numY;
    float minJ = floor(0.5 * f->numY - 0.5 * pipeH);
    float maxJ = floor(0.5 * f->numY + 0.5 * pipeH);

    for (int j = minJ; j < maxJ; ++j)
      f->m[j] = 0.0;

    setObstacle(200.0f, 300.0f, true, scene);

    scene.gravity = 0.0;
    scene.showPressure = false;
    scene.showSmoke = true;
    scene.showStreamlines = false;
    scene.showVelocities = false;

    if (sceneNr == 3)
    {
      scene.dt = 1.0 / 120.0;
      scene.numIters = 100;
      scene.showPressure = true;
    }
  }
  else if (sceneNr == 2)
  { // paint

    scene.gravity = 0.0;
    scene.overRelaxation = 1.0;
    scene.showPressure = false;
    scene.showSmoke = true;
    scene.showStreamlines = false;
    scene.showVelocities = false;
    scene.obstacleRadius = OBSTACLE_RADIUS;
  }
}

Scene scene = {
    .gravity = -9.81f,
    .dt = 1.0f / 120.0f,
    .numIters = 100,
    .frameNr = 0,
    .overRelaxation = 1.9f,
    .obstacleX = 0.0f,
    .obstacleY = 0.0f,
    .obstacleRadius = 30.0f,
    .paused = false,
    .sceneNr = 0,
    .showObstacle = false,
    .showStreamlines = false,
    .showVelocities = false,
    .showPressure = false,
    .showSmoke = true,
    .fluid = nullptr};

// Mouse interaction state
bool mouseDown = false;

// Mouse button callback
void mouse_button_callback(GLFWwindow *window, int button, int action, int mods)
{
  if (button == GLFW_MOUSE_BUTTON_LEFT)
  {
    if (action == GLFW_PRESS)
    {
      mouseDown = true;

      // Get mouse position
      double xpos, ypos;
      glfwGetCursorPos(window, &xpos, &ypos);

      // Convert screen coordinates to simulation coordinates
      FluidSolver *f = scene.fluid;
      float domainWidth = f->numX * f->h;
      float domainHeight = f->numY * f->h;

      float simX = (xpos / SCREEN_WIDTH) * domainWidth;
      float simY = ((SCREEN_HEIGHT - ypos) / SCREEN_HEIGHT) * domainHeight;

      setObstacle(simX, simY, true, scene);
    }
    else if (action == GLFW_RELEASE)
    {
      mouseDown = false;
    }
  }
}

// Mouse motion callback
void cursor_position_callback(GLFWwindow *window, double xpos, double ypos)
{
  if (mouseDown)
  {
    // Convert screen coordinates to simulation coordinates
    FluidSolver *f = scene.fluid;
    float domainWidth = f->numX * f->h;
    float domainHeight = f->numY * f->h;

    float simX = (xpos / SCREEN_WIDTH) * domainWidth;
    float simY = ((SCREEN_HEIGHT - ypos) / SCREEN_HEIGHT) * domainHeight;

    setObstacle(simX, simY, false, scene);
  }
}

void simulate()
{
  if (!scene.paused)
  {
    scene.fluid->simulate(scene.dt, scene.gravity, scene.numIters, scene.overRelaxation);
    scene.frameNr++;
  }
}

void draw(GLFWwindow *window, unsigned int textureID, unsigned int quadVAO, Shader &textureShader,
          unsigned int circleVAO, unsigned int circleVBO, Shader &circleShader, glm::mat4 &projection)
{
  // Clear the screen
  glClearColor(0.1f, 0.1f, 0.1f, 1.0f);
  glClear(GL_COLOR_BUFFER_BIT);

  FluidSolver *f = scene.fluid;
  int n = f->numY;
  float cellScale = 1.1f;
  float h = f->h;

  // Get min and max pressure
  float minP = f->p[0];
  float maxP = f->p[0];
  for (int i = 0; i < f->numCells; ++i)
  {
    minP = std::min(minP, f->p[i]);
    maxP = std::max(maxP, f->p[i]);
  }

  // Create pixel buffer for texture
  std::vector<unsigned char> pixels(f->numX * f->numY * 4);

  // Fill pixel data
  for (int i = 0; i < f->numX; ++i)
  {
    for (int j = 0; j < f->numY; ++j)
    {
      unsigned char r = 255, g = 255, b = 255, a = 255;

      if (scene.showPressure)
      {
        float p = f->p[i * n + j];
        float s = f->m[i * n + j];
        getSciColor(p, minP, maxP, &r, &g, &b);

        if (scene.showSmoke)
        {
          r = std::max(0, (int)(r - 255 * s));
          g = std::max(0, (int)(g - 255 * s));
          b = std::max(0, (int)(b - 255 * s));
        }
      }
      else if (scene.showSmoke)
      {
        float s = f->m[i * n + j];
        r = (unsigned char)(255 * s);
        g = (unsigned char)(255 * s);
        b = (unsigned char)(255 * s);

        if (scene.sceneNr == 2)
        {
          getSciColor(s, 0.0f, 1.0f, &r, &g, &b);
        }
      }
      else if (f->s[i * n + j] == 0.0f)
      {
        // Solid cells: show as dark gray if it's an obstacle, black if boundary
        if (scene.showObstacle && i > 0 && i < f->numX - 1 && j > 0 && j < f->numY - 1)
        {
          r = 64; // Gray obstacle
          g = 64;
          b = 64;
        }
        else
        {
          r = 0; // Black boundary
          g = 0;
          b = 0;
        }
      }

      // Store pixel (OpenGL and fluid sim both use bottom-left origin, no flip needed)
      int idx = (j * f->numX + i) * 4;
      pixels[idx + 0] = r;
      pixels[idx + 1] = g;
      pixels[idx + 2] = b;
      pixels[idx + 3] = a;
    }
  }

  // Upload texture
  glActiveTexture(GL_TEXTURE0);
  glBindTexture(GL_TEXTURE_2D, textureID);
  glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, f->numX, f->numY, 0, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());

  // Draw textured quad
  textureShader.use();
  textureShader.setInt("fluidTexture", 0);
  glBindVertexArray(quadVAO);
  glDrawArrays(GL_TRIANGLE_STRIP, 0, 4);
  glBindVertexArray(0);

  // Draw obstacle circle if visible
  if (scene.showObstacle)
  {
    // Calculate domain size
    float domainWidth = f->numX * f->h;
    float domainHeight = f->numY * f->h;

    // Map from simulation coordinates to screen coordinates
    float screenX = (scene.obstacleX / domainWidth) * SCREEN_WIDTH;
    float screenY = (scene.obstacleY / domainHeight) * SCREEN_HEIGHT;

    // Calculate radius in screen space
    float r = scene.obstacleRadius + f->h;
    float screenRadius = (r / domainHeight) * SCREEN_HEIGHT;

    // Generate circle vertices
    std::vector<float> circleVertices;
    createCircleVertices(circleVertices, screenX, screenY, screenRadius, 32);

    // Upload vertices
    glBindBuffer(GL_ARRAY_BUFFER, circleVBO);
    glBufferData(GL_ARRAY_BUFFER, circleVertices.size() * sizeof(float), circleVertices.data(), GL_DYNAMIC_DRAW);

    // Draw filled circle
    circleShader.use();
    circleShader.setMat4("projection", projection);

    // Set obstacle color (dark gray for smoke mode, or based on pressure)
    if (scene.showPressure)
      circleShader.setVec3("color", glm::vec3(0.0f, 0.0f, 0.0f));
    else
      circleShader.setVec3("color", glm::vec3(0.7f, 0.7f, 0.7f));

    glBindVertexArray(circleVAO);
    glDrawArrays(GL_TRIANGLE_FAN, 0, circleVertices.size() / 2);
    glBindVertexArray(0);
  }

  // Swap front and back buffers
  glfwSwapBuffers(window);

  // Poll for and process events
  glfwPollEvents();
}

GLFWwindow *initGUI(int screenWidth = 800, int screenHeight = 600)
{
  // Initialize GLFW
  if (!glfwInit())
  {
    std::cerr << "Failed to initialize GLFW" << std::endl;
    return nullptr; // Changed from -1
  }

  // Configure GLFW for OpenGL 3.3 Core Profile
  glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
  glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
  glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
  glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE); // Required on macOS

  // Create a windowed mode window and its OpenGL context
  GLFWwindow *window = glfwCreateWindow(SCREEN_WIDTH, SCREEN_HEIGHT, "Smoke Simulation", NULL, NULL);
  if (!window)
  {
    std::cerr << "Failed to create GLFW window" << std::endl;
    glfwTerminate();
    return nullptr; // Changed from -1
  }

  // Make the window's context current
  glfwMakeContextCurrent(window);

  // Initialize GLEW
  if (glewInit() != GLEW_OK)
  {
    std::cerr << "Failed to initialize GLEW" << std::endl;
    return nullptr; // Changed from -1
  }

  // Configure viewport using actual framebuffer size (handles high-DPI displays)
  int framebufferWidth, framebufferHeight;
  glfwGetFramebufferSize(window, &framebufferWidth, &framebufferHeight);
  glViewport(0, 0, framebufferWidth, framebufferHeight);
  glEnable(GL_BLEND);
  glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);

  return window; // Added missing semicolon
}

int main()
{
  GLFWwindow *window = initGUI();

  // Register mouse callbacks
  glfwSetMouseButtonCallback(window, mouse_button_callback);
  glfwSetCursorPosCallback(window, cursor_position_callback);

  // Load texture shader
  Shader textureShader("shaders/texture.vert", "shaders/texture.frag");

  // Load circle shader for obstacle
  Shader circleShader("shaders/circle.vert", "shaders/circle.frag");

  // Setup fullscreen quad
  float quadVertices[] = {
      // positions   // texCoords
      -1.0f, 1.0f, 0.0f, 1.0f,
      -1.0f, -1.0f, 0.0f, 0.0f,
      1.0f, 1.0f, 1.0f, 1.0f,
      1.0f, -1.0f, 1.0f, 0.0f};

  unsigned int quadVAO, quadVBO;
  glGenVertexArrays(1, &quadVAO);
  glGenBuffers(1, &quadVBO);
  glBindVertexArray(quadVAO);
  glBindBuffer(GL_ARRAY_BUFFER, quadVBO);
  glBufferData(GL_ARRAY_BUFFER, sizeof(quadVertices), quadVertices, GL_STATIC_DRAW);
  glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 4 * sizeof(float), (void *)0);
  glEnableVertexAttribArray(0);
  glVertexAttribPointer(1, 2, GL_FLOAT, GL_FALSE, 4 * sizeof(float), (void *)(2 * sizeof(float)));
  glEnableVertexAttribArray(1);

  // Create texture
  unsigned int textureID;
  glGenTextures(1, &textureID);
  glBindTexture(GL_TEXTURE_2D, textureID);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
  glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

  // Setup circle VAO/VBO for obstacle
  unsigned int circleVAO, circleVBO;
  glGenVertexArrays(1, &circleVAO);
  glGenBuffers(1, &circleVBO);
  glBindVertexArray(circleVAO);
  glBindBuffer(GL_ARRAY_BUFFER, circleVBO);
  glBufferData(GL_ARRAY_BUFFER, 0, NULL, GL_DYNAMIC_DRAW);
  glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 2 * sizeof(float), (void *)0);
  glEnableVertexAttribArray(0);
  glBindVertexArray(0);

  // Projection matrix for 2D rendering
  glm::mat4 projection = glm::ortho(0.0f, (float)SCREEN_WIDTH, 0.0f, (float)SCREEN_HEIGHT);

  setupScene(scene, 1);

  // Loop until the user closes the window
  while (!glfwWindowShouldClose(window))
  {
    simulate();
    draw(window, textureID, quadVAO, textureShader, circleVAO, circleVBO, circleShader, projection);
  }

  // Cleanup
  glDeleteVertexArrays(1, &quadVAO);
  glDeleteBuffers(1, &quadVBO);
  glDeleteVertexArrays(1, &circleVAO);
  glDeleteBuffers(1, &circleVBO);
  glDeleteTextures(1, &textureID);
  delete scene.fluid;

  glfwTerminate();
  return 0;
}
