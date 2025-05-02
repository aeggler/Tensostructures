// including external gui and GL stuff
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl2.h"
#include <GL/glew.h>
#include <GLFW/glfw3.h>

// including std libs
#include <array>
#include <cassert>
#include <cstddef>
#include <iostream>
#include <stdio.h>
#include <utility>
#include <vector>

#ifdef __APPLE__
#define GL_SILENCE_DEPRECATION
#endif

// including TracineLib Stuff
#include "IO/file_path_functions.h"
#include "IO/io_field.h"
#include "IO/io_obj.h"
#include "mesh_functions.h"
#include <GL_functions/GLDrawField.h>
#include <GL_functions/GLDrawMesh.h>
#include <UI/orbitball.h>
#include <box3.h>
#include <point3.h>
// #include <IO/io_features.h>
#include <connectivity.h>
#include <cross_field_functions.h>
#include <field_graph/refine_for_tracing.h>
#include <math_utils.h>
#include <mesh_features.h>
// #include <mesh_refine.h>
#include <smooth_cross_field.h>
// #include <subdivide.h>
#include <tangent_space_smooth.h>

#include <field_graph/graph.h>
#include <field_graph/patch_decomposer.h>
#include <field_graph/patch_managing.h>
#include <field_graph/path_functions.h>
#include <field_graph/path_sampling.h>

// tenso structures stuff
#include "tenso_structures/PBD.h"
#include "tenso_structures/fast_linear_tenso.h"
#include "tenso_structures/minimal_surface_curvatureAligned.h"
#include "tenso_structures/remesh_patch.h"

//#include "tenso_structures/BoundaryRopesOpt.h"

#include <mesh_subdivide.h>
#include <triangular_remesh.h>

GLFWwindow *window;
std::string PathMesh;
std::string PathField;
UI::OrbitBall trackball;

ImVec4 clear_color = ImVec4(1.0f, 1.0f, 1.0f, 1.00f);
Geo::Point3<float> mesh_color(0.9, 0.9, 0.9);
Geo::Point3<float> solved_mesh_color(0.79, 0.9, 0.87);

float line_thick = 1.f;
int selected_rend_item = 5;

int DrawMeshMode = 0;
bool showMesh = true;
bool showCross = true;
bool showSing = true;
bool has_remeshed = false;
bool loaded_features = false;

// bool showCorners = false;
bool showBoundaries = false;
bool showSolved = false;

typedef double ScalarType;
ScalarType AvEdge = 0;

// MESH DATA
bool loadedMesh = false;
std::vector<Geo::Point3<ScalarType>> VertPos, VertPos0;
std::vector<std::vector<int>> Connectivity, Connectivity0;
std::vector<Geo::Point3<ScalarType>> FaceNormals;
std::vector<Geo::Point3<ScalarType>> VertNormals;
std::vector<std::vector<int>> NextF, NextE;
Geo::Box3<ScalarType> MeshBox;

bool showRopes = false;
std::vector<Geo::Point3<double>> lampPostVert, ropeVert;
std::vector<std::pair<int, int>> lampPostEdge, ropeEdge;

// FIELD DATA
std::vector<Field::CrossF<ScalarType>> VertCurv;
std::vector<Field::CrossF<ScalarType>> FaceCurv;
bool has_cross_field = false;
bool has_load_features = false;
bool has_patch = false;
bool has_tenso = false;
int Nring = 3;
ScalarType minQCrossVert, maxQCrossVert;
std::vector<int> SingIndex, SingValue;
SmoothParam<ScalarType> SParam;

// Interface values
float TopIntevalFix = (float)SParam.TopIntevalFix;
float GlobalSmoothVal = (float)SParam.GlobalSmoothVal;

std::vector<std::pair<int, int>> Features;
std::vector<int> Corners;

std::vector<std::pair<int, int>> Boundary;
std::vector<int> BoundaryVerts;

ScalarType initial_feature_angle = 45;
ScalarType old_initial_feature_angle = 0;

bool processForTracing = false;

MinimalSurfaceSolverCurvAligned<ScalarType> MinAlign(VertPos, Connectivity);

int fixMode = 0;

std::vector<int> FixedTenso;
std::vector<Geo::Point3<ScalarType>> SolvedPos;
std::vector<Geo::Point3<ScalarType>> FaceNormalsSolved;
std::vector<Geo::Point3<ScalarType>> VertNormalsSolved;
// tracing graph
Geo::TracingGraph<ScalarType> TGraph(Geo::GT_CrossField);

Geo::CrossPathSampling<ScalarType> PathSampl(VertPos, Connectivity, TGraph,
                                             VertCurv, SingIndex, SingValue);

Geo::PatchManaging<ScalarType> PatchM(VertPos, Connectivity, VertCurv, TGraph,
                                      PathSampl.SelectedPaths);

Geo::PatchDecomposer<ScalarType> PDeco(PatchM, PathSampl, VertCurv, FaceCurv);

// remeshing for Multi Res
Geo::TriRemParam<ScalarType> RemP;

int TargeFaces = 500;
bool do_remesh = true;

void InitFieldByCurvature() {
  SParam.FixedCross.clear();
  ComputeCurvatureField<ScalarType>(VertPos, Connectivity, FaceNormals,
                                    VertNormals, VertCurv, FaceCurv, Nring);
  Field::CrossF<ScalarType>::getMinMaxQ(VertCurv, minQCrossVert, maxQCrossVert);
  GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex,
                       SingValue);

  has_cross_field = true;
}

void SaveMesh() {
  assert(!PathMesh.empty());
  std::string PathRemMesh = RemoveExtension(PathMesh);
  PathRemMesh += std::string("_remesh.obj");
  std::cout << "Saving Field on file " << PathRemMesh.c_str() << std::endl;
  bool Saved = WriteOBJ(PathRemMesh, VertPos, Connectivity);
  if (!Saved) {
    std::cout << "ERROR SAVING FIELD FILE " << std::endl;
    exit(0);
  }
}

void SavePatch() {
  assert(!PathMesh.empty());
  std::string PatchRemMesh = RemoveExtension(PathMesh);
  PatchRemMesh += std::string("_remesh.patch");
  PDeco.SavePatchesLayout(PatchRemMesh);
}

Eigen::MatrixXd _subV;
Eigen::MatrixXi _subF;

bool LoadPatch(const std::string &path) {

  // now the prep part
  std::ifstream file(path.c_str());
  if (!file) {
    std::cerr << "Error: Could not read patch file " << path.c_str()
              << std::endl;
    return false;
  }

  BoundaryVerts.clear();
  Boundary.clear();

  int currentPatch = -1;
  std::string line;
  while (getline(file, line)) {
    std::stringstream ss(line);
    std::string token;
    ss >> token;

    if (token[0] == '#') { // Header lines
      if (token[1] == 'p') {
        ss >> currentPatch; // Read patch number
      } else if (token[1] == 'c') {
        int cornerCount, corner;
        ss >> cornerCount;
        for (int i = 0; i < cornerCount; i++) {
          getline(file, line);
          std::stringstream cornerStream(line);
          cornerStream >> token >> corner; // Read corner value
          BoundaryVerts.push_back(corner);
        }
      } else if (token[1] == 'e') {
        int edgeCount, v1, v2;
        ss >> edgeCount;
        for (int i = 0; i < edgeCount; i++) {
          getline(file, line);
          std::stringstream edgeStream(line);
          edgeStream >> token >> v1 >> v2; // Read edge values
          Boundary.push_back(std::pair<int, int>(v1, v2));
        }
      }
    }
  }
  showBoundaries = true;

  MinAlign.updateSeams(BoundaryVerts, Boundary, _subV, _subF);
  return true;
}

void SaveField() {
  assert(!PathMesh.empty());
  std::string PathField = RemoveExtension(PathMesh);
  PathField += std::string("_remesh.field");
  std::cout << "Saving Field on file " << PathField.c_str() << std::endl;
  bool Saved = WriteField(PathField, VertCurv, FaceCurv);
  if (!Saved) {
    std::cout << "ERROR SAVING FIELD FILE " << std::endl;
    exit(0);
  }
  // ReadField(VertPos, Connectivity, PathField, VertCurv, FaceCurv);
}

float drift_penalty = 100.f;
float maxAngle = 45.f;
int diffuse_step = 1;

void InitGraph() {
  Geo::TragingGraphFunctions<ScalarType>::InitFromVertCrossField(
      TGraph, VertPos, Connectivity, VertCurv, drift_penalty, maxAngle,
      diffuse_step);

  Geo::PathFunctions<ScalarType>::DisableNonDirectableConnections(TGraph);

  // TGraph.DeSelectAll(0);
  //  TGraph.SelectNoteType(Geo::ExitDomain, 0);
  //  TGraph.SelectNoteType(Geo::TangentDomain, 0);
}

bool match_sing_cond = true;
int MinSides = 3;
int MaxSides = 6;

void InitConditions() {
  PDeco.ClearConditions();
  // if (single_boundary_cond)
  PDeco.AddCondition(new Geo::SingleBoundaryCondition<ScalarType>());
  // if (disk_like_cond)
  PDeco.AddCondition(new Geo::DiskLikeCondition<ScalarType>());
  // if (self_connection_cond)
  PDeco.AddCondition(new Geo::SelfConnectingPatchCondition<ScalarType>());
  if (match_sing_cond) {
    PDeco.AddCondition(new Geo::SingleSingularityCondition<ScalarType>());
    PDeco.AddCondition(new Geo::MathchSingularityCondition<ScalarType>());
  }

  if ((MinSides > 0) || (MaxSides > 0)) {
    PDeco.AddCondition(new Geo::NumSidesCondition<ScalarType>());
  }
}

void InitPatches() {
  // initialize patches corners
  // and all remaining data

  PatchM.CheckConsistentData();
  PatchM.Init();

  PatchM.CheckConsistentData();

  // then initialize the stopping conditions
  InitConditions();
  PatchM.CheckConsistentData();

  // PDeco.InitBorderVertType();

  // initialise the decomposer
  PDeco.Init();
  PatchM.CheckConsistentData();

  // then check all patches and saved the unsolved ones
  PatchM.CheckConsistentData();
  PDeco.UpdateAllUnsolvedPatches();
}

void UpdatePathFromDecomposer() {

  std::vector<Geo::Point3<ScalarType>> VertPosTest;
  std::vector<std::vector<int>> FacesTest;
  PatchM.ComposeMeshFromPatches(VertPosTest, FacesTest);
  EigenInterface<ScalarType>::GetTriMeshData(VertPosTest, FacesTest, _subF,
                                             _subV);
  // todo! Here we need the file with the submeshes for each patch !
  MinAlign.updateSeams(BoundaryVerts, Boundary, _subV, _subF);
}

void BatchDecompose() {

  std::cout << "*** INIT GRAPHS *** " << std::endl;
  InitGraph();

  InitPatches();

  bool remove_batch = true;
  PDeco.add_only_where_needed = true;
  PDeco.stop_when_solved = true;
  PDeco.dynamic_smooth = true;

  PDeco.BatchDecompose(remove_batch);

  PatchM.WriteStats();
  PDeco.WriteStats();

  PatchM.GetAllSideGlobalEdges(Boundary);
  PatchM.GetAllCorners(BoundaryVerts);

  UpdatePathFromDecomposer();
  showBoundaries = true;
  has_patch = true;
}

// void SaveFeatures() {
//   if (Features.size() == 0)
//     return;
//   assert(!PathMesh.empty());
//   std::string PathFeatures = RemoveExtension(PathMesh);
//   PathFeatures += std::string("_remesh.features");
//   std::cout << "Saving Features on file " << PathFeatures.c_str() <<
//   std::endl; bool Saved = WriteFeatures(PathFeatures, Features); if (!Saved)
//   {
//     std::cout << "ERROR SAVING FIELD FILE " << std::endl;
//     exit(0);
//   }
// }

void SmoothGlobal(bool iterative = false) {
  if (!has_cross_field)
    return;

  std::vector<Field::CrossF<ScalarType>> OldVCurv = VertCurv;
  std::vector<Field::CrossF<ScalarType>> OldFCurv = FaceCurv;

  SParam.Features = Features;

  if (!iterative)
    SmoothGlobalPolyvector(VertPos, Connectivity, FaceNormals, FaceCurv,
                           SParam);
  else
    SmoothCrossIterative(VertPos, Connectivity, FaceNormals, FaceCurv, SParam);

  GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex,
                       SingValue);
  SetVertCrossFromFace(VertPos, Connectivity, VertNormals, FaceCurv, VertCurv);

  RedistributeAnisotropy<ScalarType>(OldVCurv, VertCurv);
  RedistributeAnisotropy<ScalarType>(OldFCurv, FaceCurv);

  InitCrossFieldQualityAsAnisotropy<ScalarType>(VertCurv, 0);
  InitCrossFieldQualityAsAnisotropy<ScalarType>(FaceCurv, 0);
}

void RefineForTracing() {
  Geo::RefineForTracing<ScalarType>::RefineRequiredEdges(VertPos, Connectivity,
                                                         Features);
  Geo::getFFAdjacency(Connectivity, NextF, NextE);
  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
  has_remeshed = true;
}

void RefineForTracingConnectivity() {
  Geo::RefineForTracing<ScalarType>::RefineForConnection(VertPos, Connectivity,
                                                         FaceCurv, Features);
  Geo::getFFAdjacency(Connectivity, NextF, NextE);
  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
}

void BatchProcessCurv() {
  if (processForTracing)
    RefineForTracing();

  SParam.FixedCross.clear();
  InitFieldByCurvature();
  SmoothGlobal();

  if (processForTracing) {
    RefineForTracingConnectivity();
  }

  SetVertCrossFromFace(VertPos, Connectivity, VertNormals, FaceCurv, VertCurv);
  InitCrossFieldQualityAsAnisotropy<ScalarType>(VertCurv);
}

bool LoadMesh(const std::string &path) {
  //    oss<<"Loading "<<path.c_str()<<std::endl;
  loadedMesh = LoadOBJ(path, VertPos, Connectivity, true);
  if (loadedMesh) {
    std::cout << "Loaded " << Connectivity.size() << " faces " << VertPos.size()
              << " vertices" << std::endl;
    MeshBox.Init(VertPos);
    ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    Geo::getFFAdjacency(Connectivity, NextF, NextE);
    AvEdge = AvgEdgeLen(VertPos, Connectivity);
    VertPos0 = VertPos;
    Connectivity0 = Connectivity;
    // DesambiguateSamePosVertices(VertPos,Connectivity,0.0001);
    return true;
    // std::cout<<"FNorm 0 "<<FaceNormals.size()<<std::endl;
  } else {
    std::cout << "Mesh not loaded" << std::endl;
    return false;
  }
}

// bool LoadField(const std::string &path) {
//   // std::cout<<"Loading Field"<<path.c_str()<<std::endl;
//   bool has_loaded = ReadField(VertPos, Connectivity, path, VertCurv,
//   FaceCurv); if (has_loaded) {
//     std::cout << "Loaded Field" << std::endl;
//     showCross = true;
//     showSing = true;

//     Field::CrossF<ScalarType>::getMinMaxQ(VertCurv, minQCrossVert,
//                                           maxQCrossVert);
//     GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE,
//                          SingIndex, SingValue);
//     return true;
//   } else {
//     std::cout << "Field not loaded" << std::endl;
//     return false;
//   }
// }

bool LoadField(const std::string &path) {
  // std::cout<<"Loading Field"<<path.c_str()<<std::endl;
  has_cross_field = ReadField(VertPos, Connectivity, path, VertCurv, FaceCurv);
  if ((VertCurv.size() == 0) || (VertCurv.size() != VertPos.size())) {
    std::cout << "Init Vert Curv" << std::endl;
    SetVertCrossFromFace(VertPos, Connectivity, VertNormals, FaceCurv,
                         VertCurv);
    InitCrossFieldQualityAsAnisotropy<ScalarType>(VertCurv);
  }
  if (FaceCurv.size() == 0) {
    SetFaceCrossVectorFromVert(Connectivity, FaceNormals, VertCurv, FaceCurv);
    InitCrossFieldQualityAsAnisotropy<ScalarType>(FaceCurv);
  }
  if (has_cross_field) {
    std::cout << "Loaded Field" << std::endl;
    showCross = true;
    showSing = true;

    Field::CrossF<ScalarType>::getMinMaxQ(FaceCurv, minQCrossVert,
                                          maxQCrossVert);
    GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE,
                         SingIndex, SingValue);

    PatchM.SetSingularities(SingIndex, SingValue);
    // PatchM.SetFeatureSingularities(FeatureSingIndex, FeatureSingValue);
    return true;
  } else {
    std::cout << "Field not loaded" << std::endl;
    return false;
  }
}

static void glfw_error_callback(int error, const char *description) {
  fprintf(stderr, "Glfw Error %d: %s\n", error, description);
}

static void cursor_position_callback(GLFWwindow *window, double xpos,
                                     double ypos) {
  if (ImGui::GetIO().WantCaptureMouse)
    return;

  int display_w, display_h;
  glfwGetFramebufferSize(window, &display_w, &display_h);
  float xscale, yscale;
  glfwGetWindowContentScale(window, &xscale, &yscale);
  xpos *= xscale;
  ypos *= yscale;
  ypos = (display_h)-ypos;
  trackball.MouseMove((int)xpos, (int)ypos);
}

void mouse_button_callback(GLFWwindow *window, int button, int action,
                           int mods) {
  if (ImGui::GetIO().WantCaptureMouse)
    return;

  int display_w, display_h;
  glfwGetFramebufferSize(window, &display_w, &display_h);
  float xscale, yscale;
  glfwGetWindowContentScale(window, &xscale, &yscale);
  double xpos, ypos;
  glfwGetCursorPos(window, &xpos, &ypos);
  xpos *= xscale;
  ypos *= yscale;
  ypos = (display_h)-ypos;

  if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS)
    trackball.MouseDown((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);

  if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE)
    trackball.MouseUp((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);
}

void scroll_callback(GLFWwindow *window, double xoffset, double yoffset) {
  trackball.MouseWheel(yoffset);
}

void key_callback(GLFWwindow *window, int key, int scancode, int action,
                  int mods) {

  if (key == GLFW_KEY_LEFT_CONTROL && action == GLFW_PRESS)
    trackball.ButtonDown(UI::OrbitBall::KEY_CTRL);
  if (key == GLFW_KEY_LEFT_CONTROL && action == GLFW_RELEASE)
    trackball.ButtonUp(UI::OrbitBall::KEY_CTRL);
}

void UpdateFeatureCorners() {
  Geo::FeatureCorners(VertPos, Connectivity, initial_feature_angle, Features,
                      Corners);
}

void InitGLFW_Window() {
  if (!glfwInit()) {
    // std::cout<<"Error Initializing GLFW"<<std::endl;
    exit(0);
  }
  // return 1;

  window = glfwCreateWindow(1280, 720, "Dear ImGui GLFW+OpenGL2 example", NULL,
                            NULL);
  // if (window == NULL)
  //     return 1;
  if (window == NULL) {
    // std::cout<<"Error Initializing GLFW Window"<<std::endl;
    exit(0);
  }

  glfwMakeContextCurrent(window);
  glfwSwapInterval(1); // Enable vsync

  // Setup window
  glfwSetErrorCallback(glfw_error_callback);
  glfwSetCursorPosCallback(window, cursor_position_callback);
  glfwSetMouseButtonCallback(window, mouse_button_callback);
  glfwSetScrollCallback(window, scroll_callback);
  glfwSetKeyCallback(window, key_callback);
}

void InitIMGui() {
  // Setup Dear ImGui context
  IMGUI_CHECKVERSION();
  ImGui::CreateContext();
  ImGuiIO &io = ImGui::GetIO();
  (void)io;
  // io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;     // Enable
  // Keyboard Controls

  // Setup Dear ImGui style
  ImGui::StyleColorsClassic();

  // Setup Platform/Renderer backends
  ImGui_ImplGlfw_InitForOpenGL(window, true);
  ImGui_ImplOpenGL2_Init();
}

bool lineF = (SParam.NDir == 2);
bool crossF = (SParam.NDir == 4);

// std::vector<std::array<int, 3>> TripleVert;

void SetRenderBar() {
  ImGui::Begin("Render", NULL, ImGuiWindowFlags_AlwaysAutoResize);

  if (ImGui::CollapsingHeader("MESH")) {
    ImGui::Checkbox("Draw Original", &showMesh);
    ImGui::Checkbox("Draw Solved", &showSolved);

    ImGui::Checkbox("Draw Boundaries", &showBoundaries);
    static const char *itemsDrawMode[] = {"Smooth", "Flat", "Smooth Wire",
                                          "Flat Wire"};

    ImGui::Combo("Mesh Mode", &DrawMeshMode, itemsDrawMode,
                 IM_ARRAYSIZE(itemsDrawMode));
  }

  if (ImGui::CollapsingHeader("FIELD")) {
    ImGui::Checkbox("Show Cross", &showCross);
    ImGui::Checkbox("Show Sinularities ", &showSing);
  }
  if (ImGui::CollapsingHeader("PATCHES")) {
    ImGui::Checkbox("Show Boundaries", &showBoundaries);
  }
  ImGui::End();
}

void DoRemesh() {
  RemeshPatch<ScalarType>::RemeshWithPatchDeco(VertPos, Connectivity, Boundary,
                                               BoundaryVerts, TargeFaces);

  UpdatePathFromDecomposer();

  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);

  Geo::getFFAdjacency(Connectivity, NextF, NextE);
}

void GetFixedVert(std::vector<int> &FixedV) {
  if (fixMode == 1) {
    std::vector<int> BorderV;
    Geo::getBorderVert(Connectivity, BorderV);
    std::sort(BorderV.begin(), BorderV.end());
    std::sort(BoundaryVerts.begin(), BoundaryVerts.end());

    std::set_intersection(BorderV.begin(), BorderV.end(), BoundaryVerts.begin(),
                          BoundaryVerts.end(), std::back_inserter(FixedV));
  }
}

void SolveTenso(bool do_remesh) {
    // DO REMESH
    std::vector<Geo::Point3<ScalarType>> OldVertPos = VertPos;
    std::vector<std::vector<int>> OldConnectivity = Connectivity;
    std::vector<std::pair<int, int>> BoundaryOld = Boundary;
    std::vector<int> BoundaryVertsOld = BoundaryVerts;
    if (do_remesh) {
      DoRemesh();
    }
    // SOLVE
    std::vector<int> FixedV;
    GetFixedVert(FixedV);
    MinAlign.setFixedPoints(FixedV);
    std::vector<std::vector<int>> SolvedFaces;
    MinAlign.Solve(FixedTenso, SolvedPos, SolvedFaces);
    has_cross_field=false;

    // RESTORE HI RES
    if (do_remesh) {
      std::vector<int> FixedHigh;

      RemeshPatch<ScalarType>::FindFixedCorrespondence(
          VertPos, BoundaryVerts, Boundary, FixedTenso, OldVertPos,
          BoundaryVertsOld, BoundaryOld, FixedHigh);
      
      // //retrieve solved fixed position
      // std::vector<Geo::Point3<ScalarType>> FixedPos;
      // for (size_t i=0;i<FixedTenso.size();i++)
      //   FixedPos.push_back(SolvedPos[FixedTenso[i]]);

      FixedTenso = FixedHigh;
      VertPos = OldVertPos;
      Connectivity = OldConnectivity;
      Boundary = BoundaryOld;
      BoundaryVerts = BoundaryVertsOld;

      SolvedPos = VertPos;
      SolvedFaces = Connectivity;

      ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
      Geo::getFFAdjacency(Connectivity, NextF, NextE);
      
      
      MinimalSurfaceSolverCurvAligned<ScalarType> MinAlign_2(VertPos, Connectivity);
      MinAlign_2.updateSeams(BoundaryVerts, Boundary, _subV, _subF);
      // std::vector<int> FixedV;
      // GetFixedVert(FixedV);
      // MinAlign_2.setFixedPoints(FixedV);

      std::vector<std::vector<int>> SolvedFaces;
      MinAlign_2.SolvePositionsOnly(FixedTenso,SolvedPos,SolvedFaces);

      // std::vector<std::vector<int>> SolvedFaces;
      // MinAlign.Solve(FixedTenso,SolvedPos,SolvedFaces);
    }
  }

  void SetToolBar() {
    ImGui::Begin("Tenso Structures", NULL, ImGuiWindowFlags_AlwaysAutoResize);

    ImGui::Separator();

    if (ImGui::CollapsingHeader("Field")) {

      ImGui::Checkbox("Process mesh for Tracing", &processForTracing);

      if (ImGui::Button("BATCH FIELD")) {
        BatchProcessCurv();
        PatchM.SetSingularities(SingIndex, SingValue);
      }

      if (!has_load_features) {
        int valueA0 = floor(
            0.5 + initial_feature_angle); // Variable to store slider value
        ImGui::SetNextItemWidth(100.0f);
        ImGui::SliderInt("Inital features", &valueA0, 0, 180);
        initial_feature_angle = valueA0;
        if (old_initial_feature_angle != initial_feature_angle) {
          UpdateFeatureCorners();
          old_initial_feature_angle = initial_feature_angle;
        }
      }

      if (ImGui::Button("Refine For Tracing")) {
        RefineForTracing();
      }

      if (has_cross_field)
        if (ImGui::Button("Refine for Connectivity")) {
          RefineForTracingConnectivity();
        }

      ImGui::SliderInt("Ring", &Nring, 2, 5, "%d",
                       ImGuiSliderFlags_AlwaysClamp);
      if (ImGui::Button("Init By Curvature")) {
        if (loadedMesh)
          InitFieldByCurvature();
      }

      if (ImGui::RadioButton("Line F", lineF)) {
        lineF = true;
        crossF = false;
        SParam.NDir = 2;
      }
      ImGui::SameLine();
      if (ImGui::RadioButton("Cross F", crossF)) {
        lineF = false;
        crossF = true;
        SParam.NDir = 4;
      }

      ImGui::Checkbox("Fix Border", &SParam.align_borders);

      // Create a slider for the float value
      ImGui::SliderFloat("Top Fix", &TopIntevalFix, 0.0f, 0.3f);
      SParam.TopIntevalFix = (ScalarType)TopIntevalFix;

      ImGui::SliderFloat("Smoothness", &GlobalSmoothVal, 50, 500, "%1.f",
                         ImGuiSliderFlags_AlwaysClamp);
      SParam.GlobalSmoothVal = GlobalSmoothVal;

      if (has_cross_field && loadedMesh) {
        if (ImGui::Button("Smooth Field")) {
          if (loadedMesh)
            SmoothGlobal();
          PatchM.SetSingularities(SingIndex, SingValue);
        }
      }
    }

    ImGui::Separator();
    if (has_cross_field) {
      if (ImGui::Button("Decomose")) {
        BatchDecompose();
      }
    }

    // if (ImGui::CollapsingHeader("Remesh")) {
    //   ImGui::InputInt("target faces)", &TargeFaces);
    //   TargeFaces = std::min(TargeFaces, 1000);
    //   TargeFaces = std::max(TargeFaces, 100);
    //   if (ImGui::Button("Do Remesh")) {
    //     RemeshPatch<ScalarType>::RemeshWithPatchDeco(
    //         VertPos, Connectivity, Boundary, BoundaryVerts, TargeFaces);

    //     UpdatePathFromDecomposer();

    //     ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);

    //     Geo::getFFAdjacency(Connectivity, NextF, NextE);
    //     // ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    //     has_cross_field = false;
    //     has_patch = true;
    //   }
    // }

    if (ImGui::CollapsingHeader("TensoStructure")) {

      if (ImGui::RadioButton("Fix None", fixMode == 0))
        fixMode = 0;
      if (ImGui::RadioButton("Fix Border Vertices", fixMode == 1))
        fixMode = 1;

      // if (fixMode == 2)
      //   Geo::getBorderVert(Connectivity, FixedV);

      float val_f = MinAlign.MinSolutionGap;
      ImGui::SliderFloat("Solution GAP", &val_f, 0, 0.5, "%1.2f",
                         ImGuiSliderFlags_AlwaysClamp);
      MinAlign.MinSolutionGap = val_f;

      int val_i = MinAlign.TimeLimit;
      ImGui::SliderInt("Time Limit", &val_i, 100, 500, "%d",
                       ImGuiSliderFlags_AlwaysClamp);
      MinAlign.TimeLimit = val_i;

      int SubSampleM = -1;
      switch (MinAlign.SMode) {
      case MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Interval:
        SubSampleM = 0;
        break;
      case MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Logaritmic:
        SubSampleM = 1;
        break;
      case MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Balanced:
        SubSampleM = 2;
        break;
      default:
        assert(0); // Catch unexpected values
        break;
      }
      // ImGui::Checkbox("SubSample Mode", &SubSampleM);
      static const char *itemsSSMode[] = {"Interval", "Logaritmic", "Balanced"};

      ImGui::Combo("SubSample Mode", &SubSampleM, itemsSSMode,
                   IM_ARRAYSIZE(itemsSSMode));

      ImGui::InputInt("SubSample Ratio", &MinAlign.SubSamplRatio);
      MinAlign.SubSamplRatio = std::max(MinAlign.SubSamplRatio, -1);
      MinAlign.SubSamplRatio = std::min(MinAlign.SubSamplRatio, 4);
      switch (SubSampleM) {
      case 0:
        MinAlign.SMode =
            MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Interval;
        break;
      case 1:
        MinAlign.SMode =
            MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Logaritmic;
        break;
      case 2:
        MinAlign.SMode =
            MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Balanced;
        break;
      default:
        assert(0); // Catch unexpected values
        break;
      }
      if (has_patch) {

        float val_s = MinAlign.SmoothVal;
        ImGui::SliderFloat("Smoothing val", &val_s, 1, 10, "%f",
                           ImGuiSliderFlags_AlwaysClamp);
        MinAlign.SmoothVal = val_s;

        ImGui::InputInt("target faces)", &TargeFaces);
        TargeFaces = std::min(TargeFaces, 1000);
        TargeFaces = std::max(TargeFaces, 100);
        ImGui::Checkbox("Do Remesh", &do_remesh);

        if (ImGui::Button("Tenso Position")) {
          SolveTenso(do_remesh);
          showSolved = true;
          has_tenso = true;
          ComputeNormals(SolvedPos, Connectivity, FaceNormalsSolved,
                         VertNormalsSolved);
        }
      }
    }

    //     How to use:
    // Get data from optimization, initialize with :
    // testPBD = new PBD(V, F, boundarySet, anchorVert, subV, subF, nonTensileV,
    // nonTensileF);

    // Then in each tilmestep
    // testPBD->timeStep();

    // MatrixXd color;
    // MatrixXd Vtemp = testPBD->computeStressAndVisualize(globIteration,
    // color);
    // // return updated mesh, one argument is the distortion colorized
    if (ImGui::CollapsingHeader("Developable")) {
      if (ImGui::Button("Make Developable")) {
        if (has_tenso) {
          MatrixXd V;
          MatrixXi F;
          std::set<int> cornerSet, boundarySet, anchorVert;
          std::map<int, int> boundToFullIdx, fullToBoundIdx;
          MatrixXd nonTensileV;
          MatrixXi nonTensileF;

          MinAlign.getDataForSimulation(V, F, boundarySet, anchorVert, _subV,
                                        _subF, nonTensileV, nonTensileF);
          cout << "finished get data for simulation" << endl;

          if (_subV.rows() == 0) {
            std::cout << "No data for simulation submesh! Will crash, sorry..."
                      << std::endl;
            return;
          }
          PBD testPBD(V, F, boundarySet, anchorVert, _subV, _subF, nonTensileV,
                      nonTensileF);

          //        testPBD.Solve(50, 5);
          vector<MatrixXd> patches2DV;
          vector<MatrixXi> patches2DF;
          MatrixXd updatedVin3D;
          MatrixXd distortionColorMapPerFace;
          //        testPBD.get2DPatches(patchesV, patchesF);
          bool passedCondition =
              testPBD.Solve(100, 50, updatedVin3D, distortionColorMapPerFace,
                            patches2DV, patches2DF, 0.04, 0.30, 5.);
          // updatedVin3D contains all the 3D information, if we turn it into
          // SolvedPos, will it be displayed?
          std::vector<std::vector<int>> SolvedFaces;
          EigenInterface<ScalarType>::GetTriMeshData(F, updatedVin3D, SolvedPos,
                                                     SolvedFaces);
          //          Geo::convertEigenToGeo(;
          cout << "Did we satisfy the conditions? " << passedCondition << endl;
        }
      }
    }
    ImGui::Separator();

    if (ImGui::CollapsingHeader("Save")) {
      if (ImGui::Button("SAVE ALL")) {
        SaveMesh();
        SavePatch();
        // SaveField();
        // SaveFeatures();
      }
      // if (ImGui::Button("Save Mesh")) {
      //   SaveMesh();
      // }

      // ImGui::SameLine();
      // if (ImGui::Button("Save Field")) {
      //   SaveField();
      // }

      // ImGui::SameLine();
      // if (ImGui::Button("Save Features")) {
      //   SaveFeatures();
      // }
    }
    ImGui::End();
  }

  void GLDrawMesh() {
    bool wire = true;
    bool smoothshade = true;
    switch (DrawMeshMode) {
    case 0:
      wire = false;
      smoothshade = true;
      break;
    case 1:
      wire = false;
      smoothshade = false;
      break;
    case 2:
      wire = true;
      smoothshade = true;
      break;
    default:
      wire = true;
      smoothshade = false;
      break;
    }

    int display_w, display_h;
    glfwGetFramebufferSize(window, &display_w, &display_h);
    glViewport(0, 0, display_w, display_h);
    glClearColor(clear_color.x * clear_color.w, clear_color.y * clear_color.w,
                 clear_color.z * clear_color.w, clear_color.w);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_LIGHTING);
    glEnable(GL_LIGHT0);

    glEnable(GL_NORMALIZE);
    glEnable(GL_COLOR_MATERIAL);
    glEnable(GL_CULL_FACE);
    glEnable(GL_DEPTH_TEST);

    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();

    gluPerspective(40, (GLdouble)display_w / (GLdouble)display_h, 0.1, 100);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    gluLookAt(0, 0, 3.5f, 0, 0, 0, 0, 1, 0);

    trackball.GetView();

    trackball.Apply();
    // if (showTrackBall)
    //     trackball.DrawPostApply();

    glDisable(GL_CULL_FACE);
    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
    glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);

    GLDraw::glScale(3 / MeshBox.Diag());
    GLDraw::glTranslate(-MeshBox.Center());

    bool DrawSurface = true;

    // mesh.GLDrawBox();

    // glColor4f(mesh_color.x * mesh_color.w, mesh_color.y * mesh_color.w,
    //           mesh_color.z * mesh_color.w, mesh_color.w);

    glPushAttrib(GL_ALL_ATTRIB_BITS);
    glLineWidth(line_thick);

    // DRAW THE BORDERS
    int sizeBordInput = 5;
    int sizeBoundariesInput = 15;
    int sizeBoundariesVertsInput = 30;
    int sizeBordDef = sizeBordInput;
    int sizeBoundariesDef = sizeBoundariesInput;
    int sizeFiexedVDef = sizeBoundariesVertsInput;

    if (showSolved) {
      sizeBordInput = 2;
      sizeBoundariesInput = 5;
      sizeBoundariesVertsInput = 8;
    }

    if (showSolved) {
      GLDraw::glColor(solved_mesh_color);
      // glColor4f(solved_mesh_color.x * solved_mesh_color.w,
      //           solved_mesh_color.y * solved_mesh_color.w,
      //           solved_mesh_color.z * solved_mesh_color.w,
      //           solved_mesh_color.w);
      GLDraw::DrawSurfaceMesh<ScalarType>(
          SolvedPos, Connectivity, FaceNormalsSolved, VertNormalsSolved,
          DrawSurface, wire, smoothshade, false);

      // GLDraw::GLDrawEdges<ScalarType>(SolvedPos, Features, sizeBordDef,
      //                                 Geo::Point3<ScalarType>(0, 0, 1));

      GLDraw::DrawVertices(SolvedPos, FixedTenso,
                           Geo::Point3<ScalarType>(1, 0, 0), sizeFiexedVDef);

      GLDraw::GLDrawEdges<ScalarType>(SolvedPos, Boundary, sizeBordDef,
                                      Geo::Point3<ScalarType>(0, 1, 0));

      GLDraw::GLDrawBorders<ScalarType>(SolvedPos, Connectivity, NextF, 20);
    }

    // DRAW THE MESH
    if (!showSolved)
      GLDraw::glColor(mesh_color);
    else
      GLDraw::glColorAlpha<float>(mesh_color, 0.5f);

    if (showMesh) {
      GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Connectivity, FaceNormals,
                                          VertNormals, DrawSurface, wire,
                                          smoothshade, showSolved);

      GLDraw::GLDrawBorders<ScalarType>(VertPos, Connectivity, NextF, 20);
    }
    // // DRAW THE FEATURES
    // GLDraw::GLDrawEdges<ScalarType>(VertPos, Features, sizeBoundariesInput,
    //                                 Geo::Point3<ScalarType>(1, 0, 1));

    // GLDraw::DrawVertices(VertPos, Corners, Geo::Point3<ScalarType>(1, 0, 0),
    //                      sizeBoundariesVertsInput);

    // DRAW PATCHES
    if (showBoundaries) {
      GLDraw::GLDrawEdges<ScalarType>(VertPos, Boundary, sizeBoundariesInput,
                                      Geo::Point3<ScalarType>(0, 0, 1));

      GLDraw::DrawVertices(VertPos, BoundaryVerts,
                           Geo::Point3<ScalarType>(0, 1, 0),
                           sizeBoundariesVertsInput);
    }

    glPopAttrib();
    //}

    if (has_cross_field) {
      ScalarType scaleVal = AvEdge * (ScalarType)0.5;
      if (showCross)
        GLDraw::DrawCrossFields<ScalarType>(FaceCurv, scaleVal, maxQCrossVert,
                                            minQCrossVert);

      if (showSing)
        GLDraw::DrawSingularity<ScalarType>(VertPos, SingIndex, SingValue);
    }
  }

//  int main(int argc, char *argv[]) {
//
//    if (argc < 2) {
//      std::cout << "You should pass at least a mesh" << std::endl;
//      exit(0);
//    }
//
//    bool has_load_mesh = false;
//    for (int i = 1; i < argc; i++) {
//
//      if (GetFileExtension(std::string(argv[i])) == std::string("obj")) {
//        PathMesh = std::string(argv[i]);
//        has_load_mesh = LoadMesh(PathMesh);
//        if (!has_load_mesh)
//          exit(0);
//        continue;
//      }
//
//      if ((GetFileExtension(std::string(argv[i])) == std::string("ffield")) ||
//          (GetFileExtension(std::string(argv[i])) == std::string("field"))) {
//        if (!has_load_mesh) {
//          std::cout << "PASS MESH BEFORE FIELD " << std::endl;
//          exit(0);
//        }
//        PathField = std::string(argv[i]);
//        has_cross_field = LoadField(PathField);
//
//        if (!has_cross_field)
//          exit(0);
//        continue;
//      }
//      if (GetFileExtension(std::string(argv[i])) == std::string("patch")) {
//        PathField = std::string(argv[i]);
//        has_patch = LoadPatch(PathField);
//        if (!has_patch) {
//          std::cout << "ERROR LOADING PATCHES" << std::endl;
//          exit(0);
//        }
//        continue;
//    }
//  }
//  ImGui::Separator();
////    if (ImGui::CollapsingHeader("Create Ropes")) {
////        if (ImGui::Button("start computation ")) {
////            cout<<"starting the computation"<<endl;
////            MatrixXd ropesV; MatrixXi ropesF;
////            igl::readOBJ("../test_data/six_s0_remesh_remesh_tensile.obj", ropesV, ropesF);
////            // Vertices of interest
////            std::vector<int> vertices_of_interest = {2, 6, 11, 18, 23, 31, 48, 50, 51, 60, 62, 72, 74, 81, 90, 96, 97, 110, 113, 114, 155, 163, 164,};  // Example vertex indices
////            cout<<"read the object done "<<endl;
////            // Create optimizer
////            BoundaryNormalOptimization optimizer(ropesV, ropesF, vertices_of_interest, 4, 3, .01);
////            cout<<"created the optimizer"<<endl;
////            // Solve the optimization problem
////            if (optimizer.solve()) {
////                cout<<"solved the optimization problem"<<endl;
////                // Print results
////                optimizer.printResults(lampPostVert, lampPostEdge, ropeVert, ropeEdge);
////                showRopes = true;
////            } else {
////                std::cerr << "Optimization failed." << std::endl;
////            }
////        }
////    }
////    ImGui::Separator();
//  if (ImGui::CollapsingHeader("Save")) {
//    if (ImGui::Button("SAVE ALL")) {
//      SaveMesh();
//      SavePatch();
//      // SaveField();
//      // SaveFeatures();
//    }
//    // if (ImGui::Button("Save Mesh")) {
//    //   SaveMesh();
//    // }
//
//    // ImGui::SameLine();
//    // if (ImGui::Button("Save Field")) {
//    //   SaveField();
//    // }
//
//    // ImGui::SameLine();
//    // if (ImGui::Button("Save Features")) {
//    //   SaveFeatures();
//    // }
//  }
//  ImGui::End();
//}

//void GLDrawMesh() {
//  bool wire = true;
//  bool smoothshade = true;
//  switch (DrawMeshMode) {
//  case 0:
//    wire = false;
//    smoothshade = true;
//    break;
//  case 1:
//    wire = false;
//    smoothshade = false;
//    break;
//  case 2:
//    wire = true;
//    smoothshade = true;
//    break;
//  default:
//    wire = true;
//    smoothshade = false;
//    break;
//  }
//
//  int display_w, display_h;
//  glfwGetFramebufferSize(window, &display_w, &display_h);
//  glViewport(0, 0, display_w, display_h);
//  glClearColor(clear_color.x * clear_color.w, clear_color.y * clear_color.w,
//               clear_color.z * clear_color.w, clear_color.w);
//  glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
//
//  glEnable(GL_LIGHTING);
//  glEnable(GL_LIGHT0);
//
//  glEnable(GL_NORMALIZE);
//  glEnable(GL_COLOR_MATERIAL);
//  glEnable(GL_CULL_FACE);
//  glEnable(GL_DEPTH_TEST);
//
//  glMatrixMode(GL_PROJECTION);
//  glLoadIdentity();
//
//  gluPerspective(40, (GLdouble)display_w / (GLdouble)display_h, 0.1, 100);
//  glMatrixMode(GL_MODELVIEW);
//  glLoadIdentity();
//  gluLookAt(0, 0, 3.5f, 0, 0, 0, 0, 1, 0);
//
//  trackball.GetView();
//
//  trackball.Apply();
//  // if (showTrackBall)
//  //     trackball.DrawPostApply();
//
//  glDisable(GL_CULL_FACE);
//  glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
//  glLightModeli(GL_LIGHT_MODEL_TWO_SIDE, GL_TRUE);
//
//  GLDraw::glScale(3 / MeshBox.Diag());
//  GLDraw::glTranslate(-MeshBox.Center());
//
//  bool DrawSurface = true;
//
//  // mesh.GLDrawBox();
//
//  // glColor4f(mesh_color.x * mesh_color.w, mesh_color.y * mesh_color.w,
//  //           mesh_color.z * mesh_color.w, mesh_color.w);
//
//  glPushAttrib(GL_ALL_ATTRIB_BITS);
//  glLineWidth(line_thick);
//
//  // DRAW THE BORDERS
//  int sizeBordInput = 5;
//  int sizeBoundariesInput = 15;
//  int sizeBoundariesVertsInput = 30;
//  int sizeBordDef = sizeBordInput;
//  int sizeBoundariesDef = sizeBoundariesInput;
//  int sizeFiexedVDef = sizeBoundariesVertsInput;
//
//  if (showSolved) {
//    sizeBordInput = 2;
//    sizeBoundariesInput = 5;
//    sizeBoundariesVertsInput = 8;
//  }
//
//  if (showSolved) {
//    GLDraw::glColor(solved_mesh_color);
//    // glColor4f(solved_mesh_color.x * solved_mesh_color.w,
//    //           solved_mesh_color.y * solved_mesh_color.w,
//    //           solved_mesh_color.z * solved_mesh_color.w,
//    //           solved_mesh_color.w);
//    GLDraw::DrawSurfaceMesh<ScalarType>(SolvedPos, Connectivity, FaceNormals,
//                                        VertNormals, DrawSurface, wire,
//                                        smoothshade, false);
//
//    // GLDraw::GLDrawEdges<ScalarType>(SolvedPos, Features, sizeBordDef,
//    //                                 Geo::Point3<ScalarType>(0, 0, 1));
//
//    GLDraw::DrawVertices(SolvedPos, FixedTenso,
//                         Geo::Point3<ScalarType>(1, 0, 0), sizeFiexedVDef);
//
//    GLDraw::GLDrawEdges<ScalarType>(SolvedPos, Boundary, sizeBordDef,
//                                    Geo::Point3<ScalarType>(0, 1, 0));
//
//    GLDraw::GLDrawBorders<ScalarType>(SolvedPos, Connectivity, NextF, 20);
//  }
//
//  // DRAW THE MESH
//  if (!showSolved)
//    GLDraw::glColor(mesh_color);
//  else
//    GLDraw::glColorAlpha<float>(mesh_color, 0.5f);
//
//  if (showMesh) {
//    GLDraw::DrawSurfaceMesh<ScalarType>(VertPos, Connectivity, FaceNormals,
//                                        VertNormals, DrawSurface, wire,
//                                        smoothshade, showSolved);
//
//    GLDraw::GLDrawBorders<ScalarType>(VertPos, Connectivity, NextF, 20);
//  }
//  // // DRAW THE FEATURES
//  // GLDraw::GLDrawEdges<ScalarType>(VertPos, Features, sizeBoundariesInput,
//  //                                 Geo::Point3<ScalarType>(1, 0, 1));
//
//  // GLDraw::DrawVertices(VertPos, Corners, Geo::Point3<ScalarType>(1, 0, 0),
//  //                      sizeBoundariesVertsInput);
//
//  // DRAW PATCHES
//  if (showBoundaries) {
//    GLDraw::GLDrawEdges<ScalarType>(VertPos, Boundary, sizeBoundariesInput,
//                                    Geo::Point3<ScalarType>(0, 0, 1));
//
//    GLDraw::DrawVertices(VertPos, BoundaryVerts,
//                         Geo::Point3<ScalarType>(0, 1, 0),
//                         sizeBoundariesVertsInput);
//  }
//
//  glPopAttrib();
//  //}
//
//  if (has_cross_field) {
//    ScalarType scaleVal = AvEdge * (ScalarType)0.5;
//    if (showCross)
//      GLDraw::DrawCrossFields<ScalarType>(FaceCurv, scaleVal, maxQCrossVert,
//                                          minQCrossVert);
//
//    if (showSing)
//      GLDraw::DrawSingularity<ScalarType>(VertPos, SingIndex, SingValue);
//  }
//  if(showRopes){
//      GLDraw::GLDrawEdges<ScalarType>(ropeVert, ropeEdge, sizeBoundariesInput/4,
//                                      Geo::Point3<ScalarType>(0, 0, 1));
//      GLDraw::GLDrawEdges<ScalarType>(lampPostVert, lampPostEdge, sizeBoundariesInput,
//                                        Geo::Point3<ScalarType>(0, 0, 1));
//  }
//}
//
int main(int argc, char *argv[]) {

    if (argc < 2) {
        std::cout << "You should pass at least a mesh" << std::endl;
        exit(0);
    }

    bool has_load_mesh = false;
    for (int i = 1; i < argc; i++) {

        if (GetFileExtension(std::string(argv[i])) == std::string("obj")) {
            PathMesh = std::string(argv[i]);
            has_load_mesh = LoadMesh(PathMesh);
            if (!has_load_mesh)
                exit(0);
            continue;
        }

        if ((GetFileExtension(std::string(argv[i])) == std::string("ffield")) ||
            (GetFileExtension(std::string(argv[i])) == std::string("field"))) {
            if (!has_load_mesh) {
                std::cout << "PASS MESH BEFORE FIELD " << std::endl;
                exit(0);
//>>>>>>> Stashed changes
            }

            // if (GetFileExtension(std::string(argv[i])) == std::string("txt")) {
            //   std::string PathClist = std::string(argv[i]);
            //   bool load_clist = LoadClist(PathClist, Features, true);
            //   if (!load_clist)
            //     exit(0);
            //   std::cout << "Loaded Features" << std::endl;
            //   has_load_features = true;
            //   continue;
            // }

            // if (GetFileExtension(std::string(argv[i])) == std::string("features"))
            // {
            //   std::string PathFeat = std::string(argv[i]);
            //   bool load_feat = ReadFeatures(PathFeat, Features, true);
            //   if (!load_feat)
            //     exit(0);
            //   std::cout << "Loaded Features" << std::endl;
            //   has_load_features = true;
            //   continue;
            // }
        }

        // glWrap.m=&mesh;

        if (!has_load_mesh) {
            std::cout << "ERROR MESH NOT LOADED" << std::endl;
            exit(0);
        }
    }
        InitGLFW_Window();

        InitIMGui();

        trackball.center = Geo::Point3<float>(0, 0, 0);
        trackball.radius = 1;
        // trackball.SetSpinnable(true);

        glewInit();
        // Main loop
        while (!glfwWindowShouldClose(window)) {
            glfwPollEvents();

            // Start the Dear ImGui frame
            ImGui_ImplOpenGL2_NewFrame();
            ImGui_ImplGlfw_NewFrame();
            ImGui::NewFrame();
            SetRenderBar();
            SetToolBar();
            // Rendering
            ImGui::Render();

            GLDrawMesh();

            // If you are using this code with non-legacy OpenGL header/contexts
            // (which you should not, prefer using imgui_impl_opengl3.cpp!!), you may
            // need to backup/reset/restore other state, e.g. for current shader using
            // the commented lines below.
            ImGui_ImplOpenGL2_RenderDrawData(ImGui::GetDrawData());

            glfwMakeContextCurrent(window);
            glfwSwapBuffers(window);
        }

        // Cleanup
        ImGui_ImplOpenGL2_Shutdown();
        ImGui_ImplGlfw_Shutdown();
        ImGui::DestroyContext();

        glfwDestroyWindow(window);
        glfwTerminate();

        return 0;

}