// including external gui and GL stuff
#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl2.h"
#include <GL/glew.h>
#include <GLFW/glfw3.h>

// including std libs
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <stdio.h>
#include <string>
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

#include "tenso_structures/tensostructure_decomposition_conditions.h"
// tenso structures stuff
#include "tenso_structures/BoundaryRopesOpt.h"
#include "tenso_structures/PBD.h"
// #include "tenso_structures/fast_linear_tenso.h"
#include "tenso_structures/membrane_solver.h"

#include "svg_exporter.h"
#include <hausdorff.h>
#include <mesh_create.h>
#include <mesh_subdivide.h>
#include <outline_packer.h>
#include <surface_cluster/face_cluster.h>
#include <tangent_space_smooth.h>
#include <triangular_remesh.h>

GLFWwindow *window;
std::string PathMesh;
std::string PathField;
UI::OrbitBall trackball, trackballUV;

ImVec4 clear_color = ImVec4(1.0f, 1.0f, 1.0f, 1.00f);

float line_thick = 1.f;
int selected_rend_item = 5;

int DrawMeshMode = 0;
int DrawColorMode = 0;
int OldDrawColorMode = -1;

bool showMesh = true;
bool showCross = true;
bool showSing = true;
bool has_remeshed = false;
bool loaded_features = false;

// bool showCorners = false;
bool showBoundaries = false;
bool showSolved = false;
bool ShowSymmPlane = false;
bool UseSymmetry = false;

typedef double ScalarType;
ScalarType AvEdge = 0;

Geo::Plane3<ScalarType> SymmetryPlane;

// MESH DATA
bool loadedMesh = false;
std::vector<Geo::Point3<ScalarType>> VertPos, VertPos0;

// std::vector<std::vector<Geo::Point2<ScalarType>>> PatchesUV;
// std::vector<std::vector<Geo::Point3<ScalarType>>> Patches3D;
// std::vector<std::vector<std::vector<int>>> PatchesConnectivity;

// std::vector<Geo::Point2<ScalarType>> AssembledPatches_SplitUV;
// std::vector<Geo::Point3<ScalarType>> AssembledPatches_Split3D;
// std::vector<std::vector<int>> AssembledPatches_Connectivity;

std::vector<std::vector<int>> Connectivity, Connectivity0;
std::vector<Geo::Point3<ScalarType>> FaceNormals;
std::vector<Geo::Point3<ScalarType>> VertNormals;
std::vector<std::vector<int>> NextF, NextE;
std::vector<std::vector<int>> NextFSplit, NextESplit;
Geo::Box3<ScalarType> MeshBox;
Geo::Box2<ScalarType> TriMeshBoxUV;

bool HasUVMapping = false;
bool ShowUV = false;
bool tenso_condition = true;
bool showRopes = false;
bool drawground = false;
std::vector<Geo::Point3<double>> lampPostVert, ropeVert;
std::vector<std::pair<int, int>> lampPostEdge, ropeEdge;

// FIELD DATA
std::vector<Field::CrossF<ScalarType>> VertCurv;
std::vector<Field::CrossF<ScalarType>> FaceCurv;
bool has_cross_field = false;
bool has_load_features = false;
bool has_patch = false;
bool has_tenso = false;
bool second_step_quadr_constr = true;
int Nring = 3;
ScalarType minQCrossVert, maxQCrossVert;
std::vector<int> SingIndex, SingValue;
FieldSmoothParam<ScalarType> SParam;

// Interface values
float TopIntevalFix = (float)SParam.TopIntevalFix;
float GlobalSmoothVal = (float)SParam.GlobalSmoothVal;

std::vector<std::pair<int, int>> Features;
std::vector<int> Corners;

std::vector<std::pair<int, int>> Boundary;
std::vector<int> BoundaryVerts;

// ScalarType initial_feature_angle = 45;
// ScalarType old_initial_feature_angle = 0;

// bool processForTracing = false;

// MinimalSurfaceSolverCurvAligned<ScalarType> MinAlign(VertPos, Connectivity);

int fixMode = 1;
bool secondItFixAnchor = false;

MembraneSolver<ScalarType>::MembraneParam MParam;
MembraneSolver<ScalarType>::MembraneOutput MOut;
MembraneSolver<ScalarType>::DevelParam DParam;

// MatrixXd devRestLengths; // for getRestLengths
//  std::vector<int> FixedTenso;
//  std::vector<Geo::Point3<ScalarType>> SolvedPos;
std::vector<Geo::Point3<ScalarType>> FaceNormalsSolved;
std::vector<Geo::Point3<ScalarType>> VertNormalsSolved;
// tracing graph
Geo::TracingGraph<ScalarType> TGraph(Geo::GT_CrossField);

Geo::CrossPathSampling<ScalarType> PathSampl(VertPos, Connectivity, TGraph,
                                             VertCurv, SingIndex, SingValue);

Geo::PatchManaging<ScalarType> PatchM(VertPos, Connectivity, VertCurv, TGraph,
                                      PathSampl.SelectedPaths);

Geo::PatchDecomposer<ScalarType> PDeco(PatchM, PathSampl, VertCurv, FaceCurv);

double MaxPoles = 5;
double maxConnections = 5;
double connectionPenalty = 0.5;
double maxHeight = 50;
double maxForcePerRope = 2;
double maxErrRatio = 0.05; // 0.1;
// // remeshing for Multi Res
// Geo::TriRemParam<ScalarType> RemP;

// int TargeFaces = 500;
// bool do_remesh = true;
// bool useQuadConstr = false;
// float SolutionGap = 0.1;
// int TimeLimit = 100;
// int SubSampleM = 1;
// int SubSampleRatio = 1;
// float SmoothVal = 5;
// float MaxDBoundary = 0.04;
// int MinAnchor = 5;
// int MaxAnchor = 30; // int MinAnchor, MaxAnchor;
// float DistW = 100;
// float UseAnchorW = 10; // double DistW, UseAnchorW

// // data for the simulation
// std::set<int> boundarySet, anchorVert;
// MatrixXd V;
// MatrixXi F;
// MatrixXd nonTensileV;
// MatrixXi nonTensileF;

// Other Meshes
std::vector<Geo::Point3<ScalarType>> GroundPos;
std::vector<std::vector<int>> GroundFaces;
std::vector<Geo::Point3<ScalarType>> FaceNormalsGround;
std::vector<Geo::Point3<ScalarType>> VertNormalsGround;
std::vector<std::vector<int>> NextFGround, NextEGround;

std::vector<Geo::Point3<ScalarType>> RopedPos;
std::vector<std::vector<int>> RopeFaces;
std::vector<Geo::Point3<ScalarType>> FaceNormalsRope;
std::vector<Geo::Point3<ScalarType>> VertNormalsRope;

std::vector<Geo::Point3<ScalarType>> LampPos;
std::vector<std::vector<int>> LampFaces;
std::vector<Geo::Point3<ScalarType>> FaceNormalsLamp;
std::vector<Geo::Point3<ScalarType>> VertNormalsLamp;

std::vector<Geo::Point3<ScalarType>> AnchorPos;
std::vector<std::vector<int>> AnchorFaces;
std::vector<Geo::Point3<ScalarType>> FaceNormalsAnchor;
std::vector<Geo::Point3<ScalarType>> VertNormalsAnchor;

std::vector<Geo::Point3<ScalarType>> FaceColOriginal;
std::vector<Geo::Point3<ScalarType>> FaceColSolved;

Geo::Point3<ScalarType> mesh_color(0.9, 0.9, 0.9);
Geo::Point3<ScalarType> solved_mesh_color(0.79, 0.9, 0.87);

// std::vector<ScalarType> FaceDistortion;

// typedef enum ColorMode { CMUniform, CMError, CMDistortion };
// ColorMode CMOde = CMUniform;
// ColorMode OLDCMOde = CMUniform;
#define MAX_DISTORTION 0.1
void UpdateFaceColor() {

  OldDrawColorMode = DrawColorMode;

  if (DrawColorMode == 0) {
    FaceColOriginal =
        std::vector<Geo::Point3<ScalarType>>(Connectivity.size(), mesh_color);
    FaceColSolved = std::vector<Geo::Point3<ScalarType>>(Connectivity.size(),
                                                         solved_mesh_color);
    return;
  }

  if (DrawColorMode == 1) {
    std::vector<ScalarType> VertDist0;
    Geo::OneWayHausdorff<ScalarType>(MOut.SolvedPos, Connectivity, VertPos,
                                     Connectivity, VertDist0);

    std::vector<ScalarType> VertDist1;
    Geo::OneWayHausdorff<ScalarType>(VertPos, Connectivity, MOut.SolvedPos,
                                     Connectivity, VertDist1);

    ScalarType MaxDistance = MeshBox.Diag() * maxErrRatio;
    std::vector<Geo::Point3<ScalarType>> VertColor0, VertColor1;
    GetColorByScalar<ScalarType>(VertDist0, MaxDistance, 0, VertColor0);
    GetColorByScalar<ScalarType>(VertDist1, MaxDistance, 0, VertColor1);

    ElemColorFromVert<ScalarType>(Connectivity, VertColor0, FaceColOriginal);
    ElemColorFromVert<ScalarType>(Connectivity, VertColor1, FaceColSolved);
    return;
  }
  if (DrawColorMode == 2) {
    GetColorByScalar<ScalarType>(MOut.FaceDistortion, MAX_DISTORTION, 0,
                                 FaceColSolved);
    FaceColOriginal = FaceColSolved;
    return;
  }
}

void InitSymmetryPlane() {
  Geo::Point3<ScalarType> Center(0, 0, 0); // MeshBox.Center();
  Geo::Point3<ScalarType> Dir(1, 0, 0);
  SymmetryPlane.Init(Center, Dir);
}

void SplitMeshPlane() {
  RefineMesh<ScalarType>::SplitMeshWithPlane(VertPos, Connectivity,
                                             SymmetryPlane);

  RemoveFacesOnNegativeSide<ScalarType>(VertPos, Connectivity, SymmetryPlane);
  // smooth on tangent space to solve bad triangulation close to middle line
  Geo::Local_Param_Smooth<ScalarType>::UVSmoothParam UVP;
  UVP.fixBorder = true;
  Geo::Local_Param_Smooth<ScalarType>::Smooth(VertPos, Connectivity, UVP);
  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
  Geo::getFFAdjacency(Connectivity, NextF, NextE);
}

void InitAnchMesh() {
  AnchorPos.clear();
  AnchorFaces.clear();
  ScalarType sizeAnch = MeshBox.Diag() * 0.005;

  for (size_t i = 0; i < MOut.FixedTenso.size(); i++) {
    int IndexFix = MOut.FixedTenso[i];
    Geo::Point3<ScalarType> CurrAnchPos = MOut.SolvedPos[IndexFix];

    std::vector<Geo::Point3<ScalarType>> AncPos;
    std::vector<std::vector<int>> AncConn;
    Geo::MeshCreate<ScalarType>::Icosahedron(AncPos, AncConn, CurrAnchPos,
                                             sizeAnch);
    AppendMesh<ScalarType>(AnchorPos, AnchorFaces, AncPos, AncConn);
  }

  ComputeNormals(AnchorPos, AnchorFaces, FaceNormalsAnchor, VertNormalsAnchor);
}

ScalarType TargetL = -1;

void UpdateSeamLenght() {
  TargetL = 0;
  for (size_t i = 0; i < Boundary.size(); i++) {
    int IndexV0 = Boundary[i].first;
    int IndexV1 = Boundary[i].second;
    TargetL += (VertPos[IndexV0] - VertPos[IndexV1]).Norm();
  }
}

ScalarType AvgH = -1;
ScalarType MaxH = -1;

void UpdateHousdorff() {
  Geo::OneWayHausdorff<ScalarType>(VertPos, Connectivity, MOut.SolvedPos,
                                   Connectivity, AvgH, MaxH);
  AvgH /= MeshBox.Diag();
  MaxH /= MeshBox.Diag();
  AvgH *= 100;
  MaxH *= 100;
}

bool MakeDevelopable() {
  bool HasP = (MembraneSolver<ScalarType>::SolveDevelopable(DParam, MOut));

  Geo::OutlinePacker<ScalarType> OPack;
  OPack.Pack(MOut.AssembledPatches_SplitUV, MOut.AssembledPatches_Connectivity,
             TriMeshBoxUV.Diag() / 100);

  Geo::getFFAdjacency(MOut.AssembledPatches_Connectivity, NextFSplit,
                      NextESplit);

  HasUVMapping = HasP;
  TriMeshBoxUV.Init(MOut.AssembledPatches_SplitUV);
}

void VSACluster() {
  VertPos = VertPos0;
  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
  std::vector<std::vector<int>> ClusterFaces;
  Geo::FindVSAClusters<ScalarType>(VertPos, Connectivity, ClusterFaces, -1, -1,
                                   TargetL);

  Geo::ClusterOperations<ScalarType>::GetBorderCluster(ClusterFaces,
                                                       Connectivity, Boundary);
  Geo::ClusterOperations<ScalarType>::FindCorners(VertPos, Connectivity,
                                                  ClusterFaces, BoundaryVerts);

  bool OldQconstr = MParam.useQuadConstr;
  if (second_step_quadr_constr)
    MParam.useQuadConstr = true;

  bool fixVert = false;
  MembraneSolver<ScalarType>::SolveTenso(VertPos, Connectivity, Boundary,
                                         BoundaryVerts, MParam, MOut, fixVert);

  MParam.useQuadConstr = OldQconstr;
  // THEN FIND THE DEVELOPABLE
  MakeDevelopable();

  // FINAL UPDATE AND SHOW
  ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                 VertNormalsSolved);

  showSolved = true;
  has_tenso = true;
  showCross = false;
  showSing = false;
  has_patch=true;

  InitAnchMesh();

  UpdateFaceColor();

  UpdateSeamLenght();

  UpdateHousdorff();
}

void VoronoiCluster() {
  VertPos = VertPos0;
  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
  std::vector<std::vector<int>> ClusterFaces;
  Geo::FindVoronoiClusters<ScalarType>(VertPos, Connectivity, ClusterFaces, -1,
                                       -1, TargetL);

  Geo::ClusterOperations<ScalarType>::GetBorderCluster(ClusterFaces,
                                                       Connectivity, Boundary);
  Geo::ClusterOperations<ScalarType>::FindCorners(VertPos, Connectivity,
                                                  ClusterFaces, BoundaryVerts);

  bool OldQconstr = MParam.useQuadConstr;
  if (second_step_quadr_constr)
    MParam.useQuadConstr = true;

  bool fixVert = false;
  MembraneSolver<ScalarType>::SolveTenso(VertPos, Connectivity, Boundary,
                                         BoundaryVerts, MParam, MOut, fixVert);

  MParam.useQuadConstr = OldQconstr;
  // THEN FIND THE DEVELOPABLE
  MakeDevelopable();

  // FINAL UPDATE AND SHOW
  ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                 VertNormalsSolved);

  showSolved = true;
  has_tenso = true;
  showCross = false;
  showSing = false;
  has_patch=true;

  InitAnchMesh();

  UpdateFaceColor();

  UpdateSeamLenght();

  UpdateHousdorff();
}

void ReassembleMesh() {
  // mirror the mesh
  int NumV0 = VertPos.size();

  std::set<int> MiddleV;
  // for (size_t i = 0; i < SplittedSeqV.size(); i++)
  //   MiddleV.insert(SplittedSeqV[i].begin(), SplittedSeqV[i].end());

  std::vector<std::vector<int>> Connectivity0 = Connectivity;
  MirrorMesh<ScalarType>(VertPos, Connectivity, SymmetryPlane, MiddleV);
  MirrorMesh<ScalarType>(MOut.SolvedPos, Connectivity0, SymmetryPlane, MiddleV);

  std::vector<std::pair<int, int>> BoundaryMirr = Boundary;
  std::vector<int> BoundaryVertsMirr = BoundaryVerts;
  std::vector<int> MirrorFixedTenso = MOut.FixedTenso;

  for (size_t i = 0; i < BoundaryMirr.size(); i++) {
    BoundaryMirr[i].first += NumV0;
    BoundaryMirr[i].second += NumV0;
  }

  for (size_t i = 0; i < BoundaryVerts.size(); i++)
    BoundaryVerts[i] += NumV0;

  for (size_t i = 0; i < MirrorFixedTenso.size(); i++)
    MirrorFixedTenso[i] += NumV0;

  Boundary.insert(Boundary.end(), BoundaryMirr.begin(), BoundaryMirr.end());

  BoundaryVerts.insert(BoundaryVerts.end(), BoundaryVertsMirr.begin(),
                       BoundaryVertsMirr.end());

  MOut.FixedTenso.insert(MOut.FixedTenso.end(), MirrorFixedTenso.begin(),
                         MirrorFixedTenso.end());

  std::set<std::pair<Geo::Point3<ScalarType>, Geo::Point3<ScalarType>>>
      BoundaryPos;
  std::set<Geo::Point3<ScalarType>> BoundaryVertPos, FixedTensoPos;

  for (size_t i = 0; i < Boundary.size(); i++) {
    int IndexV0 = Boundary[i].first;
    int IndexV1 = Boundary[i].second;
    Geo::Point3<ScalarType> P0 = VertPos[IndexV0];
    Geo::Point3<ScalarType> P1 = VertPos[IndexV1];
    std::pair<Geo::Point3<ScalarType>, Geo::Point3<ScalarType>> Key(
        std::min(P0, P1), std::max(P0, P1));
    BoundaryPos.insert(Key);
  }

  for (size_t i = 0; i < BoundaryVerts.size(); i++)
    BoundaryVertPos.insert(VertPos[BoundaryVerts[i]]);

  for (size_t i = 0; i < MOut.FixedTenso.size(); i++)
    FixedTensoPos.insert(VertPos[MOut.FixedTenso[i]]);

  Boundary.clear();
  BoundaryVerts.clear();
  MOut.FixedTenso.clear();

  // then save their position
  RemoveDuplicatedVert(VertPos, Connectivity);

  for (size_t i = 0; i < Connectivity.size(); i++)
    for (size_t j = 0; j < 3; j++) {
      int IndexV0 = Connectivity[i][j];
      int IndexV1 = Connectivity[i][(j + 1) % 3];
      Geo::Point3<ScalarType> P0 = VertPos[IndexV0];
      Geo::Point3<ScalarType> P1 = VertPos[IndexV1];
      std::pair<Geo::Point3<ScalarType>, Geo::Point3<ScalarType>> Key(
          std::min(P0, P1), std::max(P0, P1));

      if (BoundaryPos.count(Key) > 0)
        Boundary.push_back(std::pair<int, int>(std::min(IndexV0, IndexV1),
                                               std::max(IndexV0, IndexV1)));
      if (BoundaryVertPos.count(P0) > 0)
        BoundaryVerts.push_back(IndexV0);
      if (BoundaryVertPos.count(P1) > 0)
        BoundaryVerts.push_back(IndexV1);

      if (FixedTensoPos.count(P0) > 0)
        MOut.FixedTenso.push_back(IndexV0);
      if (FixedTensoPos.count(P1) > 0)
        MOut.FixedTenso.push_back(IndexV1);
    }

  std::sort(Boundary.begin(), Boundary.end());
  Boundary.erase(std::unique(Boundary.begin(), Boundary.end()), Boundary.end());

  std::sort(BoundaryVerts.begin(), BoundaryVerts.end());
  BoundaryVerts.erase(std::unique(BoundaryVerts.begin(), BoundaryVerts.end()),
                      BoundaryVerts.end());

  std::sort(MOut.FixedTenso.begin(), MOut.FixedTenso.end());
  MOut.FixedTenso.erase(
      std::unique(MOut.FixedTenso.begin(), MOut.FixedTenso.end()),
      MOut.FixedTenso.end());

  ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);

  ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                 VertNormalsSolved);

  Geo::getFFAdjacency(Connectivity, NextF, NextE);

  InitAnchMesh();
}

void InitGroundMesh() {
  ScalarType Xmin = MeshBox.Min.X;
  ScalarType Ymin = MeshBox.Min.Y;
  ScalarType Zmin = MeshBox.Min.Z;
  ScalarType Xmax = MeshBox.Max.X;
  ScalarType Ymax = MeshBox.Max.Y;
  ScalarType Zmax = MeshBox.Max.Z;

  Geo::Point3<ScalarType> P0(Xmin, Ymin, Zmin);
  Geo::Point3<ScalarType> P1(Xmax, Ymin, Zmin);
  Geo::Point3<ScalarType> P2(Xmax, Ymax, Zmin);
  Geo::Point3<ScalarType> P3(Xmin, Ymax, Zmin);

  Geo::Point3<ScalarType> MinCenter = MeshBox.Center();
  MinCenter.Z = Zmin;
  P0 = MinCenter + (P0 - MinCenter) * 1.5;
  P1 = MinCenter + (P1 - MinCenter) * 1.5;
  P2 = MinCenter + (P2 - MinCenter) * 1.5;
  P3 = MinCenter + (P3 - MinCenter) * 1.5;

  Geo::MeshCreate<ScalarType>::Square(GroundPos, GroundFaces, P0, P1, P2, P3);

  ComputeNormals(GroundPos, GroundFaces, FaceNormalsGround, VertNormalsGround);

  Geo::getFFAdjacency(GroundFaces, NextFGround, NextEGround);
}

void InitRopeMesh() {
  ScalarType sizeRope = MeshBox.Diag() * 0.0015;
  ScalarType sizeLamp = MeshBox.Diag() * 0.01;

  RopedPos.clear();
  RopeFaces.clear();

  for (size_t i = 0; i < ropeVert.size() / 2; i++) {
    std::vector<Geo::Point3<ScalarType>> CylPos;
    std::vector<std::vector<int>> CylConnectivity;

    Geo::MeshCreate<ScalarType>::OrientedCylinder(
        CylPos, CylConnectivity, 12, 12, ropeVert[i * 2], ropeVert[i * 2 + 1],
        sizeRope, true);

    AppendMesh<ScalarType>(RopedPos, RopeFaces, CylPos, CylConnectivity);
  }
  ComputeNormals(RopedPos, RopeFaces, FaceNormalsRope, VertNormalsRope);

  LampPos.clear();
  LampFaces.clear();
  ScalarType Zmin = MeshBox.Min.Z;
  for (size_t i = 0; i < lampPostVert.size() / 2; i++) {
    std::vector<Geo::Point3<ScalarType>> CylPos;
    std::vector<std::vector<int>> CylConnectivity;
    lampPostVert[i * 2].Z = Zmin;
    Geo::MeshCreate<ScalarType>::OrientedCylinder(
        CylPos, CylConnectivity, 12, 12, lampPostVert[i * 2],
        lampPostVert[i * 2 + 1], sizeLamp, true);

    AppendMesh<ScalarType>(LampPos, LampFaces, CylPos, CylConnectivity);
  }
  ComputeNormals(LampPos, LampFaces, FaceNormalsLamp, VertNormalsLamp);
}

void InitFieldByCurvature() {
  SParam.FixedCross.clear();
  ComputeCurvatureField<ScalarType>(VertPos, Connectivity, FaceNormals,
                                    VertNormals, VertCurv, FaceCurv, Nring);
  Field::CrossF<ScalarType>::getMinMaxQ(VertCurv, minQCrossVert, maxQCrossVert);
  GetFaceSingularities(FaceCurv, VertPos, Connectivity, NextF, NextE, SingIndex,
                       SingValue);

  has_cross_field = true;
}

std::string folderProjectName;

void CreateOutputFolder() {
  folderProjectName = RemoveExtension(PathMesh);

  try {
    // Check if the folder already exists
    if (!std::filesystem::exists(folderProjectName)) {
      // Create the folder
      std::filesystem::create_directory(folderProjectName);
      std::cout << "Folder created successfully: " << folderProjectName
                << std::endl;
    } else {
      std::cout << "Folder already exists: " << folderProjectName << std::endl;
    }
  } catch (const std::exception &e) {
    std::cerr << "Error creating folder: " << e.what() << std::endl;
  }
}

void SaveStats() {
  assert(!PathMesh.empty());
  std::string PathStats =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathStats += std::string("_stats.txt");

  std::ofstream fout(PathStats.c_str());
  if (!fout)
    return;

  // save the number of patches
  fout << "Num Patches:" << MOut.Patches3D.size() << "\n";
  fout << "Num Anchors:" << MOut.anchorVert.size() << "\n";

  // then compute hausdorrf Distance
  fout << "Used Max Error (perc of BBDiag):" << maxErrRatio * 100 << "\n";

  ScalarType AvgDist0, MaxDist0;
  Geo::OneWayHausdorff<ScalarType>(MOut.SolvedPos, Connectivity, VertPos,
                                   Connectivity, AvgDist0, MaxDist0);
  AvgDist0 /= MeshBox.Diag();
  MaxDist0 /= MeshBox.Diag();
  AvgDist0 *= 100;
  MaxDist0 *= 100;

  ScalarType AvgDist1, MaxDist1;
  Geo::OneWayHausdorff<ScalarType>(VertPos, Connectivity, MOut.SolvedPos,
                                   Connectivity, AvgDist1, MaxDist1);
  AvgDist1 /= MeshBox.Diag();
  MaxDist1 /= MeshBox.Diag();
  AvgDist1 *= 100;
  MaxDist1 *= 100;

  fout << "Dist Tenso  - Target (perc of BBDiag) AVG:" << AvgDist0
       << " Max:" << MaxDist0 << "\n";
  fout << "Dist Target - Tenso  (perc of BBDiag) AVG:" << AvgDist1
       << " Max:" << MaxDist1 << "\n";

  ScalarType MaxDist =
      *std::max_element(MOut.FaceDistortion.begin(), MOut.FaceDistortion.end());

  ScalarType AvgDist = std::accumulate(MOut.FaceDistortion.begin(),
                                       MOut.FaceDistortion.end(), 0.0);

  AvgDist /= MOut.FaceDistortion.size();
  // MOut.FaceDistortion

  fout << "Max Distortion:" << MaxDist << "\n";
  fout << "Avg Distortion:" << AvgDist << "\n";

  fout.close();
}

void SaveTargetMesh() {
  assert(!PathMesh.empty());
  std::string PathRemMesh =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathRemMesh += std::string("_target.obj");
  std::cout << "Saving Field on file " << PathRemMesh.c_str() << std::endl;
  bool Saved = WriteOBJ(PathRemMesh, VertPos, Connectivity);
  if (!Saved) {
    std::cout << "ERROR SAVING FIELD FILE " << std::endl;
    exit(0);
  }
}

void SavePatch() {
  assert(!PathMesh.empty());
  std::string PathPatch =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathPatch += std::string("_target.patch");
  PDeco.SavePatchesLayout(PathPatch);
}

void SaveField() {
  assert(!PathMesh.empty());
  std::string PathField =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathField += std::string("_target.field");
  std::cout << "Saving Field on file " << PathField.c_str() << std::endl;
  bool Saved = WriteField(PathField, VertCurv, FaceCurv);
  if (!Saved) {
    std::cout << "ERROR SAVING FIELD FILE " << std::endl;
    exit(0);
  }
}

void SaveTensoStructure() {

  assert(MOut.PatchesUV.size() == MOut.Patches3D.size());
  assert(MOut.PatchesUV.size() == MOut.PatchesConnectivity.size());
  for (size_t i = 0; i < MOut.PatchesUV.size(); i++) {

    std::string PathTenso_3D =
        folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
    PathTenso_3D += std::to_string(i) + std::string("_tens3D.obj");
    std::cout << "Saving Field on file " << PathTenso_3D.c_str() << std::endl;
    bool Saved =
        WriteOBJ(PathTenso_3D, MOut.Patches3D[i], MOut.PatchesConnectivity[i]);

    if (!Saved) {
      std::cout << "ERROR SAVING FIELD FILE " << std::endl;
      exit(0);
    }

    std::string PathTenso_UV =
        folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
    PathTenso_UV += std::to_string(i) + std::string("_tensUV.obj");
    std::cout << "Saving Field on file " << PathTenso_UV.c_str() << std::endl;
    Saved =
        WriteOBJ(PathTenso_UV, MOut.PatchesUV[i], MOut.PatchesConnectivity[i]);

    if (!Saved) {
      std::cout << "ERROR SAVING FIELD FILE " << std::endl;
      exit(0);
    }
  }
}

void SaveScenario() {
  assert(!PathMesh.empty());
  std::string PathGround =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathGround += std::string("_ground.obj");
  bool Saved = WriteOBJ(PathGround, GroundPos, GroundFaces);
  if (!Saved) {
    std::cout << "ERROR SAVING  FILE " << std::endl;
    exit(0);
  }

  std::string PathLamp =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathLamp += std::string("_lamp.obj");
  Saved = WriteOBJ(PathLamp, LampPos, LampFaces);
  if (!Saved) {
    std::cout << "ERROR SAVING  FILE " << std::endl;
    exit(0);
  }

  std::string PathRope =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathRope += std::string("_rope.obj");
  Saved = WriteOBJ(PathRope, RopedPos, RopeFaces);
  if (!Saved) {
    std::cout << "ERROR SAVING  FILE " << std::endl;
    exit(0);
  }

  std::string PathAnchor =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathAnchor += std::string("_anchor.obj");
  Saved = WriteOBJ(PathAnchor, AnchorPos, AnchorFaces);
  if (!Saved) {
    std::cout << "ERROR SAVING  FILE " << std::endl;
    exit(0);
  }
}

void SaveSVG() {
  assert(!PathMesh.empty());
  std::string PathSVG =
      folderProjectName + "/" + GetFilanameNoExtension(PathMesh);
  PathSVG += std::string("_layout.svg");
  SvgExporter<ScalarType>::SVGParameters Param;
  Param.out_file = PathSVG;

  Param.border_size = TriMeshBoxUV.Diag() * 0.05;
  Param.border_sheet = TriMeshBoxUV.Diag() * 0.1;
  Param.text_size = TriMeshBoxUV.Diag() * 0.025;
  Param.text_dist = TriMeshBoxUV.Diag() * 0.0125;
  Param.strokeCut = TriMeshBoxUV.Diag() * 0.005;
  Param.strokeIntern = TriMeshBoxUV.Diag() * 0.005;
  Param.add_calibration_quad = true;
  Param.rearrange = true;
  Param.add_ruling_lines = false;

  SvgExporter<ScalarType>::ExportPolyline(
      MOut.AssembledPatches_Split3D, MOut.AssembledPatches_SplitUV,
      MOut.AssembledPatches_Connectivity, MOut.AssembledPatches_Connectivity,
      Param);
}

// Eigen::MatrixXd _subV;
// Eigen::MatrixXi _subF;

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

  //  MinAlign.updateSeams(BoundaryVerts, Boundary, _subV, _subF);
  return true;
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
bool single_sing_cond = true;
int MinSides = 3;
int MaxSides = 6;

TensostructuresCondition TCond(VertPos, Connectivity, MParam, MOut, DParam);

void InitConditions() {

  PDeco.ClearConditions();

  if (!tenso_condition) {
    // if (single_boundary_cond)
    PDeco.AddCondition(new Geo::SingleBoundaryCondition<ScalarType>());
    // if (disk_like_cond)
    PDeco.AddCondition(new Geo::DiskLikeCondition<ScalarType>());
    // if (self_connection_cond)
    PDeco.AddCondition(new Geo::SelfConnectingPatchCondition<ScalarType>());
    if (single_sing_cond)
      PDeco.AddCondition(new Geo::SingleSingularityCondition<ScalarType>());
    if (match_sing_cond)
      PDeco.AddCondition(new Geo::MathchSingularityCondition<ScalarType>());

    if ((MinSides > 0) || (MaxSides > 0)) {
      PDeco.AddCondition(new Geo::NumSidesCondition<ScalarType>());
    }
  } else {
    ScalarType MaxDistance = MeshBox.Diag() * maxErrRatio;
    ScalarType MaxDistortion = 0.1;
    TCond.single_sing_cond = single_sing_cond;
    TCond.match_sing_cond = match_sing_cond;
    TCond.MinSides = MinSides;
    TCond.MaxSides = MaxSides;
    TCond.Init(MaxDistance, MaxDistortion);
    PDeco.AddCondition(&TCond);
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

// void UpdatePathFromDecomposer() {

//   std::vector<Geo::Point3<ScalarType>> VertPosTest;
//   std::vector<std::vector<int>> FacesTest;
//   PatchM.ComposeMeshFromPatches(VertPosTest, FacesTest);
//   EigenInterface<ScalarType>::GetTriMeshData(VertPosTest, FacesTest, _subF,
//                                              _subV);
//   // todo! Here we need the file with the submeshes for each patch !
//   //  MinAlign.updateSeams(BoundaryVerts, Boundary, _subV, _subF);
// }

void BatchDecompose() {

  std::cout << "*** INIT GRAPHS *** " << std::endl;
  InitGraph();

  InitPatches();

  bool remove_batch = true;
  PDeco.add_only_where_needed = true;
  PDeco.stop_when_solved = true;
  PDeco.dynamic_smooth = true;
  PDeco.dynamics_smooth_steps = 10;
  PDeco.BatchDecompose(remove_batch);

  PatchM.WriteStats();
  PDeco.WriteStats();

  PatchM.GetAllSideGlobalEdges(Boundary);
  PatchM.GetAllCorners(BoundaryVerts);

  // UpdatePathFromDecomposer();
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
//   std::endl; bool Saved = WriteFeatures(PathFeatures, Features); if
//   (!Saved)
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
  // if (processForTracing)
  //   RefineForTracing();

  SParam.FixedCross.clear();
  InitFieldByCurvature();
  SmoothGlobal();

  // if (processForTracing) {
  //   RefineForTracingConnectivity();
  // }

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
    InitGroundMesh();
    InitSymmetryPlane();
    UpdateFaceColor();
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
  // trackball.MouseMove((int)xpos, (int)ypos);
  if (!ShowUV)
    trackball.MouseMove((int)xpos, (int)ypos);
  else
    trackballUV.MouseMove((int)xpos, (int)ypos);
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

  if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS) {
    if (!ShowUV)
      trackball.MouseDown((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);
    else {
      trackballUV.ButtonDown(UI::OrbitBall::KEY_CTRL);
      trackballUV.MouseDown((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);
    }
  }
  if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE) {
    if (!ShowUV)
      trackball.MouseUp((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);
    else {
      trackballUV.ButtonUp(UI::OrbitBall::KEY_CTRL);
      trackballUV.MouseUp((int)xpos, (int)ypos, UI::OrbitBall::BUTTON_LEFT);
    }
  }
}

void scroll_callback(GLFWwindow *window, double xoffset, double yoffset) {
  if (!ShowUV)
    trackball.MouseWheel(yoffset);
  else
    trackballUV.MouseWheel(yoffset);
}

void key_callback(GLFWwindow *window, int key, int scancode, int action,
                  int mods) {

  if (key == GLFW_KEY_LEFT_CONTROL && action == GLFW_PRESS)
    trackball.ButtonDown(UI::OrbitBall::KEY_CTRL);
  if (key == GLFW_KEY_LEFT_CONTROL && action == GLFW_RELEASE)
    trackball.ButtonUp(UI::OrbitBall::KEY_CTRL);
}

// void UpdateFeatureCorners() {
//   Geo::FeatureCorners(VertPos, Connectivity, initial_feature_angle,
//   Features,
//                       Corners);
// }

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

  ImGui::Checkbox("Show Ground", &drawground);

  ImGui::Checkbox("Show UV", &ShowUV);
  if (!HasUVMapping)
    ShowUV = false;

  ImGui::Checkbox("Draw Symm Plane", &ShowSymmPlane);

  if (ImGui::CollapsingHeader("MESH")) {
    ImGui::Checkbox("Draw Original", &showMesh);
    ImGui::Checkbox("Draw Solved", &showSolved);

    ImGui::Checkbox("Draw Boundaries", &showBoundaries);
    static const char *itemsDrawMode[] = {"Smooth", "Flat", "Smooth Wire",
                                          "Flat Wire"};

    ImGui::Combo("Mesh Mode", &DrawMeshMode, itemsDrawMode,
                 IM_ARRAYSIZE(itemsDrawMode));

    static const char *ItemsColorMode[] = {"Constant", "Error", "Distortion"};
    ImGui::Combo("Color Mode", &DrawColorMode, ItemsColorMode,
                 IM_ARRAYSIZE(ItemsColorMode));

    if (!has_patch)
      DrawColorMode = 0;

    if ((!HasUVMapping) && (DrawColorMode == 2))
      DrawColorMode = 0;

    if (DrawColorMode != OldDrawColorMode)
      UpdateFaceColor();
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

// void UpdateSubMeshFromBoundaries() {
//   VertPosSplit = VertPos;
//   ConnectivitySplit = Connectivity;
//   // split from the boundaries
//   SplitMeshFromEdges(VertPosSplit, ConnectivitySplit, Boundary);
//   RemoveUnfererencedVert(VertPosSplit, ConnectivitySplit);
//   // then update the Eigen meshes
//   EigenInterface<ScalarType>::GetTriMeshData(VertPosSplit,
//   ConnectivitySplit,
//                                              _subF, _subV);
// }

void GetFixedVert(std::vector<int> &FixedV) {
  FixedV.clear();
  if (fixMode == 1) {
    std::vector<int> BorderV;
    Geo::getBorderVert(Connectivity, BorderV);
    std::sort(BorderV.begin(), BorderV.end());
    std::sort(BoundaryVerts.begin(), BoundaryVerts.end());

    std::set_intersection(BorderV.begin(), BorderV.end(), BoundaryVerts.begin(),
                          BoundaryVerts.end(), std::back_inserter(FixedV));
  }
}
bool MakeDevelopableOnlyMap() {
  bool HasP =
      (MembraneSolver<ScalarType>::SolveDevelopableOnlyMap(DParam, MOut));
  Geo::OutlinePacker<ScalarType> OPack;
  OPack.Pack(MOut.AssembledPatches_SplitUV, MOut.AssembledPatches_Connectivity,
             TriMeshBoxUV.Diag() / 100);

  Geo::getFFAdjacency(MOut.AssembledPatches_Connectivity, NextFSplit,
                      NextESplit);

  HasUVMapping = HasP;
  TriMeshBoxUV.Init(MOut.AssembledPatches_SplitUV);
  return true;
}

// bool MakeDevelopable() {

//   if (MOut.subV.rows() == 0) {
//     std::cout << "No data for simulation submesh! Will crash, sorry..."
//               << std::endl;
//     return false;
//   }

//   PBD testPBD(MOut.V, MOut.F, MOut.boundarySet, MOut.anchorVert, MOut.subV,
//               MOut.subF, MOut.nonTensileV, MOut.nonTensileF);

//   // testPBD.Solve(50, 5);
//   vector<MatrixXd> patches2DV, patches3DV;
//   vector<MatrixXi> patches2DF, patches3DF;
//   MatrixXd updatedVin3D;
//   MatrixXd distortionPerFace; // dimension: #faces x 1, max stress per face

//   // //        testPBD.get2DPatches(patchesV, patchesF);
//   bool passedCondition = testPBD.Solve(
//       DParam.devel_num_ite, DParam.devel_sub_step, updatedVin3D,
//       distortionPerFace, patches2DV, patches2DF, patches3DV, patches3DF,
//       DParam.devel_maxAllowed_AverageStretch,
//       DParam.devel_maxAllowed_Stretch,
//       DParam.devel_maxAllowed_DistanceFromPosition);

//   MOut.FaceDistortion = std::vector<ScalarType>(distortionPerFace.data(),
//                                                 distortionPerFace.data() +
//                                                     distortionPerFace.rows());

//   MOut.devRestLengths = testPBD.getRestLengths();
//   // then update the 3D
//   std::vector<std::vector<int>> SolvedFaces;
//   EigenInterface<ScalarType>::GetTriMeshData(MOut.F, updatedVin3D,
//                                              MOut.SolvedPos, SolvedFaces);

//   assert(patches2DV.size() == patches2DF.size());
//   assert(patches3DV.size() == patches2DF.size());

//   // VertPosSplitUV.clear();
//   // ConnectivitySplit.clear();
//   MOut.PatchesUV.clear();
//   MOut.Patches3D.clear();
//   MOut.PatchesConnectivity.clear();

//   MOut.AssembledPatches_SplitUV.clear();
//   MOut.AssembledPatches_Split3D.clear();
//   MOut.AssembledPatches_Connectivity.clear();
//   // std::vector<Geo::Point2<ScalarType>> AssembledPatches_Connectivity;

//   int NumPatches = patches2DV.size();
//   MOut.PatchesUV.resize(patches2DV.size());
//   MOut.Patches3D.resize(patches2DV.size());
//   MOut.PatchesConnectivity.resize(patches2DV.size());

//   for (size_t i = 0; i < patches2DV.size(); i++) {
//     EigenInterface<ScalarType>::GetTriMeshData(patches2DF[i], patches2DV[i],
//                                                MOut.PatchesUV[i],
//                                                MOut.PatchesConnectivity[i]);

//     AppendMesh<ScalarType>(MOut.AssembledPatches_SplitUV,
//                            MOut.AssembledPatches_Connectivity,
//                            MOut.PatchesUV[i], MOut.PatchesConnectivity[i]);

//     EigenInterface<ScalarType>::GetTriMeshData(patches3DF[i], patches3DV[i],
//                                                MOut.Patches3D[i],
//                                                MOut.PatchesConnectivity[i]);

//     MOut.AssembledPatches_Split3D.insert(MOut.AssembledPatches_Split3D.end(),
//                                          MOut.Patches3D[i].begin(),
//                                          MOut.Patches3D[i].end());
//   }

//   TriMeshBoxUV.Init(MOut.AssembledPatches_SplitUV);

//   Geo::OutlinePacker<ScalarType> OPack;
//   OPack.Pack(MOut.AssembledPatches_SplitUV,
//   MOut.AssembledPatches_Connectivity,
//              TriMeshBoxUV.Diag() / 100);

//   Geo::getFFAdjacency(MOut.AssembledPatches_Connectivity, NextFSplit,
//                       NextESplit);
//   // WriteOBJ("meshUV.obj",VertPosSplitUV,ConnectivitySplit);
//   //  //          Geo::convertEigenToGeo(;
//   //  cout << "Did we satisfy the conditions? " << passedCondition << endl;
//   HasUVMapping = true;
//   return true;
// }

void SetToolBar() {
  ImGui::Begin("Tenso Structures", NULL, ImGuiWindowFlags_AlwaysAutoResize);

  ImGui::Text("MaxErr: %.3f", MaxH); // shows: "Value: 3.142"
  ImGui::SameLine();
  ImGui::Text(" AvgErr: %.3f", AvgH);
  ImGui::InputDouble("Seam L", &TargetL);
  if (ImGui::Button("VSA Decomp"))
    VSACluster();

  if (ImGui::Button("Voronoi Decomp"))
    VoronoiCluster();

  ImGui::Separator();

  bool OldUseSymmetry = UseSymmetry;
  ImGui::Checkbox("Use Symmetry", &UseSymmetry);
  ImGui::Checkbox("Save Steps", &TCond.save_steps);
  TCond.mirror=UseSymmetry;
  
  ImGui::SliderFloat("Field Smoothness", &GlobalSmoothVal, 50, 500, "%1.f",
                     ImGuiSliderFlags_AlwaysClamp);
  SParam.GlobalSmoothVal = GlobalSmoothVal;

  ImGui::Checkbox("Single Patch Singularities", &single_sing_cond);

  ImGui::InputDouble("Max Tenso Error", &maxErrRatio);
  maxErrRatio = std::max(maxErrRatio, 0.01);
  maxErrRatio = std::min(maxErrRatio, 1.0);

  ImGui::Checkbox("Final Step Q Cnstr", &second_step_quadr_constr);
  ImGui::Checkbox("Make Develop In Deco", &TCond.make_developable);

  if (ImGui::Button("Batch Process")) {
    VertPos = VertPos0;
    Connectivity=Connectivity0;
    MOut.SolvedPos=VertPos;
    ComputeNormals(VertPos, Connectivity, FaceNormals, VertNormals);
    Geo::getFFAdjacency(Connectivity, NextF, NextE);
    // SPLIT IF NEEDED
    if (UseSymmetry)
      SplitMeshPlane();
    // FIND THE FIELD
    BatchProcessCurv();
    PatchM.SetSingularities(SingIndex, SingValue);

    // BATCH DECOMPOSE
    BatchDecompose();

    showSolved = true;
    has_tenso = true;
    showCross = false;
    showSing = false;
    // ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
    //                VertNormalsSolved);

    PatchM.GetAllSideGlobalEdges(Boundary);
    PatchM.GetAllCorners(BoundaryVerts);
    // InitAnchMesh();
    //  //THEN REASSEMBLE
    if (UseSymmetry)
      ReassembleMesh();

    // FINAL OPTIMIZATION
    bool OldQconstr = MParam.useQuadConstr;
    if (second_step_quadr_constr)
      MParam.useQuadConstr = true;

    bool fixVert = false;
    MembraneSolver<ScalarType>::SolveTenso(
        VertPos, Connectivity, Boundary, BoundaryVerts, MParam, MOut, fixVert);

    MParam.useQuadConstr = OldQconstr;
    // THEN FIND THE DEVELOPABLE
    MakeDevelopable();

    // FINAL UPDATE AND SHOW
    ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                   VertNormalsSolved);

    showSolved = true;
    has_tenso = true;
    showCross = false;
    showSing = false;

    //       PatchM.GetAllSideGlobalEdges(Boundary);
    //       PatchM.GetAllCorners(BoundaryVerts);
    InitAnchMesh();

    UpdateFaceColor();

    UpdateSeamLenght();

    UpdateHousdorff();
  }

  if ((UseSymmetry) && (!OldUseSymmetry))
    ShowSymmPlane = true;
  if (!UseSymmetry)
    ShowSymmPlane = false;

  if (ImGui::CollapsingHeader("Symmetry")) {

    if (ImGui::Button("Split Symm")) {
      SplitMeshPlane();
    }
    if (ImGui::Button("Reasemble")) {
      ReassembleMesh();
    }
  }

  if (ImGui::CollapsingHeader("Field")) {

    // ImGui::Checkbox("Process mesh for Tracing", &processForTracing);

    ImGui::SliderFloat("Smoothness", &GlobalSmoothVal, 50, 500, "%1.f",
                       ImGuiSliderFlags_AlwaysClamp);
    SParam.GlobalSmoothVal = GlobalSmoothVal;

    ImGui::Checkbox("Align Border", &SParam.align_borders);

    if (ImGui::Button("FIND FIELD")) {
      BatchProcessCurv();
      PatchM.SetSingularities(SingIndex, SingValue);
    }

    // if (!has_load_features) {
    //   int valueA0 = floor(
    //       0.5 + initial_feature_angle); // Variable to store slider value
    //   ImGui::SetNextItemWidth(100.0f);
    //   ImGui::SliderInt("Inital features", &valueA0, 0, 180);
    //   initial_feature_angle = valueA0;
    //   if (old_initial_feature_angle != initial_feature_angle) {
    //     UpdateFeatureCorners();
    //     old_initial_feature_angle = initial_feature_angle;
    //   }
    // }

    // if (ImGui::Button("Refine For Tracing")) {
    //   RefineForTracing();
    // }

    // if (has_cross_field)
    //   if (ImGui::Button("Refine for Connectivity")) {
    //     RefineForTracingConnectivity();
    //   }

    // ImGui::SliderInt("Ring", &Nring, 2, 5, "%d",
    //                  ImGuiSliderFlags_AlwaysClamp);
    // if (ImGui::Button("Init By Curvature")) {
    //   if (loadedMesh)
    //     InitFieldByCurvature();
    // }

    // if (ImGui::RadioButton("Line F", lineF)) {
    //   lineF = true;
    //   crossF = false;
    //   SParam.NDir = 2;
    // }
    // ImGui::SameLine();
    // if (ImGui::RadioButton("Cross F", crossF)) {
    //   lineF = false;
    //   crossF = true;
    //   SParam.NDir = 4;
    // }

    // // Create a slider for the float value
    // ImGui::SliderFloat("Top Fix", &TopIntevalFix, 0.0f, 0.3f);
    // SParam.TopIntevalFix = (ScalarType)TopIntevalFix;

    // ImGui::SliderFloat("Smoothness", &GlobalSmoothVal, 50, 500, "%1.f",
    //                    ImGuiSliderFlags_AlwaysClamp);
    // SParam.GlobalSmoothVal = GlobalSmoothVal;

    // if (has_cross_field && loadedMesh) {
    //   if (ImGui::Button("Smooth Field")) {
    //     if (loadedMesh)
    //       SmoothGlobal();
    //     PatchM.SetSingularities(SingIndex, SingValue);
    //   }
    // }
  }

  if (ImGui::CollapsingHeader("Decomposition")) {

    //if (has_cross_field) {
      ImGui::Checkbox("Single patch sing", &single_sing_cond);
      // ImGui::Checkbox("Match sing values", &match_sing_cond);
      ImGui::InputInt("Min Sides", &MinSides);
      ImGui::InputInt("Max Sides", &MaxSides);
      MinSides = std::max(MinSides, 2);
      MinSides = std::min(MinSides, 3);
      MaxSides = std::max(MaxSides, 5);
      ImGui::InputDouble("Max Error (wrt BB)", &maxErrRatio);
      maxErrRatio = std::max(maxErrRatio, 0.01);
      maxErrRatio = std::min(maxErrRatio, 1.0);
      ImGui::Checkbox("Tenso Condition", &tenso_condition);
      if (tenso_condition) {
        if (ImGui::CollapsingHeader("Parameters")) {
          if (ImGui::RadioButton("Fix None", fixMode == 0))
            fixMode = 0;
          if (ImGui::RadioButton("Fix Border Vertices", fixMode == 1))
            fixMode = 1;

          ImGui::SliderFloat("Solution GAP", &MParam.SolutionGap, 0, 0.5,
                             "%1.2f", ImGuiSliderFlags_AlwaysClamp);

          // ImGui::SliderInt("Time Limit", &TimeLimit, 100, 500, "%d",
          //                  ImGuiSliderFlags_AlwaysClamp);

          // static const char *itemsSSMode[] = {"Interval", "Logaritmic",
          // "Balanced"};

          // ImGui::Combo("SubSample Mode", &SubSampleM, itemsSSMode,
          //              IM_ARRAYSIZE(itemsSSMode));

          ImGui::InputInt("SubSample Ratio", &MParam.SubSampleRatio);

          MParam.SubSampleRatio = std::max(MParam.SubSampleRatio, -1);
          MParam.SubSampleRatio = std::min(MParam.SubSampleRatio, 4);

          ImGui::InputInt("Remesh faces", &MParam.TargeFaces);
          MParam.TargeFaces = std::min(MParam.TargeFaces, 1000);
          MParam.TargeFaces = std::max(MParam.TargeFaces, 100);
          ImGui::Checkbox("Do Remesh", &MParam.do_remesh);
          ImGui::Checkbox("Use Quad Constr", &MParam.useQuadConstr);
          // ImGui::Indent();
          //  if (ImGui::CollapsingHeader("Advanced Parameters")) {

          ImGui::SliderFloat("Smoothing val", &MParam.SmoothVal, 1, 25, "%f",
                             ImGuiSliderFlags_AlwaysClamp);
          //            int MinAnchor_,int MaxAnchor_ ,double DistW_,double
          //            UseAnchorW_
          ImGui::SliderInt("Min Anchor", &MParam.MinAnchor, 0, 10, "%d",
                           ImGuiSliderFlags_AlwaysClamp);
          ImGui::SliderInt("Max Anchor", &MParam.MaxAnchor, 20, 100, "%d",
                           ImGuiSliderFlags_AlwaysClamp);
          ImGui::SliderFloat("Use Anchor weight", &MParam.UseAnchorW, 0.1, 100,
                             "%f", ImGuiSliderFlags_AlwaysClamp);
          ImGui::SliderFloat("Distortion weight", &MParam.DistW, 0.1, 200, "%f",
                             ImGuiSliderFlags_AlwaysClamp);
          ImGui::SliderFloat("Max Distortion", &MParam.MaxDBoundary, 0.001, 0.1,
                             "%f", ImGuiSliderFlags_AlwaysClamp);
          // MinAlign.SmoothVal = val_s;
          //}
        }
      //}
      if (ImGui::Button("Decomose")) {
        BatchDecompose();
        if (!tenso_condition) {
          MOut.SolvedPos = VertPos;
        }

        assert(MOut.SolvedPos.size() == VertPos.size());

        if (tenso_condition) {
          showSolved = true;
          has_tenso = true;
          showCross = false;
          showSing = false;

          ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                         VertNormalsSolved);

          PatchM.GetAllSideGlobalEdges(Boundary);
          PatchM.GetAllCorners(BoundaryVerts);
          InitAnchMesh();
        }
      }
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

  if (has_patch) {
    if (ImGui::CollapsingHeader("TensoStructure")) {
      ImGui::Checkbox("Second iteration fix anchors at position",
                      &secondItFixAnchor);

      // ImGui::Unindent();
      if (ImGui::Button("Tenso Position")) {

        MembraneSolver<ScalarType>::SolveTenso(VertPos, Connectivity, Boundary,
                                               BoundaryVerts, MParam, MOut,
                                               secondItFixAnchor);
        // SolveTenso(MParam.do_remesh, MParam.useQuadConstr);
        showSolved = true;
        has_tenso = true;
        showCross = false;
        showSing = false;
        ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                       VertNormalsSolved);
        InitAnchMesh();
      }
    }
  }
  // // return updated mesh, one argument is the distortion colorized
  if (ImGui::CollapsingHeader("Developable")) {
    ImGui::InputInt("Ite Devel", &DParam.devel_num_ite);
    DParam.devel_num_ite = std::max(DParam.devel_num_ite, 0);
    ImGui::InputInt("Substep Devel", &DParam.devel_sub_step);
    DParam.devel_sub_step = std::max(DParam.devel_sub_step, 0);

    ImGui::InputDouble("Ave Stretch", &DParam.devel_maxAllowed_AverageStretch,
                       0.0, 0.0, "%.3f");
    ImGui::InputDouble("Max Stretch", &DParam.devel_maxAllowed_Stretch, 0.0,
                       0.0, "%.3f");
    ImGui::InputDouble("Max Distance",
                       &DParam.devel_maxAllowed_DistanceFromPosition, 0.0, 0.0,
                       "%.3f");

    if (has_tenso) {
      if (ImGui::Button("Make dev only map")) {
        MakeDevelopableOnlyMap();
        InitAnchMesh();
      }
      if (ImGui::Button("Make Developable")) {
        MakeDevelopable();
        InitAnchMesh();
      }
    }
  }

  ImGui::Separator();
  if (ImGui::CollapsingHeader("Create Ropes")) {
    ImGui::InputDouble("Max Poles", &MaxPoles, 0.0, 0.0, "%.3f");
    ImGui::InputDouble("Max connectionforce per Vert ", &maxConnections, 0.0,
                       0.0, "%.3f");
    ImGui::InputDouble("Connection Penalty", &connectionPenalty, 0.0, 0.0,
                       "%.3f");
    ImGui::InputDouble("Max Height", &maxHeight, 0.0, 0.0, "%.3f");
    ImGui::InputDouble("Max Force Per Rope", &maxForcePerRope, 0.0, 0.0,
                       "%.3f");

    if (ImGui::Button("start computation of ropes  ")) {
      if (has_tenso) {
        cout << "starting the computation to create ropes " << endl;
        // later take the developable solved mesh
        MatrixXd ropesV;
        MatrixXi ropesF;
        EigenInterface<ScalarType>::GetTriMeshData(MOut.SolvedPos, Connectivity,
                                                   ropesF, ropesV);

        std::vector<int> vertices_of_interest =
            MOut.FixedTenso; // = MinAlign.getAnchorVec();

        BoundaryNormalOptimization optimizer(
            ropesV, ropesF, vertices_of_interest, MOut.devRestLengths,
            static_cast<int>(MaxPoles), maxConnections, connectionPenalty,
            maxForcePerRope, maxHeight);
        // Solve the optimization problem
        if (optimizer.solve()) {
          cout << "solved the optimization problem" << endl;
          // // Print results
          std::vector<double> ropeTension;
          lampPostVert.clear();
          lampPostEdge.clear();
          ropeVert.clear();
          ropeEdge.clear();
          optimizer.printResults(lampPostVert, lampPostEdge, ropeVert, ropeEdge,
                                 ropeTension);
          // optimizer.printResults(lampPostVert, lampPostEdge, ropeVert,
          //                        ropeEdge);
          showRopes = true;
          showMesh = false;
          cout << "finished printing, now computing normals" << endl;
          EigenInterface<ScalarType>::GetTriMeshData(
              ropesF, ropesV, MOut.SolvedPos, Connectivity);

          ComputeNormals(MOut.SolvedPos, Connectivity, FaceNormalsSolved,
                         VertNormalsSolved);
          //                std::vector<std::vector<int>> &Faces
          //                SolvedPos
          //                showSolved = true;
          InitRopeMesh();
        } else {
          std::cerr << "Optimization failed." << std::endl;
        }
      } else {
        std::cout << "No tenso structure to create ropes from" << endl;
      }
    }
  }
  ImGui::Separator();
  if (ImGui::CollapsingHeader("Save")) {
    if (ImGui::Button("SAVE ALL")) {
      CreateOutputFolder();
      SaveTargetMesh();
      SavePatch();
      SaveField();
      SaveTensoStructure();
      SaveScenario();
      SaveSVG();
      SaveStats();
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

void GLDrawMeshUV() {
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

  trackballUV.GetView();
  trackballUV.Apply();

  GLDraw::glScale(3 / TriMeshBoxUV.Diag());
  GLDraw::glTranslate(-TriMeshBoxUV.Center());

  // bool Wire = ((DrawMode == 2) || (DrawMode == 3));
  // //    if (showInitialMeshing)
  // //    {
  // //
  // GLDraw::GLDrawBorders<ScalarType>(UVSolvedMesh,SolvedFaces,NextFSolved,(ScalarType)10);

  // //
  GLDraw::DrawUVMesh<ScalarType>(MOut.AssembledPatches_SplitUV,
                                 MOut.AssembledPatches_Connectivity, true, true,
                                 GLDraw::TRTriangle);

  GLDraw::GLDrawBorders<ScalarType>(MOut.AssembledPatches_SplitUV,
                                    MOut.AssembledPatches_Connectivity,
                                    NextFSplit, (ScalarType)10);
  // //
  // GLDraw::DrawUVMesh<ScalarType>(UVSolvedRefinedMesh,DevCond.DData.RefinedFaces,Wire,true,GLDraw::TRTriangle);
  // //    }

  // if (showDevelopableConstraints) {
  //   Geo::Point3<ScalarType> colorLine(0, 0, 0);
  //   ScalarType ThickL = 2;
  //   GLDraw::GLDrawEdges<ScalarType>(UVSolvedRefinedMesh,
  //                                   DevCond.DData.SolvedDevelopabilityEdges,
  //                                   ThickL, colorLine);
  // }
  // if (showRemeshedDevelopable) {
  //   // GLDraw::GLDrawBorders<ScalarType>(UVSolvedRefinedMesh,
  //   //                                   DevCond.DData.RefinedFaces,
  //   //                                   NextFRefinedSolved,
  //   (ScalarType)10);
  //   // GLDraw::GLDrawBorders<ScalarType>(UVSolvedRemeshedMesh,
  //   // RemeshedSolvedFaces, NextFRemeshSolved, (ScalarType)10);

  //   // Geo::Point3<ScalarType> solved_mesh_color(0.4, 0.9, 0.5);
  //   // GLDraw::glColor(solved_mesh_color);
  //   // GLDraw::DrawUVMesh<ScalarType>(UVSolvedRefinedMesh,
  //   //                                DevCond.DData.RefinedFaces, Wire,
  //   true,
  //   //                                GLDraw::TRTriangle);
  //   GLDraw::GLDrawBorders<ScalarType>(UVSolvedRemeshedMesh,
  //                                     RemeshedSolvedFaces,
  //                                     NextFRemeshSolved, (ScalarType)10);
  //   GLDraw::glColor(Geo::Point3<ScalarType>(0,0,1));
  //   GLDraw::DrawUVMesh<ScalarType>(UVSolvedRemeshedMesh,
  //   RemeshedSolvedFaces, Wire, true, GLDraw::TRTriangle);
  // }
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

  // DRAW THE GROUND
  if (drawground) {
    GLDraw::glColor(Geo::Point3<ScalarType>(0.88, 1.0, 1.0));
    GLDraw::DrawSurfaceMesh<ScalarType>(GroundPos, GroundFaces,
                                        FaceNormalsGround, VertNormalsGround,
                                        true, false, true, false);

    GLDraw::GLDrawBorders<ScalarType>(GroundPos, GroundFaces, NextFGround,
                                      (ScalarType)10);
  }
  GLDraw::glColor(Geo::Point3<ScalarType>(1, 0.9, 0.55));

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
    //        if(showRopes)cout<<"showing ropes but first solved "<<endl;
    GLDraw::glColor(solved_mesh_color);
    // glColor4f(solved_mesh_color.x * solved_mesh_color.w,
    //           solved_mesh_color.y * solved_mesh_color.w,
    //           solved_mesh_color.z * solved_mesh_color.w,
    //           solved_mesh_color.w);
    GLDraw::DrawSurfaceMesh<ScalarType>(MOut.SolvedPos, Connectivity,
                                        FaceNormalsSolved, VertNormalsSolved,
                                        DrawSurface, wire, smoothshade, false,
                                        GLDraw::TRTriangle, &FaceColSolved);

    // GLDraw::GLDrawEdges<ScalarType>(SolvedPos, Features, sizeBordDef,
    //                                 Geo::Point3<ScalarType>(0, 0, 1));

    // GLDraw::DrawVertices(MOut.SolvedPos, MOut.FixedTenso,
    //                      Geo::Point3<ScalarType>(1, 0, 0), sizeFiexedVDef);

    GLDraw::glColor(Geo::Point3<ScalarType>(0.94, 0.5, 0.5));
    GLDraw::DrawSurfaceMesh<ScalarType>(AnchorPos, AnchorFaces,
                                        FaceNormalsAnchor, VertNormalsAnchor,
                                        true, false, true, false);

    GLDraw::GLDrawEdges<ScalarType>(MOut.SolvedPos, Boundary, sizeBordDef,
                                    Geo::Point3<ScalarType>(0, 1, 0));

    GLDraw::GLDrawBorders<ScalarType>(MOut.SolvedPos, Connectivity, NextF, 20);
  }

  // // DRAW THE MESH
  // if (!showSolved)
  //   GLDraw::glColor(mesh_color);
  // else
  //   GLDraw::glColorAlpha<ScalarType>(mesh_color, 0.5f);

  if (showMesh) {
    GLDraw::DrawSurfaceMesh<ScalarType>(
        VertPos, Connectivity, FaceNormals, VertNormals, DrawSurface, wire,
        smoothshade, showSolved, GLDraw::TRTriangle, &FaceColSolved);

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

  if (showRopes) {
    // DRAW THE ROPES
    GLDraw::glColor(Geo::Point3<ScalarType>(0.94, 0.9, 0.54));
    GLDraw::DrawSurfaceMesh<ScalarType>(RopedPos, RopeFaces, FaceNormalsRope,
                                        VertNormalsRope, true, false, true,
                                        false);
    // DRAW THE LAMP
    GLDraw::glColor(Geo::Point3<ScalarType>(0.5, 1.0, 0.83));
    GLDraw::DrawSurfaceMesh<ScalarType>(LampPos, LampFaces, FaceNormalsLamp,
                                        VertNormalsLamp, true, false, true,
                                        false);
    // GLDraw::GLDrawEdges<ScalarType>(ropeVert, ropeEdge, sizeBoundariesInput
    // / 4,
    //                                 Geo::Point3<ScalarType>(0, 0, 1));
    // GLDraw::GLDrawEdges<ScalarType>(lampPostVert, lampPostEdge,
    //                                 sizeBoundariesInput,
    //                                 Geo::Point3<ScalarType>(0, 0, 1));
    // GLDraw::DrawSurfaceMesh<ScalarType>(MOut.SolvedPos, Connectivity,
    //                                     FaceNormalsSolved,
    //                                     VertNormalsSolved, DrawSurface,
    //                                     wire, smoothshade, false);
  }

  if (ShowSymmPlane)
    GLDraw::glDrawPlane<ScalarType>(SymmetryPlane, MeshBox.Diag() / 2);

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
      }
      PathField = std::string(argv[i]);
      has_cross_field = LoadField(PathField);

      if (!has_cross_field)
        exit(0);
      continue;
    }

    if (GetFileExtension(std::string(argv[i])) == std::string("patch")) {
      PathField = std::string(argv[i]);
      has_patch = LoadPatch(PathField);
      if (!has_patch) {
        std::cout << "ERROR LOADING PATCHES" << std::endl;
        exit(0);
      }
      continue;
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

  InitGLFW_Window();

  InitIMGui();

  trackball.center = Geo::Point3<float>(0, 0, 0);
  trackball.radius = 1;

  trackballUV.center = Geo::Point3<float>(0, 0, 0);
  trackballUV.radius = 1;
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

    if (!ShowUV)
      GLDrawMesh();
    else
      GLDrawMeshUV();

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