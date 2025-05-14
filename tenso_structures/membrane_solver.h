#ifndef MEMBRANE_SOLVER
#define MEMBRANE_SOLVER

#include "PBD.h"
#include "minimal_surface_curvatureAligned.h"
#include "remesh_patch.h"
#include <cstddef>
#include <iostream>
#include <vector>

template <class ScalarType> struct MembraneSolver {

public:
  struct MembraneParam {
    int TargeFaces;
    bool do_remesh;
    bool useQuadConstr;
    float SolutionGap;
    int TimeLimit;
    int SubSampleM;
    int SubSampleRatio;
    float SmoothVal;
    float MaxDBoundary;
    int MinAnchor;
    int MaxAnchor;
    float DistW;
    float UseAnchorW;
    typename MinimalSurfaceSolverCurvAligned<ScalarType>::SubSampleMode SMode;
    bool FixBorderCorners;

    MembraneParam() {
      TargeFaces = 300;
      do_remesh = true;
      useQuadConstr = false;
      SolutionGap = 0.1;
      TimeLimit = 100;
      SubSampleM = 1;
      SubSampleRatio = 1;
      SmoothVal = 5;
      MaxDBoundary = 0.04;
      MinAnchor = 5;
      MaxAnchor = 30;
      DistW = 100;
      UseAnchorW = 10;
      SMode = MinimalSurfaceSolverCurvAligned<ScalarType>::SS_Logaritmic;
      FixBorderCorners = true;
    }
  };

  struct DevelParam {

    int devel_num_ite;
    int devel_sub_step;
    double devel_maxAllowed_AverageStretch;
    double devel_maxAllowed_Stretch;
    double devel_maxAllowed_DistanceFromPosition;

    DevelParam() {
      devel_num_ite = 100;
      devel_sub_step = 50;
      devel_maxAllowed_AverageStretch = 0.04;
      devel_maxAllowed_Stretch = 0.30;
      devel_maxAllowed_DistanceFromPosition = 5.0;
    }
  };

  struct MembraneOutput {
    std::vector<Geo::Point3<ScalarType>> SolvedPos;
    std::vector<int> FixedTenso;
    std::set<int> boundarySet, anchorVert;
    MatrixXd V;
    MatrixXi F;
    MatrixXd nonTensileV;
    MatrixXi nonTensileF;
    Eigen::MatrixXd subV;
    Eigen::MatrixXi subF;

    std::vector<Geo::Point2<ScalarType>> AssembledPatches_SplitUV;
    std::vector<Geo::Point3<ScalarType>> AssembledPatches_Split3D;
    std::vector<std::vector<int>> AssembledPatches_Connectivity;
    std::vector<ScalarType> FaceDistortion;
    MatrixXd devRestLengths;

    std::vector<std::vector<Geo::Point2<ScalarType>>> PatchesUV;
    std::vector<std::vector<Geo::Point3<ScalarType>>> Patches3D;
    std::vector<std::vector<std::vector<int>>> PatchesConnectivity;
  };

private:
    static PBD* testPBD;


    static void
  UpdateSolveSetup(MinimalSurfaceSolverCurvAligned<ScalarType> &MinAlign,
                   const MembraneParam &MParam) {
    MinAlign.MinSolutionGap = MParam.SolutionGap;
    MinAlign.TimeLimit = MParam.TimeLimit;
    MinAlign.SMode = MParam.SMode;
    MinAlign.SmoothVal = MParam.SmoothVal;
    MinAlign.SubSamplRatio = MParam.SubSampleRatio;
  }

  static void
  GetSubMeshFromBoundaries(const std::vector<Geo::Point3<ScalarType>> &VertPos,
                           const std::vector<std::vector<int>> &Connectivity,
                           const std::vector<std::pair<int, int>> &Boundary,
                           Eigen::MatrixXd &subV, Eigen::MatrixXi &subF) {
    std::vector<Geo::Point3<ScalarType>> VertPosSplit = VertPos;
    std::vector<std::vector<int>> ConnectivitySplit = Connectivity;

    // split from the boundaries
    SplitMeshFromEdges(VertPosSplit, ConnectivitySplit, Boundary);
    RemoveUnfererencedVert(VertPosSplit, ConnectivitySplit);

    // then update the Eigen meshes
    EigenInterface<ScalarType>::GetTriMeshData(VertPosSplit, ConnectivitySplit,
                                               subF, subV);
  }

  static void GetFixedVert(const std::vector<std::vector<int>> &Connectivity,
                           const MembraneParam &MParam,
                           const std::vector<int> &BoundaryVerts,
                           std::vector<int> &FixedV) {
    FixedV.clear();
    if (MParam.FixBorderCorners) {
      std::vector<int> BorderV;
      Geo::getBorderVert(Connectivity, BorderV);
      std::sort(BorderV.begin(), BorderV.end());
      std::vector<int> BoundaryVertsSort = BoundaryVerts;
      std::sort(BoundaryVertsSort.begin(), BoundaryVertsSort.end());

      std::set_intersection(BorderV.begin(), BorderV.end(),
                            BoundaryVertsSort.begin(), BoundaryVertsSort.end(),
                            std::back_inserter(FixedV));
    }
  }

public:
  static void SolveTenso(std::vector<Geo::Point3<ScalarType>> &VertPos,
                         std::vector<std::vector<int>> &Connectivity,
                         std::vector<std::pair<int, int>> &Boundary,
                         std::vector<int> &BoundaryVerts,
                         const MembraneParam &MParam, MembraneOutput &MOut,
                         bool &secondItFixAnchor) {

    MinimalSurfaceSolverCurvAligned<ScalarType> MinAlign(VertPos, Connectivity);
    UpdateSolveSetup(MinAlign, MParam);

    // SAVE OLD DATA
    std::vector<Geo::Point3<ScalarType>> OldVertPos = VertPos;
    std::vector<std::vector<int>> OldConnectivity = Connectivity;
    std::vector<std::pair<int, int>> BoundaryOld = Boundary;
    std::vector<int> BoundaryVertsOld = BoundaryVerts;

    // DO REMESH IF NEEDED
    if (MParam.do_remesh) {
      // DoRemesh();
      RemeshPatch<ScalarType>::RemeshWithPatchDeco(
          VertPos, Connectivity, Boundary, BoundaryVerts, MParam.TargeFaces);
    }
    // split into submeshes
    GetSubMeshFromBoundaries(VertPos, Connectivity, Boundary, MOut.subV,
                             MOut.subF);

    // update the seams
    MinAlign.updateSeams(BoundaryVerts, Boundary, MOut.subV, MOut.subF);

    // set fixed point
    std::vector<int> FixedV;
    GetFixedVert(Connectivity, MParam, BoundaryVerts, FixedV);
    MinAlign.setFixedPoints(FixedV);

    // THEN TO GET THE FIXED ONE
    std::vector<std::vector<int>> SolvedFacesTemp;
    MinAlign.Solve(MOut.FixedTenso, MOut.SolvedPos, SolvedFacesTemp,
                   MParam.MinAnchor, MParam.MaxAnchor,
                   static_cast<double>(MParam.DistW),
                   static_cast<double>(MParam.UseAnchorW));

    // RESTORE HI RES
    if (MParam.do_remesh) {
      std::vector<int> FixedHigh;

      RemeshPatch<ScalarType>::FindFixedCorrespondence(
          VertPos, BoundaryVerts, Boundary, MOut.FixedTenso, OldVertPos,
          BoundaryVertsOld, BoundaryOld, FixedHigh);

      MOut.FixedTenso = FixedHigh;
      VertPos = OldVertPos;
      Connectivity = OldConnectivity;
      Boundary = BoundaryOld;
      BoundaryVerts = BoundaryVertsOld;

      MOut.SolvedPos = VertPos;
      SolvedFacesTemp = Connectivity; // NO need for this
    }

    // THEN PERFORM THE FINAL OPTIMIZATION
    MinimalSurfaceSolverCurvAligned<ScalarType> MinAlign_2(VertPos,
                                                           Connectivity);
    UpdateSolveSetup(MinAlign_2, MParam);
    MinAlign_2.userFixAnchorPoints = secondItFixAnchor;

    // UpdateSubMeshFromBoundaries();

    // update the submeshes
    GetSubMeshFromBoundaries(VertPos, Connectivity, Boundary, MOut.subV,
                             MOut.subF);

    // update the seams
    MinAlign_2.updateSeams(BoundaryVerts, Boundary, MOut.subV, MOut.subF);

    // get again the fixed ones
    GetFixedVert(Connectivity, MParam, BoundaryVerts, FixedV);
    MinAlign_2.setFixedPoints(FixedV);

    // THEN SOLVE FOR POSITIONS ONLY
    MinAlign_2.SolvePositionsOnly(
        MOut.FixedTenso, MOut.SolvedPos, SolvedFacesTemp, MParam.MinAnchor,
        MParam.MaxAnchor, static_cast<double>(MParam.DistW),
        static_cast<double>(MParam.UseAnchorW),
        static_cast<double>(MParam.MaxDBoundary), MParam.useQuadConstr);

    // THEN GET THE DATA FOR THE NEXT STEP
    MinAlign_2.getDataForSimulation(MOut.V, MOut.F, MOut.boundarySet,
                                    MOut.anchorVert, MOut.subV, MOut.subF,
                                    MOut.nonTensileV, MOut.nonTensileF);
  }
  static bool SolveDevelopableOnlyMap(DevelParam &DParam, MembraneOutput &MOut){

      if (MOut.subV.rows() == 0) {
          std::cout << "No data for simulation submesh! Will crash, sorry..."
                    << std::endl;
          return false;
      }

      PBD testPBD(MOut.V, MOut.F, MOut.boundarySet, MOut.anchorVert, MOut.subV,
                  MOut.subF, MOut.nonTensileV, MOut.nonTensileF);

      // testPBD.Solve(50, 5);
      vector<MatrixXd> patches2DV, patches3DV;
      vector<MatrixXi> patches2DF, patches3DF;
      MatrixXd updatedVin3D;
      MatrixXd distortionPerFace; // dimension: #faces x 1, max stress per face

      // //        testPBD.get2DPatches(patchesV, patchesF);
      bool passedCondition = testPBD.solveJustMaping(
              DParam.devel_num_ite, DParam.devel_sub_step, updatedVin3D,
              distortionPerFace, patches2DV, patches2DF, patches3DV, patches3DF,
              DParam.devel_maxAllowed_AverageStretch, DParam.devel_maxAllowed_Stretch,
              DParam.devel_maxAllowed_DistanceFromPosition);

      MOut.FaceDistortion = std::vector<ScalarType>(distortionPerFace.data(),
                                                    distortionPerFace.data() +
                                                    distortionPerFace.rows());

      MOut.devRestLengths = testPBD.getRestLengths();
      // then update the 3D
      std::vector<std::vector<int>> SolvedFaces;
      EigenInterface<ScalarType>::GetTriMeshData(MOut.F, updatedVin3D,
                                                 MOut.SolvedPos, SolvedFaces);

      assert(patches2DV.size() == patches2DF.size());
      assert(patches3DV.size() == patches2DF.size());

      // VertPosSplitUV.clear();
      // ConnectivitySplit.clear();
      MOut.PatchesUV.clear();
      MOut.Patches3D.clear();
      MOut.PatchesConnectivity.clear();

      MOut.AssembledPatches_SplitUV.clear();
      MOut.AssembledPatches_Split3D.clear();
      MOut.AssembledPatches_Connectivity.clear();
      // std::vector<Geo::Point2<ScalarType>> AssembledPatches_Connectivity;

      int NumPatches = patches2DV.size();
      MOut.PatchesUV.resize(patches2DV.size());
      MOut.Patches3D.resize(patches2DV.size());
      MOut.PatchesConnectivity.resize(patches2DV.size());

      for (size_t i = 0; i < patches2DV.size(); i++) {
          EigenInterface<ScalarType>::GetTriMeshData(patches2DF[i], patches2DV[i],
                                                     MOut.PatchesUV[i],
                                                     MOut.PatchesConnectivity[i]);

          AppendMesh<ScalarType>(MOut.AssembledPatches_SplitUV,
                                 MOut.AssembledPatches_Connectivity,
                                 MOut.PatchesUV[i], MOut.PatchesConnectivity[i]);

          EigenInterface<ScalarType>::GetTriMeshData(patches3DF[i], patches3DV[i],
                                                     MOut.Patches3D[i],
                                                     MOut.PatchesConnectivity[i]);

          MOut.AssembledPatches_Split3D.insert(MOut.AssembledPatches_Split3D.end(),
                                               MOut.Patches3D[i].begin(),
                                               MOut.Patches3D[i].end());
      }
      return true;
  }
  static bool SolveDevelopable(DevelParam &DParam, MembraneOutput &MOut) {

    if (MOut.subV.rows() == 0) {
      std::cout << "No data for simulation submesh! Will crash, sorry..."
                << std::endl;
      return false;
    }

    // testPBD.Solve(50, 5);
    vector<MatrixXd> patches2DV, patches3DV;
    vector<MatrixXi> patches2DF, patches3DF;
    MatrixXd updatedVin3D;
    MatrixXd distortionPerFace; // dimension: #faces x 1, max stress per face

//      if( !SolveDevelopableOnlyMapB){
      PBD testPBD(MOut.V, MOut.F, MOut.boundarySet, MOut.anchorVert, MOut.subV,
                      MOut.subF, MOut.nonTensileV, MOut.nonTensileF);

//      }
      bool passedCondition = testPBD.Solve(
              DParam.devel_num_ite, DParam.devel_sub_step, updatedVin3D,
              distortionPerFace, patches2DV, patches2DF, patches3DV, patches3DF,
              DParam.devel_maxAllowed_AverageStretch, DParam.devel_maxAllowed_Stretch,
              DParam.devel_maxAllowed_DistanceFromPosition);

      // //        testPBD.get2DPatches(patchesV, patchesF);


    MOut.FaceDistortion = std::vector<ScalarType>(distortionPerFace.data(),
                                                  distortionPerFace.data() +
                                                      distortionPerFace.rows());

    MOut.devRestLengths = testPBD.getRestLengths();
    // then update the 3D
    std::vector<std::vector<int>> SolvedFaces;
    EigenInterface<ScalarType>::GetTriMeshData(MOut.F, updatedVin3D,
                                               MOut.SolvedPos, SolvedFaces);

    assert(patches2DV.size() == patches2DF.size());
    assert(patches3DV.size() == patches2DF.size());

    // VertPosSplitUV.clear();
    // ConnectivitySplit.clear();
    MOut.PatchesUV.clear();
    MOut.Patches3D.clear();
    MOut.PatchesConnectivity.clear();

    MOut.AssembledPatches_SplitUV.clear();
    MOut.AssembledPatches_Split3D.clear();
    MOut.AssembledPatches_Connectivity.clear();
    // std::vector<Geo::Point2<ScalarType>> AssembledPatches_Connectivity;

    int NumPatches = patches2DV.size();
    MOut.PatchesUV.resize(patches2DV.size());
    MOut.Patches3D.resize(patches2DV.size());
    MOut.PatchesConnectivity.resize(patches2DV.size());

    for (size_t i = 0; i < patches2DV.size(); i++) {
      EigenInterface<ScalarType>::GetTriMeshData(patches2DF[i], patches2DV[i],
                                                 MOut.PatchesUV[i],
                                                 MOut.PatchesConnectivity[i]);

      AppendMesh<ScalarType>(MOut.AssembledPatches_SplitUV,
                             MOut.AssembledPatches_Connectivity,
                             MOut.PatchesUV[i], MOut.PatchesConnectivity[i]);

      EigenInterface<ScalarType>::GetTriMeshData(patches3DF[i], patches3DV[i],
                                                 MOut.Patches3D[i],
                                                 MOut.PatchesConnectivity[i]);

      MOut.AssembledPatches_Split3D.insert(MOut.AssembledPatches_Split3D.end(),
                                           MOut.Patches3D[i].begin(),
                                           MOut.Patches3D[i].end());
    }
    return true;
  }
};

#endif