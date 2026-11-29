#ifndef MEMBRANE_SOLVER
#define MEMBRANE_SOLVER

#include "PBD.h"
#include "minimal_surface_curvatureAligned.h"
#include "remesh_patch.h"
#include <tangent_space_smooth.h>
#include <map>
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
    // NEW: Gurobi threads (0: all the cores)
    int Threads;
    // NEW: tangential relaxation of the triangles of the solved membrane
    // (the minimal surface makes slivers, bad for the developable step): the
    // shape does not change, the vertices slide on the surface, the seams and
    // the border slide along themselves, anchors and corners fixed
    bool RelaxTriangles;
    int RelaxSteps;

    MembraneParam() {
      Threads = 0;
      RelaxTriangles = true;
      RelaxSteps = 10;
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
    // NEW: false if Gurobi found no solution (SolvedPos is then the target)
    bool Solved = false;
    // NEW (warm start): positions of the last anchors, the start of the next
    // anchor step
    std::vector<Geo::Point3<ScalarType>> WarmAnchorPos;
    // NEW: triangle quality of the membrane before / after the relaxation
    // (radii ratio, 1 = equilateral; slivers: quality < 0.1)
    ScalarType RelaxWorstBefore = -1, RelaxWorstAfter = -1;
    int RelaxSliversBefore = -1, RelaxSliversAfter = -1;
  };

private:
    static PBD* testPBD;


    static void
  UpdateSolveSetup(MinimalSurfaceSolverCurvAligned<ScalarType> &MinAlign,
                   const MembraneParam &MParam) {
    MinAlign.MinSolutionGap = MParam.SolutionGap;
    MinAlign.TimeLimit = MParam.TimeLimit;
    MinAlign.Threads = MParam.Threads;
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

  // tangential relaxation of the solved membrane (see RelaxTriangles), with
  // the smoothing of the library: every vertex is smoothed in its tangent
  // space and reprojected on the membrane, the seams (Boundary) are feature
  // lines smoothed along themselves and reprojected on them, the mesh border
  // slides along the border; fixed: the anchors, the corners and the
  // vertices where the seams branch or end
  // quality of the triangles (radii ratio): worst and number below 0.1
  static void MembraneQuality(const std::vector<Geo::Point3<ScalarType>> &Pos,
                              const std::vector<std::vector<int>> &Faces,
                              ScalarType &Worst, int &NumSlivers) {
    Worst = 1;
    NumSlivers = 0;
    for (size_t i = 0; i < Faces.size(); i++) {
      ScalarType Q = Geo::TriMeshQuality(Pos, Faces, (int)i);
      Worst = std::min(Worst, Q);
      if (Q < 0.1)
        NumSlivers++;
    }
  }

  static void RelaxMembraneTriangles(
      std::vector<Geo::Point3<ScalarType>> &SolvedPos,
      const std::vector<std::vector<int>> &Connectivity,
      const std::vector<std::pair<int, int>> &Boundary,
      const std::vector<int> &BoundaryVerts, const std::vector<int> &Anchors,
      int Steps) {
    if (Steps <= 0)
      return;
    typename Geo::Local_Param_Smooth<ScalarType>::UVSmoothParam UVP;
    UVP.Steps = Steps;
    UVP.Damp = 0.5;
    UVP.fixBorder = false;
    UVP.FeatureLines = Boundary;
    UVP.ReprojFeatureLines = Boundary;
    std::vector<Geo::Point3<ScalarType>> ReprojPos = SolvedPos;
    std::vector<std::vector<int>> ReprojFaces = Connectivity;
    UVP.ReprojVert = &ReprojPos;
    UVP.ReprojFaces = &ReprojFaces;
    UVP.ReprojStep = 1;

    // number of seam and border edges per vertex: != 2 is a branch or an end
    std::set<std::pair<int, int>> LineEdges;
    for (const std::pair<int, int> &E : Boundary)
      LineEdges.insert(std::make_pair(std::min(E.first, E.second),
                                      std::max(E.first, E.second)));
    std::vector<std::vector<int>> NextF, NextE;
    Geo::getFFAdjacency(Connectivity, NextF, NextE);
    for (size_t f = 0; f < Connectivity.size(); f++)
      for (size_t e = 0; e < Connectivity[f].size(); e++) {
        if (NextF[f][e] >= 0)
          continue;
        int V0 = Connectivity[f][e];
        int V1 = Connectivity[f][(e + 1) % Connectivity[f].size()];
        LineEdges.insert(std::make_pair(std::min(V0, V1), std::max(V0, V1)));
      }
    std::map<int, int> LineDegree;
    for (const std::pair<int, int> &E : LineEdges) {
      LineDegree[E.first]++;
      LineDegree[E.second]++;
    }
    std::set<int> FixedSet(Anchors.begin(), Anchors.end());
    FixedSet.insert(BoundaryVerts.begin(), BoundaryVerts.end());
    for (const std::pair<const int, int> &VD : LineDegree)
      if (VD.second != 2)
        FixedSet.insert(VD.first);
    UVP.Fixed = std::vector<int>(FixedSet.begin(), FixedSet.end());

    Geo::Local_Param_Smooth<ScalarType>::Smooth(SolvedPos, Connectivity, UVP);
  }

public:
  // all the corners (BoundaryVerts) are forced anchors, and the anchors are at
  // most MaxAnchor: with more corners than MaxAnchor the model is infeasible
  // (no solution, SolvedPos stayed the target), Max Anchor raised then
  static int EffectiveMaxAnchor(const MembraneParam &MParam,
                                const std::vector<int> &BoundaryVerts,
                                bool print) {
    int NumCorners =
        (int)std::set<int>(BoundaryVerts.begin(), BoundaryVerts.end()).size();
    int MaxAnchor = MParam.MaxAnchor;
    if ((MaxAnchor > -1) && (NumCorners > MaxAnchor)) {
      MaxAnchor = NumCorners + MParam.MinAnchor;
      if (print)
        std::cout << "WARNING: " << NumCorners << " corners (forced anchors) > "
                  << "Max Anchor " << MParam.MaxAnchor
                  << ": Max Anchor raised to " << MaxAnchor << std::endl;
    }
    return MaxAnchor;
  }

  // (now returns false if the membrane could not be solved: SolvedPos is
  // then the target itself)
  // (split in the two steps below, unchanged: SolveTensoAnchors chooses the
  // anchors, SolveTensoPositions computes the positions with the anchors
  // fixed; with the symmetry the first one on the half, the second one on the
  // whole mesh with the mirrored anchors)
  static bool SolveTenso(std::vector<Geo::Point3<ScalarType>> &VertPos,
                         std::vector<std::vector<int>> &Connectivity,
                         std::vector<std::pair<int, int>> &Boundary,
                         std::vector<int> &BoundaryVerts,
                         const MembraneParam &MParam, MembraneOutput &MOut,
                         bool &secondItFixAnchor) {
    SolveTensoAnchors(VertPos, Connectivity, Boundary, BoundaryVerts, MParam,
                      MOut);
    return SolveTensoPositions(VertPos, Connectivity, Boundary, BoundaryVerts,
                               MParam, MOut, secondItFixAnchor);
  }

  // FIRST STEP: the anchors (MOut.FixedTenso, indices of VertPos); on the
  // remeshed mesh if do_remesh, VertPos and the boundaries restored after
  static bool SolveTensoAnchors(std::vector<Geo::Point3<ScalarType>> &VertPos,
                                std::vector<std::vector<int>> &Connectivity,
                                std::vector<std::pair<int, int>> &Boundary,
                                std::vector<int> &BoundaryVerts,
                                const MembraneParam &MParam,
                                MembraneOutput &MOut) {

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

    // FIX: more corners than Max Anchor (see EffectiveMaxAnchor)
    int MaxAnchor = EffectiveMaxAnchor(MParam, BoundaryVerts, true);

    // THEN TO GET THE FIXED ONE
    std::vector<std::vector<int>> SolvedFacesTemp;
    // MinAlign.Solve(MOut.FixedTenso, MOut.SolvedPos, SolvedFacesTemp,
    //                MParam.MinAnchor, MParam.MaxAnchor,
    //                static_cast<double>(MParam.DistW),
    //                static_cast<double>(MParam.UseAnchorW));
    // (the result was not checked)
    // (warm start from the anchors of the previous solve)
    MinAlign.WarmAnchorPos = MOut.WarmAnchorPos;
    MOut.Solved = MinAlign.Solve(MOut.FixedTenso, MOut.SolvedPos,
                                 SolvedFacesTemp, MParam.MinAnchor, MaxAnchor,
                                 static_cast<double>(MParam.DistW),
                                 static_cast<double>(MParam.UseAnchorW));
    if (!MOut.Solved)
      std::cout << "ERROR: membrane NOT solved (no Gurobi solution, see "
                   "minimalsurf.log): the result is the target mesh"
                << std::endl;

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
    // the anchors for the warm start of the next solve
    if (MOut.Solved) {
      MOut.WarmAnchorPos.clear();
      for (size_t i = 0; i < MOut.FixedTenso.size(); i++)
        MOut.WarmAnchorPos.push_back(VertPos[MOut.FixedTenso[i]]);
    }
    return MOut.Solved;
  }

  // SECOND STEP: the positions with the anchors MOut.FixedTenso fixed
  // (continuous problem); MOut.Solved false if not solved
  static bool SolveTensoPositions(std::vector<Geo::Point3<ScalarType>> &VertPos,
                                  std::vector<std::vector<int>> &Connectivity,
                                  std::vector<std::pair<int, int>> &Boundary,
                                  std::vector<int> &BoundaryVerts,
                                  const MembraneParam &MParam,
                                  MembraneOutput &MOut,
                                  bool &secondItFixAnchor) {
    // (the anchors of the first step are needed)
    if (!MOut.Solved) {
      std::cout << "ERROR: no anchors (first membrane step not solved): the "
                   "result is the target mesh"
                << std::endl;
      MOut.SolvedPos = VertPos;
      return false;
    }
    int MaxAnchor = EffectiveMaxAnchor(MParam, BoundaryVerts, false);
    std::vector<int> FixedV;
    std::vector<std::vector<int>> SolvedFacesTemp;
    if (MOut.SolvedPos.size() != VertPos.size())
      MOut.SolvedPos = VertPos;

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
    // MinAlign_2.SolvePositionsOnly(
    //     MOut.FixedTenso, MOut.SolvedPos, SolvedFacesTemp, MParam.MinAnchor,
    //     MParam.MaxAnchor, static_cast<double>(MParam.DistW),
    //     static_cast<double>(MParam.UseAnchorW),
    //     static_cast<double>(MParam.MaxDBoundary), MParam.useQuadConstr);
    // (same Max Anchor as the first step; the result checked)
    bool SolvedPos = MinAlign_2.SolvePositionsOnly(
        MOut.FixedTenso, MOut.SolvedPos, SolvedFacesTemp, MParam.MinAnchor,
        MaxAnchor, static_cast<double>(MParam.DistW),
        static_cast<double>(MParam.UseAnchorW),
        static_cast<double>(MParam.MaxDBoundary), MParam.useQuadConstr);
    // (not solved with the quadratic constraints on the anchors: once more
    // without them)
    if (MOut.Solved && !SolvedPos && MParam.useQuadConstr) {
      std::cout << "WARNING: second membrane step NOT solved, again without "
                   "the quadratic constraints on the anchors"
                << std::endl;
      SolvedPos = MinAlign_2.SolvePositionsOnly(
          MOut.FixedTenso, MOut.SolvedPos, SolvedFacesTemp, MParam.MinAnchor,
          MaxAnchor, static_cast<double>(MParam.DistW),
          static_cast<double>(MParam.UseAnchorW),
          static_cast<double>(MParam.MaxDBoundary), false);
    }
    // if (MOut.Solved && !SolvedPos) {
    //   std::cout << "WARNING: second membrane step NOT solved: the result of "
    //                "the first step is kept"
    //             << std::endl;
    //   // (otherwise the simulation got the target positions)
    //   MinAlign_2.SetSolvedPos(MOut.SolvedPos);
    // }
    // (wrong: with the remesh the result of the first step is on the coarse
    // mesh, SolvedPos was already the target)
    if (!SolvedPos) {
      std::cout << "ERROR: second membrane step NOT solved (see "
                   "minimalsurf.log): the result is the target mesh"
                << std::endl;
      MOut.Solved = false;
    }

    // relax the slivers of the solution (same shape), then given to the
    // simulation
    MOut.RelaxWorstBefore = MOut.RelaxWorstAfter = -1;
    MOut.RelaxSliversBefore = MOut.RelaxSliversAfter = -1;
    if (MOut.Solved && MParam.RelaxTriangles) {
      MembraneQuality(MOut.SolvedPos, Connectivity, MOut.RelaxWorstBefore,
                      MOut.RelaxSliversBefore);
      RelaxMembraneTriangles(MOut.SolvedPos, Connectivity, Boundary,
                             BoundaryVerts, MOut.FixedTenso,
                             MParam.RelaxSteps);
      MinAlign_2.SetSolvedPos(MOut.SolvedPos);
      MembraneQuality(MOut.SolvedPos, Connectivity, MOut.RelaxWorstAfter,
                      MOut.RelaxSliversAfter);
      std::cout << "relax triangles (" << MParam.RelaxSteps
                << " steps): slivers " << MOut.RelaxSliversBefore << " -> "
                << MOut.RelaxSliversAfter << ", worst quality "
                << MOut.RelaxWorstBefore << " -> " << MOut.RelaxWorstAfter
                << std::endl;
    }

    // THEN GET THE DATA FOR THE NEXT STEP
    MinAlign_2.getDataForSimulation(MOut.V, MOut.F, MOut.boundarySet,
                                    MOut.anchorVert, MOut.subV, MOut.subF,
                                    MOut.nonTensileV, MOut.nonTensileF);
    return MOut.Solved;
  }
  static bool SolveDevelopableOnlyMap(DevelParam &DParam, MembraneOutput &MOut){
    // the data for the simulation (subV, V, ...) are the ones of the last
    // solved membrane, maybe of another mesh (the half, a decomposition
    // step): without a solved membrane there is nothing to simulate
    if (!MOut.Solved) {
      std::cout << "ERROR: membrane not solved, no developable simulation"
                << std::endl;
      return false;
    }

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
    // the data for the simulation (subV, V, ...) are the ones of the last
    // solved membrane, maybe of another mesh (the half, a decomposition
    // step): without a solved membrane there is nothing to simulate
    if (!MOut.Solved) {
      std::cout << "ERROR: membrane not solved, no developable simulation"
                << std::endl;
      return false;
    }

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