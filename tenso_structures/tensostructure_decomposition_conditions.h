#ifndef TENSOSRUCTURES_DECOMPOSITION_CONDITION
#define TENSOSRUCTURES_DECOMPOSITION_CONDITION

#include "PBD.h"
#include "minimal_surface_curvatureAligned.h"
#include "remesh_patch.h"
#include <cassert>
#include <chrono>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include "membrane_solver.h"
#include "progress_log.h"
#include <field_graph/basic_decomposition_conditions.h>
#include <field_graph/patch_managing.h>

template <class ScalarType> struct TensostructuresCondidionData {
  std::vector<bool> PerPatchIsSolveable;

  std::vector<ScalarType> SolvedVertDistances;
  std::vector<ScalarType> SolvedFaceDistances;

  void Clear() {
    PerPatchIsSolveable.clear();
    SolvedVertDistances.clear();
    SolvedFaceDistances.clear();
  }
};

template <class ScalarType>
class TensostructuresCondition : public Geo::PatchCondition<ScalarType> {

public:
  bool writeDebug;
  int curr_step;
  bool mirror;

  TensostructuresCondidionData<ScalarType> DData;

  std::vector<Geo::Point3<ScalarType>> &TargetPos3D;
  std::vector<std::vector<int>> &Faces;
  typename MembraneSolver<ScalarType>::MembraneParam &MParam;
  typename MembraneSolver<ScalarType>::MembraneOutput &MOut;
  typename MembraneSolver<ScalarType>::DevelParam &DParam;

  ScalarType MaxErr;
  ScalarType MaxDistortion;

  bool match_sing_cond;
  bool single_sing_cond;
  bool make_developable;
  // NEW: with make_developable, a patch is correct only if the distortion of
  // all its faces is below MaxDistortion (before MaxDistortion was unused)
  bool check_distortion;


  // NEW: timing of the global updates (membrane and developable), printed by
  // PrintTiming
  int num_global_updates = 0;
  double time_membrane = 0, time_developable = 0;
  double time_anchors = 0, time_positions = 0;
  void ResetTiming() {
    num_global_updates = 0;
    time_membrane = time_developable = 0;
    time_anchors = time_positions = 0;
  }
  void PrintTiming() const {
    std::cout << "TIMING tenso condition: " << num_global_updates
              << " membrane solves, " << time_membrane << " s membrane ("
              << time_anchors << " s anchors, " << time_positions
              << " s positions), " << time_developable << " s developable"
              << std::endl;
  }
  // NEW: symmetry plane used to mirror the saved steps (before hardcoded)
  Geo::Plane3<ScalarType> SymmPlane;
  bool save_steps;
  int MinSides;
  int MaxSides;

  // save and restore status
  TensostructuresCondidionData<ScalarType> DDataOld;
  typename MembraneSolver<ScalarType>::MembraneOutput MOutOld;

  //std::vector<Geo::Point3<ScalarType>> SolvedPos3DOld;

  void SaveDecompMesh(const Geo::PatchManaging<ScalarType> &PatchM)
  {
    curr_step++;
    std::vector<Geo::Point3<ScalarType>> VertPosSave;
    std::vector<std::vector<int>> FacesSave;
    PatchM.ComposeMeshFromPatches(VertPosSave, FacesSave);

    // Geo::Plane3<ScalarType> SymmetryPlane;
    // Geo::Point3<ScalarType> Center(0, 0, 0); // MeshBox.Center();
    // Geo::Point3<ScalarType> Dir(1, 0, 0);
    // SymmetryPlane.Init(Center, Dir);
    // (the plane of the application)

    std::set<int> MiddleV;
    if (mirror)
    MirrorMesh<ScalarType>(VertPosSave, FacesSave, SymmPlane, MiddleV);

    std::string FileName=std::string("./target_") + 
                             std::to_string(curr_step)+
                             std::string(".obj");
    WriteOBJ(FileName.c_str(),VertPosSave, FacesSave);
  }

  void SaveMembraneMesh(const Geo::PatchManaging<ScalarType> &PatchM)
  {
    
    std::vector<Geo::Point3<ScalarType>> VertPosMembSave;
    std::vector<std::vector<int>> FacesMembSave;
    if (MOut.Patches3D.size()==0)return;
    for (size_t i=0;i<MOut.Patches3D.size();i++)
    {
      AppendMesh<ScalarType>(VertPosMembSave,FacesMembSave,
                             MOut.Patches3D[i],
                             MOut.PatchesConnectivity[i]);
    }

    // Geo::Plane3<ScalarType> SymmetryPlane;
    // Geo::Point3<ScalarType> Center(0, 0, 0); // MeshBox.Center();
    // Geo::Point3<ScalarType> Dir(1, 0, 0);
    // SymmetryPlane.Init(Center, Dir);
    // (the plane of the application)

    std::set<int> MiddleV;
    if (mirror)
    MirrorMesh<ScalarType>(VertPosMembSave, FacesMembSave, SymmPlane, MiddleV);

    std::string FileName=std::string("./membrane_") + 
              std::to_string(curr_step)+
              std::string(".obj");

    WriteOBJ(FileName.c_str(),VertPosMembSave,FacesMembSave);
  }

  // NEW: without this the decomposer never called SaveStatus/RestoreStatus:
  // each rejected candidate was undone by a new UpdateGlobalData (one more
  // membrane solve); now the membrane output is restored instead
  // (always: the old library did not have NeedSaveStatus, the decomposer
  // now calls SaveStatus / RestoreStatus only if it returns true)
  virtual bool NeedSaveStatus() const override { return true; }

  virtual void SaveStatus() override {
    DDataOld = DData;
    MOutOld=MOut;
    //FacesOld = Faces;
  }

  virtual void RestoreStatus() override {
    DData = DDataOld;
    MOut = MOutOld;
    //Faces = FacesOld;
  }

  virtual void UpdatePatchIndex(std::map<int, int> &PatchIdxRemap) override {

    std::vector<bool> New_PerPatchIsSolveable;

    for (int i = 0; i < DData.PerPatchIsSolveable.size(); i++) {
      int OldPatchIDx = i;

      // if no index, was an empty patcj
      if (PatchIdxRemap.count(OldPatchIDx) == 0)
        continue;

      int NewPatchIDx = PatchIdxRemap[OldPatchIDx];

      // allocate if needed
      if (New_PerPatchIsSolveable.size() < (NewPatchIDx + 1)) {
        New_PerPatchIsSolveable.resize(NewPatchIDx + 1);
      }

      New_PerPatchIsSolveable[NewPatchIDx] =
      DData.PerPatchIsSolveable[OldPatchIDx];
    }

    DData.PerPatchIsSolveable = New_PerPatchIsSolveable;
  }

  bool SolvablePatch(const Geo::PatchManaging<ScalarType> &PatchM,
                     const int &IndexPatch) const {

    // basic conditions, not negotiable
    if (!PatchM.isDiskLike(IndexPatch))
      return false;

    if (PatchM.NumBorders(IndexPatch) != 1)
      return false;

    if (PatchM.HasSpikeCorner(IndexPatch))
      return false;

    if (PatchM.HasConcaveCorner(IndexPatch))
      return false;

    if (HasDuplicateVert(PatchM.PData.SubPatchVertPos[IndexPatch]))
      return false;

    if ((single_sing_cond) && 
        (PatchM.HasMultipleSingularities(IndexPatch)))
      return false;

    // if ((match_sing_cond) && 
    //   (!PatchM.MatchSingularity(IndexPatch)))
    //   return false;
    // (enabled again, with its own option: default off, as before)
    if ((match_sing_cond) && (!PatchM.MatchSingularity(IndexPatch)))
      return false;
    
    if ((MaxSides>0)&&(PatchM.NumSides(IndexPatch)>MaxSides))return false;

    if ((MinSides>0)&&(PatchM.NumSides(IndexPatch)<MinSides))return false;
   
    return true;
  }

  void UpdatePatchData(const Geo::PatchManaging<ScalarType> &PatchM,
                       const int &IndexPatch) override {
    // assert(IndexPatch < PatchM.NumPatches());
    // assert(IndexPatch >=0);
    // //assert(RefDevStep > 0);

    // if (writeDebug) {
    //   std::cout << std::endl << std::endl;
    //   std::cout << "*** Updating Patch " << IndexPatch << std::endl;
    //   std::cout << "current allocated Size " << DData.PerPatchHasParam.size()
    //             << std::endl;

    //   std::cout << "--------" << std::endl;
    //   for (size_t i = 0; i < DData.PerPatchHasParam.size(); i++) {
    //     std::cout << "*** 0-Has Param  " << DData.PerPatchHasParam[i]
    //               << " Empty " << PatchM.isEmpty(i) << std::endl;
    //   }
    // }

    // allocate if needed
    if (IndexPatch >= DData.PerPatchIsSolveable.size()) {
      DData.PerPatchIsSolveable.resize(IndexPatch + 1, false);
    }

    // if (!SolvablePatch(PatchM, IndexPatch)) {
    //   DData.PerPatchIsSolveable[IndexPatch] = false;
    // }
    // (it was only set to false, never to true)
    DData.PerPatchIsSolveable[IndexPatch] = SolvablePatch(PatchM, IndexPatch);
  }

  bool UpdateGlobalData(const Geo::PatchManaging<ScalarType> &PatchM) override {
    if (writeDebug)
      std::cout << "UPDATING GLOBAL DATA" << std::endl;

    bool InSolvable = true;
    for (size_t i = 0; i < PatchM.NumPatches(); i++) {
      if (PatchM.isEmpty(i))
        continue;

      InSolvable &= SolvablePatch(PatchM, i);
    }

    if (save_steps)
      SaveDecompMesh(PatchM);

    // if (!InSolvable)
    //   return false;
    // (the distances of the previous layout stayed, and the decomposer, which
    // does not look at the returned value, judged the patches on them: no
    // distances, so no patch is correct until the layout is solvable)
    // (no patch correct while the layout is not solvable: before the
    // distances of the previous layout were kept)
    if (!InSolvable) {
      DData.SolvedVertDistances.clear();
      DData.SolvedFaceDistances.clear();
      return false;
    }

    std::vector<std::pair<int, int>> Boundary;
    std::vector<int> BoundaryVerts;
    PatchM.GetAllSideGlobalEdges(Boundary);
    PatchM.GetAllCorners(BoundaryVerts);
    // typename MembraneSolver<ScalarType>::MembraneOutput MOut;

    // (std::vector<Geo::Point3<ScalarType>> &VertPos,
    //   std::vector<std::vector<int>> &Connectivity,
    //   std::vector<std::pair<int, int>> &Boundary,
    //   std::vector<int> &BoundaryVerts,
    //   const MembraneParam &MParam,
    //   MembraneOutput &MOut, bool& secondItFixAnchor)

    bool FixCorn = true;
    
    // MembraneSolver<ScalarType>::SolveTenso(
    //     TargetPos3D, Faces, Boundary, BoundaryVerts, MParam, MOut, FixCorn);
    // (a membrane not solved is the target itself, error zero: before the
    // patches were accepted on it; now no patch is correct)
    auto TimeM0 = std::chrono::steady_clock::now();
    // bool MembraneSolved = MembraneSolver<ScalarType>::SolveTenso(
    //     TargetPos3D, Faces, Boundary, BoundaryVerts, MParam, MOut, FixCorn);
    // (the two steps of SolveTenso, timed)
    MembraneSolver<ScalarType>::SolveTensoAnchors(
        TargetPos3D, Faces, Boundary, BoundaryVerts, MParam, MOut);
    auto TimeM1 = std::chrono::steady_clock::now();
    bool MembraneSolved = MembraneSolver<ScalarType>::SolveTensoPositions(
        TargetPos3D, Faces, Boundary, BoundaryVerts, MParam, MOut, FixCorn);
    time_anchors += std::chrono::duration<double>(TimeM1 - TimeM0).count();
    time_positions += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - TimeM1)
                          .count();
    num_global_updates++;
    time_membrane += std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - TimeM0)
                         .count();
    // (short progress on the console)
    int NumPatches = 0;
    for (size_t i = 0; i < PatchM.NumPatches(); i++)
      if (!PatchM.isEmpty(i))
        NumPatches++;
    double StepTime = std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - TimeM0)
                          .count();
    if (!MembraneSolved) {
      std::cout << "WARNING: membrane not solved in the decomposition step"
                << std::endl;
      TensoLog::Console() << "  step " << num_global_updates << ": "
                          << NumPatches << " patches, membrane NOT solved ("
                          << StepTime << " s)" << std::endl;
      DData.SolvedVertDistances.clear();
      DData.SolvedFaceDistances.clear();
      return false;
    }
    
    // if (make_developable)
    //   bool HasP= (MembraneSolver<ScalarType>::SolveDevelopable(DParam,MOut));
    // (the distortion is now used by IsCorrectAfterGlobalData)
    // MOut.FaceDistortion.clear();
    // (as the original: not cleared)
    if (make_developable) {
      auto TimeD0 = std::chrono::steady_clock::now();
      MembraneSolver<ScalarType>::SolveDevelopable(DParam, MOut);
      time_developable += std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - TimeD0)
                              .count();
    }
  
    DData.SolvedVertDistances.clear();
    DData.SolvedFaceDistances.clear();
    DData.SolvedVertDistances.resize(TargetPos3D.size(), MaxErr);
    DData.SolvedFaceDistances.resize(Faces.size(), MaxErr);

    assert(MOut.SolvedPos.size()==TargetPos3D.size());
    // SolvedPos3D=MOut.SolvedPos;

    for (size_t i = 0; i < MOut.SolvedPos.size(); i++)
      DData.SolvedVertDistances[i] = (MOut.SolvedPos[i] - TargetPos3D[i]).Norm();

    // SolvedFaceDistances.clear();
    for (size_t i = 0; i < Faces.size(); i++) {
      ScalarType Avg = 0;
      int IndexV0 = Faces[i][0];
      int IndexV1 = Faces[i][1];
      int IndexV2 = Faces[i][2];
      assert(IndexV0 < DData.SolvedVertDistances.size());
      assert(IndexV1 < DData.SolvedVertDistances.size());
      assert(IndexV2 < DData.SolvedVertDistances.size());
      Avg += DData.SolvedVertDistances[IndexV0];
      Avg += DData.SolvedVertDistances[IndexV1];
      Avg += DData.SolvedVertDistances[IndexV2];
      Avg /= 3;
      DData.SolvedFaceDistances[i] = Avg;
    }

    // if (writeDebug)
    //   std::cout << "DONE" << std::endl;
    if (save_steps)
      SaveMembraneMesh(PatchM);

    // (short progress on the console: max distance in % of MaxErr)
    ScalarType MaxDist = 0;
    for (size_t i = 0; i < DData.SolvedVertDistances.size(); i++)
      MaxDist = std::max(MaxDist, DData.SolvedVertDistances[i]);
    StepTime = std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - TimeM0)
                   .count();
    TensoLog::Console() << "  step " << num_global_updates << ": "
                        << NumPatches << " patches, membrane solved, "
                        << MOut.FixedTenso.size() << " anchors, max dist "
                        << (MaxErr > 0 ? 100 * MaxDist / MaxErr : 0)
                        << "% of max err (" << StepTime << " s)" << std::endl;
    return true;
  }

  virtual void GetPerFaceScalar(const Geo::PatchManaging<ScalarType> &PatchM,
                                const int &IndexPatch,
                                std::vector<ScalarType> &FaceV) const override {
    assert(IndexPatch < PatchM.NumPatches());
    assert(IndexPatch < PatchM.PData.SubPatchFacesToOriginal.size());
    // (no distances: nothing, the decomposer skips the patch)
    if (DData.SolvedFaceDistances.size() == 0)
      return;
    for (size_t i = 0; i < PatchM.PData.SubPatchFacesToOriginal[IndexPatch].size(); i++) {
      int IndexF = PatchM.PData.SubPatchFacesToOriginal[IndexPatch][i];
      assert(IndexF >= 0);
      assert(IndexF < DData.SolvedFaceDistances.size());
      FaceV.push_back(DData.SolvedFaceDistances[IndexF]);
    }
  }

  bool IsCorrect(const Geo::PatchManaging<ScalarType> &PatchM,
                 const int &IndexPatch) const override {
    assert(MaxErr > 0);
    assert(IndexPatch >= 0);
    assert(IndexPatch < PatchM.NumPatches());

    return (SolvablePatch(PatchM, IndexPatch));
  }

  bool IsCorrectAfterGlobalData(const Geo::PatchManaging<ScalarType> &PatchM,
                                const int &IndexPatch) const override {
    assert(MaxErr > 0);
    assert(IndexPatch >= 0);
    assert(IndexPatch < PatchM.NumPatches());

    if (DData.SolvedFaceDistances.size() == 0)
      return false;
    
      assert(MOut.SolvedPos.size()==TargetPos3D.size());

    std::vector<ScalarType> FaceV;
    GetPerFaceScalar(PatchM, IndexPatch, FaceV);
    for (size_t i = 0; i < FaceV.size(); i++)
      if (FaceV[i] >= MaxErr)
        return false;

    // NEW: distortion of the developable (per face of the mesh)
    if (make_developable && check_distortion && (MaxDistortion > 0)) {
      // (developable not computed or on another mesh: not checked)
      // if (MOut.FaceDistortion.size() != Faces.size())
      //   return false;
      if (MOut.FaceDistortion.size() == Faces.size())
      for (size_t i = 0;
           i < PatchM.PData.SubPatchFacesToOriginal[IndexPatch].size(); i++) {
        int IndexF = PatchM.PData.SubPatchFacesToOriginal[IndexPatch][i];
        assert(IndexF >= 0);
        assert(IndexF < (int)MOut.FaceDistortion.size());
        if (MOut.FaceDistortion[IndexF] >= MaxDistortion)
          return false;
      }
    }

    return true;
  }

  std::string Name() const override { return std::string("tensostructure"); }

  void Init(const ScalarType _MaxErr, const ScalarType _MaxDistortion) {
    MaxErr = _MaxErr;
    // (not used)
    // Geo::Box3<ScalarType> BBox;
    // BBox.Init(TargetPos3D);
    MaxDistortion = _MaxDistortion;
    // MaxSides=_MaxSides;
  }

  bool Mandatory()const override
  {return true;}

  TensostructuresCondition(
      std::vector<Geo::Point3<ScalarType>> &_TargetPos3D,
      std::vector<std::vector<int>> &_Faces,
      typename MembraneSolver<ScalarType>::MembraneParam &_MParam,
      typename MembraneSolver<ScalarType>::MembraneOutput &_MOut,
      typename MembraneSolver<ScalarType>::DevelParam &_DParam)
      : TargetPos3D(_TargetPos3D), 
      Faces(_Faces), 
      MParam(_MParam), 
      MOut(_MOut),
      DParam(_DParam) {
    MaxErr = -1;
    MaxDistortion = -1;

    match_sing_cond = true;
    single_sing_cond = true;
    make_developable =true;
    // check_distortion = true;
    check_distortion = false;
    SymmPlane.Init(Geo::Point3<ScalarType>(0, 0, 0),
                   Geo::Point3<ScalarType>(1, 0, 0));
    MinSides = 3;
    MaxSides = 6;
    // DData.SolvedVertDistances =
    //     std::vector<ScalarType>(SolvedPos3D.size(), MaxErr * 2);

    // DData.SolvedFaceDistances =
    //     std::vector<ScalarType>(Faces.size(), MaxErr * 2);

    writeDebug = false;
    mirror =false;
    curr_step=0;
    save_steps=false;
  }
};

#endif
