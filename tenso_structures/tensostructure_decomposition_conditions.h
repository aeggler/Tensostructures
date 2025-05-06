#ifndef TENSOSRUCTURES_DECOMPOSITION_CONDITION
#define TENSOSRUCTURES_DECOMPOSITION_CONDITION

#include "PBD.h"
#include "minimal_surface_curvatureAligned.h"
#include "remesh_patch.h"
#include <cstddef>
#include <iostream>
#include <vector>

#include <field_graph/basic_decomposition_conditions.h>
#include <field_graph/patch_managing.h>
#include "membrane_solver.h"

template <class ScalarType> struct TensostructuresCondidionData {
  std::vector<bool> PerPatchHasParam;

  std::vector<ScalarType> SolvedVertDistances;
  std::vector<ScalarType> SolvedFaceDistances;

  void Clear() {
    PerPatchHasParam.clear();
    SolvedVertDistances.clear();
    SolvedFaceDistances.clear();
  }
};

template <class ScalarType>
class TensostructuresCondition : public Geo::PatchCondition<ScalarType> {

public:
  bool writeDebug;

  TensostructuresCondidionData<ScalarType> DData;

  std::vector<Geo::Point3<ScalarType>> &TargetPos3D;
  std::vector<Geo::Point3<ScalarType>> &SolvedPos3D;
  std::vector<std::vector<int>> &Faces;
  typename MembraneSolver<ScalarType>::MembraneParam &MParam;

  ScalarType MaxErr;
  ScalarType MaxDistortion;

  // save and restore status
  TensostructuresCondidionData<ScalarType> DDataOld;
  std::vector<Geo::Point3<ScalarType>> SolvedPos3DOld;

  virtual void SaveStatus() override {
    DDataOld = DData;
    SolvedPos3DOld = SolvedPos3D;
    // FacesOld = Faces;
  }

  virtual void RestoreStatus() override {
    DData = DDataOld;
    SolvedPos3D = SolvedPos3DOld;
    // Faces = FacesOld;
  }

  virtual void UpdatePatchIndex(std::map<int, int> &PatchIdxRemap) override {

    std::vector<bool> New_PerPatchHasParam;

    for (int i = 0; i < DData.PerPatchHasParam.size(); i++) {
      int OldPatchIDx = i;

      // if no index, was an empty patcj
      if (PatchIdxRemap.count(OldPatchIDx) == 0)
        continue;

      int NewPatchIDx = PatchIdxRemap[OldPatchIDx];

      // allocate if needed
      if (New_PerPatchHasParam.size() < (NewPatchIDx + 1)) {
        New_PerPatchHasParam.resize(NewPatchIDx + 1);
      }

      New_PerPatchHasParam[NewPatchIDx] = DData.PerPatchHasParam[OldPatchIDx];
    }

    DData.PerPatchHasParam = New_PerPatchHasParam;
  }

  bool SolvablePatch(const Geo::PatchManaging<ScalarType> &PatchM,
                     const int &IndexPatch)const {
    if (!PatchM.isDiskLike(IndexPatch))
      return false;
    if (PatchM.NumBorders(IndexPatch) != 1)
      return false;
    if (PatchM.HasSpikeCorner(IndexPatch))
      return false;
    if (PatchM.HasConcaveCorner(IndexPatch))
      return false;
    //((MaxSides>0)&&(PatchM.NumCorners(IndexPatch)>MaxSides))*/
    //)
    return true;
  }

  void UpdatePatchData(const Geo::PatchManaging<ScalarType> &PatchM,
                       const int &IndexPatch) override {
    assert(IndexPatch < PatchM.NumPatches());
    assert(IndexPatch >=0);
    //assert(RefDevStep > 0);

    if (writeDebug) {
      std::cout << std::endl << std::endl;
      std::cout << "*** Updating Patch " << IndexPatch << std::endl;
      std::cout << "current allocated Size " << DData.PerPatchHasParam.size()
                << std::endl;

      std::cout << "--------" << std::endl;
      for (size_t i = 0; i < DData.PerPatchHasParam.size(); i++) {
        std::cout << "*** 0-Has Param  " << DData.PerPatchHasParam[i]
                  << " Empty " << PatchM.isEmpty(i) << std::endl;
      }
    }

    // allocate if needed
    if (IndexPatch >= DData.PerPatchHasParam.size()) {
      DData.PerPatchHasParam.resize(IndexPatch + 1, false);
    }

    if (!SolvablePatch(PatchM, IndexPatch)) {
      DData.PerPatchHasParam[IndexPatch] = false;

      return;
    }
  }

  bool UpdateGlobalData(const Geo::PatchManaging<ScalarType> &PatchM) override {
    if (writeDebug)
      std::cout << "UPDATING GLOBAL DATA" << std::endl;

    //         PatchM.ComposeMeshFromPatches(SolvedPos3D, Faces);

    // CALL THE SOLVER HERE

    bool HasParam = true;
    for (size_t i = 0; i < PatchM.NumPatches(); i++) {
      // std::cout<<"Has Param  "<<PerPatchHasParam[i]<<" Empty
      // "<<PatchM.isEmpty(i)<<std::endl;
      if (PatchM.isEmpty(i))
        continue;

      HasParam &= DData.PerPatchHasParam[i];
    //   if (DData.PerPatchHasParam[i])
    //     YesParam++;
    //   else
    //     NotParam++;

      // AppendMesh(DData.RefinedTargetPos3D,
      //            DData.RefinedFaces,
      //            DData.PerPatchRefinedPos3D[i],
      //            DData.PerPatchRefinedFaces[i]);
    }

    DData.SolvedVertDistances.clear();
    DData.SolvedFaceDistances.clear();
    DData.SolvedVertDistances.resize(SolvedPos3D.size(), MaxErr);
    DData.SolvedFaceDistances.resize(Faces.size(), MaxErr);

    if (!HasParam)
      return false;

    //         // SolvedVertDistances.clear();
    for (size_t i = 0; i < SolvedPos3D.size(); i++)
      DData.SolvedVertDistances[i] = (SolvedPos3D[i] - TargetPos3D[i]).Norm();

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

    if (writeDebug)
      std::cout << "DONE" << std::endl;
  }

  virtual void GetPerFaceScalar(const Geo::PatchManaging<ScalarType> &PatchM,
                                const int &IndexPatch,
                                std::vector<ScalarType> &FaceV) const override {
    assert(IndexPatch < PatchM.NumPatches());
    assert(IndexPatch < PatchM.PData.SubPatchFacesToOriginal.size());
    for (size_t i = 0;
         i < PatchM.PData.SubPatchFacesToOriginal[IndexPatch].size(); i++) {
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

    // if (!PatchM.isDiskLike(IndexPatch))
    //     return false;

    // if (PatchM.NumBorders(IndexPatch) != 1)
    //     return false;
    return (SolvablePatch(PatchM, IndexPatch));
  }

  bool IsCorrectAfterGlobalData(const Geo::PatchManaging<ScalarType> &PatchM,
                                const int &IndexPatch) const override {
    assert(MaxErr > 0);
    assert(IndexPatch >= 0);
    assert(IndexPatch < PatchM.NumPatches());

    if (DData.SolvedFaceDistances.size() == 0)
      return false;

    std::vector<ScalarType> FaceV;
    GetPerFaceScalar(PatchM, IndexPatch, FaceV);
    for (size_t i = 0; i < FaceV.size(); i++)
      if (FaceV[i] > MaxErr)
        return false;

    return true;
  }

  std::string Name() const override { return std::string("tensostructure"); }

  void Init(const ScalarType _MaxErr, const ScalarType _MaxDistortion) {
    MaxErr = _MaxErr;
    MaxDistortion = _MaxDistortion;
    // MaxSides=_MaxSides;
  }

  TensostructuresCondition(std::vector<Geo::Point3<ScalarType>> &_TargetPos3D,
                           std::vector<Geo::Point3<ScalarType>> &_SolvedPos3D,
                           std::vector<std::vector<int>> &_Faces,
                           typename MembraneSolver<ScalarType>::MembraneParam &_MParam)
                           : TargetPos3D(_TargetPos3D), 
                             SolvedPos3D(_SolvedPos3D), 
                             Faces(_Faces),
                             MParam(_MParam) {
    MaxErr = -1; 
    MaxDistortion = -1;

    DData.SolvedVertDistances =
        std::vector<ScalarType>(SolvedPos3D.size(), MaxErr * 2);

    DData.SolvedFaceDistances =
        std::vector<ScalarType>(Faces.size(), MaxErr * 2);

    writeDebug = false;
  }
};

#endif
