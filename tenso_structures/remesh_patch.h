#ifndef REMESH_PATCH
#define REMESH_PATCH
#include <Space_Query/point_grid_3D.h>
#include <box3.h>
#include <cstddef>
#include <iostream>
#include <limits>
#include <point3.h>
#include <triangular_remesh.h>
#include "progress_log.h"
#include <vector>

template <class ScalarType> class RemeshPatch {

  static void
  SetFeaturesVect(const std::vector<std::vector<int>> &Connectivity,
                  const std::vector<std::pair<int, int>> &FeaturesPair,
                  std::vector<std::vector<bool>> &FaceFeatures) {
    std::set<std::pair<int, int>> FeaturesSet;

    for (size_t i = 0; i < FeaturesPair.size(); i++) {
      int IndexV0 = FeaturesPair[i].first;
      int IndexV1 = FeaturesPair[i].second;
      std::pair<int, int> Key(std::min(IndexV0, IndexV1),
                              std::max(IndexV0, IndexV1));
      FeaturesSet.insert(Key);
    }

    FaceFeatures = std::vector<std::vector<bool>>(Connectivity.size(),
                                                  std::vector<bool>(3, false));

    for (size_t i = 0; i < Connectivity.size(); i++)
      for (size_t j = 0; j < Connectivity[i].size(); j++) {
        int SizeF = Connectivity[i].size();
        int IndexV0 = Connectivity[i][j];
        int IndexV1 = Connectivity[i][(j + 1) % SizeF];
        std::pair<int, int> Key(std::min(IndexV0, IndexV1),
                                std::max(IndexV0, IndexV1));
        if (FeaturesSet.count(Key) == 0)
          continue;
        FaceFeatures[i][j] = true;
      }
  }

  static void
  SetFeaturesPairs(const std::vector<std::vector<bool>> &FaceFeatures,
                   const std::vector<std::vector<int>> &Connectivity,
                   std::vector<std::pair<int, int>> &FeaturesPair) {
    std::set<std::pair<int, int>> FeaturesSet;
    for (size_t i = 0; i < Connectivity.size(); i++)
      for (size_t j = 0; j < Connectivity[i].size(); j++) {
        if (!FaceFeatures[i][j])
          continue;
        int SizeF = Connectivity[i].size();
        int IndexV0 = Connectivity[i][j];
        int IndexV1 = Connectivity[i][(j + 1) % SizeF];
        std::pair<int, int> Key(std::min(IndexV0, IndexV1),
                                std::max(IndexV0, IndexV1));
        FeaturesSet.insert(Key);
      }
    FeaturesPair = std::vector<std::pair<int, int>>(FeaturesSet.begin(),
                                                    FeaturesSet.end());
  }

  static void SetCornerIdx(const std::vector<Geo::Point3<ScalarType>> &VertPos,
                           const std::vector<bool> &IsVertCorner,
                           std::vector<int> &CornerVertIDX) {
    CornerVertIDX.clear();
    for (size_t i = 0; i < IsVertCorner.size(); i++) {
      if (!IsVertCorner[i])
        continue;
      CornerVertIDX.push_back(i);
    }
  }

  static void SetCornerVect(const std::vector<Geo::Point3<ScalarType>> &VertPos,
                            const std::vector<int> &CornerVertIDX,
                            std::vector<bool> &IsVertCorner) {
    IsVertCorner = std::vector<bool>(VertPos.size(), false);

    for (size_t i = 0; i < CornerVertIDX.size(); i++)
      IsVertCorner[CornerVertIDX[i]] = true;
  }

public:

  static void RemeshWithPatchDeco(std::vector<Geo::Point3<ScalarType>> &VertPos,
                                  std::vector<std::vector<int>> &Connectivity,
                                  std::vector<std::pair<int, int>> &Boundary,
                                  std::vector<int> &Corners,
                                  int MaxFaceSize = 300) {
    std::cout << "Size:" << Connectivity.size() << std::endl;
    if (Connectivity.size() <= MaxFaceSize)
      return;

    ScalarType AVGL = AvgEdgeLen(VertPos, Connectivity);
    Geo::TriRemParam<ScalarType> RemP;
    std::cout << "Avg:" << AVGL << std::endl;
    RemP.TargetL =
        AVGL * sqrt((ScalarType)Connectivity.size() / (ScalarType)MaxFaceSize);

    Geo::Box3<ScalarType> BB;
    BB.Init(VertPos);
    ScalarType Err = BB.Diag() * 0.01;
    RemP.max_error = Err;
    // RemP.writeMSG = true;
    // (printf of the remesher: not redirected with std::cout, so off when the
    // Batch Process is quiet)
    RemP.writeMSG = (std::cout.rdbuf() == TensoLog::ConsoleBuf());

    SetFeaturesVect(Connectivity, Boundary, RemP.IsFaceEFeature);
    SetCornerVect(VertPos, Corners, RemP.IsVertCorner);

    // for (size_t i = 0; i < Corners.size(); i++)
    //   RemP.IsVertCorner[i] = true;

    Geo::TriRemesh<ScalarType>(VertPos, Connectivity, RemP);

    SetFeaturesPairs(RemP.IsFaceEFeature, Connectivity, Boundary);
    SetCornerIdx(VertPos, RemP.IsVertCorner, Corners);
  }

  static int
  FindCloseIteratively(const Geo::Point3<ScalarType> &PTest,
                       const std::vector<int> &TestIDx,
                       const std::vector<Geo::Point3<ScalarType>> &VertPos) {
    ScalarType MinD = std::numeric_limits<ScalarType>::max();
    int MinIdx = -1;
    for (size_t i = 0; i < TestIDx.size(); i++) {
      int currIDX = TestIDx[i];
      ScalarType TestD = (PTest - VertPos[currIDX]).Norm();
      if (TestD > MinD)
        continue;
      MinD = TestD;
      MinIdx = currIDX;
    }
    assert(MinIdx != -1);
    return (MinIdx);
  }

  static void FindFixedCorrespondence(
      const std::vector<Geo::Point3<ScalarType>> &VertPosLow,
      const std::vector<int> &CornerLow, 
      const std::vector<std::pair<int,int> > &BoundaryLow,
      const std::vector<int> &FixedLow,
      const std::vector<Geo::Point3<ScalarType>> &VertPosHigh,
      const std::vector<int> &CornerHigh, 
      const std::vector<std::pair<int,int> > &BoundaryHigh,
      std::vector<int> &FixedHigh) {
    std::set<int> CornerSet(CornerLow.begin(), CornerLow.end());
    FixedHigh.clear();
    std::vector<int> BoundarV;
    for (size_t i=0;i<BoundaryHigh.size();i++)
    {
        BoundarV.push_back(BoundaryHigh[i].first);
        BoundarV.push_back(BoundaryHigh[i].second);
    }
    std::sort(BoundarV.begin(), BoundarV.end());
    BoundarV.erase(std::unique(BoundarV.begin(), BoundarV.end()), BoundarV.end());

    for (size_t i = 0; i < FixedLow.size(); i++) {
      int IndexV = FixedLow[i];
      Geo::Point3<ScalarType> TestPos = VertPosLow[IndexV];
      int HighResV = -1;
      if (CornerSet.count(IndexV) > 0)
        HighResV = FindCloseIteratively(TestPos, CornerHigh, VertPosHigh);
      else
        HighResV = FindCloseIteratively(TestPos, BoundarV, VertPosHigh);

      assert(HighResV >= 0);
      FixedHigh.push_back(HighResV);
    }
  }
};

#endif // REMESH_PATCH
