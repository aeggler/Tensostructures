#ifndef FAST_LINEAR_TENSO
#define FAST_LINEAR_TENSO
// #include <Space_Query/point_grid_3D.h>
// #include <box3.h>
// #include <cstddef>
// #include <iostream>
// #include <limits>
// #include <point3.h>
// #include <triangular_remesh.h>
// #include <vector>
#include <smooth_mesh.h>
#include <point3.h>
template <class ScalarType> class FastLinearTenso {

public:

  static void Solve(const std::vector<Geo::Point3<ScalarType>> &TargetPos,
                    const std::vector<std::vector<int>> &Connectivity,
                    const std::vector<std::pair<int,int>> &Boundaries,
                    const std::vector<int> &FixeIdx,
                    const std::vector<Geo::Point3<ScalarType>> &FixedPos,
                    std::vector<Geo::Point3<ScalarType>> &SolvedPos,
                    bool Optimize_fixed = false) {
    assert(FixeIdx.size() >= 2);
    if (!Optimize_fixed) {
      SolvedPos = TargetPos;

      for (size_t i = 0; i < FixeIdx.size(); i++)
        SolvedPos[FixeIdx[i]] = FixedPos[i];

        std::vector<std::pair<int, int>> BorderE;
      Geo::getBorderEdges(Connectivity,BorderE);
      SmoothLaplacianImplicit(SolvedPos,Connectivity,FixeIdx,BorderE,false);
    }
  }
};

#endif // REMESH_PATCH
