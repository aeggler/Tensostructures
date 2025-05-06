#ifndef SVG_EXPORTER
#define SVG_EXPORTER

#include "external/Clipper/clipper.hpp"
#include "external/simple_svg_1.0.0.hpp"
#include "outline_packer.h"
#include <cassert>
#include <cmath>
#include <map>
#include <point2.h>
#include <point3.h>
#include <set>
#include <vector>

template <class ScalarType>
Geo::Point2<ScalarType>
ClosestPointSegment2D(const Geo::Point2<ScalarType> &p,
                      const Geo::Point2<ScalarType> &s1,
                      const Geo::Point2<ScalarType> &s2) {
  ScalarType cx, cy;
  double dx = s2.X - s1.X;
  double dy = s2.Y - s1.Y;
  double dot = dx * (p.X - s1.X) + dy * (p.Y - s1.Y);
  double len_sq = dx * dx + dy * dy;
  double param = dot / len_sq;
  if (param < 0) {
    cx = s1.X;
    cy = s1.Y;
  } else if (param > 1) {
    cx = s2.X;
    cy = s2.Y;
  } else {
    cx = s1.X + param * dx;
    cy = s1.Y + param * dy;
  }
  return (Geo::Point2<ScalarType>(cx, cy));
}

template <class ScalarType> class SvgExporter {
  typedef Geo::Point3<ScalarType> Coord3DType;
  typedef Geo::Point2<ScalarType> Coord2DType;

  static void GetBox(const std::vector<Coord2DType> &Points2D,
                     Coord2DType &MinBox, Coord2DType &MaxBox) {
    assert(Points2D.size() > 0);
    MinBox = Points2D[0];
    MaxBox = Points2D[0];
    for (size_t i = 1; i < Points2D.size(); i++) {
      MinBox.X = std::min(MinBox.X, Points2D[i].X);
      MinBox.Y = std::min(MinBox.Y, Points2D[i].Y);
      MaxBox.X = std::max(MaxBox.X, Points2D[i].X);
      MaxBox.Y = std::max(MaxBox.Y, Points2D[i].Y);
    }
  }

  static void GetBox(const std::vector<std::vector<Coord2DType>> &Points2D,
                     Coord2DType &MinBox, Coord2DType &MaxBox) {
    for (size_t i = 0; i < Points2D.size(); i++) {
      Coord2DType MinBoxT;
      Coord2DType MaxBoxT;
      GetBox(Points2D[i], MinBoxT, MaxBoxT);
      MinBox.X = std::min(MinBox.X, MinBoxT.X);
      MinBox.Y = std::min(MinBox.Y, MinBoxT.Y);
      MaxBox.X = std::max(MaxBox.X, MaxBoxT.X);
      MaxBox.Y = std::max(MaxBox.Y, MaxBoxT.Y);
    }
  }

  static void
  GetBoundaryEdges(const std::vector<std::vector<int>> &Connectivity2D,
                   std::vector<std::pair<int, int>> &BoundaryF_E) {
    BoundaryF_E.clear();

    std::map<std::pair<int, int>, int> EdgeCount;
    for (size_t f = 0; f < Connectivity2D.size(); f++) {
      assert(Connectivity2D[f].size() == 3);
      for (size_t e = 0; e < 3; e++) {
        int IndexE0 = e;
        int IndexE1 = (e + 1) % 3;
        int IndexV0 = Connectivity2D[f][IndexE0];
        int IndexV1 = Connectivity2D[f][IndexE1];
        std::pair<int, int> EKey(std::min(IndexV0, IndexV1),
                                 std::max(IndexV0, IndexV1));
        EdgeCount[EKey]++;
      }
    }

    // then set the border edges from Face PoV
    for (size_t f = 0; f < Connectivity2D.size(); f++)
      for (size_t e = 0; e < 3; e++) {
        int IndexE0 = e;
        int IndexE1 = (e + 1) % 3;
        int IndexV0 = Connectivity2D[f][IndexE0];
        int IndexV1 = Connectivity2D[f][IndexE1];
        std::pair<int, int> EKey(std::min(IndexV0, IndexV1),
                                 std::max(IndexV0, IndexV1));
        assert(EdgeCount.count(EKey) > 0);
        if (EdgeCount[EKey] == 1)
          BoundaryF_E.push_back(std::pair<int, int>(f, e));
      }
  }

  static void GetBoundaryVert(const std::vector<std::vector<int>> &Connectivity,
                              std::vector<int> &BoundaryV) {
    BoundaryV.clear();
    std::vector<std::pair<int, int>> BoundaryF_E;
    GetBoundaryEdges(Connectivity, BoundaryF_E);
    BoundaryV.clear();
    for (size_t i = 0; i < BoundaryF_E.size(); i++) {
      int IndexF = BoundaryF_E[i].first;
      int IndexE = BoundaryF_E[i].second;
      int sizeF = Connectivity[IndexF].size();
      int IndexV0 = Connectivity[IndexF][IndexE];
      int IndexV1 = Connectivity[IndexF][(IndexE + 1) % sizeF];
      BoundaryV.push_back(IndexV0);
      BoundaryV.push_back(IndexV1);
    }
    std::sort(BoundaryV.begin(), BoundaryV.end());
    typename std::vector<int>::iterator last =
        std::unique(BoundaryV.begin(), BoundaryV.end());
    BoundaryV.erase(last, BoundaryV.end());
  }

  static void Smooth(std::vector<Coord2DType> &To_Smooth, int steps = 1) {
    std::vector<Coord2DType> NewPos;
    NewPos.resize(To_Smooth.size(), Coord2DType(0, 0));
    for (size_t s = 0; s < steps; s++) {
      int sizePoly = To_Smooth.size() - 1;
      for (size_t i = 0; i < To_Smooth.size(); i++) {
        Coord2DType P0 = To_Smooth[(i + sizePoly - 1) % sizePoly];
        Coord2DType P1 = To_Smooth[i];
        Coord2DType P2 = To_Smooth[(i + 1) % sizePoly];
        Coord2DType PNew = (P0 + P1 + P2) / 3;
        NewPos[i] = PNew;
      }
      To_Smooth = NewPos;
    }
  }

  static void
  CreateOffsetBoundary(const std::vector<std::vector<Coord2DType>> &Outline,
                       std::vector<std::vector<Coord2DType>> &OffSetted,
                       ScalarType boundSize, bool smooth = false) {
    // Smooth(std::vector<Coord2DType> &To_OffSet,int steps=1)

    ClipperLib::ClipperOffset co;

    for (size_t i = 0; i < Outline.size(); i++) {
      std::vector<Coord2DType> SmoothedOut = Outline[i];

      ClipperLib::Path clipOutline;
      for (size_t j = 0; j < SmoothedOut.size(); j++)
        clipOutline << ClipperLib::IntPoint(SmoothedOut[j].X, SmoothedOut[j].Y);
      // co.ArcTolerance=0.5;
      co.AddPath(clipOutline, ClipperLib::jtRound, ClipperLib::etClosedPolygon);
    }

    ClipperLib::Paths solution;
    co.Execute(solution, boundSize);

    for (size_t i = 0; i < solution.size(); i++) {
      OffSetted.resize(OffSetted.size() + 1);
      for (size_t j = 0; j < solution[i].size(); j++) {
        ClipperLib::IntPoint clipPos = solution[i][j];
        Coord2DType pos(clipPos.X, clipPos.Y);
        OffSetted.back().push_back(pos);
      }
      if (smooth)
        Smooth(OffSetted.back(), 1);
    }
  }

  static void
  GetOutLines(const std::vector<Coord3DType> &Points3D,
              const std::vector<Coord2DType> &Points2D,
              const std::vector<std::vector<int>> &Connectivity3D,
              const std::vector<std::vector<int>> &Connectivity2D,
              std::vector<std::vector<int>> &outline2Vec,
              std::vector<std::vector<std::pair<int, int>>> &outlineFEVect) {
    // get the set of boundary edges
    std::vector<std::pair<int, int>> BoundaryF_E;
    GetBoundaryEdges(Connectivity2D, BoundaryF_E);

    // then sort it
    outline2Vec.clear();
    outlineFEVect.clear();

    std::set<int> InsertedE;
    for (size_t i = 0; i < BoundaryF_E.size(); i++) {
      if (InsertedE.count(i) > 0)
        continue;

      std::pair<int, int> CurrFE = BoundaryF_E[i];
      int startingF = CurrFE.first;
      int startingE = CurrFE.second;

      InsertedE.insert(i);

      int initialV = Connectivity2D[startingF][startingE];
      int nextV = Connectivity2D[startingF][(startingE + 1) % 3];

      assert(initialV >= 0);
      assert(nextV >= 0);
      assert(initialV < Points2D.size());
      assert(nextV < Points2D.size());

      // in such a case add a new boundary
      outlineFEVect.resize(outlineFEVect.size() + 1);
      outlineFEVect.back().push_back(CurrFE);

      while (nextV != initialV) {
        bool found = false;
        for (size_t j = 0; j < BoundaryF_E.size(); j++) {
          if (InsertedE.count(j) > 0)
            continue;

          std::pair<int, int> CurrFE = BoundaryF_E[j];

          int CurrF = CurrFE.first;
          int CurrE = CurrFE.second;
          assert(CurrF >= 0);
          assert(CurrF < Connectivity2D.size());
          assert(CurrE >= 0);
          assert(CurrE < 3);
          assert(CurrE < Connectivity2D[CurrF].size());

          int V0 = Connectivity2D[CurrF][CurrE];
          int V1 = Connectivity2D[CurrF][(CurrE + 1) % 3];

          if (V0 == nextV) {
            InsertedE.insert(j);
            outlineFEVect.back().push_back(CurrFE);
            nextV = V1;
            found = true;
            break;
          }
        }
        assert(found);
      }
    }

    for (size_t i = 0; i < outlineFEVect.size(); i++) {
      outline2Vec.resize(outline2Vec.size() + 1);
      for (size_t j = 0; j < outlineFEVect[i].size(); j++) {
        int CurrF = outlineFEVect[i][j].first;
        int CurrE = outlineFEVect[i][j].second;
        int CurrV = Connectivity2D[CurrF][CurrE];
        outline2Vec.back().push_back(CurrV);
      }
    }
  }

  static void
  SavePolylines(const std::vector<std::vector<Coord2DType>> &outline2Vec,
                const std::vector<ScalarType> &strokeSize,
                const std::vector<svg::Color> &strokeColor,
                const std::vector<std::vector<Coord2DType>> LabelPos,
                const ScalarType text_size, const ScalarType border_sheet,
                const std::string &SVG_Path) {
    assert(strokeSize.size() == outline2Vec.size());
    assert(strokeColor.size() == outline2Vec.size());

    Coord2DType MinBox, MaxBox;
    GetBox(outline2Vec, MinBox, MaxBox);

    int sizeX = floor(MaxBox.X - MinBox.X + 0.5);
    int sizeY = floor(MaxBox.Y - MinBox.Y + 0.5);

    int marginX = floor(border_sheet + 0.5);
    int marginY = floor(border_sheet + 0.5);
    svg::Dimensions dimensions(sizeX + 2 * marginX, sizeY + 2 * marginY);
    svg::Document doc(SVG_Path.c_str(),
                      svg::Layout(dimensions, svg::Layout::BottomLeft));
    for (size_t i = 0; i < outline2Vec.size(); i++) {
      svg::Polyline polyline(
          svg::Stroke(strokeSize[i], strokeColor[i])); // svg::Color::Black));
      for (size_t j = 0; j < outline2Vec[i].size(); j++) {
        Coord2DType CurrP = outline2Vec[i][j];
        svg::Point p_2D(CurrP.X + marginX, CurrP.Y + marginY);
        polyline << p_2D;
      }
      doc << polyline;
    }

    for (size_t i = 0; i < LabelPos.size(); i++) {
      assert(LabelPos[i].size() >= 2);
      for (size_t j = 0; j < LabelPos[i].size(); j++) {
        std::string label = std::to_string(i);
        Coord2DType currPos = LabelPos[i][j];
        currPos.X += marginX;
        currPos.Y += marginY;
        svg::Text currL(svg::Point(currPos.X, currPos.Y), label.c_str(),
                        svg::Color::Red, svg::Font(text_size, "Verdana"));

        // try to offset to center
        ScalarType TrX = -(label.size() * text_size * 0.45) / 2.0;
        ScalarType TrY = -text_size / 2.0;
        currL.offset(svg::Point(TrX, TrY));

        doc << currL;
      }
    }

    doc.save();
  }

  static void
  CheckBorderConsistency(const std::vector<std::vector<int>> &Connectivity3D,
                         const std::vector<std::vector<int>> &Connectivity2D) {
    std::vector<std::pair<int, int>> BoundaryF_E_2D;
    GetBoundaryEdges(Connectivity2D, BoundaryF_E_2D);

    std::vector<std::pair<int, int>> BoundaryF_E_3D;
    GetBoundaryEdges(Connectivity3D, BoundaryF_E_3D);

    assert(BoundaryF_E_2D == BoundaryF_E_3D);
  }

  static void FindA_to_BMap(const std::vector<std::vector<int>> &ConnectivityA,
                            const std::vector<std::vector<int>> &ConnectivityB,
                            std::vector<std::vector<int>> &VertIdx_A_to_B) {
    VertIdx_A_to_B.clear();
    int MaxIDX = 0;
    for (size_t i = 0; i < ConnectivityA.size(); i++)
      for (size_t j = 0; j < ConnectivityA[i].size(); j++)
        MaxIDX = std::max(MaxIDX, ConnectivityA[i][j]);

    VertIdx_A_to_B.resize(MaxIDX + 1);

    for (size_t i = 0; i < ConnectivityA.size(); i++)
      for (size_t j = 0; j < ConnectivityA[i].size(); j++) {
        int IndexF = i;
        int IndexVloc = j;
        int IndexVA = ConnectivityA[IndexF][IndexVloc];

        assert(IndexVA >= 0);
        assert(IndexVA < VertIdx_A_to_B.size());

        int IndexVB = ConnectivityB[IndexF][IndexVloc];

        VertIdx_A_to_B[IndexVA].push_back(IndexVB);
      }

    // then make them unique
    for (size_t i = 0; i < VertIdx_A_to_B.size(); i++) {
      std::sort(VertIdx_A_to_B[i].begin(), VertIdx_A_to_B[i].end());
      typename std::vector<int>::iterator last =
          std::unique(VertIdx_A_to_B[i].begin(), VertIdx_A_to_B[i].end());
      VertIdx_A_to_B[i].erase(last, VertIdx_A_to_B[i].end());
      // assert(VertIdx_A_to_B[i].size()>0);
    }
  }

  //    static void Vert()
  //    {

  //    }

  static void SampleSeams(const std::vector<Coord3DType> &Points3D,
                          const std::vector<Coord2DType> &VertPos2D,
                          const std::vector<std::vector<int>> &Connectivity3D,
                          const std::vector<std::vector<int>> &Connectivity2D,
                          const ScalarType Kernel,
                          std::vector<Coord3DType> &Sample3D) {
    Sample3D.clear();

    // get the 2D boundary vertices
    std::vector<int> Boundary2DV;
    GetBoundaryVert(Connectivity2D, Boundary2DV);

    std::cout << "Sampled " << Boundary2DV.size() << " bound vertices in 2D"
              << std::endl;

    // then find seams in 3D
    // first find the ones that are boundary in 3D and 2D
    std::vector<int> Sample3DTest;
    std::set<Coord3DType> VisitedPos;
    for (size_t i = 0; i < Points3D.size(); i++) {
      if (VisitedPos.count(Points3D[i]) > 0)
        Sample3DTest.push_back(i);

      VisitedPos.insert(Points3D[i]);
    }

    // then find the ones that are border in 2D but not in 3D
    // get the 3D boundary vertices
    std::vector<int> Boundary3DV;
    GetBoundaryVert(Connectivity3D, Boundary3DV);
    std::set<int> Boundary3DVSet(Boundary3DV.begin(), Boundary3DV.end());

    // find the mapping from 2D to 3D
    std::vector<std::vector<int>> VertIdx2D_To_3D;
    FindA_to_BMap(Connectivity2D, Connectivity3D, VertIdx2D_To_3D);

    for (size_t i = 0; i < Boundary2DV.size(); i++) {
      int IndexV2D = Boundary2DV[i];
      if (VertIdx2D_To_3D[IndexV2D].size() != 1) {
        std::cout << "WARNING WRONG 2D-3D MAPPING" << std::endl;
        std::cout << "2D to 3D Mapping is " << VertIdx2D_To_3D[IndexV2D].size()
                  << " instead of 1" << std::endl;
        std::cout << "Vertex " << IndexV2D << " mapping to " << std::endl;
        for (size_t j = 0; j < VertIdx2D_To_3D[IndexV2D].size(); j++)
          std::cout << VertIdx2D_To_3D[IndexV2D][j] << std::endl;

        //                std::vector<Coord3DType> Points3DTest=Points3D;
        //                std::vector<Coord2DType> Points2DTest=VertPos2D;
        //                for (size_t
        //                j=0;j<VertIdx2D_To_3D[IndexV2D].size();j++)
        //                {
        //                    int IndexV3D=VertIdx2D_To_3D[IndexV2D][j];
        //                     Points3DTest[IndexV3D]+=Coord3DType(1,1,1);
        //                }
        //                WriteOBJ(std::string("test_debug.obj"),Points3DTest,Connectivity3D);
        //                //save by debug
        //                assert(0);
        //                WriteOBJ(std::string meshFile,
        //                             const std::vector<std::vector<ScalarType
        //                             > > &VertPos, const
        //                             std::vector<std::vector<int> >
        //                             &Connectivity)
      }
      // assert(VertIdx2D_To_3D[IndexV2D].size()==1);
      int IndexV3D = VertIdx2D_To_3D[IndexV2D][0];

      if (Boundary3DVSet.count(IndexV3D) > 0)
        continue;
      Sample3DTest.push_back(IndexV3D);
    }
    std::sort(Sample3DTest.begin(), Sample3DTest.end());
    typename std::vector<int>::iterator last =
        std::unique(Sample3DTest.begin(), Sample3DTest.end());
    Sample3DTest.erase(last, Sample3DTest.end());
    std::cout << "Sampled " << Sample3DTest.size() << " seams vertices in 3D"
              << std::endl;

    // then subsample
    std::vector<bool> DeletedSample(Sample3DTest.size(), false);
    for (size_t i = 0; i < Sample3DTest.size(); i++) {
      if (DeletedSample[i])
        continue;
      for (size_t j = 0; j < Sample3DTest.size(); j++) {
        if (DeletedSample[j])
          continue;
        if (i == j)
          continue;

        Coord3DType P0 = Points3D[Sample3DTest[i]];
        Coord3DType P1 = Points3D[Sample3DTest[j]];
        ScalarType Dist = (P1 - P0).Norm();

        if (Dist > Kernel)
          continue;
        DeletedSample[j] = true;
      }
    }
    Sample3D.clear();
    // std::cout<<"B"<<std::endl;
    for (size_t i = 0; i < Sample3DTest.size(); i++) {
      if (DeletedSample[i])
        continue;
      Sample3D.push_back(Points3D[Sample3DTest[i]]);
    }
    std::cout << "Sampled:" << Sample3D.size() << " out of "
              << Sample3DTest.size() << std::endl;
  }

  static void Vert3D_to_2D(const std::vector<Coord3DType> Points3D,
                           const std::vector<std::vector<int>> &Connectivity3D,
                           const std::vector<std::vector<int>> &Connectivity2D,
                           const std::vector<Coord3DType> &Sample3D,
                           std::vector<std::vector<int>> &VertIdx2D) {
    std::vector<std::vector<int>> VertIdx3D_To_2D;
    FindA_to_BMap(Connectivity3D, Connectivity2D, VertIdx3D_To_2D);

    std::map<Coord3DType, std::vector<int>> Coord_To_Index;
    for (size_t i = 0; i < Points3D.size(); i++)
      Coord_To_Index[Points3D[i]].push_back(i);

    std::vector<std::vector<int>> VertIdx2DTest;
    VertIdx2DTest.resize(Sample3D.size());
    for (size_t s = 0; s < Sample3D.size(); s++) {

      Coord3DType currS = Sample3D[s];
      assert(Coord_To_Index.count(currS) > 0);

      for (size_t i = 0; i < Coord_To_Index[currS].size(); i++) {
        int Index3D = Coord_To_Index[currS][i];
        assert(Index3D < VertIdx3D_To_2D.size());
        assert(VertIdx3D_To_2D[Index3D].size() > 0);
        std::vector<int> Index2D = VertIdx3D_To_2D[Index3D];
        VertIdx2DTest[s].insert(VertIdx2DTest[s].end(), Index2D.begin(),
                                Index2D.end());
      }
    }

    // then make them unique
    for (size_t i = 0; i < VertIdx2DTest.size(); i++) {
      std::sort(VertIdx2DTest[i].begin(), VertIdx2DTest[i].end());
      typename std::vector<int>::iterator last =
          std::unique(VertIdx2DTest[i].begin(), VertIdx2DTest[i].end());
      VertIdx2DTest[i].erase(last, VertIdx2DTest[i].end());
      // std::cout<<VertIdx2D[i].size()<<std::endl;
    }

    VertIdx2D.clear();
    // erase the unique one for darts
    for (size_t i = 0; i < VertIdx2DTest.size(); i++) {
      if (VertIdx2DTest[i].size() < 2)
        continue;
      VertIdx2D.push_back(VertIdx2DTest[i]);
    }

    //        std::cout<<"de: "<<std::endl;
    //        for (size_t i=0;i<VertIdx2D.size();i++)
    //        {
    //            std::cout<<VertIdx2D[i].size()<<std::endl;
    //            assert(VertIdx2D[i].size()>=2);
    //        }
  }

  static bool
  RetrievePosition(const std::vector<std::vector<int>> &outVertIdx,
                   const std::vector<std::vector<Coord2DType>> &Outline2D,
                   const int &VertIdx, Coord2DType &MappedPos) {
    assert(outVertIdx.size() == Outline2D.size());
    for (size_t i = 0; i < outVertIdx.size(); i++) {
      // the vertices are replicated at the end
      assert(outVertIdx[i].size() <= Outline2D[i].size());
      for (size_t j = 0; j < outVertIdx[i].size(); j++) {
        if (outVertIdx[i][j] == VertIdx) {
          MappedPos = Outline2D[i][j];
          return true;
        }
      }
    }
    return false;
  }

  static Coord2DType
  ClosestPoint(const Coord2DType &ToProjPos,
               const std::vector<std::vector<Coord2DType>> &Outline2D) {
    ScalarType minD = std::numeric_limits<ScalarType>::max();
    Coord2DType BestP(0, 0);
    for (size_t i = 0; i < Outline2D.size(); i++)
      for (size_t j = 0; j < Outline2D[i].size(); j++) {
        int size = Outline2D[i].size();
        Geo::Point2<ScalarType> Clos = ClosestPointSegment2D(
            ToProjPos, Outline2D[i][j], Outline2D[i][(j + 1) % size]);
        ScalarType testDist = (Clos - ToProjPos).Norm();
        if (testDist > minD)
          continue;
        minD = testDist;
        BestP = Clos;
      }
    return BestP;
  }

  static void Project(const std::vector<std::vector<Coord2DType>> &TargetProj,
                      std::vector<std::vector<Coord2DType>> &Pos) {
    for (size_t i = 0; i < Pos.size(); i++)
      for (size_t j = 0; j < Pos[i].size(); j++)
        Pos[i][j] = ClosestPoint(Pos[i][j], TargetProj);
  }

public:
  struct SVGParameters {
    ScalarType scaleVal;
    ScalarType border_size;
    ScalarType border_sheet;
    ScalarType text_size;
    size_t text_dist;
    ScalarType strokeCut;
    ScalarType strokeIntern;
    std::string out_file;
    bool add_calibration_quad;
    bool add_ruling_lines;
    bool rearrange;

    SVGParameters() {
      scaleVal = 2.83;
      border_size = 5;
      border_sheet = 10;
      text_size = 2.5;
      text_dist = 1;
      strokeCut = 0.5;
      strokeIntern = 0.5;
      out_file = std::string("outSVG.svg");
      add_calibration_quad = true;
      rearrange = false;
      add_ruling_lines = true;
    }
  };

  static void Translate(std::vector<Geo::Point2<ScalarType>> &Polyline,
                        const Geo::Point2<ScalarType> &Tra) {
    for (size_t i = 0; i < Polyline.size(); i++)
      Polyline[i] = Polyline[i] + Tra;
  }

  static void
  ExportPolyline(const std::vector<std::vector<ScalarType>> &VertPos3D,
                 const std::vector<std::vector<ScalarType>> &VertPos2D,
                 const std::vector<std::vector<int>> &Connectivity3D,
                 const std::vector<std::vector<int>> &Connectivity2D,
                 // const std::vector<std::pair<int,int> > &RulingP,
                 SVGParameters Param = SVGParameters()) {

    // INITIAL CHECK
    assert(Connectivity3D.size() == Connectivity2D.size());
    // CheckBorderConsistency(Connectivity3D,Connectivity2D);

    // POINTS CONVERSION
    std::vector<Coord3DType> Points3D;
    for (size_t v = 0; v < VertPos3D.size(); v++) {
      assert(VertPos3D[v].size() == 3);
      Points3D.push_back(
          Coord3DType(VertPos3D[v][0], VertPos3D[v][1], VertPos3D[v][2]));
    }

    std::vector<Coord2DType> Points2D;
    for (size_t v = 0; v < VertPos2D.size(); v++) {
      assert(VertPos2D[v].size() == 2);
      Points2D.push_back(Coord2DType(VertPos2D[v][0] * Param.scaleVal,
                                     VertPos2D[v][1] * Param.scaleVal));
    }

    // GET OUTLINES
    std::vector<std::vector<int>> outline2VIdx;
    std::vector<std::vector<std::pair<int, int>>> outlineFEVect;
    GetOutLines(Points3D, Points2D, Connectivity3D, Connectivity2D,
                outline2VIdx, outlineFEVect);
    std::cout << "Found " << outline2VIdx.size() << " outlines" << std::endl;

    // TRANSFORM INTO 2D COORDINATES
    assert(outline2VIdx.size() == outlineFEVect.size());
    std::vector<std::vector<Coord2DType>> Outline2D;
    Outline2D.resize(outline2VIdx.size());
    for (size_t i = 0; i < outline2VIdx.size(); i++) {
      for (size_t j = 0; j < outline2VIdx[i].size(); j++) {
        int IndexV = outline2VIdx[i][j];
        Coord2DType Pos2D = Points2D[IndexV];
        Outline2D[i].push_back(Pos2D);
      }
      Outline2D[i].push_back(Outline2D[i][0]);
    }
    std::map<Geo::Point2<ScalarType>, int> PointToOutline;
    for (size_t i = 0; i < Outline2D.size(); i++)
      for (size_t j = 0; j < Outline2D[i].size(); j++)
        PointToOutline[Outline2D[i][j]] = i;

    // FIND LABELS
    // find label pos in 3D
    std::vector<Coord3DType> LabelSamples;
    std::vector<std::vector<int>> LabelIdx2D;

    if ((Param.text_size >= 0) && (Param.text_dist > 0)) {
      // SampleSeams(Points3D,Points2D,Connectivity3D,Connectivity2D,
      //             (Param.border_size*Param.text_dist)/Param.scaleVal,LabelSamples);
      SampleSeams(Points3D, Points2D, Connectivity3D, Connectivity2D,
                  (Param.border_size * Param.text_dist * Param.scaleVal),
                  LabelSamples);
      // map in 2D

      Vert3D_to_2D(Points3D, Connectivity3D, Connectivity2D, LabelSamples,
                   LabelIdx2D);
      // check that are on seams
      for (size_t i = 0; i < LabelIdx2D.size(); i++)
        assert(LabelIdx2D[i].size() >= 2);
    }

    // COMPUTE THE PACK IN 2D
    Geo::OutlinePacker<ScalarType> Pack;
    // Pack.Pack(Outline2D,Connectivity2D,Param.border_size);

    std::vector<Coord2DType> Translation;
    // std::vector<std::vector<Coord2DType> > Polylines;

    if (Param.rearrange) {
      Pack.GetTranslation(Outline2D, Translation,
                          Param.border_size * Param.scaleVal);

      for (size_t i = 0; i < Outline2D.size(); i++) {
        Translate(Outline2D[i], Translation[i]);
      }
    }

    // translate labels
    std::vector<std::vector<Coord2DType>> LabelPos2D;

    if ((Param.text_size >= 0) && (Param.text_dist > 0)) {
      LabelPos2D.resize(LabelIdx2D.size());
      for (size_t i = 0; i < LabelIdx2D.size(); i++)
        for (size_t j = 0; j < LabelIdx2D[i].size(); j++) {
          Coord2DType currPosLabel;
          bool found = RetrievePosition(outline2VIdx, Outline2D,
                                        LabelIdx2D[i][j], currPosLabel);
          // assert(found);
          if (!found)
            std::cout << "WARNING WRONG LABEL POSITION" << std::endl;
          else
            LabelPos2D[i].push_back(currPosLabel);
        }
      // check that are on seams
      std::vector<std::vector<Coord2DType>> LabelPos2DSwap;
      for (size_t i = 0; i < LabelPos2D.size(); i++) {
        if (LabelPos2D[i].size() < 2) {
          std::cout << "WARNING WRONG LABEL COUNT" << std::endl;
          continue;
        }
        LabelPos2DSwap.push_back(LabelPos2D[i]);
        // assert(LabelPos2D[i].size()>=2);
      }
      LabelPos2D = LabelPos2DSwap;
      std::cout << "Assembled " << LabelPos2D.size() << " labels" << std::endl;

      // SNAP THE LABEL IN THE MIDDLE OF THE BOUNDARY
      std::vector<std::vector<Coord2DType>> MiddleOffSetted;
      CreateOffsetBoundary(Outline2D, MiddleOffSetted,
                           (Param.scaleVal * Param.border_size) / 2);
      Project(MiddleOffSetted, LabelPos2D);
    }

    std::vector<ScalarType> strokeSize;
    std::vector<svg::Color> strokeColor;

    if (Param.border_size > 0) {
      strokeSize = std::vector<ScalarType>(
          Outline2D.size(), Param.strokeIntern); //*Param.scaleVal
      strokeColor = std::vector<svg::Color>(Outline2D.size(), svg::Color::Red);
    } else {
      strokeSize = std::vector<ScalarType>(Outline2D.size(),
                                           Param.strokeCut); // Param.scaleVal);
      strokeColor =
          std::vector<svg::Color>(Outline2D.size(), svg::Color::Black);
    }
    // ADD THE LAST BORDER
    std::vector<std::vector<Coord2DType>> FinalOffSetted;

    if (Param.border_size > 0) {
      CreateOffsetBoundary(Outline2D, FinalOffSetted,
                           Param.scaleVal * Param.border_size, true);

      for (size_t i = 0; i < FinalOffSetted.size(); i++)
        FinalOffSetted[i].push_back(FinalOffSetted[i][0]);

      // std::cout<<OffSetted.size()<<std::endl;
      Outline2D.insert(Outline2D.end(), FinalOffSetted.begin(),
                       FinalOffSetted.end());
      strokeSize.resize(Outline2D.size(), Param.strokeCut); //*Param.scaleVal
      strokeColor.resize(Outline2D.size(), svg::Color::Black);
    }

    if (Param.add_calibration_quad) {
      // std::cout<<"ADDING CALIBRATION QUAD"<<std::endl;
      Geo::Box2<ScalarType> BB2D;
      for (size_t i = 0; i < Outline2D.size(); i++)
        for (size_t j = 0; j < Outline2D[i].size(); j++)
          BB2D.Add(Outline2D[i][j]);

      // Geo::Point2<ScalarType> MinP=BB2D.Min+Geo::Point2<ScalarType>(10,10);
      Geo::Point2<ScalarType> MinP = BB2D.Max; // Geo::Point2<ScalarType>(10,10);
      Outline2D.resize(Outline2D.size() + 1);
      strokeSize.resize(Outline2D.size(),
                        Param.strokeIntern); //*Param.scaleVal*
      strokeColor.resize(Outline2D.size(), svg::Color::Black);
      Outline2D.back().push_back(MinP);
      Outline2D.back().push_back(
          MinP + Geo::Point2<ScalarType>(10 * Param.scaleVal, 0));
      Outline2D.back().push_back(
          MinP +
          Geo::Point2<ScalarType>(10 * Param.scaleVal, 10 * Param.scaleVal));
      Outline2D.back().push_back(
          MinP + Geo::Point2<ScalarType>(0, 10 * Param.scaleVal));
      Outline2D.back().push_back(MinP + Geo::Point2<ScalarType>(0, 0));
    }
    // if (Param.add_ruling_lines)
    // {
    //     for (size_t i=0;i<RulingP.size();i++)
    //     {
    //         int IndexV0=RulingP[i].first;
    //         int IndexV1=RulingP[i].second;
    //         Geo::Point2<ScalarType> P0_2D=Points2D[IndexV0];
    //         Geo::Point2<ScalarType> P1_2D=Points2D[IndexV1];
    //         std::vector<Geo::Point2<ScalarType> > RulingL;
    //         RulingL.push_back(P0_2D);
    //         RulingL.push_back(P1_2D);

    //         assert(PointToOutline.count(P0_2D)>0);
    //         int IndexP=PointToOutline[P0_2D];

    //         if (Param.rearrange)
    //             Translate(RulingL,Translation[IndexP]);

    //         Outline2D.resize(Outline2D.size()+1);
    //         strokeSize.resize(Outline2D.size(),Param.strokeIntern);//*Param.scaleVal*
    //         strokeColor.resize(Outline2D.size(),svg::Color::Red);
    //         Outline2D.back().push_back(RulingL[0]);
    //         Outline2D.back().push_back(RulingL[1]);
    //     }
    // }
    std::cout << "Outline 2D size:" << Outline2D.size() << std::endl;
    std::cout << "strokeSize size:" << strokeSize.size() << std::endl;
    std::cout << "strokeColor size:" << strokeColor.size() << std::endl;
    // write everything
    SavePolylines(Outline2D, strokeSize, strokeColor, LabelPos2D,
                  Param.text_size * Param.scaleVal,
                  Param.scaleVal * Param.border_sheet, Param.out_file);
  }

  static void
  ExportPolyline(const std::vector<Geo::Point3<ScalarType>> &VertPos3D,
                 const std::vector<Geo::Point2<ScalarType>> &VertPos2D,
                 const std::vector<std::vector<int>> &Connectivity3D,
                 const std::vector<std::vector<int>> &Connectivity2D,
                 // const std::vector<std::pair<int,int> > &RulingP,
                 SVGParameters Param = SVGParameters()) {
    assert(VertPos3D.size() == VertPos2D.size());
    assert(Connectivity3D.size() == Connectivity2D.size());
    std::vector<std::vector<ScalarType>> VertPos3D_Vect, VertPos2D_Vect;
    VertPos3D_Vect.resize(VertPos3D.size());
    VertPos2D_Vect.resize(VertPos2D.size());

    for (size_t i = 0; i < VertPos3D.size(); i++) {
      VertPos3D_Vect[i].push_back(VertPos3D[i].X);
      VertPos3D_Vect[i].push_back(VertPos3D[i].Y);
      VertPos3D_Vect[i].push_back(VertPos3D[i].Z);

      VertPos2D_Vect[i].push_back(VertPos2D[i].X);
      VertPos2D_Vect[i].push_back(VertPos2D[i].Y);
      // VertPos2D[i].push_back(SolvedVertPos[i].Z);
    }

    ExportPolyline(VertPos3D_Vect,
                   VertPos2D_Vect,
                   Connectivity3D,
                   Connectivity2D,
                   Param);
  }
};

#endif
