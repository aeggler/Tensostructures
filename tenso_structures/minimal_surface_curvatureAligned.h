#ifndef LIBIGL_EXAMPLE_PROJECT_MINIMAL_SURFACE_CURVATUREALIGNED_H
#define LIBIGL_EXAMPLE_PROJECT_MINIMAL_SURFACE_CURVATUREALIGNED_H

#include "progress_log.h"
#include "cotangent.h"
#include "point3.h"
#include <cassert>
#include <cstddef>
#include <gurobi_c++.h>
#include <igl/per_vertex_normals.h>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
// #include "utensils.h"
#include <unordered_set>
#include "igl/writeOBJ.h"
using namespace Eigen;
using namespace std;

struct BoundaryData {
    std::vector<bool> isLoop;
    std::vector<std::vector<int>>
            orderedPatches; // Each vector is one boundary patch
};

// Construct ordered boundary patches (to be called once)
BoundaryData constructOrderedBoundaries(
        const std::vector<std::pair<int, int>> &boundaryEdges) {

    BoundaryData result;

    if (boundaryEdges.empty())
        return result;

    // Build adjacency list from edges
    std::unordered_map<int, std::vector<int>> adjacency;
    for (const auto &edge : boundaryEdges) {
        adjacency[edge.first].push_back(edge.second);
        adjacency[edge.second].push_back(edge.first);
    }

    // Track vertices we've already assigned to boundary patches
    std::unordered_set<int> processedVertices;

    // Keep finding boundary patches until all edges are accounted for
    while (processedVertices.size() < adjacency.size()) {
        // Find an unprocessed vertex with one or two neighbors (boundary endpoint
        // or part of a boundary)
        int startVertex = -1;
        for (const auto &[vertex, neighbors] : adjacency) {
            if (processedVertices.find(vertex) == processedVertices.end() &&
                (neighbors.size() == 1 || neighbors.size() == 2)) {
                startVertex = vertex;
                // Prefer vertices with one neighbor (definite endpoints)
                if (neighbors.size() == 1)
                    break;
            }
        }

        // If no suitable vertex found, we might have a closed loop or we're done
        if (startVertex == -1) {
            // Look for any unprocessed vertex to handle closed loops
            for (const auto &[vertex, neighbors] : adjacency) {
                if (processedVertices.find(vertex) == processedVertices.end()) {
                    startVertex = vertex;
                    break;
                }
            }

            // If still no vertex found, we're done
            if (startVertex == -1)
                break;
        }

        // Start a new boundary patch
        std::vector<int> currentPatch;
        currentPatch.push_back(startVertex);
        processedVertices.insert(startVertex);

        // Traverse in one direction
        int current = startVertex;
        bool foundNext = true;

        while (foundNext) {
            foundNext = false;
            for (int neighbor : adjacency[current]) {
                if (processedVertices.find(neighbor) == processedVertices.end()) {
                    currentPatch.push_back(neighbor);
                    processedVertices.insert(neighbor);
                    current = neighbor;
                    foundNext = true;
                    break;
                }
            }
        }

        // If our start vertex had more than one neighbor, we need to trace in the
        // other direction too
        if (adjacency[startVertex].size() > 1) {
            std::vector<int> reversePatch;

            // Find the other direction neighbor that we didn't process
            for (int neighbor : adjacency[startVertex]) {
                // Skip neighbors we've already processed
                if (processedVertices.find(neighbor) != processedVertices.end())
                    continue;

                current = neighbor;
                reversePatch.push_back(neighbor);
                processedVertices.insert(neighbor);

                // Traverse in reverse direction
                foundNext = true;
                while (foundNext) {
                    foundNext = false;
                    for (int nextNeighbor : adjacency[current]) {
                        if (processedVertices.find(nextNeighbor) ==
                            processedVertices.end()) {
                            reversePatch.push_back(nextNeighbor);
                            processedVertices.insert(nextNeighbor);
                            current = nextNeighbor;
                            foundNext = true;
                            break;
                        }
                    }
                }
                break;
            }

            // Prepend reverse patch to current patch (in reverse order)
            if (!reversePatch.empty()) {
                std::vector<int> completePatch;
                completePatch.reserve(reversePatch.size() + currentPatch.size());

                // Add reverse patch in reverse order
                for (auto it = reversePatch.rbegin(); it != reversePatch.rend(); ++it) {
                    completePatch.push_back(*it);
                }

                // Add current patch
                completePatch.insert(completePatch.end(), currentPatch.begin(),
                                     currentPatch.end());

                // Update current patch
                currentPatch = std::move(completePatch);
            }
        }

        // Only add non-empty patches
        if (!currentPatch.empty()) {
            result.orderedPatches.push_back(std::move(currentPatch));
        }
    }
    for(int i = 0; i < result.orderedPatches.size(); i++){
        auto patch = result.orderedPatches[i];
        bool isLoop = adjacency[patch.front()].size() == 2 &&
                      adjacency[patch.back()].size() == 2 &&
                      std::find(adjacency[patch.back()].begin(), adjacency[patch.back()].end(), patch.front()) != adjacency[patch.back()].end();
        result.isLoop.push_back(isLoop);
    }


    return result;
}

std::vector<int> selectEveryNthBoundaryVertex(const BoundaryData &boundaryData,
                                              int n) {

    if (n <= 0)
        return {};

    std::vector<int> result;

    // Process each boundary patch separately
    for (const auto &patch : boundaryData.orderedPatches) {
        for (size_t i = 0; i < patch.size(); i += n) {
            result.push_back(patch[i]);
        }
    }

    return result;
}

// Helper function to recursively add midpoints
void addMidpointsRecursive(const std::vector<int> &patch,
                           std::vector<size_t> &pointIndices,
                           int remainingLevels,
                           std::unordered_set<int> &sampledVertices,
                           std::vector<int> &result) {

    if (remainingLevels <= 0)
        return;

    // Make a copy of the current indices before adding new ones
    std::vector<size_t> currentIndices = pointIndices;

    // New indices vector to collect the midpoints for this level
    std::vector<size_t> newIndices;
    size_t patchSize = patch.size();

    auto circularDistance = [patchSize](size_t a, size_t b) -> size_t {
        return (b + patchSize - a) % patchSize;
    };

    auto circularMidpoint = [patchSize](size_t a, size_t b) -> size_t {
        size_t dist = (b + patchSize - a) % patchSize;
        return (a + dist / 2) % patchSize;
    };


    // Generate midpoints between consecutive points
    for (size_t i = 0; i < currentIndices.size() - 1; i++) {
        size_t start = currentIndices[i];
        size_t end = currentIndices[i + 1];

        // Skip if they're adjacent points
        if (circularDistance(start, end) <= 1)
            continue;

        // Calculate midpoint index
        size_t mid = circularMidpoint(start, end);
        int midVertex = patch[mid];

//        // Add the midpoint to our results if not already included
        if (sampledVertices.find(midVertex) == sampledVertices.end()) {
//            cout<<"MID VERTEX: "<<midVertex<<endl;
            result.push_back(midVertex);
            sampledVertices.insert(midVertex);
        }

        if (sampledVertices.find(midVertex) == sampledVertices.end()) {
//            std::cout << "MID VERTEX: " << midVertex << std::endl;
            result.push_back(midVertex);
            sampledVertices.insert(midVertex);
        }

        newIndices.push_back(mid);

    }

    // Merge the new midpoints into the original pointIndices array
    // We need to maintain sorted order for the next recursion level
    if (!newIndices.empty()) {
        std::vector<size_t> mergedIndices;
        mergedIndices.reserve(currentIndices.size() + newIndices.size());

        // Merge the two sorted arrays
        std::merge(currentIndices.begin(), currentIndices.end(), newIndices.begin(),
                   newIndices.end(), std::back_inserter(mergedIndices));

        // Update the pointIndices for the next recursion level
        pointIndices = mergedIndices;

        // Continue to the next level
        addMidpointsRecursive(patch, pointIndices, remainingLevels - 1,
                              sampledVertices, result);
    }
}


// Modified function for logarithmic boundary sampling
std::vector<int> logarithmicBoundarySampling(const BoundaryData &boundaryData,
                                             int level,
                                             const std::set<int> &cornerSet) {

    if (level < 0)
        return {};

    std::vector<int> result;
    std::unordered_set<int> sampledVertices;

    // First, include all corner vertices
    for (const auto &patch : boundaryData.orderedPatches) {
        for (int vertex : patch) {
            if (cornerSet.find(vertex) != cornerSet.end()) {
                if (sampledVertices.find(vertex) == sampledVertices.end()) {
                    result.push_back(vertex);
//                    cout<<"corner vertex "<<vertex<<endl;
                    sampledVertices.insert(vertex);
                }
            }
        }
    }

    // Process each boundary patch separately for midpoint sampling
    int count = 0 ;
    for (const auto &patch : boundaryData.orderedPatches) {
//        cout<<count<<" patch size "<<patch.size()<<endl;
        count++;
        // Find segments between corners within this patch
        std::vector<std::pair<int, int>> segments;
        std::vector<int> cornerIndices;

        // Identify corners in this patch
        for (size_t i = 0; i < patch.size(); i++) {
            if (cornerSet.find(patch[i]) != cornerSet.end()) {
                cornerIndices.push_back(i);
//                cout<<"corner index "<<i<<endl;
            }
        }

        // If no corners found, treat the whole patch as one segment
        if (cornerIndices.empty()) {
//            cout<<"no corners found "<<endl;

            if (!patch.empty()) {
//                cout<<"adding whole patch "<<patch.size()<<endl;
                segments.push_back({0, static_cast<int>(patch.size()) - 1});
            }
        } else {
            if(boundaryData.isLoop[count-1]){// we want to merge first and last into one
                // Add segments between consecutive corners
                for (size_t i = 0; i < cornerIndices.size() - 1; i++) {
//                    cout<<"adding segment "<<cornerIndices[i]<<" "<<cornerIndices[i+1]<<endl;
                    segments.push_back({cornerIndices[i], cornerIndices[i + 1]});
                }

                // Add segment from last corner to first conrer since we are in a loop!
                if (cornerIndices.back() < static_cast<int>(patch.size()) - 1) {
//                    cout<<"adding last segment "<<cornerIndices.back()<<" "<<-cornerIndices[0]<<endl;
                    segments.push_back(
                            {cornerIndices.back(), -cornerIndices[0]});
                }
            }
            else{
//                cout<<"found some corners "<<cornerIndices.size()<<endl;
                // Add segment from patch start to first corner if needed
                if (cornerIndices[0] > 0) {
                    segments.push_back({0, cornerIndices[0]});
//                    cout<<"starting in the middle "<<cornerIndices[0]<<endl;
                }

                // Add segments between consecutive corners
                for (size_t i = 0; i < cornerIndices.size() - 1; i++) {
//                    cout<<"adding segment "<<cornerIndices[i]<<" "<<cornerIndices[i+1]<<endl;
                    segments.push_back({cornerIndices[i], cornerIndices[i + 1]});
                }

                // Add segment from last corner to patch end if needed
                if (cornerIndices.back() < static_cast<int>(patch.size()) - 1) {
//                    cout<<"adding last segment "<<cornerIndices.back()<<" "<<patch.size()-1<<endl;
                    segments.push_back(
                            {cornerIndices.back(), static_cast<int>(patch.size()) - 1});
                }
            }

        }

        // Apply logarithmic sampling to each segment
        for (const auto &segment : segments) {
            int start = segment.first;
            int end = segment.second;
            std::vector<size_t> pointIndices;

            if (end >= 0) {
                // Normal segment
                if (end <= start) continue;
                pointIndices = {static_cast<size_t>(start), static_cast<size_t>(end)};
            } else {
//                cout<<"we are in the wrapped segment "<<endl;
                // Wrapped segment
                end = -end;
                pointIndices = {static_cast<size_t>(start), static_cast<size_t>(end)};

            }


            // Add midpoints recursively based on level
            addMidpointsRecursive(patch, pointIndices, level, sampledVertices,
                                  result);
        }
    }
    //
    return result;
}

template <class ScalarType> class MinimalSurfaceSolverCurvAligned {
public:
    ScalarType MinSolutionGap;
    ScalarType TimeLimit;
    // NEW: Gurobi threads (0: Gurobi decides, all the cores; before 2)
    int Threads = 0;
    // NEW (warm start): positions of the anchors of the previous solve; the
    // closest boundary vertices are given to Gurobi as starting anchors (only
    // the start: same model, same optimum)
    std::vector<Geo::Point3<ScalarType>> WarmAnchorPos;
    ScalarType SmoothVal = 5;
    bool removeDistanceThereshold = true;
    enum SubSampleMode { SS_Interval, SS_Logaritmic, SS_Balanced };

    SubSampleMode SMode;
    int SubSamplRatio;
    bool userFixAnchorPoints;

private:
    std::vector<Geo::Point3<ScalarType>> &VertPos;
    std::vector<Geo::Point3<ScalarType>> VertPosTarget;

    std::vector<std::vector<int>> &Faces;

    std::vector<Geo::Point3<ScalarType>> SolvedPos;
    std::vector<int> Fixed;
    std::vector<int> manualFixed;
    std::vector<std::vector<Index>> boundaryL;
    MatrixXi subF;
    MatrixXd subV;
    bool FixAnchor;
    bool UseCotangent;
    bool SecondStepWeight;
    bool secondIterationOpt, secondIterationOptPerform;
    VectorXi fixedVert;

    int MinAnchor, MaxAnchor;
    ScalarType WeightTolW;
    ScalarType DistW;
    ScalarType UseAnchorW;
    ScalarType cotanWeightFactor;
    ScalarType prevAnchorW;
    ScalarType MaxD, MaxDBoundary;

    ScalarType MinForce;
    ScalarType MaxForce;
    ScalarType MinIntW;
    ScalarType MaxIntW;
    ScalarType MinDist;
    // InterpLapType ILapType;
    std::set<int> cornerSet;
    std::set<int> boundarySet;
    std::vector<std::pair<int, int>> boundaryEdgeList;
    std::map<int, int> boundToFullIdx, fullToBoundIdx;

    // from the results
    ScalarType MaxDist;
    ScalarType maxDistBound;
    double distortionError;
    double anchorError;
    double dError;
    int totalAnchorInObjFunction;
    double totalDistortionErrorInObjFunction;
    double totalDErrorInObjFunction;

    // for fast n-th iteration
    BoundaryData boundaryData;

    std::vector<std::vector<std::pair<int, ScalarType>>> VertLaplW;
    std::map<std::pair<int, int>, int> EdgeIdx;

    ScalarType SumWeight(const int &IndexV) {
        assert(IndexV >= 0);
        assert(IndexV < VertPos.size());
        ScalarType SumW = 0;
        for (size_t i = 0; i < VertLaplW[IndexV].size(); i++)
            SumW += VertLaplW[IndexV][i].second;
        return SumW;
    }
    int VertexVariable(const int &IndexV, const int &IndexC) {
        assert(IndexV >= 0);
        assert(IndexV < VertPos.size());
        assert(IndexC >= 0);
        assert(IndexC < 3);
        int IndexVar = IndexV * 3 + IndexC;
        return IndexVar;
    }

    void VertexComponent(const int &IndexVariable, int &IndexV, int &IndexC) {
        IndexV = IndexVariable / 3;
        IndexC = IndexVariable % 3;
    }

    int NumVertexVariables() { return (VertPos.size() * 3); }

    void InitLaplacianConstraint() {
        cout << "STEP 0" << endl;

        std::vector<std::vector<ScalarType>> CotWeight;
        Geo::CotangentWeightTriMesh(VertPosTarget, Faces, CotWeight);

        cout << "STEP 1" << endl;

        assert(CotWeight.size() == Faces.size());
        // save cotangent per edge
        std::map<std::pair<int, int>, ScalarType> EdgeCtg;
        for (size_t i = 0; i < Faces.size(); i++)
            for (size_t j = 0; j < Faces[i].size(); j++) {
                int IndexV0 = Faces[i][j];
                int IndexV1 = Faces[i][(j + 1) % Faces[i].size()];
                std::pair<int, int> Key(std::min(IndexV0, IndexV1),
                                        std::max(IndexV0, IndexV1));
                EdgeCtg[Key] = CotWeight[i][j];
                //                assert(CotWeight[i][j] > 0);
            }
        cout << "STEP 2" << endl;

        std::vector<bool> IsB;
        Geo::getBorderVert(Faces, IsB);
        VertLaplW.clear();
        VertLaplW.resize(VertPos.size());
        assert(IsB.size() == VertPos.size());
        for (size_t i = 0; i < Faces.size(); i++)
            for (size_t j = 0; j < Faces[i].size(); j++) {
                int IndexV0 = Faces[i][j];
                int IndexV1 = Faces[i][(j + 1) % Faces[i].size()];
                ScalarType CurrW = 1;
                if (UseCotangent) {
                    std::pair<int, int> Key(std::min(IndexV0, IndexV1),
                                            std::max(IndexV0, IndexV1));
                    assert(EdgeCtg.count(Key) > 0);
                    CurrW = EdgeCtg[Key];
                }

                ScalarType AdjustedW0 = CurrW;
                ScalarType AdjustedW1 = CurrW;

                if (secondIterationOpt && fixedVert(IndexV1) == 1) {
                    AdjustedW0 *= cotanWeightFactor;
                }

                if (secondIterationOpt && fixedVert(IndexV0) == 1)
                    AdjustedW1 *= cotanWeightFactor;

                if (!IsB[IndexV0]) {
                    VertLaplW[IndexV0].push_back(
                            std::pair<int, ScalarType>(IndexV1, AdjustedW0));
                }
                if (!IsB[IndexV1]) {
                    VertLaplW[IndexV1].push_back(
                            std::pair<int, ScalarType>(IndexV0, AdjustedW1));
                }
            }
        cout << "STEP 3" << endl;

        std::vector<std::pair<int, int>> BorderE;
        Geo::getBorderEdges(Faces, BorderE);
        for (size_t i = 0; i < BorderE.size(); i++) {
            int IndexV0 = BorderE[i].first;
            int IndexV1 = BorderE[i].second;
            ScalarType CurrW = 1;
            if (UseCotangent) {
                std::pair<int, int> Key(std::min(IndexV0, IndexV1),
                                        std::max(IndexV0, IndexV1));
                assert(EdgeCtg.count(Key) > 0);
                CurrW = EdgeCtg[Key];
            }
            VertLaplW[IndexV0].push_back(std::pair<int, ScalarType>(IndexV1, 1));
            VertLaplW[IndexV1].push_back(std::pair<int, ScalarType>(IndexV0, 1));
        }
        cout << "STEP 4" << endl;

        // FIX: the cotangent weights are negative for obtuse angles: on very
        // obtuse or degenerate triangles the sum around a vertex can be <= 0
        // (or NaN), and the assert SumW > 0 failed. For those vertices only,
        // uniform weights (the other vertices are unchanged)
        int NumUniform = 0;
        for (size_t i = 0; i < VertLaplW.size(); i++) {
            ScalarType SumW = 0;
            for (size_t n = 0; n < VertLaplW[i].size(); n++)
                SumW += VertLaplW[i][n].second;
            if (SumW > 1e-12)
                continue;
            for (size_t n = 0; n < VertLaplW[i].size(); n++)
                VertLaplW[i][n].second = 1;
            NumUniform++;
        }
        if (NumUniform > 0)
            cout << "WARNING: " << NumUniform
                 << " vertices with non positive cotangent weights (obtuse or "
                    "degenerate triangles): uniform weights there"
                 << endl;
    }

    void InitEdgeIdx() {
        int CurrIdx = 0;
        for (size_t i = 0; i < Faces.size(); i++)
            for (size_t j = 0; j < Faces[i].size(); j++) {
                int IndexV0 = Faces[i][j];
                int IndexV1 = Faces[i][(j + 1) % Faces[i].size()];
                std::pair<int, int> EdgeK(std::min(IndexV0, IndexV1),
                                          std::max(IndexV0, IndexV1));
                if (EdgeIdx.count(EdgeK) == 0) {
                    EdgeIdx[EdgeK] = CurrIdx;
                    CurrIdx++;
                }
            }
    }

    // bounding box diagonal used to
    // tune weights and constraints
    ScalarType BBdiag;

    // vert position variables
    std::vector<GRBVar> x;
    // tolerance distance variable
    std::vector<GRBVar> d;
    // boolean variables for the anchors
    std::vector<GRBVar> b;
    // inteerpolation weights optimized
    std::vector<std::vector<GRBVar>> IWeights;
    // force variables
    std::vector<GRBVar> f;
    // height adjustment per variable on the boundary
    std::vector<GRBVar> t;
    // Final per edge tension
    std::map<std::pair<int, int>, ScalarType> PerEdgeTens;

    // the quadratic objective
    GRBQuadExpr objective;
    bool useQuadConstr = false;

    void ResetGRBVariables() {
        x.clear();
        d.clear();
        b.clear();
        IWeights.clear();
        f.clear();
    }
    // NEW: indicator constraint "anchor of IndexV == BinVal -> Expr Sense Rhs".
    // In the second iteration the anchors are fixed (fixedVert): the
    // constraint is added as a plain one when active, skipped otherwise (same
    // model, but continuous: before Gurobi kept binaries and indicators, and
    // on large meshes the barrier failed and the time limit was reached
    // without any solution)
    void AddIndicator(GRBModel &model, int IndexV, GRBVar &BVar, int BinVal,
                      const GRBLinExpr &Expr, char Sense, double Rhs,
                      const std::string &Name) {
        if (secondIterationOpt) {
            assert(IndexV < fixedVert.size());
            if (fixedVert(IndexV) == BinVal)
                model.addConstr(Expr, Sense, Rhs, Name);
            return;
        }
        model.addGenConstrIndicator(BVar, BinVal, Expr, Sense, Rhs, Name);
    }

    void keepFixedPointPositionInFirstIterationConstraint(GRBModel &model){
//        cout<<"keep fixed point position in first iteration constraint"<<endl;
        for (auto i : boundarySet) { // iterate over full indices, get limited ones
            for(int j = 0; j<3; j++){
                int idxV = i;
//                cout<<idxV<<" idxV "<<VertPosTarget.size()<<endl;
                int idx= VertexVariable(idxV,j);
//                cout<<idx<<" idx "<<endl;g
//                cout<<fullToBoundIdx[idxV]<<" fullToBoundIdx "<<endl;
                ScalarType CurrVal = VertPosTarget[idxV].V(j);

                // model.addGenConstrIndicator(b[fullToBoundIdx[idxV]], 1, x[idx]== CurrVal, "keep_pos" + std::to_string(i) + "_" + std::to_string(j));
                AddIndicator(model, idxV, b[fullToBoundIdx[idxV]], 1, x[idx],
                             GRB_EQUAL, CurrVal,
                             "keep_pos" + std::to_string(i) + "_" + std::to_string(j));
            }
        }

    }

    void InitVertPosVariables(GRBModel &model,
                              const std::set<int> &Fixed = std::set<int>()) {
        std::vector<Geo::Point3<ScalarType>> currPosition = SolvedPos;

        MatrixXd tempV;
        MatrixXi tempF;
        EigenInterface<ScalarType>::GetTriMeshData(VertPos, Faces, tempF, tempV);
        igl::boundary_loop(tempF, boundaryL);

        x = std::vector<GRBVar>(NumVertexVariables());
        for (int i = 0; i < NumVertexVariables(); i++) {
            int IndexV, IndexC;
            VertexComponent(i, IndexV, IndexC);
            ScalarType CurrVal = currPosition[IndexV].V(IndexC);

            // if we are in the second iteration and the vertex is a fixed one and it
            // is also on the mesh boundary then fix it to the original position
            bool found = false;
            for (std::vector<Index> &innerVec : boundaryL) {
                if (std::find(innerVec.begin(), innerVec.end(), IndexV) !=
                    innerVec.end()) {
                    found = true;
                    break;
                }
            }

            // and if we are in the fixe to bound case !!
            if (secondIterationOpt && fixedVert(IndexV) == 1 && found &&
                std::find(manualFixed.begin(), manualFixed.end(), IndexV) ==
                manualFixed.end() &&
                manualFixed.size() != 0) {
                CurrVal = VertPosTarget[IndexV].V(IndexC);
                x[i] = model.addVar(CurrVal, CurrVal, CurrVal, GRB_CONTINUOUS,
                                    "x_" + std::to_string(i));
            } else
                // if we set some fixed points they also stay in position
            if (std::find(manualFixed.begin(), manualFixed.end(), IndexV) ==
                manualFixed.end()) {

                x[i] = model.addVar(-GRB_INFINITY, GRB_INFINITY, CurrVal,
                                    GRB_CONTINUOUS, "x_" + std::to_string(i));
            } else {
                x[i] = model.addVar(CurrVal, CurrVal, CurrVal, GRB_CONTINUOUS,
                                    "x_" + std::to_string(i));
            }
        }
    }

    void InitInterpWVariables(GRBModel &model) {
        // interpolation weights variables
        IWeights =
                std::vector<std::vector<GRBVar>>(VertPos.size(), std::vector<GRBVar>());
        // one interp variable per vert per neigh
        for (int i = 0; i < VertPos.size(); i++) {
            int sizeNeigh = VertLaplW[i].size();
            IWeights[i].resize(sizeNeigh);
            for (int j = 0; j < IWeights[i].size(); j++)
                IWeights[i][j] =
                        model.addVar(MinIntW, MaxIntW, 0.33333, GRB_CONTINUOUS, "baryW");
        }
    }

    void InitToleranceInterpolationVariables(GRBModel &model) {
        d = std::vector<GRBVar>(NumVertexVariables());
        for (int i = 0; i < NumVertexVariables(); i++) {
            d[i] = model.addVar(-GRB_INFINITY, GRB_INFINITY, 0.0, GRB_CONTINUOUS,
                                "d_" + std::to_string(i));
        }
    }

    void InitBooleanAnchorVariables(GRBModel &model) {
        b = std::vector<GRBVar>(fullToBoundIdx.size());

        std::vector<int> FixCandidates;
        if(!secondIterationOpt){
            if (SubSamplRatio == -1) {
                // in this case sample all
                FixCandidates = selectEveryNthBoundaryVertex(boundaryData, 1);
            } else {
                switch (SMode) {
                    case SS_Interval:
                        FixCandidates =
                                selectEveryNthBoundaryVertex(boundaryData, SubSamplRatio);
                        break;

                    case SS_Logaritmic:
                        FixCandidates =
                                logarithmicBoundarySampling(boundaryData, SubSamplRatio, cornerSet);
                        break;

                    case SS_Balanced:
                        assert(0); // Not implemented or should never happen
                        break;

                    default:
                        assert(0); // Catch unexpected values
                        break;
                }
                // this can be replaced by
                // std::vector<int> logSelection =
                // logarithmicBoundarySampling(boundaryData, 3, cornerSet);
            }

//            cout<<"The fixed set contains "<<FixCandidates.size()<<" vertices"<<endl;
//            for(auto it: FixCandidates){
////                cout<<it<<", ";
//            }cout<<endl<<endl;
        }else{
            for(int i = 0 ; i<fixedVert.size(); i++){
                if(fixedVert(i) == 1){
//                    cout<<"second iteration fixed vert "<<i<<endl;
                }
            }
        }


        for (auto i : boundarySet) { // iterate over full indices, get limited ones
            // from full to bound
            // if we are in the second iteration then the b value is fixed
            if (secondIterationOpt) {
                assert(i < fixedVert.size());
                assert(fixedVert(i) == 0 || fixedVert(i) == 1);

                // b[fullToBoundIdx[i]] =
                //         model.addVar(fixedVert(i), fixedVert(i), fixedVert(i), GRB_BINARY,
                //                      "b_" + std::to_string(i));
                // (the anchors are already decided: a fixed continuous
                // variable, no integer variable in the model; the indicator
                // constraints on it are added as plain constraints, see
                // AddIndicator)
                b[fullToBoundIdx[i]] =
                        model.addVar(fixedVert(i), fixedVert(i), fixedVert(i), GRB_CONTINUOUS,
                                     "b_" + std::to_string(i));

            } else if ((cornerSet.find(i) != cornerSet.end()) ||
                       (std::find(manualFixed.begin(), manualFixed.end(), i) !=
                        manualFixed.end())) {
                // fix for sure
                b[fullToBoundIdx[i]] =
                        model.addVar(1.0, 1.0, 1., GRB_BINARY, "b_" + std::to_string(i));

            } else if (std::find(FixCandidates.begin(), FixCandidates.end(), i) !=
                       FixCandidates.end()) {
                // every third one is a candidate
                b[fullToBoundIdx[i]] =
                        model.addVar(0.0, 1.0, 0., GRB_BINARY, "b_" + std::to_string(i));
            } else {
                // not in the chosen candidate, rule out !
                b[fullToBoundIdx[i]] =
                        model.addVar(0.0, 0.0, 0., GRB_BINARY, "b_" + std::to_string(i));
            }
        }

        // NEW (warm start): the anchors of the previous solve as start (the
        // closest boundary vertex to each of them); consistent with the
        // bounds: forced anchors 1, excluded vertices 0
        if ((!secondIterationOpt) && (!WarmAnchorPos.empty())) {
            std::set<int> WarmV;
            for (size_t k = 0; k < WarmAnchorPos.size(); k++) {
                int BestV = -1;
                ScalarType BestD = std::numeric_limits<ScalarType>::max();
                for (auto i : boundarySet) {
                    ScalarType D = (VertPos[i] - WarmAnchorPos[k]).Norm();
                    if (D < BestD) {
                        BestD = D;
                        BestV = i;
                    }
                }
                if (BestV >= 0)
                    WarmV.insert(BestV);
            }
            model.update();
            int NumStart = 0;
            for (auto i : boundarySet) {
                double StartVal = 0;
                if ((cornerSet.find(i) != cornerSet.end()) ||
                    (std::find(manualFixed.begin(), manualFixed.end(), i) !=
                     manualFixed.end()))
                    StartVal = 1;
                else if ((std::find(FixCandidates.begin(), FixCandidates.end(),
                                    i) != FixCandidates.end()) &&
                         (WarmV.count(i) > 0))
                    StartVal = 1;
                b[fullToBoundIdx[i]].set(GRB_DoubleAttr_Start, StartVal);
                NumStart += (StartVal > 0.5);
            }
            std::cout << "warm start: " << NumStart << " starting anchors"
                      << std::endl;
        }
    }

    void InitForceVariables(GRBModel &model) {
        f = std::vector<GRBVar>(EdgeIdx.size());
        for (int i = 0; i < EdgeIdx.size(); i++) {
            f[i] = model.addVar(MinForce, MaxForce, (MaxForce + MinForce) / 2.0,
                                GRB_CONTINUOUS, "f_" + std::to_string(i));
        }
    }

    void SetMaxDistanceCondition(GRBModel &model, ScalarType DistVal) {
        // set max distance condition
        for (int i = 0; i < VertPos.size(); i++) {
            if ((secondIterationOpt && fixedVert(i) == 1) ||
                boundarySet.find(i) != boundarySet.end()) {
                continue;
            }
            GRBQuadExpr QExpr = 0.0;
            int IndexV = i;
            // for each component
            for (size_t c = 0; c < 3; c++) {
                int IndexVar = VertexVariable(IndexV, c);
                ScalarType RestPos = VertPosTarget[IndexV].V(c);
                QExpr += (x[IndexVar] - RestPos) * (x[IndexVar] - RestPos);
            }
            model.addQConstr(QExpr <= DistVal, "min_dist");
        }
    }

    void SetMaxDistanceConditionFixedPoints(GRBModel &model,
                                            ScalarType DistValBoundary) {

        for (auto i : boundarySet) {
            // just look at the actually fixed ones
            if (secondIterationOpt && fixedVert(i) == 0) {
                continue;
            }
            GRBQuadExpr QExpr = 0.0;
            int IndexV = i;
            // for each component
            for (size_t c = 0; c < 3; c++) {
                int IndexVar = VertexVariable(IndexV, c);
                ScalarType RestPos = VertPosTarget[IndexV].V(c);
                QExpr += (x[IndexVar] - RestPos) * (x[IndexVar] - RestPos);
            }

            model.addQConstr(QExpr <= DistValBoundary, "min_dist");
        }
    }
    void GetObjFunctionComponents() {
        distortionError = 0;
        double anchorW = 0;
        dError = 0;

        // this is to read the solution and get more detailed information about the
        // composition of the objective function
        for (int i = 0; i < b.size(); i++) {
            double value = b[i].get(GRB_DoubleAttr_X);

            if (value <= 0)
                continue;
            anchorW += value;
        }

        for (int i = 0; i < SolvedPos.size(); i++) {
            Vector3d value, target;
            for (int j = 0; j < 3; j++) {
                int IndexVar = VertexVariable(i, j);
                value(j) = x[IndexVar].get(GRB_DoubleAttr_X);
                target(j) = VertPosTarget[i].V(j);
            }
            distortionError += (value - target).squaredNorm();
        }

        for (int i = 0; i < d.size(); i++) {
            dError += d[i].get(GRB_DoubleAttr_X) * d[i].get(GRB_DoubleAttr_X);
        }

        // test: recover a position and check what is the error if it is not fixed
        for (int i : boundarySet) {
            int IndexV = i;
            // get sum of neighbours
            ScalarType SumW = SumWeight(IndexV);
            assert(SumW > 0);
            Vector3d diff, dVec;
            // for each component
            for (int c = 0; c < 3; c++) {

                // get the vertex variable considering the component
                int IndexVar = VertexVariable(IndexV, c);

                // sum up all neighbours by their weight
                double avgExpr = 0.0;
                assert(VertLaplW[IndexV].size() > 0);
                // for each neighbour
                for (size_t n = 0; n < VertLaplW[IndexV].size(); n++) {
                    // get index of vertex
                    int IndexN = VertLaplW[IndexV][n].first;
                    assert(IndexN != IndexV);
                    // the interpolation weight
                    ScalarType WeightN = VertLaplW[IndexV][n].second;
                    //                        assert(WeightN > 0);
                    // and relative vertex component variable
                    int VarNeigh = VertexVariable(IndexN, c);
                    assert(VarNeigh >= 0);
                    assert(VarNeigh < x.size());
                    // sum up neigh times its weight
                    avgExpr += (WeightN / SumW) * x[VarNeigh].get(GRB_DoubleAttr_X);
                }

                assert(IndexVar < d.size());
                assert(IndexVar < x.size());
                diff(c) = x[IndexVar].get(GRB_DoubleAttr_X) - avgExpr;
                dVec(c) = d[IndexVar].get(GRB_DoubleAttr_X);
            }
        }

        anchorError = anchorW;
        totalAnchorInObjFunction = anchorError * UseAnchorW;
        totalDistortionErrorInObjFunction = distortionError * DistW / BBdiag;
        totalDErrorInObjFunction = WeightTolW / BBdiag * (dError);
        cout << endl
             << endl
             << "****************" << endl
             << "Incentive anchor : " << anchorError
             << "           , weighted: " << totalAnchorInObjFunction << endl;
        cout << "Distortion error : " << distortionError
             << "     , weighted: " << totalDistortionErrorInObjFunction << endl;
        cout << "D Error          : " << dError
             << "  , weighted: " << totalDErrorInObjFunction << endl;
        cout << "------------------" << endl;
        cout << "In total: "
             << anchorW * UseAnchorW + distortionError * DistW / BBdiag +
                WeightTolW / BBdiag * (dError)
             << endl;
    }
    void InitQuadrativObjectiveFunction(GRBModel &model, bool InterpTol,
                                        bool DistRest, bool Anchor) {

        objective = 0;
        // if we are in a second iteration, add a punishment if we deviate from the
        // original fixed vertices

        // ADD INTERPOL TOLERANCE W
        // for (int i = 0; i < NumVertexVariables(); i++) {
        if (InterpTol)
            for (int i = 0; i < d.size(); i++) {
                objective += WeightTolW / BBdiag * (d[i] * d[i]);
            }

        // add distance term
        if ((DistRest) && (DistW > 0)) {
            for (int i = 0; i < VertPos.size(); i++) {
                int IndexV = i;
                for (int c = 0; c < 3; c++) {
                    int IndexVar = VertexVariable(IndexV, c);
                    ScalarType RestPos = VertPosTarget[IndexV].V(c);
                    objective += DistW / BBdiag * (x[IndexVar] - RestPos) *
                                 (x[IndexVar] - RestPos);
                }
            }
        }

        // add the boolean
        if (Anchor)
            for (int i = 0; i < b.size(); i++) {
                objective += b[i] * UseAnchorW;
            }
    }

    bool SolveGurobi(GRBModel &model, bool UpdatePos, bool UpdateAnchor) {
        model.update();

        model.setObjective(objective, GRB_MINIMIZE);
        model.set(GRB_DoubleParam_Heuristics, 0.1);
        model.set(GRB_DoubleParam_MIPGap, MinSolutionGap); // 1% gap
        //   model.set(GRB_DoubleParam_MIPGapAbs, 10); // Absolute gap
        model.set(GRB_DoubleParam_TimeLimit, TimeLimit);
        model.set(GRB_IntParam_MIPFocus, 2);
        // int threads = 2;
        // (was hardcoded to 2 threads of 15 available)
        int threads = Threads;
        model.set(GRB_IntParam_Threads, threads); // Use 4 threads
        //   model.set(GRB_IntParam_Cuts, 2); // Moderate cut aggressiveness
        //   model.set(GRB_IntParam_NodeMethod, 2);
        model.set(GRB_IntParam_Presolve, 2);
        model.set(GRB_IntParam_Method, 2); // Barrier method
        model.set(GRB_IntParam_CrossoverBasis, 1);
        cout << "using Threads #" << threads << endl;

        model.optimize();
        if (model.get(GRB_IntAttr_Status) == GRB_OPTIMAL)
            std::cout << "Optimal solution found!\n";

        int sol_count = model.get(GRB_IntAttr_SolCount);
        if (sol_count > 0) {
            std::cout << " found solution!" << std::endl;

            // if updating positions
            if (UpdatePos && (x.size() > 0)) {
                SolvedPos = VertPos;
                for (int i = 0; i < x.size(); ++i) {
                    for (int i = 0; i < x.size(); ++i) {
                        double ValueVar = x[i].get(GRB_DoubleAttr_X);
                        int IndexV, IndexC;
                        VertexComponent(i, IndexV, IndexC);
                        SolvedPos[IndexV].V(IndexC) = ValueVar;
                    }
                }
            }

            if (UpdateAnchor && (b.size() > 0)) {
                Fixed.clear();
                for (int i = 0; i < b.size(); ++i) {

                    double Valueb = b[i].get(GRB_DoubleAttr_X);
                    if (Valueb > 0.5)
                        Fixed.push_back(boundToFullIdx[i]);
                }
            }
            GetObjFunctionComponents();
            return true;
        } else {
            std::cout << " NOT found solution!" << std::endl;
            return false;
        }
    }

    bool OptimalAnchorStep() {
        // Create environment
        Fixed.clear();
        ResetGRBVariables();

        try {
            GRBEnv env = GRBEnv(true);
            env.set("LogFile", "minimalsurf.log");
            // (quiet Batch Process, std::cout redirected: the Gurobi log only
            // in minimalsurf.log, not on the console)
            if (std::cout.rdbuf() != TensoLog::ConsoleBuf())
                env.set("LogToConsole", "0");
            env.start();

            GRBModel model = GRBModel(env);

            InitVertPosVariables(model);
            // if we are int the very first iteration where fixed points are decided


            InitToleranceInterpolationVariables(model);
            // 7.3. updated to fix corners, and only boundary as potentials
            InitBooleanAnchorVariables(model);

            if(!secondIterationOpt && secondIterationOptPerform){
                keepFixedPointPositionInFirstIterationConstraint(model);
            }
            if(secondIterationOpt&& !secondIterationOptPerform ){
                cout<<"in a final second iteration of the solver "<<userFixAnchorPoints<<endl;
                if(userFixAnchorPoints){
                    keepFixedPointPositionInFirstIterationConstraint(model);
                    cout<<"Keeping the position of the fixed points in the first iteration"<<endl;
                }

            }
            // 7.3. test! new condition !
            // ADD THE INTERPOLATION CONSTR INDICATOR
            // IF ANCHOR BOOLEAN ==1 THEN ACTIVATE THE
            // INTERPOLATION CONDITION
            // for each vertex
            for (int i = 0; i < VertPos.size(); i++) {
                int IndexV = i;
                // get sum of neighbours
                ScalarType SumW = SumWeight(IndexV);
                assert(SumW > 0);
                // for each component
                for (int c = 0; c < 3; c++) {

                    // get the vertex variable considering the component
                    int IndexVar = VertexVariable(IndexV, c);

                    // sum up all neighbours by their weight
                    GRBLinExpr avgExpr = 0.0;
                    assert(VertLaplW[IndexV].size() > 0);
                    // for each neighbour
                    for (size_t n = 0; n < VertLaplW[IndexV].size(); n++) {
                        // get index of vertex
                        int IndexN = VertLaplW[IndexV][n].first;
                        assert(IndexN != IndexV);
                        // the interpolation weight
                        ScalarType WeightN = VertLaplW[IndexV][n].second;
                        //                        assert(WeightN > 0);
                        // and relative vertex component variable
                        int VarNeigh = VertexVariable(IndexN, c);
                        assert(VarNeigh >= 0);
                        assert(VarNeigh < x.size());
                        // sum up neigh times its weight
                        avgExpr += (WeightN / SumW) * x[VarNeigh];
                    }

                    assert(IndexVar < d.size());
                    assert(IndexVar < x.size());

                    // then if not an anchor (b==0) then x should be interpolation of
                    // neighbours plus a tolerance variable
                    // if boundary then only for the interpolated, ie b==0
                    if (boundarySet.find(IndexV) != boundarySet.end()) {
                        // model.addGenConstrIndicator(b[fullToBoundIdx[IndexV]], 0,
                        //                             x[IndexVar] - avgExpr + d[IndexVar],
                        //                             GRB_EQUAL, 0.0, "indicator_constraint");
                        AddIndicator(model, IndexV, b[fullToBoundIdx[IndexV]], 0,
                                     x[IndexVar] - avgExpr + d[IndexVar],
                                     GRB_EQUAL, 0.0, "indicator_constraint");
                    } else { // not a boundary therefore always interpolate
                        model.addConstr(x[IndexVar] - avgExpr + d[IndexVar], GRB_EQUAL, 0.0,
                                        "indicator_constraint");
                    }
                }
            }
            // ADD THE CONSTR INDICATOR
            // THAT FIX THE ANCHOR WHEN CHOSEN,
            // if the user want to fix anchor
            if (FixAnchor) {
                // for each vertex
                for (int i = 0; i < VertPos.size(); i++) {
                    int IndexV = i;
                    // for each component
                    for (int c = 0; c < 3; c++) {
                        // get the variable
                        int IndexVar = VertexVariable(IndexV, c);
                        // get the currnet component of its rest position
                        ScalarType RestPos = VertPos[IndexV].V(c);
                        // add the constraint
                        // model.addGenConstrIndicator(
                        //         b[IndexV], 1, x[IndexVar], GRB_EQUAL, RestPos,
                        //         "fixed_constraint" + std::to_string(IndexVar));
                        // (b has one variable per boundary vertex: indexed by
                        // fullToBoundIdx, only the boundary vertices can be
                        // anchors)
                        if (boundarySet.find(IndexV) == boundarySet.end())
                            continue;
                        AddIndicator(model, IndexV, b[fullToBoundIdx[IndexV]], 1,
                                     x[IndexVar], GRB_EQUAL, RestPos,
                                     "fixed_constraint" + std::to_string(IndexVar));
                    }
                }
            }

            // SET THE MAXIMUM DISTANCE CONDITION
            // THE MAX VALUE IS PARAMETRIC WRT BBDIAGONAL

            if (!removeDistanceThereshold) {
                ScalarType DistVal = pow(BBdiag * MaxD, 2);
                ScalarType DistValBoundary = pow(BBdiag * MaxDBoundary, 2);
                SetMaxDistanceCondition(model, DistVal);
                SetMaxDistanceConditionFixedPoints(model, DistValBoundary);
                cout << "Setting max distance condition with dist val thereshold "
                     << DistValBoundary << endl;
            }
            if(secondIterationOpt && !secondIterationOptPerform && useQuadConstr){
                ScalarType DistValBoundary = pow(BBdiag * MaxDBoundary, 2);
//            SetMaxDistanceCondition(model, DistVal);
                SetMaxDistanceConditionFixedPoints(model, DistValBoundary);
                cout << "Setting max distance condition with dist val thereshold "
                     << DistValBoundary << endl;
            }


            // SET THE CONSTRAINTS THAT
            // THE MINIMAL ANCHOR
            // (in the second iteration the anchors are fixed: the number of
            // anchors is a constant, the two constraints could only make the
            // model infeasible)
            if ((MinAnchor > 0) && (!secondIterationOpt)) {
                GRBLinExpr fixExpr = 0.0;
                for (int i = 0; i < boundarySet.size(); i++)
                    fixExpr += b[i];
                model.addConstr(fixExpr >= MinAnchor, "Minimal Fix");
            }
            if ((MaxAnchor > -1) && (!secondIterationOpt)) {

                GRBLinExpr fixExpr = 0.0;
                for (int i = 0; i < boundarySet.size(); i++)
                    fixExpr += b[i];
                model.addConstr(fixExpr <= MaxAnchor, "Maximal Fix");
            }

            InitQuadrativObjectiveFunction(model, true, true, true);

            bool solved = SolveGurobi(model, true, true);
            return solved;

        } catch (GRBException &e) {
            std::cerr << "Gurobi error: " << e.getMessage() << "\n";
        } catch (const std::exception &e) {
            std::cerr << "Standard exception: " << e.what() << "\n";
        }
        return false;
    }

    void findMax() {
        maxDistBound = 0;
        MaxDist = 0;
        for (size_t i = 0; i < VertPos.size(); i++) {
            if (!secondIterationOpt) {
                if (boundarySet.find(i) != boundarySet.end()) {
                    maxDistBound =
                            std::max(maxDistBound, (VertPosTarget[i] - SolvedPos[i]).Norm());
                } else {
                    MaxDist = std::max(MaxDist, (VertPosTarget[i] - SolvedPos[i]).Norm());
                }
            } else {
                if (fixedVert(i) == 1) {
                    maxDistBound =
                            std::max(maxDistBound, (VertPosTarget[i] - SolvedPos[i]).Norm());
                } else {
                    MaxDist = std::max(MaxDist, (VertPosTarget[i] - SolvedPos[i]).Norm());
                }
            }
        }
    }
    void createTimestamp(std::ostringstream &timestamp) {
        timestamp.clear();
        std::time_t tt = std::time(nullptr);
        std::tm *now = std::localtime(&tt);
        // Create timestamp string (YYYYMMDD_HHMM)

        timestamp << (now->tm_year + 1900) << (now->tm_mon + 1) << now->tm_mday
                  << "_" << now->tm_hour << ":" << now->tm_min << ":"
                  << now->tm_sec;
    }

    void updateParameters(int MinAnchor_, int MaxAnchor_, double DistW_, double UseAnchorW_) {
        MinAnchor= MinAnchor_ ;
        MaxAnchor =MaxAnchor_ ;
        DistW= DistW_ ; // 0.051;//0.01;// 0.1; //0.01;///15.50; // weight of distance
        UseAnchorW =UseAnchorW_ ;

    }

public:
    void setFixedPoints(vector<int> &userInputFixedPoints) {
        manualFixed.clear();
        manualFixed = userInputFixedPoints;
        for (int i : manualFixed) {
            assert(boundarySet.find(i) != boundarySet.end());
        }
    }
    void updateSeams(std::vector<int> &_corners,
                     std::vector<std::pair<int, int>> &_edges,
                     Eigen::MatrixXd &_subV, // the object consisting of submeshes
                     Eigen::MatrixXi &_subF  // and the corresponding faces
    ) {
        cornerSet.clear();
        for (int i = 0; i < _corners.size(); i++) {
            cornerSet.insert(_corners[i]);
        }
        boundaryEdgeList.clear();
        boundarySet.clear();
        for (int i = 0; i < _edges.size(); i++) {
            boundaryEdgeList.push_back(_edges[i]);
            boundarySet.insert(_edges[i].first);
            boundarySet.insert(_edges[i].second);
        }
        subV.resize(_subV.rows(), _subV.cols());
        subF.resize(_subF.rows(), _subF.cols());
        subV = _subV;
        subF = _subF;

        // update the maps too
        boundToFullIdx.clear();
        fullToBoundIdx.clear();
        int count = 0;
        for (int i = 0; i < VertPos.size(); i++) {
            if (boundarySet.find(i) != boundarySet.end()) {
                boundToFullIdx[count] = i;
                fullToBoundIdx[i] = count;
                count++;
            }
        }
        cout << cornerSet.size() << " corners and " << boundarySet.size()
             << " boundary vertices" << endl;
        cout << "A total of " << VertPos.size() << " vertices" << endl;
        boundaryData = constructOrderedBoundaries(boundaryEdgeList);
    }
    vector<int> getAnchorVec(){return Fixed; }
    void getDataForSimulation(
            MatrixXd &_V, MatrixXi &_F, // from opt
            //                            std::set<int> &_cornerSet,
            std::set<int> &_boundarySet,
            std::set<int> &_anchorVert, // from opt
            //                            std::map<int, int> &_boundToFullIdx,
            //                            std::map<int, int> &_fullToBoundIdx, // from
            //                            opt
            MatrixXd &_subV,
            MatrixXi &_subF, // read from submesh!
            MatrixXd &_nonTensileV, MatrixXi &_nonTensileF) {
        cout << subF.rows() << " and vertices in submesh  " << subV.rows() << endl;
        // Geo::convertGeoToEigen(SolvedPos, Faces, _V, _F);
        cout<<SolvedPos.size()<<" solved pos vertices"<<endl;
        EigenInterface<ScalarType>::GetTriMeshData(SolvedPos, Faces, _F, _V);
        cout<<_V.rows()<<" to check the rows here "<<endl;
        // Geo::convertGeoToEigen(VertPosTarget, Faces, _nonTensileV, _nonTensileF);
        EigenInterface<ScalarType>::GetTriMeshData(VertPosTarget, Faces,
                                                   _nonTensileF, _nonTensileV);
        //    _cornerSet = cornerSet;
        _boundarySet = boundarySet;
        // the anchors were added to the ones of the previous solves, never
        // cleared: anchors of other meshes (the half, the decomposition steps,
        // a previous Batch Process) given to the simulation, wrong vertices
        // pulled to their position and, when their index is out of the mesh,
        // crash in PBD (V_initial.row(i), Eigen Block assert); from scratch now
        _anchorVert.clear();
        for (int i = 0; i < Fixed.size(); i++) {
            _anchorVert.insert(Fixed[i]);
        }
        //    _boundToFullIdx = boundToFullIdx;
        //    _fullToBoundIdx = fullToBoundIdx;
        // read the submesh too
        _subV = subV;
        _subF = subF;
    }

    bool getOptFunctionResults(ScalarType &_maxDist, ScalarType &_maxDistBound,
                               double &_distortionError, double &_anchorError,
                               double &_dError, int &_totalAnchorInObjFunction,
                               double &_totalDistortionErrorInObjFunction,
                               double &_totalDErrorInObjFunction) {
        _maxDist = MaxDist;
        _maxDistBound = maxDistBound;
        _distortionError = distortionError;
        _anchorError = anchorError;
        _dError = dError;
        _totalAnchorInObjFunction = totalAnchorInObjFunction;
        _totalDistortionErrorInObjFunction = totalDistortionErrorInObjFunction;
        _totalDErrorInObjFunction = totalDErrorInObjFunction;
        // missing return (undefined behaviour with -O3)
        return true;
    }



    // NEW: the positions given to the simulation (getDataForSimulation), e.g.
    // the ones of the first step when the second one is not solved
    void SetSolvedPos(const std::vector<Geo::Point3<ScalarType>> &_SolvedPos) {
        SolvedPos = _SolvedPos;
    }

    bool SolvePositionsOnly(std::vector<int> &_Fixed, // input!!!
                            std::vector<Geo::Point3<ScalarType>> &_SolvedPos,
                            std::vector<std::vector<int>> &_Faces,
                            int MinAnchor_, int MaxAnchor_, double DistW_, double UseAnchorW_, double MaxDBoundary_, bool withQuadConstr) {
        updateParameters(MinAnchor_, MaxAnchor_, DistW_, UseAnchorW_);
        MaxDBoundary = MaxDBoundary_;
        // main difference to first step
        secondIterationOpt = true;
        useQuadConstr = withQuadConstr;
        secondIterationOptPerform = false;
        Fixed = _Fixed;
        fixedVert = VectorXi::Zero(VertPos.size());
        for (int i = 0; i < _Fixed.size(); i++) {
            fixedVert(_Fixed[i]) = 1;
        }

        _Faces = Faces;
        cotanWeightFactor = static_cast<double>(SmoothVal);
        cout << cornerSet.size() << " corners and " << boundarySet.size()
             << " boundary vertices" << endl;
        // new one
        VertPosTarget = VertPos;
        Geo::Box3<ScalarType> BBox;
        BBox.Init(VertPos);
        BBdiag = BBox.Diag();
        InitLaplacianConstraint();

        InitEdgeIdx();

        // igl::writeOBJ("subV.obj", subV, subF);
        SolvedPos = VertPos;
        cout<<"another new test "<<userFixAnchorPoints<<endl;
        bool solvedAnchor = OptimalAnchorStep();
        if (!solvedAnchor)
            return false;

        MatrixXd VertV;
        MatrixXi FacesV;
        // Geo::convertGeoToEigen(SolvedPos, Faces, VertV, FacesV);
        EigenInterface<ScalarType>::GetTriMeshData(SolvedPos, Faces, FacesV, VertV);

        std::ostringstream timestamp;
        createTimestamp(timestamp);


        _SolvedPos = SolvedPos;

        bool solvedOpt = false;
        bool solvedForces = false;

        findMax();

        std::cout << "** MaxDist:" << MaxDist << " limit " << pow(BBdiag * MaxD, 2)
                  << " from " << MaxD << std::endl;
        std::cout << "** MaxDistBoundary:" << maxDistBound << " limit "
                  << pow(BBdiag * MaxDBoundary, 2) << " from " << MaxDBoundary
                  << std::endl<<std::endl;
        for(int i = 0 ; i<_Fixed.size(); i++){
            std::cout<<_Fixed[i]<<" ";
        }
        std::cout<<endl<<"these were the given fixed points"<<std::endl;
        return true; //(solvedInit && solvedOpt && solvedForces);
    }

    bool Solve(std::vector<int> &_Fixed,
               std::vector<Geo::Point3<ScalarType>> &_SolvedPos,
               std::vector<std::vector<int>> &_Faces,
               int MinAnchor_, int MaxAnchor_, double DistW_, double UseAnchorW_ ) {

        updateParameters(MinAnchor_, MaxAnchor_, DistW_, UseAnchorW_);
        _Faces = Faces;
        cotanWeightFactor = static_cast<double>(SmoothVal);
        cout << cornerSet.size() << " corners and " << boundarySet.size()
             << " boundary vertices" << endl;
        // new one
        VertPosTarget = VertPos;
        Geo::Box3<ScalarType> BBox;
        BBox.Init(VertPos);
        BBdiag = BBox.Diag();
        InitLaplacianConstraint();

        InitEdgeIdx();

        // igl::writeOBJ("subV.obj", subV, subF);
        SolvedPos = VertPos;

        bool solvedAnchor = OptimalAnchorStep();
        if (!solvedAnchor)
            return false;
        cout << "passed anchor step" << endl << endl << endl;
        cout << "************" << endl;

        MatrixXd VertV;
        MatrixXi FacesV;
        // Geo::convertGeoToEigen(SolvedPos, Faces, VertV, FacesV);
        EigenInterface<ScalarType>::GetTriMeshData(SolvedPos, Faces, FacesV, VertV);

        std::ostringstream timestamp;
        createTimestamp(timestamp);

        // Generate filename
//        std::string filename = "SolvedPosCurvAligned_" + timestamp.str() + ".obj";
//        cout << endl
//             << endl
//             << "************* writing file ************" << endl
//             << timestamp.str() << endl
//             << "**************************" << endl
//             << endl;
//         igl::writeOBJ(filename, VertV, FacesV);

        _Fixed = Fixed;
        _SolvedPos = SolvedPos;

        bool solvedOpt = false;
        bool solvedForces = false;

        std::cout << "*** RECAP ***" << std::endl;

        fixedVert = VectorXi::Zero(VertPos.size());
        std::cout << "Fixed size " << _Fixed.size() << " and elem: ";

        for (int i = 0; i < _Fixed.size(); i++) {
            cout << _Fixed[i] << " ";
            fixedVert(_Fixed[i]) = 1;
        }

        cout << endl << endl;

        findMax();

        cout << "end testing position before second " << endl;
        std::cout << "** MaxDist:" << MaxDist << " limit " << pow(BBdiag * MaxD, 2)
                  << " from " << MaxD << std::endl;
        std::cout << "** MaxDistBoundary:" << maxDistBound << " limit "
                  << pow(BBdiag * MaxDBoundary, 2) << " from " << MaxDBoundary
                  << std::endl;

        if (secondIterationOptPerform) {
            cout << endl
                 << endl
                 << "**********************" << endl
                 << "**********************" << endl
                 << "**********************" << endl
                 << "Starting the second step. Smoothing and position optimization"
                 << endl
                 << "Smooth reweight factor: " << cotanWeightFactor << endl
                 << "**********************" << endl
                 << "**********************" << endl
                 << "**********************" << endl;

            //            fixedVert is set , restart the issue and run pretty much the
            //            same
            secondIterationOpt = true;
            InitLaplacianConstraint(); // update with new weights for smoothing
            bool solvedSecond = OptimalAnchorStep();
            if (!solvedSecond)
                return false;

            cout << "passed second step" << endl << endl << endl;
            cout << "************" << endl;

            // Geo::convertGeoToEigen(SolvedPos, Faces, VertV, FacesV);
            EigenInterface<ScalarType>::GetTriMeshData(SolvedPos, Faces, FacesV,
                                                       VertV);

            createTimestamp(timestamp);

//            filename = "SolvedPosCurvAlignedAfterSecondIteration_" + timestamp.str() +
//                       ".obj";
//            cout << endl
//                 << endl
//                 << "************* writing file ************" << endl
//                 << filename << endl
//                 << "**************************" << endl
//                 << endl;
            // igl::writeOBJ(filename, VertV, FacesV);
            _SolvedPos = SolvedPos;

            findMax();
        }
        return true; //(solvedInit && solvedOpt && solvedForces);
    }

    MinimalSurfaceSolverCurvAligned(
            std::vector<Geo::Point3<ScalarType>> &_VertPos,
            std::vector<std::vector<int>> &_Faces)
            : VertPos(_VertPos), Faces(_Faces) //, VertPosTarget(_VertPos)
    {
        SubSamplRatio = 1;
        SMode = SS_Logaritmic;
        secondIterationOpt = false; // always, we start with the first iteration
        VertPosTarget = VertPos;

        FixAnchor = false;
        UseCotangent = true;
        secondIterationOptPerform = true;
        //        false; // in general we want a second iteration to be performed

        SecondStepWeight =
                false; // TODO bring back ! optimize interpolation weights for even
        // better reconstruction result , not sure if needed !
        //        AnchorMaxDist = true; // never used! Could be added to set a max
        //        distance for the anchor points
        cotanWeightFactor = 5; // default, set in solve function
        MinAnchor = 5;
        MaxAnchor = 23;
        WeightTolW = 1e10; // weight of error in weighted neighbor reconstruction
        DistW = 100; // 0.051;//0.01;// 0.1; //0.01;///15.50; // weight of distance
        // from initial position
        UseAnchorW = 15; // weight of the b_i bool variables
        prevAnchorW = 0; // 1; ;
        // todo
        MaxD = 4.055; // 0.1;//0.04;//0.055;// 0.02;// 0.025;0.055 // 0.02;//
        // manages tradeoff approx accuracy vs number of fixed points
        MaxDBoundary = .0410;

        MinSolutionGap = 0.1; // ? some gurobi internal parameter
        TimeLimit = 500; // how much time we allow, rather small for now for faster
        // iterating
        MinForce = 0.1;  // when solving for the forces
        MaxForce = 1;
        MinIntW = 0.2; // when solving for the weights
        MaxIntW = 0.8;
        MinDist = 0.0; // 25; // minimum distance between fixed vertices

        cout << "Started the min surface curvature aligned process" << endl;
        cout << "parameters: " << MinAnchor << " WeightTolW: " << WeightTolW
             << " DistW: " << DistW << " UseAnchorW: " << UseAnchorW
             << " MaxD: " << MaxD << " maxDBoundary: " << MaxDBoundary << endl;
        cout << "using a max anchor with " << MaxAnchor << " and min anchor "
             << MinAnchor << endl;
        cout << TimeLimit << " TimeLimit" << endl;
    }
};
#endif // LIBIGL_EXAMPLE_PROJECT_MINIMAL_SURFACE_CURVATUREALIGNED_H