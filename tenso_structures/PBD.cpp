//
// Created by Anna Maria Eggler on 13.03.2025.
//

#include "PBD.h"
// #include "Timer.h"
#include <cstddef>
#include <igl/Hit.h>
#include <igl/cylinder.h>
// #include "utensils.h"
#include <cassert>
#include <igl/adjacency_matrix.h>
#include <igl/arap.h>
#include <igl/boundary_loop.h>
#include <igl/connected_components.h>
#include <igl/facet_components.h>
#include <igl/lscm.h>
#include <igl/lscm_hessian.h>
#include <igl/point_mesh_squared_distance.h>
#include <igl/ray_mesh_intersect.h>
#include <igl/slice.h>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <igl/writeOBJ.h>

double cotTheta(const Eigen::Matrix<double, 3, 1, Eigen::DontAlign> &v,
                const Eigen::Matrix<double, 3, 1, Eigen::DontAlign> &w) {
  const double cosTheta = v.dot(w);
  const double sinTheta = (v.cross(w)).norm();
  return (cosTheta / sinTheta);
}

void extract_submesh(
    const Eigen::MatrixXd &V,              // Original vertices
    const Eigen::MatrixXi &F,              // Original faces
    const Eigen::VectorXi &patch_vertices, // Indices of vertices to keep
    Eigen::MatrixXd &V_patch,              // Output sliced vertices
    Eigen::MatrixXi &F_patch,
    map<int, int> &mapPatchToFull) // Output sliced faces
{
  // 1. Extract the vertices (you've already done this part)
  igl::slice(V, patch_vertices, 1, V_patch);

  // 2. Create a mapping from old vertex indices to new ones
  std::unordered_map<int, int> vertex_map;
  for (int i = 0; i < patch_vertices.size(); i++) {
    vertex_map[patch_vertices(i)] = i;
    mapPatchToFull[i] = patch_vertices(i);
  }

  // 3. Find faces that only use vertices in our patch
  std::vector<Eigen::RowVectorXi> valid_faces;

  for (int i = 0; i < F.rows(); i++) {
    bool is_valid = true;
    for (int j = 0; j < F.cols(); j++) {
      if (vertex_map.find(F(i, j)) == vertex_map.end()) {
        is_valid = false;
        break;
      }
    }
    if (is_valid) {
      // Create a new face with updated indices
      Eigen::RowVectorXi new_face(F.cols());
      for (int j = 0; j < F.cols(); j++) {
        new_face(j) = vertex_map[F(i, j)];
      }
      valid_faces.push_back(new_face);
    }
  }

  // 4. Create the new face matrix
  F_patch.resize(valid_faces.size(), F.cols());
  for (int i = 0; i < valid_faces.size(); i++) {
    F_patch.row(i) = valid_faces[i];
  }
}

int globalCount = 0;

double PBD::analyzeDistortion(double maxAllowed_AverageStretch,
                              double maxAllowed_Stretch,
                              double maxAllowed_DistanceFromPosition
                              ) {
  double maxRelDistortion = -1.;
  int maxDistortionIdx1, maxDistortionIdx2;
  MatrixXd currentEdgeLengths;
  igl::edge_lengths(V, F, currentEdgeLengths);


  MatrixXd currentStretch = MatrixXd::Zero(restLengths.rows(), restLengths.cols());
  double currentStretchSum = 0;
  for (int i = 0; i < restLengths.rows(); i++) {
      for (int j = 0; j < restLengths.cols(); j++) {
          if (abs(currentEdgeLengths(i, j) - restLengths(i, j)) < 1e-12) {
                currentStretch(i, j) = 0;
                continue;
            }
          // assert(restLengths(i, j) > 1e-5) ;
          assert(restLengths(i, j) > 0);
          // consistent computation with mapping computation
          // centered around 1 if no stretch-> 0
          currentStretch(i, j) = currentEdgeLengths(i, j) / restLengths(i, j) - 1;
          currentStretchSum += abs(currentStretch(i, j));
          if(abs(currentStretch(i, j)) > maxRelDistortion) {
              maxDistortionIdx1 = i;
              maxDistortionIdx2 = j;
          }
          maxRelDistortion = max(maxRelDistortion, abs(currentStretch(i, j)));
      }
  }
  double avg = currentStretchSum /( restLengths.rows() * restLengths.cols());
    //    if(globalCount%100==0)
    //        printHistogram(currentStretch);
    double perVertAverage = false;
    double perFaceAverage = false;
    double perFaceMax = true;

    cout << endl << endl << "In last simulation: avg relative distortion " << avg * 100 << "%" << endl;
  cout << "In last simulation: Max relative distortion "<< maxRelDistortion * 100 << " % , occurs between verts "
       << maxDistortionIdx1 << " and " << maxDistortionIdx2 << endl << endl;


  // it is time to do another step of the distance to the original mesh
  // measure!
  MatrixXd squareD;
  MatrixXi I;
  MatrixXd C;
  //        MatrixXd nonTensileVcurr = nonTensileV;// getNonTensileV();
  igl::point_mesh_squared_distance(V, nonTensileV, F, squareD, I, C);
// cout<<"point mesh squared distance done"<<endl;
  // double maxDist = squareD.maxCoeff();
  // (squared distances: compared with a distance)
  double maxDist = std::sqrt(squareD.maxCoeff());
  double distSum = squareD.sum();

  bool distanceThereshold = maxDist<maxAllowed_DistanceFromPosition;
  bool averageStretch = avg<maxAllowed_AverageStretch;
  bool maxStretch = maxRelDistortion<maxAllowed_Stretch;
//  cout<<"returning from  analyze distortion"<<endl;
  return (distanceThereshold && averageStretch && maxStretch);

}
void PBD::edgeLengthsUpdate(int globIteration) {
  //    restLengths*= (1/0.9);
  double maxRelDistortion = -1.;
  double distortionSum = 0;
  int maxDistortionIndex1, maxDistortionIndex2;
  MatrixXd currentLengths;
  igl::edge_lengths(V, F, currentLengths);
//  igl::writeOBJ("currentLengths.obj", V, F);
  restLengths.setZero();
  std::vector<double> relDistortionsVec;
  int NumNonManifoldEdges = 0;
  for (int i = 0; i < numPatches; i++) {
    std::map<int, int> mapPatchToFull;
    MatrixXd edgeLengths2D;
    MatrixXi FpatchI;
    mapTo2D(i, globIteration, mapPatchToFull, edgeLengths2D, FpatchI);
    for (int j = 0; j < FpatchI.rows(); j++) {
      for (int c = 0; c < 3; c++) {
        int vv0 = FpatchI(j, c);
        int vv1 = FpatchI(j, (c + 1) % 3);
        int v0 = mapPatchToFull[vv0];
        int v1 = mapPatchToFull[vv1];
        if (v1 < v0)
          swap(v0, v1);
        assert(edgeToBothFaces.find(make_pair(v0, v1)) !=
               edgeToBothFaces.end());

        std::vector<pair<int, int>> faces = edgeToBothFaces[make_pair(v0, v1)];
        // OLD: an edge was taken as global boundary when its two vertices were
        // consecutive in globalBoundaryVector; with several boundary loops
        // concatenated in that vector the closing edge of each loop was
        // missed (and faces[1] read out of bounds) and a fake edge between
        // two loops could be taken as boundary (one side of rest length left
        // to zero). The boundary edges are the ones with a single face.
        // bool globalBound =
        //     (globalBoundary.contains(v0) && globalBoundary.contains(v1));
        bool globalBound = (faces.size() == 1);
        if (faces.size() > 2) NumNonManifoldEdges++;
        // OLD check (consecutive vertices in globalBoundaryVector):
        // if(globalBound){// check if the vertices are one after the other, if there is a corner in between it is not a boundary edge
        // int bgOf1 = -1; int bgOf2 = -1;
        // for(int ii = 0; ii<globalBoundaryVector.size(); ii++){
        // if(globalBoundaryVector(ii) == v0 ){
        // if(bgOf1 != -1){
        // cout<<"ERROR: two global boundaries for one vertex "<<v0<<endl;
        // }
        // bgOf1 = ii;
        // }
        // if(globalBoundaryVector(ii) == v1 ){
        // if(bgOf2 != -1){
        // cout<<"ERROR: two global boundaries for one vertex "<<v1<<endl;
        // }
        // bgOf2 = ii;
        // }
        // }

        // if(abs(bgOf2-bgOf1)<=1|| abs(bgOf2-bgOf1) == globalBoundaryVector.size()-1){
        // //we are fine

        // }else{
        // // it is not a boundary edge
        // globalBound = false;
        // }
        // }
        pair<int, int> faceAndIndex1 = faces[0];

        assert(faceAndIndex1.first < currentLengths.rows() &&
               faceAndIndex1.second < 3);
        assert(currentLengths(faceAndIndex1.first, faceAndIndex1.second) ==
               currentLengths(faceAndIndex1.first, faceAndIndex1.second));

        double temp = currentLengths(faceAndIndex1.first, faceAndIndex1.second);
        double diff = temp - edgeLengths2D(j, (c + 2) % 3);
        double relDistortion = abs(diff) / edgeLengths2D(j, (c + 2) % 3);

        if (relDistortion > maxRelDistortion) {
          maxRelDistortion = relDistortion;
          maxDistortionIndex1 = v0;
          maxDistortionIndex2 = v1;
        }
        double factor = 0.5;
        // if boundary then change has double power
        if (globalBound) {
          factor *= 2;
          relDistortionsVec.push_back(
              relDistortion); // so that it is also twice in the average
        }
        // avoid summing twice
        relDistortionsVec.push_back(relDistortion);
        distortionSum += factor * abs(diff);
//        if ( faceAndIndex1.first ==0 && faceAndIndex1.second==0) {
//            cout<<i<<" computed length is "<<(edgeLengths2D(j, (c + 2) % 3))<<" from face "<<j<<" and edge index "<<(c+2)%3<<endl;
//        }
        restLengths(faceAndIndex1.first, faceAndIndex1.second) +=
            factor * (edgeLengths2D(j, (c + 2) % 3));
//          if (faceAndIndex1.first ==0 && faceAndIndex1.second==0) {
//            cout<<i<<" rest length is "<<restLengths(faceAndIndex1.first, faceAndIndex1.second)<<" from face "<<faceAndIndex1.first<<" and edge index "<<faceAndIndex1.second<<endl;
//          }
        if (!globalBound) {
          assert(faces.size() >= 2);
          pair<int, int> faceAndIndex2 = faces[1];
          assert(faceAndIndex2.first < currentLengths.rows() && faceAndIndex2.second < 3);
          // wensure that full face first and index 2+1 and 2+2 are equal to v0 v1 , else we hav ea  mapping problem
//          if(faceAndIndex2.first ==0 && faceAndIndex2.second==0) {
//            cout<<i<<" other side computed length is "<<(edgeLengths2D(j, (c + 2) % 3))<<" from face "<<j<<" and edge index "<<(c+2)%3<<endl;
//            cout<<"face and index 2: "<<faceAndIndex2.first<<" "<<faceAndIndex2.second<<endl;
//            cout<<"the full indices are "<<v0<<" "<<v1<<endl;
//            cout<<"while the first were "<<faceAndIndex1.first<<" "<<faceAndIndex1.second<<endl;
//          }
          restLengths(faceAndIndex2.first, faceAndIndex2.second) +=
              factor * (edgeLengths2D(j, (c + 2) % 3));
        }
      }
    }
//      cout<<"after patch "<<i<<" rest lenght of 0, 0 is after patches loop  "<<restLengths(0, 0)<<endl;

  }

//  cout<<"rest lenght of 0, 0 is after patches loop  "<<restLengths(0, 0)<<endl;
  if (NumNonManifoldEdges > 0)
    cout << "WARNING: " << NumNonManifoldEdges
         << " non manifold edges in the developable mesh" << endl;
  // safety net: a rest length that is zero (edge never visited) or collapsed
  // (degenerate triangle in the 2D map) would make the stretch constraints
  // singular; it is replaced by the current 3D length of the edge
  {
    double AvgL = currentLengths.mean();
    double MinRest = 1e-6 * AvgL;
    int NumFixed = 0;
    for (int f = 0; f < restLengths.rows(); f++)
      for (int e = 0; e < 3; e++)
        if (!(restLengths(f, e) > MinRest)) {
          restLengths(f, e) = std::max(currentLengths(f, e), MinRest);
          NumFixed++;
        }
    if (NumFixed > 0)
      cout << "WARNING: " << NumFixed
           << " degenerate rest lengths replaced by the 3D lengths" << endl;
  }
  auto const count = static_cast<double>(relDistortionsVec.size());
  double avg =
      std::reduce(relDistortionsVec.begin(), relDistortionsVec.end()) / count;
  cout << endl
       << endl
       << "Sum of distortions " << distortionSum << ", relative distortion "
       << avg * 100 << "%" << endl;
  cout << "Max relative distortion " << maxRelDistortion * 100
       << " % , occurs between verts " << maxDistortionIndex1 << " and "
       << maxDistortionIndex2 << endl
       << endl;

  vel = MatrixXd::Zero(numVert, 3); // clear velocity due to new directions
}
// DEBUG: when the free boundary LSCM fails on a patch, the patch (and the
// whole mesh, for the context) are saved and the program exits; comment the
// define to go on with the fallback guess (InitialGuess2D)
// (off: uncomment to debug)
// #define LSCM_FAIL_SAVE_AND_EXIT
// (the LSCM with two fixed boundary vertices is now always used)

// NEW: initial 2D guess of a patch when the free boundary LSCM fails (its
// eigen solver fails the same way at every call). First LSCM with two
// boundary vertices fixed (the first one and the farthest from it on the
// boundary, at their 3D distance), then, if also that fails, the projection on
// the best fitting plane. Only an initial guess: ARAP follows.
static bool InitialGuess2D(const MatrixXd &V, const MatrixXi &F,
                           MatrixXd &V_uv) {
  std::vector<std::vector<int>> Loops;
  igl::boundary_loop(F, Loops);
  if ((Loops.size() > 0) && (Loops[0].size() >= 2)) {
    // longest boundary loop
    size_t Best = 0;
    for (size_t l = 1; l < Loops.size(); l++)
      if (Loops[l].size() > Loops[Best].size())
        Best = l;
    const std::vector<int> &L = Loops[Best];
    int V0 = L[0], V1 = L[1];
    double MaxD = -1;
    for (size_t k = 1; k < L.size(); k++) {
      double D = (V.row(L[k]) - V.row(V0)).norm();
      if (D > MaxD) {
        MaxD = D;
        V1 = L[k];
      }
    }
    if (MaxD > 0) {
      Eigen::VectorXi b(2);
      b << V0, V1;
      Eigen::MatrixXd bc(2, 2);
      bc << 0, 0, MaxD, 0;
      if (igl::lscm(V, F, b, bc, V_uv) && V_uv.allFinite())
        return true;
    }
  }
  // projection on the best fitting plane
  Eigen::RowVector3d C = V.colwise().mean();
  Eigen::MatrixXd Q = V.rowwise() - C;
  Eigen::Matrix3d Cov = Q.transpose() * Q;
  Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> ES(Cov);
  // (eigenvalues in increasing order: the two largest span the plane)
  Eigen::Vector3d U = ES.eigenvectors().col(2), W = ES.eigenvectors().col(1);
  V_uv.resize(V.rows(), 2);
  V_uv.col(0) = Q * U;
  V_uv.col(1) = Q * W;
  return false;
}

void PBD::mapTo2D(int i, int globIteration, std::map<int, int> &mapPatchToFull,
                  MatrixXd &edgeLengths2D, MatrixXi &FpatchI) {

  int patchSize = listOfSizes(i);
  VectorXi patch = VectorXi::Zero(patchSize);
  for (int j = 0; j < patchSize; j++) {
    patch(j) = perPatch2DVert[i][j];
  }
  // Step 1 extract the mesh
  MatrixXd VpatchI;
  extract_submesh(V, F, patch, VpatchI, FpatchI, mapPatchToFull);
//  igl::writeOBJ("V"+ to_string(i)+"patchI.obj", VpatchI, FpatchI);
  // clearly vpatchi and fpatchi are the 3d mesh of the subpatch
  MatrixXd extractedEdgeLengths;
  igl::edge_lengths(VpatchI, FpatchI, extractedEdgeLengths);
  double avgOrig =
      extractedEdgeLengths.sum() / (extractedEdgeLengths.rows() * 3);

  // Step 2 get an initial guess from lscm
  MatrixXd VpatchIMapped;
  if (globIteration == 1) {
    // first iteration, we need to run lscm to find initial guess
    // (the free boundary LSCM is spectral: igl::eigs looks for the 3 smallest
    // eigenvalues, the first two are both zero, the translations, and on
    // coincident eigenvalues eigs restarts in a loop without limit, "igl::eigs
    // RESTART", or fails, "Failed to converge"; worse with more components)
    // bool worked = igl::lscm(VpatchI, FpatchI, VpatchIMapped);
    // // ugly hack. I am sorry for this. But it is just the first iteration where
    // // we need an even so bad guess. I do not care as immediately after we will
    // // run arap
    // if (!worked) {
    //   while (!worked) {
    //     cout << "lscm failed, trying again" << endl;
    //     worked = igl::lscm(VpatchI, FpatchI, VpatchIMapped);
    //   }
    // }
    // VectorXi perIdxComponentTEst;
    // cout << igl::facet_components(FpatchI, perIdxComponentTEst)
    //      << " num components" << endl;

    // the patch: components and boundary loops
    VectorXi perIdxComponentTEst;
    int NumComp = igl::facet_components(FpatchI, perIdxComponentTEst);
    std::vector<std::vector<int>> Loops;
    igl::boundary_loop(FpatchI, Loops);
    cout << NumComp << " num components, " << Loops.size()
         << " boundary loops" << endl;

    // as the original: the free boundary LSCM first (same result); if it
    // fails, LSCM with two boundary vertices fixed (direct linear solve, no
    // eigenvalues), then the plane projection; no retry loop
    // (define PBD_PINNED_LSCM to skip the free boundary LSCM: faster, no
    // "igl::eigs RESTART")
    // bool pinned = true;
    // #ifdef PBD_PINNED_LSCM
    //     pinned = InitialGuess2D(VpatchI, FpatchI, VpatchIMapped);
    // #else
    //     if (!igl::lscm(VpatchI, FpatchI, VpatchIMapped)) {
    //       cout << "lscm (free boundary) failed on patch " << i
    //            << ": two fixed boundary vertices" << endl;
    //       pinned = InitialGuess2D(VpatchI, FpatchI, VpatchIMapped);
    //     }
    // #endif
    // (always the LSCM with two fixed vertices: for a disk the map is the
    // same for any two fixed vertices up to a similarity, removed by the
    // rescale and by ARAP; no eigenvalues, no "igl::eigs RESTART")
    bool pinned = InitialGuess2D(VpatchI, FpatchI, VpatchIMapped);
    bool worked = true;

#ifdef LSCM_FAIL_SAVE_AND_EXIT
    // DEBUG: a patch that is not a disk, or where the pinned LSCM fails, is
    // saved (with the whole mesh) and the program exits
    if ((NumComp != 1) || (Loops.size() != 1) || (!pinned)) {
      std::string PatchFile = "lscm_failed_patch_" + std::to_string(i) + ".obj";
      igl::writeOBJ(PatchFile, VpatchI, FpatchI);
      igl::writeOBJ("lscm_failed_full_mesh.obj", V, F);
      cout << "BAD PATCH " << i << " (" << FpatchI.rows() << " faces, "
           << VpatchI.rows() << " vertices, " << NumComp << " components, "
           << Loops.size() << " boundary loops, pinned lscm "
           << (pinned ? "ok" : "FAILED") << "): saved " << PatchFile
           << " and lscm_failed_full_mesh.obj, exiting" << endl;
      exit(0);
    }
#endif
    if (!pinned)
      cout << "lscm failed on patch " << i
           << ": initial guess by projection on the best plane" << endl;
    // (ARAP fixes only the vertices of the first face: the other components
    // are free)
    if (NumComp > 1)
      cout << "WARNING: patch " << i << " has " << NumComp << " components"
           << endl;
    assert(worked);
    MatrixXd mappedEdgeLengths;
    igl::edge_lengths(VpatchIMapped, FpatchI, mappedEdgeLengths);
    double avgMapped = mappedEdgeLengths.sum() / (mappedEdgeLengths.rows() * 3);
    if (!worked || !std::isfinite(avgMapped) || avgMapped < 1e-10) {
      std::cerr << "LSCM produced degenerate mapping for patch " << i << "! Falling back to 3D edge lengths." << std::endl;
      igl::edge_lengths(VpatchI, FpatchI, edgeLengths2D);
      patch2DVertices[i] = VpatchI.leftCols(2);
      return;
    }
    cout << "lscm ok, avgMapped=" << avgMapped << endl;
    // rescale the guess to the 3D size of the patch (as before the
    // stabilisation: the pinned LSCM has arbitrary scale)
    double scale = avgOrig / avgMapped;
    VpatchIMapped *= scale;
    cout << "changed scale to " << scale << endl;

  } else {
    VpatchIMapped = patch2DVertices[i];
  }


    // Step 3: Setup ARAP
  // OLD: the 3 vertices of face 0 were fixed at their positions in the
  // initial guess; if that triangle is distorted in the guess (LSCM area
  // scaling, or the map of the previous iteration while the 3D mesh moved)
  // ARAP cannot fix it and the neighbours shrink or flip (2D / 3D edge
  // ratio down to 0.04 on snail)
  // igl::ARAPData arap_data;
  // arap_data.max_iter = 50;             // Number of ARAP iterations
  // Eigen::VectorXi vert_constraints(3); // No constraints
  // vert_constraints(0) = FpatchI(0, 0);
  // vert_constraints(1) = FpatchI(0, 1);
  // vert_constraints(2) = FpatchI(0, 2);
  // // ARAP works in 2D
  // int dim = 2;
  // igl::arap_precomputation(VpatchI, FpatchI, dim, vert_constraints, arap_data);
  //
  // // Step 4: Run ARAP solver
  // MatrixXd vert_pos(3, 2);
  // vert_pos.row(0) = VpatchIMapped.row(FpatchI(0, 0));
  // vert_pos.row(1) = VpatchIMapped.row(FpatchI(0, 1));
  // vert_pos.row(2) = VpatchIMapped.row(FpatchI(0, 2));
  // if (!igl::arap_solve(vert_pos, arap_data, VpatchIMapped)) {
  //   std::cerr << "ARAP failed!" << std::endl;
  //   return;
  // }
  // a single fixed vertex: it only removes the translation, the shape of
  // every triangle is free
  igl::ARAPData arap_data;
  arap_data.max_iter = 50;             // Number of ARAP iterations
  Eigen::VectorXi vert_constraints(1);
  vert_constraints(0) = FpatchI(0, 0);
  // ARAP works in 2D
  int dim = 2;
  igl::arap_precomputation(VpatchI, FpatchI, dim, vert_constraints, arap_data);

  // Step 4: Run ARAP solver
  MatrixXd vert_pos(1, 2);
  vert_pos.row(0) = VpatchIMapped.row(FpatchI(0, 0));
  if (!igl::arap_solve(vert_pos, arap_data, VpatchIMapped)) {
    std::cerr << "ARAP failed!" << std::endl;
    // (edgeLengths2D must be filled anyway: the 2D lengths are the 3D ones)
    igl::edge_lengths(VpatchI, FpatchI, edgeLengths2D);
    patch2DVertices[i] = VpatchI.leftCols(2);
    return;
  }
  // update the saved guess
  patch2DVertices[i] = VpatchIMapped;

    patch2DFaces[i] = FpatchI;
  patch3DFaces[i] = FpatchI;
  patch3DVertices[i] = VpatchI;


  MatrixXd patchMappedTemp;
  patchMappedTemp.resize(VpatchIMapped.rows(), 3);
  patchMappedTemp.setZero();
  patchMappedTemp.block(0, 0, VpatchIMapped.rows(), 2) = VpatchIMapped;
//    igl::writeOBJ("V"+ to_string(i)+"patchIMapped.obj", patchMappedTemp, FpatchI);

    igl::edge_lengths(patchMappedTemp, FpatchI, edgeLengths2D);
//    cout<<"checking after mapping function "<<edgeLengths2D.row(1305)<<endl;

  // check: flipped triangles in the 2D map (usually slivers of the 3D mesh)
  {
    int NumNeg = 0, NumPos = 0;
    for (int f = 0; f < FpatchI.rows(); f++) {
      Eigen::RowVector2d a = VpatchIMapped.row(FpatchI(f, 0));
      Eigen::RowVector2d b = VpatchIMapped.row(FpatchI(f, 1));
      Eigen::RowVector2d c = VpatchIMapped.row(FpatchI(f, 2));
      double A = (b - a)(0) * (c - a)(1) - (b - a)(1) * (c - a)(0);
      if (A < 0) NumNeg++; else NumPos++;
    }
    // (orientation is arbitrary: the minority are the flipped ones)
    int NumFlipped = std::min(NumNeg, NumPos);
    if (NumFlipped > 0)
      cout << "WARNING: patch " << i << ": " << NumFlipped
           << " flipped triangles in the 2D map" << endl;
  }
}

MatrixXd PBD::computeStressAndVisualize(int globIteration, MatrixXd &color) {
  globalCount++;
  // very cheap version: compute edge lengths
  MatrixXd currentEdgeLengths;
  igl::edge_lengths(V, F, currentEdgeLengths);

  MatrixXd currentStretch =
      MatrixXd::Zero(restLengths.rows(), restLengths.cols());
  double currentStretchSum = 0;
  for (int i = 0; i < restLengths.rows(); i++) {
    for (int j = 0; j < restLengths.cols(); j++) {
      if (abs(currentEdgeLengths(i, j) - restLengths(i, j)) < 1e-12) {
        currentStretch(i, j) = 0;
        continue;
      }
      // assert(restLengths(i, j) > 1e-5);
      assert(restLengths(i, j) > 0);
      // consisten computation with mapping computation
      currentStretch(i, j) = currentEdgeLengths(i, j) / restLengths(i, j) -
                             1; // centered around 1 if no stretch-> 0
      currentStretchSum += abs(currentStretch(i, j));
    }
  }
  //    if(globalCount%100==0)
  //        printHistogram(currentStretch);
  color.setZero();
  double perVertAverage = false;
  double perFaceAverage = false;
  double perFaceMax = true;
  if (perVertAverage) {
    VectorXd stressPerVertex = VectorXd::Zero(V.rows());
    for (int i = 0; i < V.rows(); i++) {
      int numNeigh = vvAdj[i].size();
      for (int j = 0; j < numNeigh; j++) {
        int neigh = vvAdj[i][j];
        int curr = i;
        if (neigh < curr)
          swap(neigh, curr);

        pair<int, int> faceAndIdx = edgeToFaceAndIndex[make_pair(curr, neigh)];
        //                double currStress  =
        //                currentEdgeLengths(faceAndIdx.first,
        //                faceAndIdx.second); double restStress =
        //                restLengths(faceAndIdx.first, faceAndIdx.second);

        stressPerVertex(i) +=
            currentStretch(faceAndIdx.first, faceAndIdx.second);
      }
      stressPerVertex(i) /= numNeigh;
    }
    igl::jet(stressPerVertex, true, color);
  } else if (perFaceAverage) {
    VectorXd stressPerFace = VectorXd::Zero(F.rows());
    stressPerFace = currentStretch.cwiseAbs().rowwise().sum();
    stressPerFace /= 3;

    igl::jet(stressPerFace, true, color);
  } else if (perFaceMax) {
    VectorXd stressPerFace = VectorXd::Zero(F.rows());

    stressPerFace = currentStretch.cwiseAbs().rowwise().maxCoeff();
//    igl::jet(stressPerFace, true, color);
    color.resize(F.rows(), 1);color= stressPerFace;
    // OLD: the concatenated boundary vector was walked as a single loop
    // (fake edges between different boundary loops)
    // int n = globalBoundaryVector.rows();
    // for (int i = 0; i < n; i++) {
    //   int v0 = globalBoundaryVector(i);
    //   int v1 = globalBoundaryVector((i + 1) % n);
    //   if (v1 < v0)
    //     swap(v0, v1);
    //   pair<int, int> currEdge = edgeToFaceAndIndex[make_pair(v0, v1)];
    //   currentStretchSum += currentStretch(currEdge.first, currEdge.second);
    // }
    for (const std::vector<int> &Loop : globalBoundaryLoops) {
      int n = Loop.size();
      for (int i = 0; i < n; i++) {
        int v0 = Loop[i];
        int v1 = Loop[(i + 1) % n];
        if (v1 < v0)
          swap(v0, v1);
        auto It = edgeToFaceAndIndex.find(make_pair(v0, v1));
        if (It == edgeToFaceAndIndex.end()) continue;
        currentStretchSum += currentStretch(It->second.first, It->second.second);
      }
    }
  }
  // we are double counting all interior vertices , so we need to do the same
  // for the outer boundary edges
  int totalNumEdgesWithDoubleCounts =
      restLengths.rows() * 3 + globalBoundaryVector.rows();
  cout << globIteration << " current deviation on avg "
       << currentStretchSum / (totalNumEdgesWithDoubleCounts)*100
       << " %, max stress in % " << currentStretch.cwiseAbs().maxCoeff() * 100
       << endl;

  if (globIteration % 50 == 0) {
    // it is time to do another step of the distance to the original mesh
    // measure!
    MatrixXd squareD;
    MatrixXi I;
    MatrixXd C;
    //        MatrixXd nonTensileVcurr = nonTensileV;// getNonTensileV();
    igl::point_mesh_squared_distance(V, nonTensileV, F, squareD, I, C);

    double maxDist = squareD.maxCoeff();
    double distSum = squareD.sum();
  }
  return V;
}

MatrixXd PBD::timeStep() {
  //    Timer t("Time step ");
  // the stress is already computed, we can use it here
  Eigen::MatrixXd x_new = V;

  // line (5) of the algorithm
  // https://matthias-research.github.io/pages/publications/posBasedDyn.pdf we
  // only use it to add gravity to the system
  vel.col(1) = vel.col(1).array() + (timestep * w * (-1) * grav);

  // (7)
  p = V + timestep * vel;
  //    t.printTime(" set p ");
  //    setupCollisionConstraints();
  //    init_stretchUV();
  //(9)-(11), the loop should be repeated several times per timestep (according
  //to Jan Bender)

  int num_const_iterations = 5;
  for (int i = 0; i <  num_const_iterations; i++){
    solveBendingConstraint();
    solveStretchConstraint();

    //        solveConstrainedVertices();
    solveConstrainedVerticesOnBoundary();

  }
  //    t.printTime(" solved all iterations  ");
  // (13) velocity and position update
  for (int i = 0; i < numVert; i++) {
    vel.row(i) = (p.row(i) - x_new.row(i)) / timestep;

    vel.row(i) *= dampingFactor; // damping
    // line 14
    x_new.row(i) = p.row(i);
    // line 16, modified according to friction and restitution coefficients.
    // todo, for now assume there are no collisions
  }
  //    t.printTime(" updated velocity and position ");
  //(14)
  V = x_new;

  // (16) Velocity update only for collision , see above
  return x_new;
}

bool PBD::init_IsometricBendingConstraint(const Vector3d &p0,
                                          const Vector3d &p1,
                                          const Vector3d &p2,
                                          const Vector3d &p3, Matrix4d &Q) {
  // Compute matrix Q for quadratic bending
  const Vector3d *x[4] = {&p2, &p3, &p0, &p1};

  const Vector3d e0 = *x[1] - *x[0];
  const Vector3d e1 = *x[2] - *x[0];
  const Vector3d e2 = *x[3] - *x[0];
  const Vector3d e3 = *x[2] - *x[1];
  const Vector3d e4 = *x[3] - *x[1];

  const double c01 = cotTheta(e0, e1);
  const double c02 = cotTheta(e0, e2);
  const double c03 = cotTheta(-e0, e3);
  const double c04 = cotTheta(-e0, e4);

  const double A0 = 0.5 * (e0.cross(e1)).norm();
  const double A1 = 0.5 * (e0.cross(e2)).norm();

  const double coef = -3. / (2. * (A0 + A1));
  const double K[4] = {c03 + c04, c01 + c02, -c01 - c03, -c02 - c04};
  const double K2[4] = {coef * K[0], coef * K[1], coef * K[2], coef * K[3]};

  for (unsigned char j = 0; j < 4; j++) {
    for (unsigned char k = 0; k < j; k++) {
      Q(j, k) = Q(k, j) = K[j] * K2[k];
    }
    Q(j, j) = K[j] * K2[j];
  }

  return true;
}


bool PBD::solve_IsometricBendingConstraint(
    const Vector3d &p0, const Vector3d &p1, const Vector3d &p2,
    const Vector3d &p3, const Matrix4d &Q, Vector3d &corr0, Vector3d &corr1,
    Vector3d &corr2, Vector3d &corr3) {
  const Vector3d *x[4] = {&p2, &p3, &p0, &p1};

  double energy = 0.0;
  for (unsigned char k = 0; k < 4; k++)
    for (unsigned char j = 0; j < 4; j++)
      energy += Q(j, k) * (x[k]->dot(*x[j]));
  energy *= 0.5;

  Vector3d gradC[4];
  gradC[0].setZero();
  gradC[1].setZero();
  gradC[2].setZero();
  gradC[3].setZero();
  for (unsigned char k = 0; k < 4; k++)
    for (unsigned char j = 0; j < 4; j++)
      gradC[j] += Q(j, k) * *x[k];

  double sum_normGradC = 0.0;
  for (unsigned int j = 0; j < 4; j++) {
    sum_normGradC += gradC[j].squaredNorm();
  }
  double eps = 1e-7;
  // exit early if required
  if (fabs(sum_normGradC) > eps) {
    // compute impulse-based scaling factor
    const double s = energy / sum_normGradC;

    corr0 = -bendingStiffness * (s)*gradC[2];
    corr1 = -bendingStiffness * (s)*gradC[3];
    corr2 = -bendingStiffness * (s)*gradC[0];
    corr3 = -bendingStiffness * (s)*gradC[1];

    return true;
  }
  return false;
}

void PBD::solveBendingConstraint() {
  for (int j = 0; j < e4size; j++) {
    Vector3d deltap0, deltap1, deltap2, deltap3;

    // if the common edge is a seam then ignore the bending
    int id0 = e4list(j, 0);
    int id1 = e4list(j, 1);
    if (boundaryVert.contains(id0) && boundaryVert.contains(id1))
      continue;

    int id2 = e4list(j, 2);
    int id3 = e4list(j, 3);
    // now we got the correction delta p, add it to p
    solve_IsometricBendingConstraint(p.row(id0), p.row(id1), p.row(id2),
                                     p.row(id3), Q(j), deltap0, deltap1,
                                     deltap2, deltap3);
    p.row(id0) += deltap0;
    p.row(id1) += deltap1;
    p.row(id2) += deltap2;
    p.row(id3) += deltap3;
  }
}

bool PBD::solve_DistanceConstraint(int v0, int v1, Vector3d &corr0,
                                   Vector3d &corr1) {
  Vector3d p0 = p.row(v0);
  Vector3d p1 = p.row(v1);
  Vector3d n = p1 - p0;
  double d = n.norm();
  n.normalize();

  Vector3d corr;
  /* trial  no elongation, just shortening */

  int face, idx;
  bool swaped = false;
  if (v1 < v0) {
    swap(v0, v1);
    swaped = true;
  }

  // edge to face and index might be wrong ! todo
  if (edgeToFaceAndIndex.find(make_pair(v0, v1)) == edgeToFaceAndIndex.end()) {
    cout << "error face for update not found" << endl;
    exit(1);
  }
  pair<int, int> faceIndex = edgeToFaceAndIndex[make_pair(v0, v1)];

    // assert(restLengths(faceIndex.first, faceIndex.second) > 1e-5);
    assert(restLengths(faceIndex.first, faceIndex.second) > 0);

  corr = distanceStiffness * n *
         (d - restLengths(faceIndex.first, faceIndex.second)) / 2;
  corr0 = corr;
  corr1 = -corr;
  return true;
}

void PBD::solveStretchConstraint() { /*each edges distance should remain, since
                                        we iterate over every face we iterate
                                        over every edge twice- but that should
                                        not be a problem */

  for (auto edge : E) {
    Vector3d deltap0, deltap1;

    solve_DistanceConstraint(edge.first, edge.second, deltap0, deltap1);
    p.row(edge.first) += deltap0;
    p.row(edge.second) += deltap1;
    //
  }
}

// need constrained vertices and how they are defined. best if pulled directly
// to the position or boundary ?
void PBD::solveConstrainedVerticesOnBoundary() {
  for (int i : anchorVert) {
    Vector3d dir = V_initial.row(i) - p.row(i);
    p.row(i) += boundaryStiffness * dir;
  }
}
bool PBD::solveJustMaping(
        int num_ite,
        int sub_step,
        MatrixXd&updated3D, MatrixXd& color,
        vector<MatrixXd>& patches2DV, vector<MatrixXi>& patches2DF,
        vector<MatrixXd>& patches3DV, vector<MatrixXi>& patches3DF,
        double maxAllowed_AverageStretch,
        double maxAllowed_Stretch,
        double maxAllowed_DistanceFromPosition
        ){
    solvedMapping= true;
    edgeLengthsUpdate(1);
    updated3D = computeStressAndVisualize(1,color);

    get3DPatches(patches3DV, patches3DF);
    get2DPatches(patches2DV, patches2DF);
    return analyzeDistortion(maxAllowed_AverageStretch,
        maxAllowed_Stretch,
        maxAllowed_DistanceFromPosition);
}
bool PBD::Solve(int num_ite,
                int sub_step,
                MatrixXd&updated3D, MatrixXd& color,
                vector<MatrixXd>& patches2DV, vector<MatrixXi>& patches2DF,
                vector<MatrixXd>& patches3DV, vector<MatrixXi>& patches3DF,
                double maxAllowed_AverageStretch,
                double maxAllowed_Stretch,
                double maxAllowed_DistanceFromPosition
                )
{
  int global_iteration =0;
  if(solvedMapping) global_iteration++;
  for (size_t s = 0; s <num_ite; s++) {
      cout<<"iteration "<<s<<endl;
     global_iteration++;
    // every few iteration update the 2D map
    if ((global_iteration % sub_step) == 1){
        edgeLengthsUpdate(global_iteration);
//        cout<<restLengths.row(4648)<<" the row of 4648 directly after update "<<endl;
    }
    timeStep();
//    cout<<restLengths.row(4648)<<" the row of 4648"<<endl;
//    igl::writeOBJ("VAfterTimeSTep_"+ to_string(global_iteration)+".obj", V, F);
    updated3D = computeStressAndVisualize(global_iteration,color);

  }
  get3DPatches(patches3DV, patches3DF);
  get2DPatches(patches2DV, patches2DF);
  return analyzeDistortion(maxAllowed_AverageStretch,
                      maxAllowed_Stretch,
                      maxAllowed_DistanceFromPosition);
}
