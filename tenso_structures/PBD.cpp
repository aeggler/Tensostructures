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
void PBD::analyzeDistortion() {
  double maxRelDistortion = -1.;
  double distortionSum = 0;
  int maxDistortionIndex1, maxDistortionIndex2;
  std::vector<double> relDistortionVec;
  MatrixXd currentLengths;
  igl::edge_lengths(V, F, currentLengths);
  for (int i = 0; i < numPatches; i++) { //
    std::map<int, int> mapPatchToFull;
    MatrixXi FpatchI;
    int patchSize = listOfSizes(i);
    VectorXi patch = VectorXi::Zero(patchSize);
    for (int j = 0; j < patchSize; j++) {
      patch(j) = perPatch2DVert[i][j];
    }
    // Step 1 extract the mesh
    MatrixXd VpatchI;
    extract_submesh(V, F, patch, VpatchI, FpatchI, mapPatchToFull);
    for (int j = 0; j < FpatchI.rows(); j++) {
      for (int c = 0; c < 3; c++) {
        int vv0 = FpatchI(j, c);
        int vv1 = FpatchI(j, (c + 1) % 3);
        int v0 = mapPatchToFull[vv0];
        int v1 = mapPatchToFull[vv1];
        if (v1 < v0)
          swap(v0, v1);
        if (edgeToFaceAndIndex.find(make_pair(v0, v1)) ==
            edgeToFaceAndIndex.end()) {
          cout << "in analyze step: error face for update not found" << endl;
          exit(1);
        }
        // face found, we can update the rest length
        pair<int, int> faceAndIndex = edgeToFaceAndIndex[make_pair(v0, v1)];
        double temp = currentLengths(faceAndIndex.first, faceAndIndex.second);
        double diff =
            temp -
            restLengths(
                j, (c + 2) %
                       3); // because at this point rest lengths are 2d lengths
        double relDistortion = abs(diff) / temp;

        if (relDistortion > maxRelDistortion) {
          maxRelDistortion = relDistortion;
          maxDistortionIndex1 = v0;
          maxDistortionIndex2 = v1;
        }
        double factor = 0.5;
        // if boundary then change has double power
        if (globalBoundary.contains(v0) && globalBoundary.contains(v1)) {
          factor *= 2;
          relDistortionVec.push_back(
              relDistortion); // so that it is also twice in the average
        }
        // avoid summing twice
        distortionSum += factor * abs(diff);
        relDistortionVec.push_back(relDistortion);
      }
    }
  }
  int count = static_cast<double>(relDistortionVec.size());
  double avg =
      std::reduce(relDistortionVec.begin(), relDistortionVec.end()) / (count);
  cout << endl
       << endl
       << "In last simulation: Sum of distortions " << distortionSum
       << ", relative distortion " << avg * 100 << "%" << endl;
  cout << "In last simulation: Max relative distortion "
       << maxRelDistortion * 100 << " % , occurs between verts "
       << maxDistortionIndex1 << " and " << maxDistortionIndex2 << endl
       << endl;
  outFile << endl
          << endl
          << "In last simulation: Sum of distortions " << distortionSum
          << ", relative distortion " << avg * 100 << "%" << endl;
  outFile << "In last simulation: Max relative distortion "
          << maxRelDistortion * 100 << " % , occurs between verts "
          << maxDistortionIndex1 << " and " << maxDistortionIndex2 << endl
          << endl;
}
void PBD::edgeLengthsUpdate(int globIteration) {
  //    restLengths*= (1/0.9);
  double maxRelDistortion = -1.;
  double distortionSum = 0;
  int maxDistortionIndex1, maxDistortionIndex2;
  MatrixXd currentLengths;
  igl::edge_lengths(V, F, currentLengths);
  restLengths.setZero();
  std::vector<double> relDistortionsVec;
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
        bool globalBound =
            (globalBoundary.contains(v0) && globalBoundary.contains(v1));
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

        restLengths(faceAndIndex1.first, faceAndIndex1.second) +=
            factor * (edgeLengths2D(j, (c + 2) % 3));
        if (!globalBound) {
          pair<int, int> faceAndIndex2 = faces[1];
          assert(faceAndIndex2.first < currentLengths.rows() &&
                 faceAndIndex2.second < 3);
          restLengths(faceAndIndex2.first, faceAndIndex2.second) +=
              factor * (edgeLengths2D(j, (c + 2) % 3));
        }
      }
    }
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

  outFile << endl
          << endl
          << "Sum of distortions " << distortionSum << ", relative distortion "
          << avg * 100 << "%" << endl;
  outFile << "Max relative distortion " << maxRelDistortion * 100
          << " % , occurs between verts " << maxDistortionIndex1 << " and "
          << maxDistortionIndex2 << endl
          << endl;
  vel = MatrixXd::Zero(numVert, 3); // clear velocity due to new directions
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
  // igl::writeOBJ("patch"+to_string(i)+"_extracted.obj", VpatchI, FpatchI);
  MatrixXd extractedEdgeLengths;
  igl::edge_lengths(VpatchI, FpatchI, extractedEdgeLengths);
  double avgOrig =
      extractedEdgeLengths.sum() / (extractedEdgeLengths.rows() * 3);

  // Step 2 get an initial guess from lscm
  MatrixXd VpatchIMapped;
  if (globIteration == 1) {
    // first iteration, we need to run lscm to find initial guess
    bool worked = igl::lscm(VpatchI, FpatchI, VpatchIMapped);
    // ugly hack. I am sorry for this. But it is just the first iteration where
    // we need an even so bad guess. I do not care as immediately after we will
    // run arap
    if (!worked) {
      while (!worked) {
        cout << "lscm failed, trying again" << endl;
        worked = igl::lscm(VpatchI, FpatchI, VpatchIMapped);
      }
    }
    VectorXi perIdxComponentTEst;
    cout << igl::facet_components(FpatchI, perIdxComponentTEst)
         << " num components" << endl;
    assert(worked);
    MatrixXd mappedEdgeLengths;
    igl::edge_lengths(VpatchIMapped, FpatchI, mappedEdgeLengths);
    double avgMapped = mappedEdgeLengths.sum() / (mappedEdgeLengths.rows() * 3);
    double scale = avgOrig / avgMapped;
    VpatchIMapped *= scale;
    cout << "changed scale to " << scale << endl;
    MatrixXd VpatchIMapped2D = MatrixXd::Zero(VpatchIMapped.rows(), 3);
    VpatchIMapped2D.block(0, 0, VpatchIMapped.rows(), 2) = VpatchIMapped;
    // igl::writeOBJ("patch"+to_string(i)+"_flatened.obj", VpatchIMapped2D,
    // FpatchI);
  } else {
    VpatchIMapped = oldArapGuessesPerPatch[i];
  }

  // Step 3: Setup ARAP
  igl::ARAPData arap_data;
  arap_data.max_iter = 50;             // Number of ARAP iterations
  Eigen::VectorXi vert_constraints(3); // No constraints
  vert_constraints(0) = FpatchI(0, 0);
  vert_constraints(1) = FpatchI(0, 1);
  vert_constraints(2) = FpatchI(0, 2);
  // ARAP works in 2D
  int dim = 2;
  igl::arap_precomputation(VpatchI, FpatchI, dim, vert_constraints, arap_data);

  // Step 4: Run ARAP solver
  MatrixXd vert_pos(3, 2);
  vert_pos.row(0) = VpatchIMapped.row(FpatchI(0, 0));
  vert_pos.row(1) = VpatchIMapped.row(FpatchI(0, 1));
  vert_pos.row(2) = VpatchIMapped.row(FpatchI(0, 2));
  if (!igl::arap_solve(vert_pos, arap_data, VpatchIMapped)) {
    std::cerr << "ARAP failed!" << std::endl;
    return;
  }
  // update the saved guess
  oldArapGuessesPerPatch[i] = VpatchIMapped;
  MatrixXd UVArap;
  UVArap.resize(VpatchIMapped.rows(), 3);
  UVArap.setZero();
  UVArap.block(0, 0, VpatchIMapped.rows(), 2) = VpatchIMapped;
  // igl::writeOBJ("iteration_"+ to_string(globIteration)
  // +"_patch"+to_string(i)+"_arap.obj", UVArap, FpatchI);
  igl::edge_lengths(UVArap, FpatchI, edgeLengths2D);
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
      assert(restLengths(i, j) > 1e-5);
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
    igl::jet(stressPerFace, true, color);
    int n = globalBoundaryVector.rows();
    for (int i = 0; i < n; i++) {
      int v0 = globalBoundaryVector(i);
      int v1 = globalBoundaryVector((i + 1) % n);
      if (v1 < v0)
        swap(v0, v1);
      pair<int, int> currEdge = edgeToFaceAndIndex[make_pair(v0, v1)];
      currentStretchSum += currentStretch(currEdge.first, currEdge.second);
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
  for (int i = 0; i < 1; i++) { //} num_const_iterations; i++){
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
// oke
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

// ok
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
// ok
void PBD::solveBendingConstraint() {
  // for each pair of adjacent triangles, precomputed from restshape (2D pattern
  // TODO)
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

// ok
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

  corr = distanceStiffness * n *
         (d - restLengths(faceIndex.first, faceIndex.second)) / 2;
  corr0 = corr;
  corr1 = -corr;
  return true;
}
// ok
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

void PBD::Solve(int num_ite, int sub_step) 
{
  int global_iteration =0;
  for (size_t s = 0; s < num_ite; s++) {
    timeStep();

    MatrixXd color;
    global_iteration++;
    MatrixXd Vtemp = computeStressAndVisualize(global_iteration,color);

    // every few iteration update the 2D map
    if ((global_iteration % sub_step) == 0)
      edgeLengthsUpdate(global_iteration);
  }
}

void scaleV(MatrixXd &Vscaled, MatrixXd &V) {
  // Compute the bounding box of the mesh
  Eigen::Vector3d min_corner = V.colwise().minCoeff();
  Eigen::Vector3d max_corner = V.colwise().maxCoeff();

  // Calculate the current size in X and Y dimensions
  double x_size = max_corner(0) - min_corner(0);
  double y_size = max_corner(1) - min_corner(1);

  // Find the limiting dimension (the one that will reach 200 first)
  double scale_factor = 1.0;
  if (x_size > 0 && y_size > 0) {
    double x_scale = 180.0 / x_size;
    double y_scale = 180.0 / y_size;
    scale_factor = std::min(x_scale, y_scale);
  }
  cout << "the scale factor is " << scale_factor << endl;

  // Center the mesh at the origin (in X-Y plane)
  Eigen::Vector3d center;
  center << (min_corner(0) + max_corner(0)) / 2.0,
      (min_corner(1) + max_corner(1)) / 2.0,
      0; // Keep Z as is

  // Apply scaling and centering
  for (int i = 0; i < Vscaled.rows(); i++) {
    // Center the mesh
    Vscaled(i, 0) -= center(0);
    Vscaled(i, 1) -= center(1);

    // Scale the mesh
    Vscaled(i, 0) *= scale_factor;
    Vscaled(i, 1) *= scale_factor;
    Vscaled(i, 2) *= scale_factor; // Also scale Z to maintain proportions
  }
  // make bottom left 0,0
  double minx = abs(Vscaled.col(0).minCoeff());
  double miny = abs(Vscaled.col(1).minCoeff());
  for (int i = 0; i < Vscaled.rows(); i++) {
    Vscaled(i, 0) += minx;
    Vscaled(i, 1) += miny;
  }
  //    Vscaled.col(0) += minx;
  //    Vscaled.col(1) += abs(Vscaled.col(1).minCoeff());
}
