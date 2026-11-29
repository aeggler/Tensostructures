//
// Created by Anna Maria Eggler on 30.04.2025.
//

#ifndef TENSO_STRUCTURES_BOUNDARYROPESOPT_H
#define TENSO_STRUCTURES_BOUNDARYROPESOPT_H

#endif //TENSO_STRUCTURES_BOUNDARYROPESOPT_H
#include <igl/boundary_loop.h>
#include <igl/per_vertex_normals.h>
#include <Eigen/Core>
#include <Eigen/Dense>
#include <gurobi_c++.h>
#include <vector>
#include <iostream>
#include <memory>
#include "igl/bounding_box_diagonal.h"
using namespace std;

// NEW: early stop of the rope optimization: Gurobi stops by itself at the
// gap StopGap (MIPGap); this callback stops it also when the gap is already
// below StallGap and nothing improved (best solution or bound, relative
// change below StallImprove) for StallTime seconds
class RopesStallCallback : public GRBCallback {
public:
  double StallGap = 0.30;
  double StallTime = 30;
  double StallImprove = 0.01;

private:
  double LastBest = GRB_INFINITY, LastBound = -GRB_INFINITY;
  double LastChangeTime = 0;

protected:
  void callback() override {
    try {
      if (where != GRB_CB_MIP)
        return;
      double Best = getDoubleInfo(GRB_CB_MIP_OBJBST);
      double Bound = getDoubleInfo(GRB_CB_MIP_OBJBND);
      double Time = getDoubleInfo(GRB_CB_RUNTIME);
      double Scale = std::max(1e-9, std::abs(Best));
      bool Changed =
          (LastBest >= GRB_INFINITY) ||
          (std::abs(Best - LastBest) > StallImprove * Scale) ||
          (std::abs(Bound - LastBound) > StallImprove * Scale);
      if (Changed) {
        LastBest = Best;
        LastBound = Bound;
        LastChangeTime = Time;
        return;
      }
      if (Best >= GRB_INFINITY)
        return; // (no solution yet)
      double Gap = std::abs(Best - Bound) / Scale;
      if ((Gap <= StallGap) && ((Time - LastChangeTime) >= StallTime)) {
        std::cout << "ropes: stopped, gap " << 100 * Gap << "% and no improvement for "
                  << Time - LastChangeTime << " s" << std::endl;
        GRBCallback::abort(); // (not std::abort)
      }
    } catch (...) {
    }
  }
};

class BoundaryNormalOptimization {
public:
    BoundaryNormalOptimization(
            const Eigen::MatrixXd &V,
            const Eigen::MatrixXi &F,
            const std::vector<int> &vertices_of_interest,
            const Eigen::MatrixXd& restLengths,
            int max_boundary_points ,
            double max_connections_per_vertex ,
            double connection_penalty   // Penalty for each connection to minimize connections
            , double maxForcePerRope,
            double maxHeight,
            // NEW: a pole in the middle of the bbox (under the tent), and the
            // ropes from the top of the poles down to the anchors
            bool use_central_pole = false,
            bool ropes_from_above = true,
            // NEW: symmetric ropes, only the half space N.p >= D (anchors and
            // poles); the caller mirrors the result
            bool use_half = false,
            Eigen::Vector3d half_n = Eigen::Vector3d(1, 0, 0),
            double half_d = 0
    ) :
            V_(V),
            F_(F),
            maxForcePerRope_(maxForcePerRope),
            maxHeight_(maxHeight),
            vertices_of_interest_(vertices_of_interest),
            restLengths_(restLengths),
            max_NumberOf_boundary_points_(max_boundary_points),
            max_connections_per_vertex_(max_connections_per_vertex),
            connection_penalty_(connection_penalty),
            UseCentralPole_(use_central_pole),
            RopesFromAbove_(ropes_from_above),
            UseHalf_(use_half), HalfN_(half_n.normalized()), HalfD_(half_d) {
        std::cout<<"starting the init "<<F_.rows()<<std::endl;
        // Extract the boundary loop
        std::vector<std::vector<int>> boundary;
        igl::boundary_loop(F_, boundary);
        double BBdiag = igl::bounding_box_diagonal(V_);
        // maxHeight*= BBdiag;
        // (the parameter was scaled, not the member: maxHeight_ stayed the
        // absolute value of the interface, the bounds of the heights depended
        // on the size of the mesh; now Max Height is a fraction of the
        // diagonal above the lowest point of the mesh)
        BBDiag_ = BBdiag;
        BaseZ_ = V_.col(2).minCoeff();
        // maxHeight_ = BaseZ_ + maxHeight * BBdiag;
        // (fraction of the diagonal: poles too short, under the tent)
        // maxHeight_ = maxHeight;
        // (absolute z, as the original: 50 on a mesh of diagonal 5 sends all
        // the ropes to the sky; depends on the size of the model)
        // now relative to the height of the tent: 1 = the highest point of
        // the membrane, 1.25 = a quarter more
        double TopZ = V_.col(2).maxCoeff();
        maxHeight_ = BaseZ_ + maxHeight * (TopZ - BaseZ_);
        // (length unit of the fixed steps / margins, 1 for a diagonal of 500)
        Unit_ = BBdiag / 500.0;

        // Convert boundary to a sequence of 3D points
        std::vector<int> alsoOnBound;
        boundary_points_.clear();
        std::cout<<"before clearing the boundary points "<<boundary.size()<<std::endl;
        std::cout<<vertices_of_interest_.size()<<std::endl;
        // (half space: tolerance at the size of the mesh)
        HalfTol_ = 1e-4 * BBdiag;
        if (UseHalf_) {
            std::vector<int> HalfVert;
            for (int v : vertices_of_interest_)
                if (InHalf(V_.row(v).transpose()))
                    HalfVert.push_back(v);
            std::cout << "ropes: symmetric, " << HalfVert.size() << " of "
                      << vertices_of_interest_.size() << " anchors on the half" << std::endl;
            vertices_of_interest_ = HalfVert;
        }
        for (int i = 0; i < boundary.size(); i++) {
            for(int j = 0; j < boundary[i].size(); j++) {
                // (symmetric: only the poles on the half)
                if (UseHalf_ && !InHalf(V_.row(boundary[i][j]).transpose()))
                    continue;
                boundary_points_.push_back(V_.row(boundary[i][j]));
                if (std::find(vertices_of_interest_.begin(), vertices_of_interest_.end(), boundary[i][j]) != vertices_of_interest_.end()) {
                    // boundary[i][j] is in vertices_of_interest_
                    alsoOnBound.push_back(boundary[i][j]);
                }
            }

        }

        double maxX = V.col(0).maxCoeff();
        double minX = V.col(0).minCoeff();
        double maxY = V.col(1).maxCoeff();
        double minY = V.col(1).minCoeff();
        VectorXd middle = VectorXd::Zero(3);
        middle(0) = (maxX + minX)/2; // 173./2;
        middle(1) = (maxY + minY)/2; //225./2;
        // middle(2) = -94.7724;
        // (z of one specific model; replaced by the height anyway)
        middle(2) = BaseZ_;
        // boundary_points_.push_back(middle);
        // (the middle pole is under the tent: optional, off by default)
        if (UseCentralPole_)
            boundary_points_.push_back(middle);


        std::cout<<"Boundary points: "<<boundary_points_.size()<<std::endl;

        std::vector<int> vertices_of_interest_copy;
        for(int i = 0; i< vertices_of_interest_.size(); i++){
            if(std::find(alsoOnBound.begin(), alsoOnBound.end(), vertices_of_interest_[i]) == alsoOnBound.end()){// not on boundary, so push back
                vertices_of_interest_copy.push_back(vertices_of_interest_[i]);
            }
        }
        std::cout<<"before vertices of interest was "<<vertices_of_interest_.size()<<" now it is "<<vertices_of_interest_copy.size()<<std::endl;
        vertices_of_interest_.clear();
        vertices_of_interest_ = vertices_of_interest_copy;

        // Compute vertex normals
        igl::per_vertex_normals(V_, F_, N_);
        N_.rowwise().normalize();

        tensionForcePerVert.resize(vertices_of_interest_.size(), 3);
        MatrixXd currentRestLengths;
        igl::edge_lengths(V_, F_, currentRestLengths);
        vector<vector<int>> vertexFaceAdjecencyList;
        createVertexFaceAdjacencyList(F_, vertexFaceAdjecencyList);
        double gravityFactor = 0.01;

        for(int i = 0; i < vertices_of_interest_.size(); i++){
            int v = vertices_of_interest_[i];
            Eigen::Vector3d force = Eigen::Vector3d::Zero();
            for(int j = 0; j < vertexFaceAdjecencyList[v].size(); j++){
                int f = vertexFaceAdjecencyList[v][j];

                int viIdx;
                if(F_(f, 0) == v){
                    viIdx = 0;
                }else if (F_(f, 1) == v){
                    viIdx = 1;
                }else if (F_(f, 2) == v){
                    viIdx = 2;
                }else{
                    std::cout<<"Error: vertex "<<v<<" not found in face "<<f<<std::endl;
                    continue;
                }

                Eigen::Vector3d vi = V_.row(F_(f, viIdx));
                int plus1 = (viIdx+1)%3;
                int plus2 = (viIdx+2)%3;
                Eigen::Vector3d v1 = V_.row(F_(f, plus1));
                Eigen::Vector3d v2 = V_.row(F_(f, plus2));
                // compute forces to both
                Eigen::Vector3d edge1 = v1 - vi;
                Eigen::Vector3d edge2 = v2 - vi;
                Eigen::Vector3d force1 = edge1.normalized() * (currentRestLengths(f, plus2)-restLengths_(f, plus2 )) ;// because the edge appears in two faces
                Eigen::Vector3d force2 = edge2.normalized() * ( currentRestLengths(f, plus1)- restLengths_(f, plus1) ) ;
                force += force1 + force2;

            }
            Eigen::Vector3d gravity = Eigen::Vector3d(0, 0, -9.81) * gravityFactor;
            force += gravity;
            tensionForcePerVert.row(i) = force;
        }
        cout<<"tensionForcePerVert: "<<tensionForcePerVert<<endl;

        // precompute the heights for each vertex boundary poiunt pair
//        minHeightsPerVertPerPole = computeAllMinHeights(V_.col(2).minCoeff()-10,maxHeight_);
        // computeAllRanges(V_.col(2).minCoeff()-10,maxHeight_, minHeightsPerVertPerPole, maxHeightsPerVertPerPole);
        // (margin of 10 units at the size of the mesh)
        computeAllRanges(BaseZ_ - 10 * Unit_, maxHeight_,
                         minHeightsPerVertPerPole, maxHeightsPerVertPerPole);
        cout<<"finished computing the ranges "<<boundary_points_.size()<<endl;
        poleHeights = computePoleHeights(boundary_points_.size() );
        cout<<"finished computing the min heights"<<endl;
    }

    // Compute a point on the boundary based on parameter s ∈ [0,1]
    Eigen::Vector3d computeBoundaryPosition(int s, double h ) const {
       // no more interpolation
        Eigen::Vector3d boundary_pos =  boundary_points_[s];
        boundary_pos[2] = h; // Set the height to h
        return boundary_pos;
    }
    VectorXd computePoleHeights(int numPoles){
        VectorXd maxPoleHeight = VectorXd ::Zero(numPoles);
        maxPoleHeight.setConstant(maxHeight_);
        double base = V_.col(2).minCoeff();
        double epsilon = 1e-3;
        cout<<numPoles<<" num Poles and max height "<<maxHeight_<<endl;

        // for(int i =0 ; i<numPoles-1; i++){
        // (the last one is the middle pole only if there)
        int NumBorderPoles = UseCentralPole_ ? numPoles - 1 : numPoles;
        for(int i =0 ; i<NumBorderPoles; i++){
//            cout<<numPoles<<" pole point "<<i<<endl;
//            return maxPoleHeight;
            Eigen::Vector3d pole_point = boundary_points_[i];
            pole_point(2) = base;
            // direction is straight up!
            Eigen::Vector3d direction= Eigen::Vector3d ::Zero();
            direction(2) = 1;
            // find intersections with the mesh
            std::vector<igl::Hit> hits;
            bool found = ray_mesh_intersect(pole_point, direction, V_, F_, hits);

            if(found){
                double tmin= 1e9;
                bool validT = false;
                for (const auto& hit : hits){
                    if(hit.t< epsilon) continue;
                    VectorXd intersectPoint = pole_point + hit.t * direction;
                    if((intersectPoint-boundary_points_[i]).norm() <= epsilon){
                        continue;
                    }
                    validT = true;
                    tmin = std::min(tmin, static_cast<double>(hit.t));
                }
                if(validT) maxPoleHeight(i) = base+tmin;
            }
            cout<<pole_point.transpose()<< " pole point "<<i<<" height "<<maxPoleHeight(i)<<endl;
        }
        return maxPoleHeight;
    }
    double computeMinHeight(const Eigen::Vector3d& vertPos, const Eigen::Vector3d& polePos,
                            const igl::AABB<Eigen::MatrixXd, 3>& tree,int vertIdx, int poleIdx,
                            double h_min , double h_max,
                            double epsilon = 1e-4) {
        double low = h_min, high = h_max, best = h_max;
        bool foundValidHeight = false;

        while ((high - low) > epsilon) {
            double mid = 0.5 * (low + high);
//            if(vertIdx== 87)cout<<"with poleIDx "<<poleIdx<<"low: "<<low<<" high: "<<high<<" mid "<<mid<<endl;

            Eigen::Vector3d pole_point(polePos(0), polePos(1), mid);

            Eigen::RowVector3d source = vertPos.transpose();
            Eigen::RowVector3d target = pole_point.transpose();
            Eigen::RowVector3d dir = target - source;

            // Check for intersection using libigl::ray_mesh_intersect
            Eigen::Vector3d d = dir.normalized();
            igl::Hit hit;
            vector<igl::Hit> hits;
            bool found = tree.intersect_ray(V_, F_, source, dir, 1e-6, hit);
            bool found1 = ray_mesh_intersect( source, dir, V_, F_,hits);

            bool anyWithinSegment= false ;
            for(int i = 0; i<hits.size(); i++){
                if(hits[i].t< dir.norm() && hits[i].t> epsilon){
                    anyWithinSegment = true;
                    break;
                }
            }
            // Check if the intersection lies within the segment [0, 1]
            if (( found ||found1) && anyWithinSegment) {

                low = mid;  // too low, intersected
            } else {
                best = mid; // valid height, try smaller
                high = mid;
                foundValidHeight = true;

            }
        }

        if (!foundValidHeight) {
            return -2 * h_min;
        }


        return best;
    }
    bool rayTriangleIntersect(
            const Vector3d &orig, const Vector3d &dir,
            const Vector3d &v0, const Vector3d &v1, const Vector3d &v2,
            double &t)
    {
        double EPSILON = 1e-4;
        Vector3d edge1 = v1 - v0;
        Vector3d edge2 = v2 - v0;

        Vector3d h = dir.cross(edge2);
        double a = edge1.dot(h);

        if (std::abs(a) < EPSILON)
            return false; // Ray is parallel to triangle

        double f = 1.0 / a;
        Vector3d s = orig - v0;
        double u = f * s.dot(h);
        if (u < 0.0 || u > 1.0)
            return false;

        Vector3d q = s.cross(edge1);
        double v = f * dir.dot(q);
        if (v < 0.0 || u + v > 1.0)
            return false;

        // At this stage we can compute t to find out where the intersection point is on the line
        t = f * edge2.dot(q);
        if (t > EPSILON)
            return true; // Ray intersection
        else
            return false; // Line intersection but not a ray intersection
    }


    void findRayMeshIntersections(
            const Vector3d &source,
            const Vector3d &dir,
            const MatrixXd &V_,
            const MatrixXi &F_,
            std::vector<double> &hits)
    {
        hits.clear();
        for (int i = 0; i < F_.rows(); ++i) {
            Vector3d v0 = V_.row(F_(i, 0));
            Vector3d v1 = V_.row(F_(i, 1));
            Vector3d v2 = V_.row(F_(i, 2));

            double t;
            if (rayTriangleIntersect(source, dir, v0, v1, v2, t)) {
                hits.push_back(t);
            }
        }
    }

    std::pair<double, double> computeRange(
            const Eigen::Vector3d& vertPos,
            const Eigen::Vector3d& polePos,
            const igl::AABB<Eigen::MatrixXd, 3>& tree,
            int vertIdx, int poleIdx,
            double h_min, double h_max,
            double step = -1, double epsilon = -1) {
        // (step 1 and epsilon 1e-6 absolute before: relative to the size now)
        // (at most 500 heights tested on the range)
        if (step <= 0)
            step = std::max(Unit_, (h_max - h_min) / 500.0);
        if (epsilon <= 0)
            epsilon = 1e-5 * BBDiag_;

        std::vector<std::pair<double, double>> valid_ranges;
        bool in_valid_range = false;
        double range_start = -1;
//        if(poleIdx ==-1) cout<<"starting with hmin "<<h_min<<" hmax "<<h_max<<endl;
        for (double h = h_min; h <= h_max; h += step) {
            Eigen::Vector3d pole_point(polePos(0), polePos(1), h);

            Eigen::RowVector3d source = vertPos.transpose();
            Eigen::RowVector3d target = pole_point.transpose();
            Eigen::RowVector3d dir = target - source;

//            std::vector<igl::Hit> hits;
//            bool found = ray_mesh_intersect(source, dir.normalized(), V_, F_, hits);
            // vector<double> hitsV;
            // findRayMeshIntersections(source, dir.normalized(), V_, F_, hitsV);
            // bool intersects = false;
            // for (const auto& hit : hitsV) {
            //     if (hit < dir.norm() && hit > epsilon) {
            //         intersects = true;
            //         break;
            //     }
            // }
            // (all the faces tested for each height: the first hit after
            // epsilon with the AABB tree, same result)
            bool intersects = false;
            {
                Eigen::RowVector3d d = dir.normalized();
                igl::Hit hit;
                if (tree.intersect_ray(V_, F_, source, d, epsilon, hit))
                    intersects = (hit.t < dir.norm());
            }

            if (!intersects) {
                if (!in_valid_range) {
                    range_start = h;
                    in_valid_range = true;
                }
            } else {
                if (in_valid_range) {
                    valid_ranges.push_back({range_start, h - step});
                    in_valid_range = false;
                }
            }
        }

        if (in_valid_range) {
            valid_ranges.push_back({range_start, h_max});
        }

        // // Return the *first* valid range found, or {-1, -1} if none
        // if (!valid_ranges.empty()) {
        //     return valid_ranges.front();
        // } else {
        //     return { -1, -1 };
        // }
        // (the search starts below the lowest point: the first free range was
        // often under the ground, below the lower bound of the heights, no
        // solution; now the first range above the ground, cut at the ground)
        if (!RopesFromAbove_) {
            for (const std::pair<double, double> &R : valid_ranges) {
                if (R.second < BaseZ_)
                    continue;
                if (R.first > h_max)
                    break;
                return {std::max(R.first, BaseZ_), R.second};
            }
            return { -1, -1 };
        }
        // (the first free range from below is usually under the membrane:
        // pole tip low and the rope going up to the anchor; the highest free
        // range above the anchor instead, rope from the pole top down)
        double LowZ = std::max(BaseZ_, vertPos(2));
        for (int r = (int)valid_ranges.size() - 1; r >= 0; r--) {
            const std::pair<double, double> &R = valid_ranges[r];
            if (R.second < LowZ)
                break;
            if (R.first > h_max)
                continue;
            return {std::max(R.first, LowZ), std::min(R.second, h_max)};
        }
        return { -1, -1 };
    }

    void computeAllRanges(double h_min, double h_max, Eigen::MatrixXd& minHeightsPerVertPerPole_, Eigen::MatrixXd& maxHeightsPerVertPerPole_){
        int vert = vertices_of_interest_.size();
        int poles = boundary_points_.size();

        igl::AABB<Eigen::MatrixXd, 3> tree;
        tree.init(V_, F_);
        double eps = 1e-5;
        minHeightsPerVertPerPole_= Eigen::MatrixXd::Zero(vert, poles);
        maxHeightsPerVertPerPole_= Eigen::MatrixXd::Zero(vert, poles);

        for (int i = 0; i < vert; i++){
            cout<<"computing range for vert "<<i<<endl;
            Eigen::Vector3d vertPos = V_.row(vertices_of_interest_[i]);
            for (int j = 0; j < poles; j++){
                Eigen::Vector3d polePos = boundary_points_[j];
                int poleIdx = j;
                if(j==poles-1){
                    poleIdx = -1;
                }
                std::pair<double, double> range = computeRange(vertPos,polePos,tree, vertices_of_interest_[i], poleIdx,  h_min ,  h_max);
                if(j==poles-1){
                    cout<<vertices_of_interest_[i]<< " the range for vert "<<i<<" and them middle pole "<<j<<" is "<<range.first<<" "<<range.second<<endl;
                }
                if (range.first != -1 && range.second != -1) {
                    minHeightsPerVertPerPole_(i, j) = range.first;
                    maxHeightsPerVertPerPole_(i, j) = range.second;
                } else {
                    minHeightsPerVertPerPole_(i, j) = -2 * h_min;
                    maxHeightsPerVertPerPole_(i, j) = -2 * h_min;
                }
            }
        }

    }

    Eigen::MatrixXd computeAllMinHeights(double h_min , double h_max){
        igl::AABB<Eigen::MatrixXd, 3> tree;
        tree.init(V_, F_);
        int vert = vertices_of_interest_.size();
        int poles = boundary_points_.size();


        double eps = 1e-5;
        Eigen::MatrixXd minHeightsPerVertPerPole_ = Eigen::MatrixXd::Zero(vert, poles);
        for (int i = 0; i < vert; i++){
            Eigen::Vector3d vertPos = V_.row(vertices_of_interest_[i]);
            vertPos(2) += 1e-4;
            for (int j = 0; j < poles; j++){
                Eigen::Vector3d polePos = boundary_points_[j];
                minHeightsPerVertPerPole_(i, j) = eps+ computeMinHeight(vertPos,polePos, tree, vertices_of_interest_[i], j,  h_min ,  h_max);
//                cout<<"min height for vert "<<vertices_of_interest_[i]<<" and pole "<<j<<" is "<<minHeightsPerVertPerPole_(i, j)<<endl;

//                    std::vector<std::vector<int>> boundary;
//                    igl::boundary_loop(F_, boundary);
//                    int idx;
//                    if(boundary[0].size()> j) idx = boundary[0][j];
//                    else idx = boundary[1][j - boundary[0].size()];
//                    cout<<"pole j is "<<j<<" and the idx is "<<idx<<endl;
//                    cout<<polePos.transpose()<<endl<<" min height "<<minHeightsPerVertPerPole_(i, j)<<" height, pos "<<vertPos.transpose()<<endl;



            }
        }
        return minHeightsPerVertPerPole_;

    }



    bool solve() {
        // todo add how much we add a force, to get closer to equilibrium
        // test sum of forces instead of dot product
        normAlignWeight_ =1;
        try {
            // Create Gurobi environment and model
            GRBEnv env = GRBEnv();
            GRBModel model = GRBModel(env);

            // Create variables for the s parameters (boundary positions)
            std::vector<GRBVar> s_vars;
            int maxVal = boundary_points_.size()-1;
            for (int i = 0; i < max_NumberOf_boundary_points_; i++) {
                s_vars.push_back(model.addVar(0.0, maxVal, 0.0, GRB_INTEGER, "s_" + std::to_string(i)));
            }

            // For each s_var[j], create indicator variables for each possible index value
            std::vector<std::vector<GRBVar>> s_index_indicators;
            for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                std::vector<GRBVar> indicators;
                for (int k = 0; k <= maxVal; k++) {
                    indicators.push_back(model.addVar(0.0, 1.0, 0.0, GRB_BINARY,
                                                      "s_" + std::to_string(j) + "_is_" + std::to_string(k)));
                }
                s_index_indicators.push_back(indicators);

                // Add constraint that s_vars[j] equals the selected index
                GRBLinExpr indexSum = 0;
                for (int k = 0; k <= maxVal; k++) {
                    indexSum += k * indicators[k];
                }
                model.addConstr(s_vars[j] == indexSum);

                // Add constraint that exactly one indicator is 1
                GRBLinExpr indicatorSum = 0;
                for (int k = 0; k <= maxVal; k++) {
                    indicatorSum += indicators[k];
                }
                model.addConstr(indicatorSum == 1);
            }
            // add a constraint that each position may appear only once
            for (int k = 0; k <= maxVal; k++) {
                GRBLinExpr indicatorSum = 0;
                for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                    indicatorSum += s_index_indicators[j][k];
                }
                model.addConstr(indicatorSum <= 1, "only_one_" + std::to_string(k));
            }

            cout<<"Boundary points: "<<s_vars.size()<<endl;
            // Create variables for heights
            std::vector<std::vector<GRBVar>> h_vars(vertices_of_interest_.size());

            // Create binary variables to indicate which connections are used
            std::vector<std::vector<GRBVar>> use_connection(vertices_of_interest_.size());


            // Create variables and constraints
            for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
                double lowerBound = V_.col(2).minCoeff();//V_(vertices_of_interest_[i], 2);
                for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                    // Height variable for this connection
                    h_vars[i].push_back(model.addVar(lowerBound, maxHeight_, 0.0, GRB_CONTINUOUS,
                                                     "h_" + std::to_string(i) + "_" + std::to_string(j)));

                    // variable indicating if this connection is used
                    use_connection[i].push_back(model.addVar(0.0, maxForcePerRope_, 0.0, GRB_CONTINUOUS,//GRB_BINARY,
                                                             "use_" + std::to_string(i) + "_" + std::to_string(j)));
                }
            }
            // make sure we avoid really small values
            for (int i = 0 ; i< vertices_of_interest_.size(); i++){
                for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                    //changed
//                    model.addConstr(use_connection[i][j] >= 0.05, "min_height_" + std::to_string(i) + "_" + std::to_string(j));
                }
            }

            double nonValue =-2*( V_.col(2).minCoeff()-10);
            int NumBlocked = 0;
            // gen constraint that we have at least the computed value
            for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
                for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                    // for(int k = 0 ; k<maxVal; k++){
                    // (the last pole, the middle one, was skipped)
                    for(int k = 0 ; k<=maxVal; k++){
                        double minH = minHeightsPerVertPerPole(i, k);
                        double maxH = maxHeightsPerVertPerPole(i, k);
//                        if (minH == nonValue )
//                        {
//                            model.addConstr(s_index_indicators[j][k] == 0, "min_height_" + std::to_string(i) + "_" + std::to_string(j));
//                            continue;
//                        }
                        // OLD: for a pole with no free line to vertex i the range was
                        // the fake value -2*h_min (above Max Height, or below the
                        // lowest point) and the height had to be in it even if the
                        // rope was not used: a pole was possible only if visible by
                        // ALL the vertices, often none, no solution. Now such a
                        // pole only forbids that rope (force 0).
                        bool Blocked = (minH == nonValue) || (maxH < minH) ||
                                       (minH > poleHeights[k]) ||
                                       (minH > maxHeight_);
                        if (Blocked) {
                            model.addGenConstrIndicator(s_index_indicators[j][k], 1, use_connection[i][j] <= 0, "blocked_" + std::to_string(i) + "_" + std::to_string(j) + "_" + std::to_string(k));
                            NumBlocked++;
                            continue;
                        }
                        // Add constraint that h_vars[i][j] is less than the maximum height
                        model.addGenConstrIndicator(s_index_indicators[j][k], 1, h_vars[i][j] >= minH, "max_height_" + std::to_string(i) + "_" + std::to_string(j));
                        model.addGenConstrIndicator(s_index_indicators[j][k], 1, h_vars[i][j] <= maxH, "max_height_" + std::to_string(i) + "_" + std::to_string(j));
                        // make sure the pole is small enough to not interfere with the mesh itself, percomputed values
                        model.addGenConstrIndicator(s_index_indicators[j][k], 1, h_vars[i][j] <= poleHeights[k], "dummyMaxPolesHeight");
                    }
                }
            }

            // Add constraint: each vertex connects to at most max_connections_per_vertex boundary points
            for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
                GRBLinExpr sum_connections = 0;
                for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                    sum_connections += use_connection[i][j];
                }
//                model.addConstr(sum_connections <= max_connections_per_vertex_,
//                                "max_conn_" + std::to_string(i));

//                 Ensure at least one connection per vertex
// possible source of issues
                // model.addConstr(sum_connections >= 0.001, "min_conn_" + std::to_string(i));
                // (a vertex that sees no pole can have no rope: required only
                // where possible, otherwise no solution at all)
                bool AnyPole = false;
                for (int k = 0; k <= maxVal; k++) {
                    double minH = minHeightsPerVertPerPole(i, k);
                    double maxH = maxHeightsPerVertPerPole(i, k);
                    if ((minH != nonValue) && (maxH >= minH) &&
                        (minH <= poleHeights[k]) && (minH <= maxHeight_))
                        AnyPole = true;
                }
                if (AnyPole)
                    model.addConstr(sum_connections >= 0.001, "min_conn_" + std::to_string(i));
                else
                    std::cout << "WARNING: ropes: anchor " << vertices_of_interest_[i]
                              << " sees no pole, left without rope" << std::endl;
            }


            // the objective: each used connection comes with a small penalty
            // the alignment with the normal has to be maximized

            std::cout << "ropes: " << NumBlocked << " (vertex, pole) pairs without a free line" << std::endl;
            // create a quadratic objective function
            // double upperBound = 100;
            // (the weighted sums of the coordinates are bounded by it: with
            // coordinates of hundreds no solution; now from the size of the
            // problem: coordinates x force x number of poles, plus the force)
            double MaxCoord = std::max(V_.cwiseAbs().maxCoeff(), std::abs(maxHeight_));
            double MaxTension = (tensionForcePerVert.size() > 0) ? tensionForcePerVert.cwiseAbs().maxCoeff() : 0;
            double upperBound = 2 * (MaxCoord + 1) * maxForcePerRope_ * max_NumberOf_boundary_points_ + MaxTension + 1;
            GRBQuadExpr objective = 0.0;
            cout<<"using connection penalty "<<connection_penalty_<<endl;
            for (size_t i = 0; i < vertices_of_interest_.size(); i++) {

                Eigen::Vector3d vertex_normal = N_.row(vertices_of_interest_[i]).normalized();
                cout<<"the normal would be "<<vertex_normal.transpose()<<endl;
                cout<<"but we are testing "<<(-1)* tensionForcePerVert.row(i)<<endl;
                // OR WE DO tensionForcePerVert.row(vertices_of_interest_[i]);
                vertex_normal =(-1)* tensionForcePerVert.row(i);
                Eigen::Vector3d vCurr = V_.row(vertices_of_interest_[i]);
                GRBQuadExpr b1=0;
                GRBQuadExpr b2 = 0;
                GRBQuadExpr b3 = 0;
                GRBLinExpr used_count = 0;

                for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                    // Add connection penalty, this term seems fine
                    objective += connection_penalty_ * use_connection[i][j];
                    for(int l = 0 ; l<=maxVal; l++){
                        b1 += boundary_points_[l](0) * s_index_indicators[j][l]  * use_connection[i][j];
                        b2 += boundary_points_[l](1) * s_index_indicators[j][l]  * use_connection[i][j];
                    }

                    b3 +=  h_vars[i][j] * use_connection[i][j];
                    used_count += use_connection[i][j];
                }
                // to get the average we need to count!
                GRBVar b1_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                GRBVar b2_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                GRBVar b3_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                model.addQConstr(b1_lin == b1, "b1_lin_" + std::to_string(i));
                model.addQConstr(b2_lin == b2, "b2_lin_" + std::to_string(i));
                model.addQConstr(b3_lin == b3, "b3_lin_" + std::to_string(i));

                GRBQuadExpr b1_used = b1_lin -vCurr(0) * used_count; // computed a weighted average
                GRBQuadExpr b2_used = b2_lin -vCurr(1) * used_count;
                GRBQuadExpr b3_used = b3_lin -vCurr(2) * used_count;

                // test linearize
                GRBVar b1_used_abs = model.addVar(-0, upperBound, 0.0, GRB_CONTINUOUS);
                model.addConstr(b1_used_abs >= b1_used-  vertex_normal(0), "b1_used_lin" + std::to_string(i));
                model.addConstr(b1_used_abs >= -(b1_used-  vertex_normal(0)), "b1_used_lin" + std::to_string(i));
                GRBVar b2_used_abs = model.addVar(-0, upperBound, 0.0, GRB_CONTINUOUS);
                model.addConstr(b2_used_abs >= b2_used-  vertex_normal(1), "b2_used_lin" + std::to_string(i));
                model.addConstr(b2_used_abs >= -(b2_used-  vertex_normal(1)), "b2_used_lin" + std::to_string(i));
                GRBVar b3_used_abs = model.addVar(-0, upperBound, 0.0, GRB_CONTINUOUS);
                model.addConstr(b3_used_abs >= b3_used-  vertex_normal(2), "b3_used_lin" + std::to_string(i));
                model.addConstr(b3_used_abs >= -(b3_used-  vertex_normal(2)), "b3_used_lin" + std::to_string(i));

                objective += normAlignWeight_* (b1_used_abs + b2_used_abs + b3_used_abs) ;
                // end test linearize


                // linearize the vector
//                GRBVar b1_used_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
//                model.addQConstr(b1_used_lin == b1_used , "b1_used_lin" + std::to_string(i));
//                GRBVar b2_used_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
//                model.addQConstr(b2_used_lin == b2_used , "b2_used_lin" + std::to_string(i));
//                GRBVar b3_used_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
//                model.addQConstr(b3_used_lin == b3_used , "b3_used_lin" + std::to_string(i));
//
//                // compute the norm
//                double epsilon = 1e-6;
//
//                GRBQuadExpr norm = b1_used_lin *b1_used_lin + b2_used_lin*b2_used_lin + b3_used_lin*b3_used_lin + epsilon;
//                GRBVar norm_var = model.addVar(0.0, upperBound, 0.0, GRB_CONTINUOUS);
////                objective += norm_var * normLenFactor;
//                model.addQConstr(norm_var == norm, "norm_" + std::to_string(i));
//                GRBVar norm_inv = model.addVar(0.0, upperBound, 0.0, GRB_CONTINUOUS);
//                model.addGenConstrPow(norm_inv, norm_var, -0.5, "norm_inv_" + std::to_string(i));
//
//                GRBQuadExpr alignment1 = (b1_used_lin *norm_inv - vertex_normal(0)) ;
//                GRBQuadExpr alignment2 = (b2_used_lin *norm_inv - vertex_normal(1)) ;
//                GRBQuadExpr alignment3 = (b3_used_lin *norm_inv - vertex_normal(2));
//                GRBVar al1 = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
//                GRBVar al2 = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
//                GRBVar al3 = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
//                model.addQConstr(al1 == alignment1, "al1_" + std::to_string(i));
//                model.addQConstr(al2 == alignment2, "al2_" + std::to_string(i));
//                model.addQConstr(al3 == alignment3, "al3_" + std::to_string(i));
//
//                objective += normAlignWeight_ * (al1*al1 + al2*al2 + al3*al3); // normAlignWeight * alignment;

            }

            // Set the objective function (maximize)
            model.setObjective(objective, GRB_MINIMIZE);
cout<<"using norm align weight "<<normAlignWeight_<<endl;
            // Set optimization parameters

            model.set(GRB_IntParam_OutputFlag, 1);      // Show output
            model.set(GRB_IntParam_NonConvex, 2);       // Allow non-convex quadratic optimization
            // model.set(GRB_DoubleParam_MIPGap, 0.05);       // Set MIP gap tolerance
            // (stop at StopGap, and earlier if stalled below StallGap)
            model.set(GRB_DoubleParam_MIPGap, StopGap);
            RopesStallCallback StallCB;
            StallCB.StallGap = StallGap;
            StallCB.StallTime = StallTime;
            model.setCallback(&StallCB);
            model.set(GRB_IntParam_MIPFocus, 1);        // Focus on finding feasible solutions
            model.set(GRB_DoubleParam_TimeLimit, 300);  // Set time limit to 5 minutes

            // Optimize the model
            model.optimize();

            // Check if optimization was successful
            // if (model.get(GRB_IntAttr_Status) == GRB_OPTIMAL ||
            //     model.get(GRB_IntAttr_Status) == GRB_TIME_LIMIT) {
            // (at the time limit with no solution the values are not there:
            // exception, reported as a Gurobi error)
            int Status = model.get(GRB_IntAttr_Status);
            if (Status == GRB_INFEASIBLE || Status == GRB_INF_OR_UNBD)
                std::cerr << "ropes: the model is infeasible (no pole position works for all the anchors with these Max Poles / Max Height / Max Force)" << std::endl;
            // (GRB_INTERRUPTED: stopped by the stall callback)
            if (((Status == GRB_OPTIMAL) || (Status == GRB_TIME_LIMIT) ||
                 (Status == GRB_INTERRUPTED)) &&
                (model.get(GRB_IntAttr_SolCount) > 0)) {
                // Store results
                boundary_params_.clear();
                for (int i = 0; i < max_NumberOf_boundary_points_; i++) {
                    boundary_params_.push_back(s_vars[i].get(GRB_DoubleAttr_X));
                }

                heights_.resize(vertices_of_interest_.size(), std::vector<double>(max_NumberOf_boundary_points_, 0.0));
                connection_status_.resize(vertices_of_interest_.size(), std::vector<double>(max_NumberOf_boundary_points_, 0.0));

                for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
                    for (int j = 0; j < max_NumberOf_boundary_points_; j++) {
                        heights_[i][j] = h_vars[i][j].get(GRB_DoubleAttr_X);
                        connection_status_[i][j] = use_connection[i][j].get(GRB_DoubleAttr_X);//(use_connection[i][j].get(GRB_DoubleAttr_X) > 0.5);
                        // if(connection_status_[i][j] < 1e-3){
                        // (the minimum force of a vertex is 1e-3: with the
                        // rounding of the solver some ropes were dropped)
                        if(connection_status_[i][j] < 1e-4){
                            connection_status_[i][j] = 0;
                        }
                    }
                }


                return true;
        }
            else {
                std::cerr << "Optimization failed with status: "
                          << model.get(GRB_IntAttr_Status) << std::endl;
                return false;
            }
        }catch (const GRBException &e) {
            std::cerr << "Gurobi error: " << e.getMessage() << std::endl;
            return false;
        } catch (...) {
            std::cerr << "Unknown error occurred." << std::endl;
            return false;
        }
    }

 void printResults( std::vector<Geo::Point3<double>>& lampPostVert,
                    std::vector<std::pair<int, int>>& lampPostEdge,
                    std::vector<Geo::Point3<double>>& ropeVert,
                    std::vector<std::pair<int, int>>& ropeEdge,
                    vector<double> &ropeTension) const {
        std::cout << "Boundary parameters (s values):" << std::endl;
        lampPostVert.resize(2*boundary_params_.size());
        lampPostEdge.resize(boundary_params_.size());
        vector<double> maxLampPostHeight(boundary_params_.size(), 0);


    int count = 0 ;
     double objConnections= 0;
     double objAlign = 0;
     std::cout << "\nConnections and heights:" << std::endl;

     for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
         std::cout << "Vertex " << vertices_of_interest_[i] << ":" << std::endl;
         bool has_connections = false;
         double sumStatus = 0.0;
         int num_connections = 0;
         Eigen::VectorXd b = Eigen::VectorXd::Zero(3);
         Eigen::Vector3d vertex_normal = N_.row(vertices_of_interest_[i]).normalized();
         Eigen::Vector3d vCurr = V_.row(vertices_of_interest_[i]);

         for (size_t j = 0; j < max_NumberOf_boundary_points_; j++) {
             if (connection_status_[i][j]>0) {
                 objConnections+= connection_penalty_* connection_status_[i][j];
                 has_connections = true;
                 num_connections++;

                 Eigen::Vector3d boundary_pos = computeBoundaryPosition(boundary_params_[j], heights_[i][j]);
                 b += boundary_pos *connection_status_[i][j];
                 sumStatus += connection_status_[i][j];

                 maxLampPostHeight[j] = std::max(maxLampPostHeight[j], heights_[i][j]);

                 int connectorIdx = boundary_params_[j];
                 int vIdx = vertices_of_interest_[i];
                 ropeVert.push_back(Geo::Point3<double>(V_.row(vIdx)(0), V_.row(vIdx)(1), V_.row(vIdx)(2)));
                 ropeVert.push_back(Geo::Point3<double>(boundary_points_[connectorIdx](0), boundary_points_[connectorIdx](1), heights_[i][j]));
                 ropeEdge.push_back(std::pair<int, int>(2*count, 2*count+1));
                 ropeTension.push_back(connection_status_[i][j]);
                 count++;

                 std::cout << j <<"  Connected to boundary at s=" << boundary_params_[j]
                 << " with height=" << heights_[i][j]<<" where min height would be "<<minHeightsPerVertPerPole(i, j)<<
                                                    " amount = "<<connection_status_[i][j] << std::endl;
             }
         }



         if (has_connections) {
             double epsilon = 1e-6;
             b(0) -= sumStatus * vCurr(0);
             b(1) -= sumStatus * vCurr(1);
             b(2) -= sumStatus * vCurr(2);
             cout<<"Normal would be "<<N_.row(vertices_of_interest_[i])<<endl;
             cout<<"Computed force is: "<<b.normalized().transpose()<<endl;

            double bNorm2 = b.squaredNorm()+ epsilon; // avoid division by zero
            double bNorm = sqrt(bNorm2);
            b(0) *= bNorm;
            b(1) *= bNorm;
            b(2) *= bNorm;
             double diff1 = b(0) - vertex_normal( 0);
             double diff2 = b(1) - vertex_normal( 1);
             double diff3 = b(2) - vertex_normal( 2);
             double normDiff = diff1*diff1+diff2*diff2+diff3*diff3 ;
             cout<<"so we get a difference of : "<<normDiff <<endl<<endl;
             objAlign += normDiff * normAlignWeight_;
         } else {
             std::cout << "  No valid connections found." << std::endl;
         }
     }
     cout<<ropeVert.size()<<" rope vertices and "<<ropeEdge.size()<<" edges"<<endl;
     cout<<vertices_of_interest_.size()<<" total vertices to connect to"<<endl;
     cout<<endl<<endl<<"The total  penalty is: "<<objConnections+ objAlign<<endl;
     cout<<"The alignment penalty is: "<<objAlign<<endl;
     cout<<"The connection penalty is: "<<objConnections<<endl<<endl;

     // create vertices for lamp posts
     for(int i = 0 ; i<boundary_params_.size(); i++){
         int vertIdx = boundary_params_[i];
         // Geo::Point3<double> lampPostVertGround(boundary_points_[vertIdx](0), boundary_points_[vertIdx](1), 0);
         // (ground at the lowest point of the mesh, not at z = 0)
         Geo::Point3<double> lampPostVertGround(boundary_points_[vertIdx](0), boundary_points_[vertIdx](1), BaseZ_);
         Geo::Point3<double> lampPostVertHigh(boundary_points_[vertIdx](0), boundary_points_[vertIdx](1), maxLampPostHeight[i]);
         lampPostVert[2*i] = lampPostVertGround;
         lampPostVert[2*i+1] = lampPostVertHigh;
         lampPostEdge[i] = std::pair<int, int>(2*i, 2*i+1);
     }

  }

                    // Method to get the optimized boundary parameters
const std::vector<double>& getBoundaryParams() const {
        return boundary_params_;
    }

                    // Method to get the optimized heights
 const std::vector<std::vector<double>>& getHeights() const {
        return heights_;
    }

                    // Method to get the connection status
 const std::vector<std::vector<double>>& getConnectionStatus() const {
        return connection_status_;
    }

 private:
    // Input data
    Eigen::MatrixXd V_;                        // Vertices
    Eigen::MatrixXi F_;                        // Faces
    std::vector<int> vertices_of_interest_;    // Vertex indices to optimize for
    int max_NumberOf_boundary_points_;                  // Maximum number of boundary points
    int max_connections_per_vertex_;           // Maximum connections per vertex
    double connection_penalty_;                // Penalty for each connection
    double normAlignWeight_;               // Weight for normal alignment
    double maxForcePerRope_;              // Maximum force per rope
    double maxHeight_;
public:
    // NEW: stop criteria of the optimization (MIP gap; stall below StallGap
    // for StallTime seconds)
    double StopGap = 0.25;
    double StallGap = 0.30;
    double StallTime = 30;
private:
    // NEW: size of the mesh
    double BBDiag_ = 1, BaseZ_ = 0, Unit_ = 1;
    bool UseCentralPole_ = false;
    bool RopesFromAbove_ = true;
    bool UseHalf_ = false;
    Eigen::Vector3d HalfN_ = Eigen::Vector3d(1, 0, 0);
    double HalfD_ = 0, HalfTol_ = 0;
    bool InHalf(const Eigen::Vector3d &P) const {
        return (HalfN_.dot(P) - HalfD_) >= -HalfTol_;
    }
    // Precomputed data
    std::vector<Eigen::Vector3d> boundary_points_;  // Points on the boundary loop
    Eigen::MatrixXd N_;                             // Vertex normals
    Eigen::MatrixXd restLengths_;                  // Rest lengths of edges
    Eigen::MatrixXd tensionForcePerVert;         // Tension force per vertex
    Eigen::MatrixXd minHeightsPerVertPerPole;
    Eigen::MatrixXd maxHeightsPerVertPerPole;
    Eigen::VectorXd poleHeights;

    // Results
    std::vector<double> boundary_params_;                     // s values for boundary points
    std::vector<std::vector<double>> heights_;                // h values for each vertex and boundary point
    std::vector<std::vector<double>> connection_status_;        // Whether a connection is active
};
