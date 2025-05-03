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

using namespace std;
class BoundaryNormalOptimization {
public:
    BoundaryNormalOptimization(
            const Eigen::MatrixXd &V,
            const Eigen::MatrixXi &F,
            const std::vector<int> &vertices_of_interest,
            int max_boundary_points = 5,
            int max_connections_per_vertex = 3,
            double connection_penalty = 0.1  // Penalty for each connection to minimize connections
    ) :
            V_(V),
            F_(F),
            vertices_of_interest_(vertices_of_interest),
            max_boundary_points_(max_boundary_points),
            max_connections_per_vertex_(max_connections_per_vertex),
            connection_penalty_(connection_penalty) {
        std::cout<<"starting the init "<<F_.rows()<<std::endl;
        // Extract the boundary loop
        std::vector<std::vector<int>> boundary;
        igl::boundary_loop(F_, boundary);

        // Convert boundary to a sequence of 3D points
        std::vector<int> alsoOnBound;
        boundary_points_.clear();
        std::cout<<"before clearing the boundary points "<<boundary.size()<<std::endl;
        std::cout<<vertices_of_interest_.size()<<std::endl;
        for (int i = 0; i < boundary.size(); i++) {
            for(int j = 0; j < boundary[i].size(); j++) {
                std::cout<<"boundary "<<i<<" "<<j<<" "<<boundary[i][j]<<" and the size is "<<V_.rows()<<std::endl;
                boundary_points_.push_back(V_.row(boundary[i][j]));
                if (std::find(vertices_of_interest_.begin(), vertices_of_interest_.end(), boundary[i][j]) != vertices_of_interest_.end()) {
                    // boundary[i][j] is in vertices_of_interest_
                    alsoOnBound.push_back(boundary[i][j]);
                    std::cout<<"removing the vertex "<<boundary[i][j]<<" from the list of vertices of interest"<<std::endl;
                }
            }

        }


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
    }

    // Compute a point on the boundary based on parameter s ∈ [0,1]
    Eigen::Vector3d computeBoundaryPosition(int s, double h ) const {
       // no more interpolation
        Eigen::Vector3d boundary_pos =  boundary_points_[s];
        boundary_pos[2] = h; // Set the height to h
        return boundary_pos;
    }

    bool solve(double normAlignWeight, double connection_penalty,  double maxHeight ) {
        // todo add how much we add a force, to get closer to equilibrium
        // test sum of forces instead of dot product
        connection_penalty_ = connection_penalty;
        normAlignWeight_ = normAlignWeight;
        try {
            // Create Gurobi environment and model
            GRBEnv env = GRBEnv();
            GRBModel model = GRBModel(env);

            // Create variables for the s parameters (boundary positions)
            std::vector<GRBVar> s_vars;
            int maxVal = boundary_points_.size()-1;
            for (int i = 0; i < max_boundary_points_; i++) {
                s_vars.push_back(model.addVar(0.0, maxVal, 0.0, GRB_INTEGER, "s_" + std::to_string(i)));
            }

            // For each s_var[j], create indicator variables for each possible index value
            std::vector<std::vector<GRBVar>> s_index_indicators;
            for (int j = 0; j < max_boundary_points_; j++) {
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
                for (int j = 0; j < max_boundary_points_; j++) {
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
                double lowerBound = V_(vertices_of_interest_[i], 2)+0.5;
                for (int j = 0; j < max_boundary_points_; j++) {
                    // Height variable for this connection
                    h_vars[i].push_back(model.addVar(lowerBound, maxHeight, 0.0, GRB_CONTINUOUS,
                                                     "h_" + std::to_string(i) + "_" + std::to_string(j)));

                    // Binary variable indicating if this connection is used
                    use_connection[i].push_back(model.addVar(0.0, 1.5, 0.0, GRB_CONTINUOUS,//GRB_BINARY,
                                                             "use_" + std::to_string(i) + "_" + std::to_string(j)));
                }
            }

            // Add constraint: each vertex connects to at most max_connections_per_vertex boundary points
            for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
                GRBLinExpr sum_connections = 0;
                for (int j = 0; j < max_boundary_points_; j++) {
                    sum_connections += use_connection[i][j];
                }
                model.addConstr(sum_connections <= max_connections_per_vertex_,
                                "max_conn_" + std::to_string(i));

                // Ensure at least one connection per vertex
                model.addConstr(sum_connections >= 1, "min_conn_" + std::to_string(i));
            }


            // the objective: each used connection comes with a small penalty
            // the alignment with the normal has to be maximized

            // create a quadratic objective function
            double upperBound = 100;
            GRBQuadExpr objective = 0.0;
            for (size_t i = 0; i < vertices_of_interest_.size(); i++) {

                Eigen::Vector3d vertex_normal = N_.row(vertices_of_interest_[i]).normalized();
                Eigen::Vector3d vCurr = V_.row(vertices_of_interest_[i]);
                GRBQuadExpr b1=0;
                GRBQuadExpr b2 = 0;
                GRBQuadExpr b3 = 0;
                GRBLinExpr used_count = 0;

                for (int j = 0; j < max_boundary_points_; j++) {
                    // Add connection penalty
                    objective += connection_penalty_ * use_connection[i][j];
                    for(int l = 0 ; l<maxVal; l++){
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

//                GRBVar used_count_var = model.addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS);
//                model.addQConstr(used_count == used_count_var, "uc" + std::to_string(i));
//
//                GRBVar inv_used_count = model.addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS);
//                model.addGenConstrPow(inv_used_count, used_count_var, -1.0, "inv_count");
//                // compute the vector as average of the directions - start position
//                  // computes plain average , therfore also normalize hte currV part by number of terms
//                GRBQuadExpr b1_used = b1_lin* inv_used_count -vCurr(0);
//                GRBQuadExpr b2_used = b2_lin* inv_used_count -vCurr(1);
//                GRBQuadExpr b3_used = b3_lin* inv_used_count -vCurr(2);
                GRBQuadExpr b1_used = b1_lin -vCurr(0) * used_count; // computed a weighted average
                GRBQuadExpr b2_used = b2_lin -vCurr(1) * used_count;
                GRBQuadExpr b3_used = b3_lin -vCurr(2) * used_count;

                // linearize the vector
                GRBVar b1_used_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                model.addQConstr(b1_used_lin == b1_used , "b1_used_lin" + std::to_string(i));
                GRBVar b2_used_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                model.addQConstr(b2_used_lin == b2_used , "b2_used_lin" + std::to_string(i));
                GRBVar b3_used_lin = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                model.addQConstr(b3_used_lin == b3_used , "b3_used_lin" + std::to_string(i));

                // compute the norm
                double epsilon = 1e-6;

                GRBQuadExpr norm = b1_used_lin *b1_used_lin + b2_used_lin*b2_used_lin + b3_used_lin*b3_used_lin + epsilon;
                GRBVar norm_var = model.addVar(0.0, upperBound, 0.0, GRB_CONTINUOUS);
//                objective += norm_var * normLenFactor;
                model.addQConstr(norm_var == norm, "norm_" + std::to_string(i));
                GRBVar norm_inv = model.addVar(0.0, upperBound, 0.0, GRB_CONTINUOUS);
                model.addGenConstrPow(norm_inv, norm_var, -0.5, "norm_inv_" + std::to_string(i));

                // the normalized dot product
//                GRBQuadExpr alignment = b1_used_lin * norm_inv  *vertex_normal(0) +
//                             b2_used_lin * norm_inv *vertex_normal(1) +
//                             b3_used_lin * norm_inv *vertex_normal(2);

// alternative: compute the difference |b_normalized - vertex_normal| -> gives how much they differ in direction
                GRBQuadExpr alignment1 = (b1_used_lin *norm_inv -vertex_normal(0)) ;
                GRBQuadExpr alignment2 =        (b2_used_lin *norm_inv - vertex_normal(1)) ;
                GRBQuadExpr alignment3 =       (b3_used_lin *norm_inv - vertex_normal(2));
                GRBVar al1 = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                GRBVar al2 = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                GRBVar al3 = model.addVar(-upperBound, upperBound, 0.0, GRB_CONTINUOUS);
                model.addQConstr(al1 == alignment1, "al1_" + std::to_string(i));
                model.addQConstr(al2 == alignment2, "al2_" + std::to_string(i));
                model.addQConstr(al3 == alignment3, "al3_" + std::to_string(i));

                objective += normAlignWeight * (al1*al1 + al2*al2 + al3*al3); // normAlignWeight * alignment;
//                GRBVar alignment_abs = model.addVar(0.0, GRB_INFINITY, 0.0, GRB_CONTINUOUS);
//                model.addQConstr(alignment_abs >= alignment, "abs_pos");
//                model.addQConstr(alignment_abs >= -alignment, "abs_neg");
//
//                objective +=normAlignWeight* alignment_abs;// alignment_abs;

            }

            // Set the objective function (maximize)
            model.setObjective(objective, GRB_MINIMIZE);

            // Set optimization parameters

            model.set(GRB_IntParam_OutputFlag, 1);      // Show output
            model.set(GRB_IntParam_NonConvex, 2);       // Allow non-convex quadratic optimization
            model.set(GRB_DoubleParam_MIPGap, 0.05);       // Set MIP gap tolerance
            model.set(GRB_IntParam_MIPFocus, 1);        // Focus on finding feasible solutions
            model.set(GRB_DoubleParam_TimeLimit, 300);  // Set time limit to 5 minutes

            // Optimize the model
            model.optimize();

            // Check if optimization was successful
            if (model.get(GRB_IntAttr_Status) == GRB_OPTIMAL ||
                model.get(GRB_IntAttr_Status) == GRB_TIME_LIMIT) {
                // Store results
                boundary_params_.clear();
                for (int i = 0; i < max_boundary_points_; i++) {
                    boundary_params_.push_back(s_vars[i].get(GRB_DoubleAttr_X));
                }

                heights_.resize(vertices_of_interest_.size(), std::vector<double>(max_boundary_points_, 0.0));
                connection_status_.resize(vertices_of_interest_.size(), std::vector<double>(max_boundary_points_, 0.0));

                for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
                    for (int j = 0; j < max_boundary_points_; j++) {
                        heights_[i][j] = h_vars[i][j].get(GRB_DoubleAttr_X);
                        connection_status_[i][j] = use_connection[i][j].get(GRB_DoubleAttr_X);//(use_connection[i][j].get(GRB_DoubleAttr_X) > 0.5);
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
                    std::vector<std::pair<int, int>>& ropeEdge) const {
        std::cout << "Boundary parameters (s values):" << std::endl;
        lampPostVert.resize(2*boundary_params_.size());
        lampPostEdge.resize(boundary_params_.size());
        vector<double> maxLampPostHeight(boundary_params_.size(), 0);

     for (size_t i = 0; i < boundary_params_.size(); i++) {
            std::cout << "  s_" << i << ": " << boundary_params_[i]<<" "<<boundary_points_[i].transpose() << std::endl;
     }
    int count = 0 ;
     double objConnections= 0;
     double objAlign = 0;
     std::cout << "\nConnections and heights:" << std::endl;
     for (size_t i = 0; i < vertices_of_interest_.size(); i++) {
         std::cout << "Vertex " << vertices_of_interest_[i] << ":" << std::endl;
         bool has_connections = false;
         double total_alignment = 0.0;
         int num_connections = 0;
         Eigen::VectorXd computeForce = Eigen::VectorXd::Zero(3);

         for (size_t j = 0; j < boundary_params_.size(); j++) {
             if (connection_status_[i][j]>0) {
                 objConnections+= connection_penalty_* connection_status_[i][j];
                 has_connections = true;
                 num_connections++;

                 Eigen::Vector3d boundary_pos = computeBoundaryPosition(boundary_params_[j], heights_[i][j]);
                 Eigen::Vector3d elevated_pos = boundary_pos;
                 elevated_pos(2) += heights_[i][j];
                 maxLampPostHeight[j] = std::max(maxLampPostHeight[j], heights_[i][j]);

                 Eigen::Vector3d vertex_pos = V_.row(vertices_of_interest_[i]);
                 Eigen::Vector3d vertex_normal = N_.row(vertices_of_interest_[i]);

                 Eigen::Vector3d direction = (elevated_pos - vertex_pos).normalized();
                 computeForce += (elevated_pos-vertex_pos)*connection_status_[i][j];
                 double alignment = direction.dot(vertex_normal);
                 total_alignment += alignment;

                 int connectorIdx = boundary_params_[j];
                 int vIdx = vertices_of_interest_[i];
                 ropeVert.push_back(Geo::Point3<double>(V_.row(vIdx)(0), V_.row(vIdx)(1), V_.row(vIdx)(2)));
                 ropeVert.push_back(Geo::Point3<double>(boundary_points_[connectorIdx](0), boundary_points_[connectorIdx](1), heights_[i][j]));
                 ropeEdge.push_back(std::pair<int, int>(2*count, 2*count+1));
                 count++;

                 std::cout << j <<"  Connected to boundary at s=" << boundary_params_[j]
                 << " with height=" << heights_[i][j]
                 << " (alignment: " << alignment << "), amount = "<<connection_status_[i][j] << std::endl;
             }
         }

         if (has_connections) {
             cout<<"Normal would be "<<N_.row(vertices_of_interest_[i])<<endl;
             cout<<"Computed force is: "<<computeForce.normalized().transpose()<<endl;
             auto diff = computeForce.normalized().transpose() - N_.row(vertices_of_interest_[i]);
             cout<<"intermediate "<<diff<<endl;
             double normDiff = diff.norm();
             cout<<"so we get a difference of : "<<normDiff <<endl;
             objAlign += normDiff * normAlignWeight_;
             std::cout << "  Average alignment: " << (total_alignment / num_connections) << std::endl;
         } else {
             std::cout << "  No valid connections found." << std::endl;
         }
     }
     cout<<ropeVert.size()<<" rope vertices and "<<ropeEdge.size()<<" edges"<<endl;
     cout<<vertices_of_interest_.size()<<" total vertices to connect to"<<endl;
     cout<<endl<<endl<<"The total  penalty is: "<<objConnections+ objAlign<<endl;
     cout<<"The alignment penalty is: "<<objAlign<<endl;
     cout<<"The connection penalty is: "<<objConnections<<endl;

     // create vertices for lamp posts
     for(int i = 0 ; i<boundary_params_.size(); i++){
         int vertIdx = boundary_params_[i];
         Geo::Point3<double> lampPostVertGround(boundary_points_[vertIdx](0), boundary_points_[vertIdx](1), 0);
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
    int max_boundary_points_;                  // Maximum number of boundary points
    int max_connections_per_vertex_;           // Maximum connections per vertex
    double connection_penalty_;                // Penalty for each connection
    double normAlignWeight_;               // Weight for normal alignment
    // Precomputed data
    std::vector<Eigen::Vector3d> boundary_points_;  // Points on the boundary loop
    Eigen::MatrixXd N_;                             // Vertex normals

    // Results
    std::vector<double> boundary_params_;                     // s values for boundary points
    std::vector<std::vector<double>> heights_;                // h values for each vertex and boundary point
    std::vector<std::vector<double>> connection_status_;        // Whether a connection is active
};
