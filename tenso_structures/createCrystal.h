//
// Created by Anna Maria Eggler on 07.05.2025.
//

#ifndef TENSO_STRUCTURES_CREATECRYSTAL_H
#define TENSO_STRUCTURES_CREATECRYSTAL_H
#include <gurobi_c++.h>
#include <igl/per_vertex_normals.h>
#include <igl/cylinder.h>
#include <iostream>
#include <igl/writeOBJ.h>

using namespace std;
using namespace Eigen;



void createCylinderWithCaps(
        const Eigen::Vector3d& start,
        const Eigen::Vector3d& end,
        double radius,
        int res,
        Eigen::MatrixXd& V,
        Eigen::MatrixXi& F)
{
    // Get the direction vector
    Eigen::Vector3d dir = end - start;
    double length = dir.norm();
    dir.normalize();
    cout<<"in the function "<<dir<<endl;
    cout<<"start "<<start.transpose()<<endl<<end.transpose()<<"end"<<endl;
    // Create a cylinder along the z-axis (without caps)
    Eigen::MatrixXd V_cyl;
    Eigen::MatrixXi F_cyl;
    igl::cylinder(res, 15, V_cyl, F_cyl);

    // Scale to desired radius and lenght -1
    double usedLen = length*3/4;
    for (int i = 0; i < V_cyl.rows(); i++) {
        V_cyl(i, 0) *= radius;
        V_cyl(i, 1) *= radius;
        V_cyl(i, 2) *= usedLen;
    }

    // Find top ring of vertices - use a more robust method
    std::vector<int> top_ring;
    double max_z = -std::numeric_limits<double>::infinity();

    // First pass: find maximum z value
    for (int i = 0; i < V_cyl.rows(); i++) {
        if (V_cyl(i, 2) > max_z) {
            max_z = V_cyl(i, 2);
        }
    }

    // Second pass: find all vertices at (or very close to) max_z
    for (int i = 0; i < V_cyl.rows(); i++) {
        if (std::abs(V_cyl(i, 2) - max_z) < 1e-5) {
            top_ring.push_back(i);
        }
    }

    // Verify if we found any vertices for the top ring
    if (top_ring.empty()) {
        throw std::runtime_error("Failed to find top ring vertices");
    }
    cout<<"after ring "<<top_ring.size()<<endl;

    // Count vertices and prepare matrices for final mesh with top cap only
    int num_original_vertices = V_cyl.rows();
    int total_vertices = num_original_vertices + 1; // Original + 1 center point for top cap

    // Prepare matrices for final mesh
    Eigen::MatrixXd V_with_caps(total_vertices, 3);
    cout<<"after ring 1"<<endl;
    // Copy original vertices
    V_with_caps.block(0, 0, num_original_vertices, 3) = V_cyl;

    // Add center vertex for top cap
    int top_center_idx = num_original_vertices;
    V_with_caps.row(top_center_idx) = Eigen::RowVector3d(0, 0, length);
    cout<<"after ring 12"<<endl;

    // Determine total faces (original + cap triangles)
    int num_original_faces = F_cyl.rows();
    int num_cap_faces = res; // Triangles for top cap only

    Eigen::MatrixXi F_with_caps(num_original_faces + num_cap_faces, 3);

    // Copy original faces
    F_with_caps.block(0, 0, num_original_faces, 3) = F_cyl;
    cout<<"after ring 13"<<endl;

    // Add faces for top cap
    for (int i = 0; i < res; i++) {
        int v1 = top_center_idx;
        int v2 = top_ring[i];
        int v3 = top_ring[(i+1)%res];

        F_with_caps.row(num_original_faces + i) = Eigen::RowVector3i(v1, v2, v3);
    }
    cout<<"after ring 14"<<endl;

    // Calculate rotation from z-axis to the target direction
    Eigen::Vector3d z_axis(0, 0, 1);
    cout<<"before rotation"<<endl;
    // Set up rotation matrix
    Eigen::Matrix3d R;

    if ((dir - z_axis).norm() < 1e-6) {
        // Direction is already z-axis
        R = Eigen::Matrix3d::Identity();
    } else if ((dir + z_axis).norm() < 1e-6) {
        // Direction is negative z-axis
        R = -Eigen::Matrix3d::Identity();
        R(2,2) = 1; // Keep z flipped
    } else {
        // General case: create rotation between z-axis and direction
        // Using rotation matrix directly for better control
        Eigen::Vector3d axis = z_axis.cross(dir).normalized();
        double angle = acos(z_axis.dot(dir));
        R = Eigen::AngleAxisd(angle, axis).toRotationMatrix();
    }

    // Apply rotation and translation to all vertices
    V = V_with_caps;
    for (int i = 0; i < V.rows(); i++) {
        // First translate so that cylinder starts at origin
        Eigen::Vector3d transformed = R * Eigen::Vector3d(V(i, 0), V(i, 1), V(i, 2));
        // Then translate to start position
        V(i, 0) = transformed(0) + start(0);
        V(i, 1) = transformed(1) + start(1);
        V(i, 2) = transformed(2) + start(2);
    }

    F = F_with_caps;
}

void createStructure(MatrixXd& crystalBottom, MatrixXd& crystalTop, double bbDiag, double minZ){
//    double scale=  5.41802;
//    fixedPositionsMatrix *= scale;

     for(int i = 0 ; i< crystalBottom.rows(); i++){
            MatrixXd  Vi; MatrixXi Fi;
            //bbDiag*0.2
            double radius = 4;
            createCylinderWithCaps(crystalBottom.row(i), crystalTop.row(i),5 , 20, Vi, Fi);
            igl::writeOBJ("cylinder_of_face"+to_string(i)+".obj", Vi, Fi);

         cout<<"creating extra cylinders"<<endl;
         MatrixXd  Vie; MatrixXi Fie;
         VectorXd start = crystalTop.row(i);
         VectorXd end = crystalTop.row(i);

         Eigen::Vector3d dir = crystalBottom.row(i) - crystalTop.row(i);
         double length = 0.25*dir.norm();
         double bblen = bbDiag*0.37;
         double lenUsed = std::min(length, bblen);
         if(crystalTop(i,2)<= minZ+25){
             cout<<"we are in min Z Row "<<endl;
             lenUsed = 0.3*bbDiag;
         }

         start(0)-= bbDiag*0.5;
         start(2) -= lenUsed;

         end(0) += bbDiag*0.5;
         end(2) -= lenUsed;

         createCylinderWithCaps(start, end, radius/6, 20, Vie, Fie);
         igl::writeOBJ("boolSubtract_"+to_string(i)+".obj", Vie, Fie);
        }
        cout<<"finished creating the cylinders"<<endl;
        cout<<"finished last subtract cylinder"<<endl;
}
void createCrystal(std::vector<int>& FixedTenso, std::vector<Geo::Point3<double>>& SolvedPos, double minZ, double bbDiag){
    MatrixXd CrystalPointsTarget(FixedTenso.size(), 3);
    MatrixXd CrystalPointsStart(FixedTenso.size(), 3);
    // for now skip the ground position intersection check
    for (int i = 0 ; i< FixedTenso.size(); i++){
        CrystalPointsTarget(i,0) = SolvedPos[FixedTenso[i]].V(0);
        CrystalPointsTarget(i,1) = SolvedPos[FixedTenso[i]].V(1);
        CrystalPointsTarget(i,2) = SolvedPos[FixedTenso[i]].V(2);

        CrystalPointsStart(i,0) = SolvedPos[FixedTenso[i]].V(0);
        CrystalPointsStart(i,1) = SolvedPos[FixedTenso[i]].V(1);
        CrystalPointsStart(i,2) = minZ;
    }

    createStructure(CrystalPointsStart, CrystalPointsTarget, bbDiag, minZ);

}


#endif //TENSO_STRUCTURES_CREATECRYSTAL_H
