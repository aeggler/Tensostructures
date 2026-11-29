//
// Created by Anna Maria Eggler on 13.03.2025.
//

#ifndef LIBIGL_EXAMPLE_PROJECT_PBD_H
#define LIBIGL_EXAMPLE_PROJECT_PBD_H

#include <map>
#include <set>
#include <iostream>
#include <fstream>
//#include "MathFunctions.h"
#include <unordered_set>

#include <vector>
#include <Eigen/Core>
#include <igl/readOBJ.h>
//#include <igl/opengl/glfw/Viewer.h>
#include <igl/edge_lengths.h>
#include <igl/adjacency_list.h>
#include <igl/boundary_loop.h>
#include <igl/vertex_triangle_adjacency.h>
#include <igl/jet.h>
#include <igl/adjacency_matrix.h>
#include <igl/connected_components.h>
#include <igl/point_mesh_squared_distance.h>

#include "adjacency.h"


using namespace Eigen;
using namespace std;

typedef std::vector<std::pair<int, int>> Edges;


class PBD {
private:
//    ofstream outFile;
    std::set<int> boundaryVert;
    std::set<int> anchorVert;
    MatrixXd vel; //
    MatrixXd p; // the velocities for each vertex
    MatrixXd V, V_initial;
    MatrixXi F, F_initial;
    MatrixXd nonTensileV; MatrixXi nonTensileF;

    Edges E;
    MatrixXd restLengths;
    MatrixXi e4list;
    Eigen::Matrix<Matrix4d, Dynamic, 1> Q;
    std::vector<std::vector<int> > vvAdj;
    std::map<std::pair<int, int>  , std::pair<int, int> > edgeToFaceAndIndex;

    // stuff for the mapping
    int numPatches;
    MatrixXd subV;
    MatrixXi subF;
    VectorXi perIdxComponent, listOfSizes;
    std::map<int, int > map3Dto2D;
    std::map<int, std::vector<int> > map2dTo3D;
    std::map<int, int> map2DIdToPatch;
    std::vector<std::vector<int> > perPatch2DVert;
//    std::vector<MatrixXd> oldArapGuessesPerPatch;
    std::vector<MatrixXd> patch2DVertices, patch3DVertices;
    std::vector<MatrixXi> patch2DFaces, patch3DFaces;
    std::unordered_set<int> globalBoundary;
    VectorXi globalBoundaryVector;
    // boundary loops of the whole mesh (globalBoundaryVector is their concatenation)
    std::vector<std::vector<int> > globalBoundaryLoops;
    bool solvedMapping = false;

    double timestep; // size of a timestep
    int num_const_iterations; // number of constraint iterations
    double w; // weight of the gravity
    double grav; // gravity
    double collision_damping = 0.0;
    double distanceStiffness; // for general edge stretching
    double bendingStiffness; // for general bending
    double stretchUVStiffness = 0.5; // for stretching in uv direction
    double boundaryStiffness ; // for fixing vertices to fixed points / on the boundary
    double dampingFactor;
    double shrinkingCoeff;
    double e4size;
    int numVert; // number of vertices
    int numFace;
    std::map<std::pair<int, int>, std::vector<std::pair<int, int> > > edgeToBothFaces;

    void setupCollisionConstraints();
    void init_stretchUV();
    void solveBendingConstraint();
    void solveStretchConstraint();
    void solveStretchUV();
    void solveConstrainedVertices();
    void mapTo2D(int i,int globIteration,  std::map<int, int> & mapPatchToFull, MatrixXd& edgeLengths2D,  MatrixXi& FpatchI);
    void solveConstrainedVerticesOnBoundary();
    bool init_IsometricBendingConstraint(const Vector3d &p0, const Vector3d &p1,
                                              const Vector3d &p2, const Vector3d &p3, Matrix4d &Q);
    bool solve_IsometricBendingConstraint(
            const Vector3d &p0, const Vector3d &p1, const Vector3d &p2, const Vector3d &p3, const Matrix4d &Q,
            Vector3d &corr0, Vector3d &corr1, Vector3d &corr2, Vector3d &corr3);

    bool solve_DistanceConstraint( int face, int idx , Vector3d &corr0, Vector3d &corr1);
    /* we precomputed the normal and collision point of each vertex, now add the constraint (instead of checking collision in each iteration
     this is imprecise but much faster and acc to paper works fine in practice*/
    void solveCollisionConstraint();
    void findGroundPoints(MatrixXd& groundPositions,MatrixXd& groundAngles,  MatrixXd& goalPositions);
    void get3DPatches(std::vector<MatrixXd>& patchVert, std::vector<MatrixXi>& patchFaces){
        int size = perPatch2DVert.size();
        patchVert.resize(size);
        patchFaces.resize(size);
        for(int i = 0 ; i<size; i++){
            patchFaces[i].resize(patch3DFaces[i].rows(), patch3DFaces[i].cols());
            patchFaces[i]= patch3DFaces[i];

            patchVert[i].resize(patch3DVertices[i].rows(), patch3DVertices[i].cols());
            patchVert[i] = patch3DVertices[i];
        }
    }

    void get2DPatches(std::vector<MatrixXd>& patchVert, std::vector<MatrixXi>& patchFaces){
        int size = perPatch2DVert.size();
        patchVert.resize(size);
        patchFaces.resize(size);
        for(int i = 0 ; i<size; i++){
            patchFaces[i].resize(patch2DFaces[i].rows(), patch2DFaces[i].cols());
            patchFaces[i]= patch2DFaces[i];

            patchVert[i].resize(patch2DVertices[i].rows(), patch2DVertices[i].cols());
            patchVert[i] = patch2DVertices[i];
        }
    }

public:

    MatrixXd getNonTensileV(){return nonTensileV; }
    double analyzeDistortion(double maxAllowed_AverageStretch,
        double maxAllowed_Stretch,
        double maxAllowed_DistanceFromPosition
        );
    MatrixXd getRestLengths () { return restLengths;}

    void externalUpdateVertices(MatrixXd &VUpdate){
        assert(VUpdate.rows() == V.rows());
        V = VUpdate;
//        outFile<<endl <<"******************"<< "External update vertices"<<"******************" << endl<<endl;
    };
//    void Solve(int num_ite = 50, int sub_step = 5);
    bool solveJustMaping(int num_ite , int sub_step, MatrixXd& updated3D, MatrixXd& color,
                         vector<MatrixXd>& patches2DV, vector<MatrixXi>& patches2DF,
                         vector<MatrixXd>& patches3DV, vector<MatrixXi>& patches3DF,
                         double maxAllowed_AverageStretch ,
                         double maxAllowed_Stretch ,
                         double maxAllowed_DistanceFromPosition);

    bool Solve(int num_ite , int sub_step, MatrixXd& updated3D, MatrixXd& color,
               vector<MatrixXd>& patches2DV, vector<MatrixXi>& patches2DF,
               vector<MatrixXd>& patches3DV, vector<MatrixXi>& patches3DF,
               double maxAllowed_AverageStretch ,
               double maxAllowed_Stretch ,
               double maxAllowed_DistanceFromPosition
    );
    MatrixXd timeStep();
    void edgeLengthsUpdate(int globIteration);
    PBD(){}
    PBD(MatrixXd &V, MatrixXi& F, std::set<int>& boundaryVert, std::set<int>& anchorSet, MatrixXd& subV, MatrixXi& subF, MatrixXd& nonTensileV, MatrixXi& nonTensileF
    ){
        cout<<"starting the PBD constructor"<<endl;
        std::time_t t = std::time(nullptr);
        std::tm* now = std::localtime(&t);

        // Create timestamp string (YYYYMMDD_HHMM)
        std::ostringstream timestamp;
        timestamp << (now->tm_year + 1900)
                  << (now->tm_mon + 1)
                  << now->tm_mday << "_"
                  << now->tm_hour<<"-"
                  << now->tm_min<<"-"
                  <<now->tm_sec;
//        outFile.open("output_"+timestamp.str()+".txt");
        cout<<"starting initializing the PBD"<<endl;
        this->V = V; V_initial = V;
        this->F = F; F_initial = F;
        this->boundaryVert = boundaryVert;
        this-> anchorVert = anchorSet;
        this-> subF= subF;
        this-> subV = subV;
        //igl::writeOBJ("subMesh.obj", subV, subF);
        this-> nonTensileV = nonTensileV;
        this-> nonTensileF = nonTensileF;
        cout<<"finished initializing the PBD"<<endl;
        igl::adjacency_list(F, vvAdj);

        numVert = V.rows();
        numFace = F.rows();
        E = extractEdges(F);
cout<<"binary search and create the edge list"<<endl;
        vector<vector<int>> globB;
        igl::boundary_loop(F, globB);
        int globbsize= 0 ;
        for(int i=0; i<globB.size(); i++){
            globbsize += globB[i].size();
        }
        globalBoundaryVector.resize(globbsize);
        int count   = 0;

        for(int i=0; i<globB.size(); i++){
            globbsize += globB[i].size();
            for(int j=0; j<globB[i].size(); j++){
                globalBoundary.insert(globB[i][j]);
                globalBoundaryVector(count) = globB[i][j];
                count++;
            }

        }

        globalBoundaryLoops = globB;
        if (globB.size() > 1)
            cout << "WARNING: " << globB.size() << " boundary loops in the developable mesh" << endl;
cout<<"binary search boundary done"<<endl;
        vel = MatrixXd::Zero(numVert, 3);
        p = V;
        timestep = 0.07;
        num_const_iterations = 7;
        distanceStiffness = 0.3;
        bendingStiffness = 0.05;
        shrinkingCoeff = 1.;
        boundaryStiffness = 0.8;
        w = 0;// TODO , set the parameters !
        grav = 9.81;
        dampingFactor = 0.3;
cout<<"set some parameters"<<endl;
        //preComputeConstraintsForRestshape
        igl::edge_lengths(V, F, restLengths);
        restLengths *= shrinkingCoeff;

        createFacePairEdgeListWith4VerticeIDs(F, e4list);
        e4size = e4list.rows();
        Q.resize(e4size);
        // todo not sure if we actually need bending much...
cout<<"created edge list"<<endl;
        for(int j= 0; j<e4size; j++){
            int id0 = e4list(j, 0);
            int id1 = e4list(j, 1);
            int id2 = e4list(j, 2);
            int id3 = e4list(j, 3);
            init_IsometricBendingConstraint(V.row(id0), V.row(id1), V.row(id2), V.row(id3), Q(j));
        }
cout<<"init bending constraints done"<<endl;
        for(int i = 0 ; i<F.rows(); i++){
            for(int j = 0 ; j<3; j++){

                int v0= F(i, j);
                int v1 = F(i, (j+1)%3);
                if(v1<v0) swap(v0, v1);

                if(edgeToFaceAndIndex.find(make_pair(v0, v1)) == edgeToFaceAndIndex.end()){
                    edgeToFaceAndIndex[make_pair(v0, v1)] = make_pair(i, (j+2)%3 );
                    // not found yet
                    std::vector<std::pair<int, int> > content;
                    content.push_back(make_pair(i, (j+2)%3));
                    edgeToBothFaces[make_pair(v0, v1)] = content;

                }else{

                    std::vector<std::pair<int, int> > content = edgeToBothFaces[make_pair(v0, v1)];
                    content.push_back(make_pair(i, (j+2)%3));
                    assert(content.size()<=2);

                    edgeToBothFaces[make_pair(v0, v1)] = content;
                }


            }
        }
        cout<<"further done"<<endl;
        MatrixXd currentEdgeLengths;
        igl::edge_lengths(V, F, currentEdgeLengths );
        MatrixXd currentStretch = (restLengths.array() /currentEdgeLengths.array());
        cout<<"setup mapping "<<subF.rows()<<endl;
        // things for the 2d mapping
        SparseMatrix<int> adjMatrix;
        igl::adjacency_matrix(subF, adjMatrix);
cout<<"adjacency matrix done"<<endl;
        igl::connected_components(adjMatrix, perIdxComponent, listOfSizes);
        numPatches = perIdxComponent.maxCoeff()+1;
        patch2DVertices.resize(numPatches);
        patch2DFaces.resize(numPatches);
        patch3DVertices.resize(numPatches);
        patch3DFaces.resize(numPatches);
        cout<<"we have a total of "<<numPatches<<" patches"<<endl;

        Eigen::VectorXd sqrD;
        Eigen::VectorXi I;
        Eigen::MatrixXd C;

        nonTensileV.col(0) += Eigen::VectorXd::Constant(nonTensileV.rows(), 1e-7);//1e-7; // to avoid numerical issues

        igl::point_mesh_squared_distance(subV,nonTensileV,nonTensileF, sqrD,I,C);

        perPatch2DVert.resize(numPatches);
        for (int i = 0 ; i<subV.rows(); i++){
            int idx3D = i;
            int closestFace = I(i);
            if(closestFace==-1) cout<<"ERROR NO FACE FOUND"<<endl;
            double d0 = (nonTensileV.row(nonTensileF(closestFace, 0)) - subV.row(i)).squaredNorm();
            double d1 = (nonTensileV.row(nonTensileF(closestFace, 1)) - subV.row(i)).squaredNorm();
            double d2 = (nonTensileV.row(nonTensileF(closestFace, 2)) - subV.row(i)).squaredNorm();
            int idx2D = -1;
            if(d0<d1 && d0<d2){
                idx2D = nonTensileF(closestFace, 0);
            }
            else if(d1<d0 && d1<d2){
                idx2D = nonTensileF(closestFace, 1);
            }
            else{
                idx2D = nonTensileF(closestFace, 2);
            }

            map3Dto2D[idx3D] = idx2D;
            if(map2dTo3D.find(idx2D)==map2dTo3D.end()){
                map2dTo3D[idx2D] = std::vector<int>();
            }
            map2dTo3D[idx2D].push_back(idx3D);

            int patch = perIdxComponent(i);
            map2DIdToPatch[idx2D] = patch;
            perPatch2DVert[patch].push_back(idx2D);
        }
    }

    MatrixXd computeStressAndVisualize(int globIteration, MatrixXd& color);
};


#endif //LIBIGL_EXAMPLE_PROJECT_PBD_H
