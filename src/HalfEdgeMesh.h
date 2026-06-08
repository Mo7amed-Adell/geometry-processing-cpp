#pragma once
#include <vector>
#include <string>
#include<array>
#include <utility>
#include <Eigen/Dense>
#include <Eigen/Sparse>

struct HalfEdge {
    int vertex;   // vertex this half-edge points TO
    int face;     // face this half-edge belongs to (-1 if boundary)
    int next;     // next half-edge around the same face
    int twin;     // opposite half-edge (-1 if boundary)
    double cotWeight = 0.0;
};

struct HEVertex {
    float x, y, z;
    int halfedge; // any outgoing half-edge from this vertex
};

struct HEFace {
    int halfedge; // any half-edge of this face
};

class HalfEdgeMesh {
public:
    std::vector<HalfEdge> halfedges;  // all half-edges in the mesh
    std::vector<HEVertex> vertices;   // all vertices in the mesh
    std::vector<HEFace> faces;  
    std::vector<std::array<int, 3>> faceVertices;// all faces in the mesh
    std::vector<std::pair<int, int>> nonManifoldEdges;
    std::vector<int> nonManifoldVertices;
    std::vector<std::vector<int>> boundaryLoops;


    bool loadOBJ(const std::string& filename);  // load mesh from file
    void buildHalfEdges(); 
    std::vector<int> getOutgoingHalfEdges(int vertexIndex);// build connectivity
    std::vector<int> getOneRing(int vertexIndex);
    std::vector<int> getFacesAroundVertex(int vertexIndex);
    std::vector<int> detectBoundaryEdges();
    void detectNonmanifoldVertices();
    void detectBoundaryLoops();
    bool isManifold();
    Eigen::Vector3d getFaceNormal(int faceIndex);
    double getFaceArea(int faceIndex);
    Eigen::Vector3d getVertexNormal(int vertexIndex);
    void computeCotangentWeights();
    Eigen::SparseMatrix<double> computeLaplacian();
    double computeMeanCurvature(int vertexIndex, const Eigen::MatrixXd& LX);
    double computeGaussianCurvature(int vertexIndex);
    void smoothLaplacian(int iterations, double lambda);
    void smoothTaubin(int iterations, double lambda, double mu);
    void printStats();   // print mesh info
};
