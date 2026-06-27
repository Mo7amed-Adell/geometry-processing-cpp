#pragma once
#include <vector>
#include <string>
#include<array>
#include <utility>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <fstream>

struct HalfEdge {
    int vertex = -1;   // vertex this half-edge points TO
    int face = -1;     // face this half-edge belongs to (-1 if boundary)
    int next = -1;     // next half-edge around the same face
    int twin = -1;     // opposite half-edge (-1 if boundary)
    double cotWeight = 0.0;
};

struct HEVertex {
    float x = 0.0f, y = 0.0f, z = 0.0f;
    int halfedge = -1; // any outgoing half-edge from this vertex
    bool deleted = false;
};

struct HEFace {
    int halfedge = -1; // any half-edge of this face
};

struct EdgeKey {
    int from, to;

    EdgeKey(int v1, int v2) : from{ v1 }, to{v2} {
        a = std::min(from, to);
        b = std::max(from, to);
    }

    bool operator==(const EdgeKey& other) const
    {
        return from == other.from && to == other.to;
    }
    bool duplicate( const EdgeKey& other) const  {
        return a == other.a && b == other.b;
    }
private:
    int a, b;
};

struct EdgeKeyHash
{
    std::size_t operator()(const EdgeKey& e) const
    {
        return std::hash<int>()(e.from) ^
            (std::hash<int>()(e.to) << 1);
    }
};

class BVH;

class HalfEdgeMesh {
public:
    std::vector<HalfEdge> halfedges;  // all half-edges in the mesh
    std::vector<HEVertex> vertices;   // all vertices in the mesh
    std::vector<HEFace> faces;  
    std::vector<std::array<int, 3>> faceVertices;// all faces in the mesh
    std::vector<std::pair<int, int>> nonManifoldEdges;
    std::vector<int> nonManifoldVertices;
    std::vector<std::vector<int>> boundaryLoops;
    int lastFlipCount = 0;
    bool lastGlobalFlip = false;


    bool loadOBJ(const std::string& filename);  // load mesh from file
    void buildHalfEdges(); 
    std::vector<int> getOutgoingHalfEdges(int vertexIndex);// build connectivity
    std::vector<int> getOneRing(int vertexIndex);
    std::vector<int> getFacesAroundVertex(int vertexIndex);
    std::vector<int> detectBoundaryEdges();
    bool isBoundaryVertex(int v);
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
    int prev(int he);
    int fromVertex(int he);

    bool flipEdge(int he);
    bool splitEdge(int he);
    bool collapseEdge(int he);
    double edgeLength(int he);
    double computeAverageEdgeLength();
    int vertexValence(int v);

    int idealValence(int v)
    {
        return 6;  
    }
    bool shouldFlip(int he);
   void tangentialSmooth(double lambda);
   void isotropicRemesh(int iterations);
   void fillHole(std::vector<int> boundaryLoop);
   void fillAllHoles();
   void validateMesh();
   void mergeDuplicateVertices();
   std::vector<int> getNeighborFaces(int faceIdx);
   void fixFaceOrientations();
   void exportOBJ(const std::string& filename);
   void rebuildEdgeMap();
private:
    std::unordered_map<EdgeKey, int, EdgeKeyHash> edgemap_;




};
