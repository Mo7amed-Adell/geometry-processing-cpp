#define _USE_MATH_DEFINES
#include "HalfEdgeMesh.h"
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <array>
#include <set>
#include <Eigen/Sparse>
#include <cmath>

bool HalfEdgeMesh::loadOBJ(const std::string& filename)
{
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Could not open file: " << filename << std::endl;
        return false;
    }
    std::string line;
    while (std::getline(file, line)) {
        std::istringstream ss(line);
        std::string prefix;
        ss >> prefix;
        if (prefix == "v") {
            HEVertex v;
            ss >> v.x >> v.y >> v.z;
            v.halfedge = -1; // not set yet
            vertices.push_back(v);
        }
        else if (prefix == "f") {
            HEFace f;
            int v0, v1, v2;
            ss >> v0 >> v1 >> v2;
            v0--; v1--; v2--; // OBJ indices start at 1
            f.halfedge = -1; // not set yet
            faces.push_back(f);

            // store face vertices temporarily
            std::array<int, 3> face = { v0, v1, v2 };
            faceVertices.push_back(face);
        }
    }
    return true;
}

void HalfEdgeMesh::buildHalfEdges()
{
    // map from (fromVertex, toVertex) to half-edge index
    std::map<std::pair<int, int>, int> edgeMap;

    // Step 1 - create half-edges for every face
    for (int i = 0; i < faceVertices.size(); i++) {
        int A = faceVertices[i][0];
        int B = faceVertices[i][1];
        int C = faceVertices[i][2];

        int he0 = halfedges.size();
        int he1 = halfedges.size() + 1;
        int he2 = halfedges.size() + 2;

        // create 3 half-edges for this face
        // check for non-manifold before adding to edgeMap
        if (edgeMap.count({ A, B })) nonManifoldEdges.push_back({ A, B });
        else edgeMap[{A, B}] = he0;

        if (edgeMap.count({ B, C })) nonManifoldEdges.push_back({ B, C });
        else edgeMap[{B, C}] = he1;

        if (edgeMap.count({ C, A })) nonManifoldEdges.push_back({ C, A });
        else edgeMap[{C, A}] = he2;

        // A→B
        HalfEdge h0;
        h0.vertex = B;
        h0.face = i;
        h0.next = he1;
        h0.twin = -1;
        halfedges.push_back(h0);

        // B→C
        HalfEdge h1;
        h1.vertex = C;
        h1.face = i;
        h1.next = he2;
        h1.twin = -1;
        halfedges.push_back(h1);

        // C→A
        HalfEdge h2;
        h2.vertex = A;
        h2.face = i;
        h2.next = he0;
        h2.twin = -1;
        halfedges.push_back(h2);

        // set face's halfedge pointer
        faces[i].halfedge = he0;

        // set vertex outgoing halfedge pointers
        vertices[A].halfedge = he0;
        vertices[B].halfedge = he1;
        vertices[C].halfedge = he2;

        // add to edgeMap
        edgeMap[{A, B}] = he0;
        edgeMap[{B, C}] = he1;
        edgeMap[{C, A}] = he2;
    }

    // Step 2 - find twins
 // Step 2 - find twins
    for (auto& [key, heIndex] : edgeMap) {
        int from = key.first;
        int to = key.second;

        auto it = edgeMap.find({ to, from });
        if (it != edgeMap.end()) {
            halfedges[heIndex].twin = it->second;
        }
    }
}

std::vector<int> HalfEdgeMesh::getOutgoingHalfEdges(int vertexIndex)
{
    std::vector<int> result;
    if (vertices[vertexIndex].halfedge == -1) return result;

    int start = vertices[vertexIndex].halfedge;
    int he = start;

    do {
        result.push_back(he);

        // if boundary, stop
        if (halfedges[he].twin == -1) break;

        he = halfedges[halfedges[he].twin].next;
    } while (he != start);

    return result;
}

std::vector<int> HalfEdgeMesh::getOneRing(int vertexIndex)
{
    std::vector<int> neighbors;

    std::vector<int> outgoing = getOutgoingHalfEdges(vertexIndex);
    for (int he : outgoing) {
        neighbors.push_back(halfedges[he].vertex);
    }

    return neighbors;
}

std::vector<int> HalfEdgeMesh::getFacesAroundVertex(int vertexIndex)
{
    std::vector<int> result;

    std::vector<int> outgoing = getOutgoingHalfEdges(vertexIndex);
    for (int he : outgoing) {
        if (halfedges[he].face != -1) {
            result.push_back(halfedges[he].face);
        }
    }

    return result;
}

std::vector<int> HalfEdgeMesh::detectBoundaryEdges()
{
    std::vector<int> boundaryEdges;
    int i = 0;
    for (auto& halfEdge : halfedges) {
        if (halfEdge.twin == -1) {
            boundaryEdges.push_back(i);
        }
        i++;
    }
    return boundaryEdges;
}

void HalfEdgeMesh::detectNonmanifoldVertices()
{
    for (int v = 0; v < vertices.size(); v++) {
        int total = 0;
        for (int i = 0; i < halfedges.size(); i++) {
            int from = halfedges[halfedges[halfedges[i].next].next].vertex;
            if (from == v) {
                total++;
            }
        }
        int reachable = getOutgoingHalfEdges(v).size();
        if (total > reachable) {
            nonManifoldVertices.push_back(v);

        }
    }
}

void HalfEdgeMesh::detectBoundaryLoops() {
    boundaryLoops.clear();
    std::vector<int> boundaryEdges = detectBoundaryEdges();
    std::set<int> visited;

    for (int start : boundaryEdges) {
        if (visited.count(start)) continue;

        std::vector<int> loop;
        int he = start;
        do {
            loop.push_back(he);
            visited.insert(he);
            he = halfedges[he].next;
        } while (he != start);

        boundaryLoops.push_back(loop);
    }
}

bool HalfEdgeMesh::isManifold()
{
    return nonManifoldEdges.empty();
}

Eigen::Vector3d HalfEdgeMesh::getFaceNormal(int faceIndex)
{
    int A = faceVertices[faceIndex][0];
    int B = faceVertices[faceIndex][1];
    int C = faceVertices[faceIndex][2];

    Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
    Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
    Eigen::Vector3d vc(vertices[C].x, vertices[C].y, vertices[C].z);

    Eigen::Vector3d e1 = vB - vA;
    Eigen::Vector3d e2 = vc - vA;

    Eigen::Vector3d normal  = e1.cross(e2).normalized();

    return normal;

}

double HalfEdgeMesh::getFaceArea(int faceIndex)
{
    int A = faceVertices[faceIndex][0];
    int B = faceVertices[faceIndex][1];
    int C = faceVertices[faceIndex][2];

    Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
    Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
    Eigen::Vector3d vC(vertices[C].x, vertices[C].y, vertices[C].z);

    Eigen::Vector3d e1 = vB - vA;
    Eigen::Vector3d e2 = vC - vA;

    return 0.5 * e1.cross(e2).norm();
}

Eigen::Vector3d HalfEdgeMesh::getVertexNormal(int vertexIndex)
{
    std::vector<int> faces = getFacesAroundVertex(vertexIndex);
    Eigen::Vector3d sum  = Eigen::Vector3d::Zero() ;

    for (int face : faces) {
        int A = faceVertices[face][0];
        int B = faceVertices[face][1];
        int c = faceVertices[face][2];

        Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
        Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
        Eigen::Vector3d vc(vertices[c].x, vertices[c].y, vertices[c].z);

        Eigen::Vector3d e1 = vB - vA;
        Eigen::Vector3d e2 = vc - vA;

        Eigen::Vector3d normal = e1.cross(e2);
        sum += normal;
    }

    return sum.normalized();
    
}

void HalfEdgeMesh::computeCotangentWeights()
{
    for (int i = 0; i < halfedges.size(); i++) {
        if (halfedges[i].twin == -1) continue;
        int A = halfedges[halfedges[halfedges[i].next].next].vertex;
        int B = halfedges[i].vertex;
        int C = halfedges[halfedges[i].next].vertex;
        int D = halfedges[halfedges[halfedges[i].twin].next].vertex;
       

        Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
        Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
        Eigen::Vector3d vC(vertices[C].x, vertices[C].y, vertices[C].z);
        Eigen::Vector3d vD(vertices[D].x, vertices[D].y, vertices[D].z);

        Eigen::Vector3d e1 = vA - vC;
        Eigen::Vector3d e2 = vB - vC;
        Eigen::Vector3d e3 = vA - vD;
        Eigen::Vector3d e4 = vB - vD;


        double denom1 = e1.cross(e2).norm();
        double denom2 = e3.cross(e4).norm();

        if (denom1 < 1e-10 || denom2 < 1e-10) continue;

        double cot1 = e1.dot(e2) / denom1;
        double cot2 = e3.dot(e4) / denom2;
        halfedges[i].cotWeight = (cot1 + cot2) / 2;
         
    }

}

Eigen::SparseMatrix<double> HalfEdgeMesh::computeLaplacian()
{
    int n = vertices.size();
    Eigen::SparseMatrix<double> L(n, n);
    for (int he = 0; he < halfedges.size(); he++) {
        int i  = halfedges[halfedges[halfedges[he].next].next].vertex;
        int j = halfedges[he].vertex;
        double w = halfedges[he].cotWeight;
        L.coeffRef(i, j) -= w;
        L.coeffRef(i, i) += w;
        
        
    }
    return L;

}

double HalfEdgeMesh::computeMeanCurvature(int vertexIndex , const Eigen::MatrixXd& LX)
{
    if (vertices[vertexIndex].halfedge == -1) return 0.0;
    std::vector<int> faces = getFacesAroundVertex(vertexIndex);
    double sum = 0.0;
    for (int face : faces) {
        double faceArea = getFaceArea(face);
        sum += faceArea;
    }
    sum = sum / 3;
    double meanCurv = 0.5 * LX.row(vertexIndex).norm() / sum;

    return meanCurv;

}

double HalfEdgeMesh::computeGaussianCurvature(int vertexIndex)
{
    if (vertices[vertexIndex].halfedge == -1) return 0.0;
    std::vector<int> faces = getFacesAroundVertex(vertexIndex);
    double sum = 0.0;
    double angleSum = 0.0;
    for (int face : faces) {
        int A = faceVertices[face][0];
        int B = faceVertices[face][1];
        int C = faceVertices[face][2];

        int j = -1, k = -1;
        if (A == vertexIndex) { j = B; k = C; }
        else if (B == vertexIndex) { j = A; k = C; }
        else if (C == vertexIndex) { j = A; k = B; }
        if (j == -1 || k == -1) continue;

        Eigen::Vector3d vi(vertices[vertexIndex].x, vertices[vertexIndex].y, vertices[vertexIndex].z);
        Eigen::Vector3d vj(vertices[j].x, vertices[j].y, vertices[j].z);
        Eigen::Vector3d vk(vertices[k].x, vertices[k].y, vertices[k].z);

        Eigen::Vector3d u = vj - vi;
        Eigen::Vector3d v = vk - vi;

        double angle = atan2(u.cross(v).norm(), u.dot(v));
        angleSum += angle;

        double faceArea = getFaceArea(face);
        sum += faceArea;

    }
    sum = sum / 3;
    double twoPi = 2.0 * M_PI;
    double guassianCurv = (twoPi - angleSum) / sum;

    return guassianCurv;
    
    
}

void HalfEdgeMesh::smoothLaplacian(int iterations, double lambda)
{
    for (int iter = 0; iter < iterations; iter++) {
        std::vector<Eigen::Vector3d> temp(vertices.size());

        for (int i = 0; i < vertices.size(); i++) {
            auto neighbors = getOneRing(i);
            if (neighbors.empty()) continue;

            Eigen::Vector3d sum = Eigen::Vector3d::Zero();
            for (int n : neighbors) {
                sum += Eigen::Vector3d(vertices[n].x, vertices[n].y, vertices[n].z);
            }
            Eigen::Vector3d average = sum / neighbors.size();
            Eigen::Vector3d old = Eigen::Vector3d(vertices[i].x, vertices[i].y, vertices[i].z);
            Eigen::Vector3d newP = old + lambda * (average - old);
            temp[i] = newP;
        }
        for (int i = 0; i < vertices.size(); i++) {
            vertices[i].x = temp[i].x();
            vertices[i].y = temp[i].y();
            vertices[i].z = temp[i].z();
        }
    }
}

void HalfEdgeMesh::smoothTaubin(int iterations, double lambda, double mu)
{
    for (int i = 0; i < iterations; i++) {
        smoothLaplacian(1, lambda);
        smoothLaplacian(1, mu);
    }
}

void HalfEdgeMesh::printStats()
{
    int boundaryCount = 0;
    for (int i = 0; i < halfedges.size(); i++) {
        if (halfedges[i].twin == -1) {
            boundaryCount++;
        }
    }

    std::cout << "Vertices:       " << vertices.size() << std::endl;
    std::cout << "Faces:          " << faces.size() << std::endl;
    std::cout << "Half-edges:     " << halfedges.size() << std::endl;
    std::cout << "Boundary edges: " << boundaryCount << std::endl;
}
