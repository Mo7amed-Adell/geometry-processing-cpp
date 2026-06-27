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
#include <algorithm>
#include <string>
#include "spatial/KDTree.h"
#include "spatial/BVH.h"
#include <unordered_set>
bool HalfEdgeMesh::loadOBJ(const std::string& filename)
{
    vertices.clear();
    faces.clear();
    faceVertices.clear();
    halfedges.clear();

    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Could not open file: " << filename << std::endl;
        return false;
    }

    auto parseIndex = [](const std::string& s) -> int {
        // handles: v, v/vt, v/vt/vn
        size_t slash = s.find('/');
        std::string token = (slash == std::string::npos) ? s : s.substr(0, slash);
        return std::stoi(token) - 1; // OBJ is 1-based
        };

    std::string line;
    while (std::getline(file, line))
    {
        std::istringstream ss(line);
        std::string prefix;
        ss >> prefix;

        if (prefix == "v")
        {
            HEVertex v;
            ss >> v.x >> v.y >> v.z;
            v.halfedge = -1;
            v.deleted = false;
            vertices.push_back(v);
        }
        else if (prefix == "f")
        {
            std::vector<std::string> tokens;
            std::string t;

            while (ss >> t)
                tokens.push_back(t);

            if (tokens.size() < 3)
                continue; // invalid face

            // triangulate polygon (fan method)
            int v0 = parseIndex(tokens[0]);

            for (size_t i = 1; i + 1 < tokens.size(); i++)
            {
                int v1 = parseIndex(tokens[i]);
                int v2 = parseIndex(tokens[i + 1]);

                if (v0 < 0 || v1 < 0 || v2 < 0 ||
                    v0 >= (int)vertices.size() ||
                    v1 >= (int)vertices.size() ||
                    v2 >= (int)vertices.size())
                    continue;

                HEFace f;
                f.halfedge = -1;
                faces.push_back(f);

                faceVertices.push_back({ v0, v1, v2 });
            }
        }
    }

    file.close();

    if (faces.empty() || faceVertices.empty())
        return false;

    return true;
}

void HalfEdgeMesh::buildHalfEdges()
{
    edgemap_.clear();
    halfedges.clear();
    nonManifoldEdges.clear();
    nonManifoldVertices.clear();
    boundaryLoops.clear();


    // map from (fromVertex, toVertex) to half-edge index
   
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
        if (edgemap_.count({ A, B })) nonManifoldEdges.push_back({ A, B });
        else edgemap_[{A, B}] = he0;

        if (edgemap_.count({ B, C })) nonManifoldEdges.push_back({ B, C });
        else edgemap_[{B, C}] = he1;

        if (edgemap_.count({ C, A })) nonManifoldEdges.push_back({ C, A });
        else edgemap_[{C, A}] = he2;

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
        if (vertices[A].halfedge == -1) vertices[A].halfedge = he0;
        if (vertices[B].halfedge == -1) vertices[B].halfedge = he1;
        if (vertices[C].halfedge == -1) vertices[C].halfedge = he2;

    }

    // Step 2 - find twins
 // Step 2 - find twins
    for (auto& [key, heIndex] : edgemap_) {
        int from = key.from;
        int to = key.to;

        auto it = edgemap_.find({ to, from });
        if (it != edgemap_.end()) {
            halfedges[heIndex].twin = it->second;
        }
    }
    for (int v = 0; v < vertices.size(); v++) {
        int he = vertices[v].halfedge;
        if (he == -1 || halfedges[he].face == -1) continue;
        // if current outgoing halfedge is boundary, try to find a better one
        if (halfedges[he].twin == -1) {
            auto outgoing = getOutgoingHalfEdges(v);
            for (int h : outgoing) {
                if (halfedges[h].twin != -1) {
                    vertices[v].halfedge = h;
                    break;
                }
            }
        }
    }
}

std::vector<int> HalfEdgeMesh::getOutgoingHalfEdges(int vertexIndex)
{
    std::vector<int> result;

    int start = vertices[vertexIndex].halfedge;
    if (start == -1) return result;

    int he = start;

    int guard = 0;
    int maxSteps = halfedges.size();

    do {
        if (halfedges[he].face == -1) break;
        result.push_back(he);

        int twin = halfedges[he].twin;

        if (twin == -1)
        {
            // boundary: cannot continue full rotation
            break;
        }

        he = halfedges[twin].next;

        if (he == -1) break;

        guard++;
        if (guard > maxSteps) break;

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
    std::cout << "edgemap_ size: " << edgemap_.size() << "\n";
    std::vector<int> boundaryEdges;

    for (const auto& [key, he] : edgemap_)
    {
        int count = 0;

        for (const auto& [otherKey, otherHe] : edgemap_)
        {
            if (key.duplicate(otherKey))
                count++;
        }

        if (count == 1)
            boundaryEdges.push_back(he);
    }

    return boundaryEdges;
}

bool HalfEdgeMesh::isBoundaryVertex(int v)
{
    auto edges = getOutgoingHalfEdges(v);
    for (int he : edges)
        if (halfedges[he].twin == -1)
            return true;
    return false;
}

void HalfEdgeMesh::detectNonmanifoldVertices()
{
    nonManifoldVertices.clear();
    for (int v = 0; v < vertices.size(); v++) {
        int total = 0;
        for (int i = 0; i < halfedges.size(); i++) {
            if (halfedges[i].face == -1)
                continue;

            int from = fromVertex(i);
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

            int v = halfedges[he].vertex;
            auto outgoing = getOutgoingHalfEdges(v);

            int next = -1;
            for (int h : outgoing) {
                if (halfedges[h].twin == -1 && !visited.count(h)) {
                    next = h;
                    break;
                }
            }

            if (next == -1) break;
            he = next;

        } while (he != start);

        if (!loop.empty())
            boundaryLoops.push_back(loop);
    }
}

bool HalfEdgeMesh::isManifold()
{
    return nonManifoldEdges.empty();
}

Eigen::Vector3d HalfEdgeMesh::getFaceNormal(int faceIndex)
{
    if (faces[faceIndex].halfedge == -1)
        return Eigen::Vector3d::Zero();

    int A = faceVertices[faceIndex][0];
    int B = faceVertices[faceIndex][1];
    int C = faceVertices[faceIndex][2];

    Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
    Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
    Eigen::Vector3d vc(vertices[C].x, vertices[C].y, vertices[C].z);

    Eigen::Vector3d e1 = vB - vA;
    Eigen::Vector3d e2 = vc - vA;

    Eigen::Vector3d normal = e1.cross(e2);
    double len = normal.norm();
    if (len < 1e-12) return Eigen::Vector3d(0, 0, 0);

    return normal / len;

}

double HalfEdgeMesh::getFaceArea(int faceIndex)
{
    if (faces[faceIndex].halfedge == -1)
        return 0.0;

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
    std::vector<int> fces = getFacesAroundVertex(vertexIndex);
    Eigen::Vector3d sum  = Eigen::Vector3d::Zero() ;

    for (int face : fces) {
        if (faces[face].halfedge == -1) continue;
        int A = faceVertices[face][0];
        int B = faceVertices[face][1];
        int c = faceVertices[face][2];

        Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
        Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
        Eigen::Vector3d vc(vertices[c].x, vertices[c].y, vertices[c].z);

        Eigen::Vector3d e1 = vB - vA;
        Eigen::Vector3d e2 = vc - vA;

        Eigen::Vector3d normal = e1.cross(e2);
        double len = normal.norm();
        if (len < 1e-12) continue;   // skip degenerate face
        sum += normal;
    }
    if (sum.norm() < 1e-12) return Eigen::Vector3d(0, 0, 0);

    return sum.normalized();
    
}

void HalfEdgeMesh::computeCotangentWeights()
{
    for (int i = 0; i < halfedges.size(); i++) {
        if (halfedges[i].twin == -1) continue;

        if (halfedges[i].face == -1) continue;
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
        if (halfedges[he].face == -1) continue;
        int twin = halfedges[he].twin;

        // ensure each edge processed once
        if (twin != -1 && he > twin)
            continue;

        int i  = halfedges[halfedges[halfedges[he].next].next].vertex;
        int j = halfedges[he].vertex;

        double w = halfedges[he].cotWeight;
        L.coeffRef(i, j) -= w;
        L.coeffRef(j, i) -= w;

        L.coeffRef(i, i) += w;
        L.coeffRef(j, j) += w;


        
        
    }
    return L;

}

double HalfEdgeMesh::computeMeanCurvature(int vertexIndex , const Eigen::MatrixXd& LX)
{
    if (vertices[vertexIndex].halfedge == -1) return 0.0;
    std::vector<int> fces = getFacesAroundVertex(vertexIndex);
    double sum = 0.0;
    for (int face : fces) {
        if (faces[face].halfedge == -1) continue;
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
    std::vector<int> fces = getFacesAroundVertex(vertexIndex);
    double sum = 0.0;
    double angleSum = 0.0;
    for (int face : fces) {
        if (faces[face].halfedge == -1) continue;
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
    double expected = isBoundaryVertex(vertexIndex) ? M_PI : 2.0 * M_PI;
    double guassianCurv = (expected - angleSum) / sum;

    return guassianCurv;
    
    
}

void HalfEdgeMesh::smoothLaplacian(int iterations, double lambda)
{
    for (int iter = 0; iter < iterations; iter++) {
        std::vector<Eigen::Vector3d> temp(vertices.size());

        for (int i = 0; i < vertices.size(); i++) {
            auto neighbors = getOneRing(i);

            Eigen::Vector3d old(vertices[i].x, vertices[i].y, vertices[i].z);

            if (neighbors.empty()) {
                temp[i] = old;
                continue;
            }

            Eigen::Vector3d sum = Eigen::Vector3d::Zero();
            for (int n : neighbors) {
                sum += Eigen::Vector3d(vertices[n].x, vertices[n].y, vertices[n].z);
            }
            Eigen::Vector3d average = sum / neighbors.size();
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
        if (halfedges[i].face == -1)
            continue;

        if (halfedges[i].twin == -1)
            boundaryCount++;
    }

    std::cout << "Vertices:       " << vertices.size() << std::endl;
    std::cout << "Faces:          " << faces.size() << std::endl;
    std::cout << "Half-edges:     " << halfedges.size() << std::endl;
    std::cout << "Boundary edges: " << boundaryCount << std::endl;
}

int HalfEdgeMesh::prev(int he)
{
    return halfedges[halfedges[he].next].next;
}

int HalfEdgeMesh::fromVertex(int he)
{
    return halfedges[prev(he)].vertex;
}

bool HalfEdgeMesh::flipEdge(int he)
{
    if (halfedges[he].twin == -1) {
        return false;
    }

   

    int A = halfedges[halfedges[he].twin].vertex;
    int B = halfedges[he].vertex;
    int C = halfedges[halfedges[he].next].vertex;
    int D = halfedges[halfedges[halfedges[he].twin].next].vertex;

    auto neighborsA = getOneRing(A);
    for (int n : neighborsA) {
        if (n == D) return false;
    }
    // he corrosponds to A - B -> when we split we are gonna reuse this as A - M
    int h3 = halfedges[he].twin; // B - A -> when we split we reuse it as M - A
    int h1 = halfedges[he].next; //B - C
    int h2 = halfedges[h1].next; // C - A

    int h4 = halfedges[h3].next; // A - D
    int h5 = halfedges[h4].next; // D - B
    int faceIndx1 = halfedges[he].face; // face 1
    int faceIndx2 = halfedges[halfedges[he].twin].face; // face 2


    //rewrting next pointers
    halfedges[he].next = h2;
    halfedges[h1].next = h3;
    halfedges[h2].next = h4;
    halfedges[h3].next = h5;
    halfedges[h4].next = he;
    halfedges[h5].next = h1;

    // update the vertices both the given halfedge and its twin point to
    halfedges[he].vertex = C;
    halfedges[h3].vertex = D;

    
    //update face ownership
    halfedges[he].face = faceIndx1;
    halfedges[h1].face = faceIndx2;
    halfedges[h2].face = faceIndx1;
    halfedges[h3].face = faceIndx2;
    halfedges[h4].face = faceIndx1;
    halfedges[h5].face = faceIndx2;

    //update face handles
    faces[faceIndx1].halfedge = he;
    faces[faceIndx2].halfedge = h3;

    //update face vertices
    //face 1
    faceVertices[faceIndx1][0] = A;
    faceVertices[faceIndx1][1] = D;
    faceVertices[faceIndx1][2] = C;
    //face 2
    faceVertices[faceIndx2][0] = C;
    faceVertices[faceIndx2][1] = D;
    faceVertices[faceIndx2][2] = B;

    vertices[A].halfedge = h4; 
    vertices[B].halfedge = h1;  
    rebuildEdgeMap();
     
    return true;

}

bool HalfEdgeMesh::splitEdge(int he)
{
    if (he < 0 || he >= halfedges.size()) return false;

    if (halfedges[he].twin == -1) {
        return false;
    }
    if (halfedges[he].face == -1 || halfedges[halfedges[he].twin].face == -1) return false;



    int A = halfedges[halfedges[he].twin].vertex;
    int B = halfedges[he].vertex;
    int C = halfedges[halfedges[he].next].vertex;
    int D = halfedges[halfedges[halfedges[he].twin].next].vertex;

    int h3 = halfedges[he].twin;
    int h1 = halfedges[he].next;
    int h2 = halfedges[h1].next;

    int h4 = halfedges[h3].next;
    int h5 = halfedges[h4].next;
    int faceIndx1 = halfedges[he].face;
    int faceIndx2 = halfedges[halfedges[he].twin].face;

    // calculate the split point we call it SP stands for split point
    HEVertex SP;
    SP.x = (vertices[A].x + vertices[B].x) / 2.0f;
    SP.y = (vertices[A].y + vertices[B].y) / 2.0f;
    SP.z = (vertices[A].z + vertices[B].z) / 2.0f;
    SP.halfedge = -1; // will be set later

    int M = vertices.size();
    vertices.push_back(SP);

    int newHE[6];
    for (int i = 0; i < 6; i++) {
        newHE[i] = halfedges.size();
        halfedges.push_back(HalfEdge());
    }
    //we will reuse he and h3 for  AM and MA respectively
    int MB = newHE[0]; // M→B
    int BM = newHE[1]; // B→M
    int MC = newHE[2]; // M→C
    int CM = newHE[3]; // C→M
    int MD = newHE[4]; // M→D
    int DM = newHE[5]; // D→M

    // we initialize two more faces we had 2 already so now we have total of 4 faces
    int newFace1 = faces.size();
    faces.push_back(HEFace());
    faceVertices.push_back({ 0, 0, 0 });

    int newFace2 = faces.size();
    faces.push_back(HEFace());
    faceVertices.push_back({ 0, 0, 0 });
    // reuse A - B as A - M
    halfedges[he].vertex = M;      // now points TO M instead of B
    halfedges[he].next = MC;     // next in triangle AMC is M→C
    halfedges[he].twin = h3;     // twin is M→A
    halfedges[he].face = faceIndx1; // belongs to face one (top left) 

    // reuse B - A as M - A still the twin of he
    halfedges[h3].vertex = A;     // still points to A
    halfedges[h3].next = h4;     // next in triangle ADM is AD
    halfedges[h3].twin = he;     // twin is M→A
    halfedges[h3].face = newFace1; // belongs to face three (bottom left) 

    // update h1 -> B - C
    halfedges[h1].vertex = C;     // points to C
    halfedges[h1].next = CM;     // next in triangle MBC is CM
    halfedges[h1].face = faceIndx2; // belongs to face two (top right) 

    // update h2 -> C - A
    halfedges[h2].vertex = A;     // points to A
    halfedges[h2].next = he;     // next in triangle AMC is AM
    halfedges[h2].face = faceIndx1; // belongs to face one (top left) 

    // update h4 -> A - D
    halfedges[h4].vertex = D;     // points to d
    halfedges[h4].next = DM;     // next in triangle ADM is DM
    halfedges[h4].face = newFace1; // belongs to face three (bottom left) 

    // update h5 -> D - B
    halfedges[h5].vertex = B;     // points to B
    halfedges[h5].next = BM;     // next in triangle MDP is BM
    halfedges[h5].face = newFace2; // belongs to face FOUR (bottom right) 

    // set MB
    halfedges[MB].vertex = B;     // points to B
    halfedges[MB].next = h1;     // next in triangle MBC is BC
    halfedges[MB].twin = BM;     // its twin is BM
    halfedges[MB].face = faceIndx2; // belongs to face two (top right) 

    // set BM
    halfedges[BM].vertex = M;     // points to M
    halfedges[BM].next = MD;     // next in triangle MDB is BC
    halfedges[BM].twin = MB;     // its twin is MB
    halfedges[BM].face = newFace2; // belongs to face four (bottom right) 

    // set MC
    halfedges[MC].vertex = C;     // points to C
    halfedges[MC].next = h2;     // next in triangle AMC is CA
    halfedges[MC].twin = CM;     // its twin is CM
    halfedges[MC].face = faceIndx1; // belongs to face one (top left) 

    // set CM
    halfedges[CM].vertex = M;     // points to M
    halfedges[CM].next = MB;     // next in triangle MBC is MB
    halfedges[CM].twin = MC;     // its twin is MC
    halfedges[CM].face = faceIndx2; // belongs to face two (top right) 

    // set MD
    halfedges[MD].vertex = D;     // points to D
    halfedges[MD].next = h5;     // next in triangle MDB is DB
    halfedges[MD].twin = DM;     // its twin is DM
    halfedges[MD].face = newFace2; // belongs to face four (bottom right)

    // set DM
    halfedges[DM].vertex = M;     // points to M
    halfedges[DM].next = h3;     // next in triangle ADM is MA(h3)
    halfedges[DM].twin = MD;     // its twin is MD
    halfedges[DM].face = newFace1; // belongs to face three (bottom left) 

    //update face vertices
    faceVertices[faceIndx1][0] = A;
    faceVertices[faceIndx1][1] = M;     // face one top left AMC
    faceVertices[faceIndx1][2] = C;

    faceVertices[faceIndx2][0] = M;
    faceVertices[faceIndx2][1] = B;    // face two top right MBC
    faceVertices[faceIndx2][2] = C;

    faceVertices[newFace1][0] = A;
    faceVertices[newFace1][1] = D;     // face three bottm left ADM
    faceVertices[newFace1][2] = M;

    faceVertices[newFace2][0] = M;
    faceVertices[newFace2][1] = D;     // face four bottom right MDB
    faceVertices[newFace2][2] = B;

    // set outgoing halfedge for each vertex
    vertices[A].halfedge = he;
    vertices[B].halfedge = h1;
    vertices[C].halfedge = h2;
    vertices[D].halfedge = h5;
    vertices[M].halfedge = MB;

    faces[faceIndx1].halfedge = he;
    faces[faceIndx2].halfedge = MB;
    faces[newFace1].halfedge = h3;
    faces[newFace2].halfedge = BM;

    rebuildEdgeMap();
    return true;


}

bool HalfEdgeMesh::collapseEdge(int he)
{
    if (halfedges[he].twin == -1) {
        return false;
    }

    int A = halfedges[halfedges[he].twin].vertex;
    int B = halfedges[he].vertex;
    int C = halfedges[halfedges[he].next].vertex;
    int D = halfedges[halfedges[halfedges[he].twin].next].vertex;

    auto neighborsA = getOneRing(A);
    auto neighborsB = getOneRing(B);

    int sharedCount = 0;
    for (int n : neighborsA)
        for (int m : neighborsB)
            if (n == m) sharedCount++;

    if (sharedCount != 2) return false;

    int h3 = halfedges[he].twin;
    int h1 = halfedges[he].next;
    int h2 = halfedges[h1].next;

    int h4 = halfedges[h3].next;
    int h5 = halfedges[h4].next;
    int faceIndx1 = halfedges[he].face;
    int faceIndx2 = halfedges[h3].face;

    vertices[A].x = (vertices[A].x + vertices[B].x) / 2;
    vertices[A].y = (vertices[A].y + vertices[B].y) / 2;
    vertices[A].z = (vertices[A].z + vertices[B].z) / 2;

    for (auto& halfedge : halfedges) {
        if (halfedge.vertex == B) halfedge.vertex = A;
    }

    // --- CRITICAL FIX: Properly stitch the outer neighboring edges ---
    int h1t = halfedges[h1].twin;
    int h2t = halfedges[h2].twin;
    if (h1t != -1 && h2t != -1) {
        halfedges[h1t].twin = h2t;
        halfedges[h2t].twin = h1t;
    }

    int h4t = halfedges[h4].twin;
    int h5t = halfedges[h5].twin;
    if (h4t != -1 && h5t != -1) {
        halfedges[h4t].twin = h5t;
        halfedges[h5t].twin = h4t;
    }
    // -----------------------------------------------------------------

    // Reset deleted halfedges
    halfedges[he] = HalfEdge();
    halfedges[h3] = HalfEdge();
    halfedges[h1] = HalfEdge();
    halfedges[h2] = HalfEdge();
    halfedges[h4] = HalfEdge();
    halfedges[h5] = HalfEdge();

    faces[faceIndx1].halfedge = -1;
    faces[faceIndx2].halfedge = -1;

    vertices[B].halfedge = -1; // Mark B as deleted

    // Fix vertex outgoing halfedge pointers
    vertices[A].halfedge = -1;
    for (int i = 0; i < halfedges.size(); i++) {
        if (halfedges[i].face == -1) continue;
        if (fromVertex(i) == A) {
            vertices[A].halfedge = i;
            break;
        }
    }

    // Update remaining face indices
    for (int i = 0; i < faceVertices.size(); i++) {
        if (faces[i].halfedge == -1) continue;
        for (int j = 0; j < 3; j++) {
            if (faceVertices[i][j] == B)
                faceVertices[i][j] = A;
        }
    }

    rebuildEdgeMap();
    return true;
}

double HalfEdgeMesh::edgeLength(int he)
{
    int A = fromVertex(he);
    int B = halfedges[he].vertex;

    Eigen::Vector3d vA(
        vertices[A].x,
        vertices[A].y,
        vertices[A].z);

    Eigen::Vector3d vB(
        vertices[B].x,
        vertices[B].y,
        vertices[B].z);

    return (vB - vA).norm();
}

double HalfEdgeMesh::computeAverageEdgeLength()
{
    double sum = 0.0;
    int count = 0;

    for (int he = 0; he < halfedges.size(); he++)
    {
        if (halfedges[he].face == -1)
            continue;

        int twin = halfedges[he].twin;

        if (twin != -1 && he > twin)
            continue;

        sum += edgeLength(he);
        count++;
    }

    return count ? sum / count : 0.0;
}

int HalfEdgeMesh::vertexValence(int v)
{
    return static_cast<int>(getOneRing(v).size());
}

bool HalfEdgeMesh::shouldFlip(int he)
{
    if (halfedges[he].twin == -1) return false;
    if (halfedges[he].face == -1) return false;
    int A = fromVertex(he);
    int B = halfedges[he].vertex;
    int C = halfedges[halfedges[he].next].vertex;
    int D = halfedges[halfedges[halfedges[he].twin].next].vertex;

    auto nbrsA = getOneRing(A);
    for (int n : nbrsA) if (n == D) return false;
    auto nbrsB = getOneRing(B);
    for (int n : nbrsB) if (n == C) return false;

    int before =
        abs(vertexValence(A) - 6) +
        abs(vertexValence(B) - 6) +
        abs(vertexValence(C) - 6) +
        abs(vertexValence(D) - 6);

    int after =
        abs((vertexValence(A) - 1) - 6) +
        abs((vertexValence(B) - 1) - 6) +
        abs((vertexValence(C) + 1) - 6) +
        abs((vertexValence(D) + 1) - 6);

    return after < before;
}

void HalfEdgeMesh::tangentialSmooth(double lambda)
{
    std::vector<Eigen::Vector3d> newPos(vertices.size());

    for (int v = 0; v < vertices.size(); v++)
    {
        auto nbrs = getOneRing(v);
        Eigen::Vector3d p(
            vertices[v].x,
            vertices[v].y,
            vertices[v].z);

        if (nbrs.empty()) {
            newPos[v] = p;
            continue;
        }

     

        Eigen::Vector3d avg = Eigen::Vector3d::Zero();

        for (int n : nbrs)
        {
            avg += Eigen::Vector3d(
                vertices[n].x,
                vertices[n].y,
                vertices[n].z);
        }

        avg /= nbrs.size();

        Eigen::Vector3d lap = avg - p;

        Eigen::Vector3d normal = getVertexNormal(v);

        Eigen::Vector3d tangent =
            lap - lap.dot(normal) * normal;

        newPos[v] = p + lambda * tangent;
    }

    for (int v = 0; v < vertices.size(); v++)
    {
        vertices[v].x = newPos[v].x();
        vertices[v].y = newPos[v].y();
        vertices[v].z = newPos[v].z();
    }
}

void HalfEdgeMesh::isotropicRemesh(int iterations)
{
    double targetLength = computeAverageEdgeLength();

    for (int iter = 0; iter < iterations; iter++) {


        // 1. split long edges
        double splitThreshold = 4.0 / 3.0 * targetLength;

        int splitSize = static_cast<int>(halfedges.size());
        for (int he = 0; he < splitSize; he++) {
            if (halfedges[he].face == -1)  continue;

            int twin = halfedges[he].twin;
            if (twin != -1 && he > twin)
                continue;

            if (edgeLength(he) > splitThreshold)
            {
                if (!splitEdge(he)) {
                    continue;
                }
            }

        }
      
        // 2. collapse short edges
        double collapseThreshold = 4.0 / 5.0 * targetLength;
        int collapseSize = static_cast<int>(halfedges.size());
        for (int he = 0; he < collapseSize; he++)
        {
            if (halfedges[he].face == -1)
                continue;

            int twin = halfedges[he].twin;
            if (twin != -1 && he > twin) continue;

            if (edgeLength(he) < collapseThreshold)
            {
                if (!collapseEdge(he)) {
                    continue;
                }
            }
        }
    





            // 3. flip edges for valence
            int flipSize = static_cast<int>(halfedges.size());
            for (int he = 0; he < flipSize; he++) {
                if (halfedges[he].face == -1)
                    continue;

                int twin = halfedges[he].twin;
                if (twin != -1 && he > twin)
                    continue;


                if (shouldFlip(he)) {
                    if (!flipEdge(he)) {
                        continue;
                    }
                }
            }
            // 4. tangential smooth
            computeCotangentWeights();// recomputes weights for each halfedge cuz there are new ones added
            tangentialSmooth(0.3);

        
    }
}

void HalfEdgeMesh::fillHole(std::vector<int> boundaryLoop)
{
    if (boundaryLoop.size() < 3)
        return;

    std::vector<int> boundaryVertices;
    for (int he : boundaryLoop)
        boundaryVertices.push_back(halfedges[he].vertex);

    std::reverse(boundaryVertices.begin(), boundaryVertices.end());

    // Determine an average normal for the hole based on adjacent faces
    Eigen::Vector3d holeNormal = Eigen::Vector3d::Zero();
    for (int he : boundaryLoop) {
        if (halfedges[he].twin != -1 && halfedges[halfedges[he].twin].face != -1) {
            holeNormal += getFaceNormal(halfedges[halfedges[he].twin].face);
        }
    }
    if (holeNormal.norm() < 1e-10) {
        holeNormal = Eigen::Vector3d(0, 0, 1); // fallback if boundary has no faces
    }
    holeNormal.normalize();

    // Lambda to check if a point p is inside triangle (a, b, c) using barycentric coordinates
    auto pointInTri = [](const Eigen::Vector3d& p, const Eigen::Vector3d& a, const Eigen::Vector3d& b, const Eigen::Vector3d& c) -> bool {
        Eigen::Vector3d v0 = b - a;
        Eigen::Vector3d v1 = c - a;
        Eigen::Vector3d v2 = p - a;

        double dot00 = v0.dot(v0);
        double dot01 = v0.dot(v1);
        double dot02 = v0.dot(v2);
        double dot11 = v1.dot(v1);
        double dot12 = v1.dot(v2);

        double denom = dot00 * dot11 - dot01 * dot01;
        if (std::abs(denom) < 1e-12) return false;

        double invDenom = 1.0 / denom;
        double u = (dot11 * dot02 - dot01 * dot12) * invDenom;
        double v = (dot00 * dot12 - dot01 * dot02) * invDenom;

        return (u >= -1e-6) && (v >= -1e-6) && (u + v <= 1 + 1e-6);
        };

    // Ear Clipping Loop
    while (boundaryVertices.size() > 3) {
        double bestScore = -1.0;
        int bestIdx = -1;

        for (int i = 0; i < (int)boundaryVertices.size(); i++) {
            int A_idx = boundaryVertices[(i - 1 + boundaryVertices.size()) % boundaryVertices.size()];
            int B_idx = boundaryVertices[i];
            int C_idx = boundaryVertices[(i + 1) % boundaryVertices.size()];

            Eigen::Vector3d vA(vertices[A_idx].x, vertices[A_idx].y, vertices[A_idx].z);
            Eigen::Vector3d vB(vertices[B_idx].x, vertices[B_idx].y, vertices[B_idx].z);
            Eigen::Vector3d vC(vertices[C_idx].x, vertices[C_idx].y, vertices[C_idx].z);

            Eigen::Vector3d e1 = vB - vA;
            Eigen::Vector3d e2 = vC - vB;

            // Convexity check: ignore reflex vertices
            Eigen::Vector3d triNormal = e1.cross(e2);
            if (triNormal.dot(holeNormal) < 0) continue;

            // Check if any other boundary vertex lies inside this triangle
            bool valid = true;
            for (int j = 0; j < (int)boundaryVertices.size(); j++) {
                int testV = boundaryVertices[j];
                if (testV == A_idx || testV == B_idx || testV == C_idx) continue;

                Eigen::Vector3d vP(vertices[testV].x, vertices[testV].y, vertices[testV].z);
                if (pointInTri(vP, vA, vB, vC)) {
                    valid = false;
                    break;
                }
            }

            if (!valid) continue;

            // Calculate the minimum angle of the triangle to use as our scoring metric
            double a_len = (vB - vA).norm();
            double b_len = (vC - vB).norm();
            double c_len = (vA - vC).norm();

            double cos1 = std::max(-1.0, std::min(1.0, (a_len * a_len + c_len * c_len - b_len * b_len) / (2.0 * a_len * c_len)));
            double cos2 = std::max(-1.0, std::min(1.0, (a_len * a_len + b_len * b_len - c_len * c_len) / (2.0 * a_len * b_len)));

            double angle1 = std::acos(cos1);
            double angle2 = std::acos(cos2);
            double angle3 = M_PI - angle1 - angle2;

            double min_angle = std::min({ angle1, angle2, angle3 });

            // Pick the ear that has the largest minimum angle
            if (min_angle > bestScore) {
                bestScore = min_angle;
                bestIdx = i;
            }
        }

        // Fallback: if no valid convex ear is found (e.g. complex non-planar loop)
        // Pick the triangle with the smallest area to force progress and avoid infinite loops
        if (bestIdx == -1) {
            double minArea = 1e30;
            for (int i = 0; i < (int)boundaryVertices.size(); i++) {
                int A_idx = boundaryVertices[(i - 1 + boundaryVertices.size()) % boundaryVertices.size()];
                int B_idx = boundaryVertices[i];
                int C_idx = boundaryVertices[(i + 1) % boundaryVertices.size()];

                Eigen::Vector3d vA(vertices[A_idx].x, vertices[A_idx].y, vertices[A_idx].z);
                Eigen::Vector3d vB(vertices[B_idx].x, vertices[B_idx].y, vertices[B_idx].z);
                Eigen::Vector3d vC(vertices[C_idx].x, vertices[C_idx].y, vertices[C_idx].z);

                double area = 0.5 * (vB - vA).cross(vC - vA).norm();
                if (area < minArea) {
                    minArea = area;
                    bestIdx = i;
                }
            }
        }

        int A_idx = boundaryVertices[(bestIdx - 1 + boundaryVertices.size()) % boundaryVertices.size()];
        int B_idx = boundaryVertices[bestIdx];
        int C_idx = boundaryVertices[(bestIdx + 1) % boundaryVertices.size()];

        // Push face with A, C, B to match boundary winding
        faceVertices.push_back({ A_idx,  B_idx,  C_idx });
        faces.push_back(HEFace());

        // Clip the ear (remove the vertex from the loop)
        boundaryVertices.erase(boundaryVertices.begin() + bestIdx);
    }

    // Add the final remaining triangle
    int A = boundaryVertices[0];
    int B = boundaryVertices[1];
    int C = boundaryVertices[2];
    faceVertices.push_back({ A, B, C });
    faces.push_back(HEFace());

}

void HalfEdgeMesh::fillAllHoles()
{
    detectBoundaryLoops();
    std::cout << "Found " << boundaryLoops.size() << " holes\n";
    for (int i = 0; i < boundaryLoops.size(); i++) {
        std::cout << "Loop " << i << " size: " << boundaryLoops[i].size() << "\n";
    }
    for (auto& loop : boundaryLoops)
        fillHole(loop);

    for (int i = 0; i < vertices.size(); i++) {
        int start = vertices[i].halfedge;
        int he = start;
        int count = 0;
        do {
            if (he < 0 || he >= halfedges.size()) {

                break;
            }
            if (halfedges[he].face < 0 || halfedges[he].face >= faces.size()) {
                break;
            }
            int tw = halfedges[he].twin;
            if (tw < 0 || tw >= halfedges.size()) {
                break;
            }
            he = halfedges[tw].next;
            count++;
            if (count > 100) {
                break;
            }
        } while (he != start);
    }
    buildHalfEdges();
    
}

void HalfEdgeMesh::validateMesh()
{
    std::cout << "Validating mesh...\n";
    int errors = 0;
    for (int i = 0; i < halfedges.size(); i++) {
        if (halfedges[i].face == -1) continue;

        // check vertex index valid
        if (halfedges[i].vertex < 0 || halfedges[i].vertex >= vertices.size()) {
            std::cout << "HE " << i << " has invalid vertex " << halfedges[i].vertex << "\n";
            errors++;
        }
        // check next index valid
        if (halfedges[i].next < 0 || halfedges[i].next >= halfedges.size()) {
            std::cout << "HE " << i << " has invalid next " << halfedges[i].next << "\n";
            errors++;
        }
        // check face index valid
        if (halfedges[i].face < 0 || halfedges[i].face >= faces.size()) {
            std::cout << "HE " << i << " has invalid face " << halfedges[i].face << "\n";
            errors++;
        }
    }
    std::cout << "Total errors: " << errors << "\n";

}

void HalfEdgeMesh::mergeDuplicateVertices()
{
    Eigen::Vector3d minCorner(vertices[0].x , vertices[0].y , vertices[0].z);
    Eigen::Vector3d maxCorner(vertices[0].x, vertices[0].y, vertices[0].z);
    for (auto& v : vertices) {
        Eigen::Vector3d pos(v.x, v.y, v.z);
        minCorner = minCorner.cwiseMin(pos);
        maxCorner = maxCorner.cwiseMax(pos);
    }
    double epsilon = 1e-4 * (maxCorner - minCorner).norm();
    KDTree kd;
    std::vector<Eigen::Vector3d> positions;
    for (auto& v : vertices) {
        positions.push_back(Eigen::Vector3d(v.x, v.y, v.z));
    }
    kd.buildTree(positions);
    for (int i = 0; i < positions.size(); i++) {
        if (vertices[i].deleted) continue;
        auto results = kd.RadiusSearch(positions[i], epsilon);
        for (int j = 0; j < results.size(); j++) {
            int pointIdx = results[j].pointIndex;
            if (pointIdx == i) continue;
            vertices[pointIdx].deleted = true;
            // update each halfedge that points to the deleted vertex to point to current vertex
            for (auto& he : halfedges) {
                if (he.vertex == pointIdx) {
                    he.vertex = i;
                }
            }
            // if a face contains a deleted vertex update it to the current vertex instead of deleted one
            for (auto& face : faceVertices) {
                for (int k = 0; k < 3; k++) {
                    if (face[k] == pointIdx) {
                        face[k] = i;
                    }
                }
            }

        }
    }
}

std::vector<int> HalfEdgeMesh::getNeighborFaces(int faceIdx)
{
    std::vector<int> result;
    auto face = faces[faceIdx];
    int faceEdge = face.halfedge;
    auto faceEdge1 = halfedges[faceEdge];
    int from1 = fromVertex(faceEdge);
    int to1 = faceEdge1.vertex;
    if (faceEdge1.twin != -1) {
        int face1 = halfedges[faceEdge1.twin].face;
        result.push_back(face1);
    }
    else {
        for (auto& [key, he] : edgemap_) {
            if (he != faceEdge && key.duplicate({ from1 , to1 })) {
                int face1 = halfedges[he].face;
                result.push_back(face1);
            }
        }
    }
   
    auto faceEdge2 = halfedges[faceEdge1.next];
    int from2 = fromVertex(faceEdge1.next);
    int to2 = faceEdge2.vertex;
    if (faceEdge2.twin != -1) {
        int face2 = halfedges[faceEdge2.twin].face;
        result.push_back(face2);
    }
    else {
        for (auto& [key, he] : edgemap_) {
            if (he != faceEdge1.next && key.duplicate({ from2 , to2 })) {
                int face2 = halfedges[he].face;
                result.push_back(face2);
            }
        }
    }
 
    auto faceEdge3 = halfedges[faceEdge2.next];
    int from3 = fromVertex(faceEdge2.next);
    int to3 = faceEdge3.vertex;

    if (faceEdge3.twin != -1) {
        int face3 = halfedges[faceEdge3.twin].face;
        result.push_back(face3);
    }
    else {
        for (auto& [key, he] : edgemap_) {
            if (he != faceEdge2.next && key.duplicate({ from3 , to3 })) {
                int face3 = halfedges[he].face;
                result.push_back(face3);
            }
        }
    }
   
    return result;


}

void HalfEdgeMesh::fixFaceOrientations()
{
    lastFlipCount = 0;
    lastGlobalFlip = false;

    // Step 1 - BFS to make orientation consistent
    std::vector<bool> visited(faces.size(), false);
    for (int i = 0; i < (int)faces.size(); i++) {
        if (visited[i]) continue;
        visited[i] = true;
        std::vector<int> stack;
        stack.push_back(i);
        while (!stack.empty()) {
            int f = stack.back();
            stack.pop_back();
            auto Fnormal = getFaceNormal(f);
            for (int neighbor : getNeighborFaces(f)) {
                auto Nnormal = getFaceNormal(neighbor);
                double dot = Fnormal.dot(Nnormal);
                if (dot < 0) {
                    std::swap(faceVertices[neighbor][1], faceVertices[neighbor][2]);
                    lastFlipCount++;
                }
                if (!visited[neighbor]) {
                    visited[neighbor] = true;
                    stack.push_back(neighbor);
                }
            }
        }
    }

    // Step 2 - compute signed volume
    double signedVolume = 0;
    for (int i = 0; i < (int)faces.size(); i++) {
        if (faces[i].halfedge == -1) continue;
        int A = faceVertices[i][0];
        int B = faceVertices[i][1];
        int C = faceVertices[i][2];
        Eigen::Vector3d vA(vertices[A].x, vertices[A].y, vertices[A].z);
        Eigen::Vector3d vB(vertices[B].x, vertices[B].y, vertices[B].z);
        Eigen::Vector3d vC(vertices[C].x, vertices[C].y, vertices[C].z);
        signedVolume += vA.dot(vB.cross(vC)) / 6.0;
    }

    // Step 3 - flip entire mesh if inside-out
    if (signedVolume < 0) {
        lastGlobalFlip = true;
        for (int i = 0; i < (int)faces.size(); i++) {
            if (faces[i].halfedge == -1) continue;
            std::swap(faceVertices[i][1], faceVertices[i][2]);
            lastFlipCount++;
        }
    }
}

void HalfEdgeMesh::exportOBJ(const std::string& filename)
{
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cout << "Failed to open file: " << filename << "\n";
        return;
    }

    // build index map and write vertices
    std::vector<int> indexMap(vertices.size(), -1);
    int newIdx = 1;
    for (int i = 0; i < (int)vertices.size(); i++) {
        if (!vertices[i].deleted) {
            file << "v " << vertices[i].x << " " << vertices[i].y << " " << vertices[i].z << "\n";
            indexMap[i] = newIdx++;
        }
    }

    // write faces
    for (int i = 0; i < (int)faces.size(); i++) {
        if (faces[i].halfedge == -1) continue;
        int a = indexMap[faceVertices[i][0]];
        int b = indexMap[faceVertices[i][1]];
        int c = indexMap[faceVertices[i][2]];
        if (a == -1 || b == -1 || c == -1) continue;
        file << "f " << a << " " << b << " " << c << "\n";
    }

    file.close();
    std::cout << "Exported to " << filename << "\n";

}

void HalfEdgeMesh::rebuildEdgeMap()
{
    edgemap_.clear();

    for (int he = 0; he < halfedges.size(); he++)
    {
        if (halfedges[he].face == -1)
            continue;

        edgemap_[{
            fromVertex(he),
                halfedges[he].vertex
        }] = he;
    }
}

