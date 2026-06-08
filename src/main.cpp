#include <iostream>
#include "HalfEdgeMesh.h"
#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"
#include <Eigen/Sparse>
#include <random>

void visualizeMesh(const std::string& filename, const std::string& name) {
    HalfEdgeMesh mesh;
    if (!mesh.loadOBJ(filename)) return;
    mesh.buildHalfEdges();
    mesh.computeCotangentWeights();
    int n = mesh.vertices.size();
    std::cout << "Processing " << name << " with " << n << " vertices" << std::endl;
    Eigen::SparseMatrix<double> L = mesh.computeLaplacian();
    Eigen::MatrixXd X(n, 3);
    for (int i = 0; i < n; i++) {
        X(i, 0) = mesh.vertices[i].x;
        X(i, 1) = mesh.vertices[i].y;
        X(i, 2) = mesh.vertices[i].z;
    }
    Eigen::MatrixXd LX = L * X;
    std::vector<float> meanCurv(n), gaussCurv(n);
    for (int i = 0; i < n; i++) {
        meanCurv[i] = (float)mesh.computeMeanCurvature(i, LX);
        gaussCurv[i] = (float)mesh.computeGaussianCurvature(i);
    }
    std::vector<std::array<float, 3>> positions;
    for (auto& v : mesh.vertices)
        positions.push_back({ v.x, v.y, v.z });
    std::vector<std::array<int, 3>> faces;
    for (auto& fv : mesh.faceVertices)
        faces.push_back({ fv[0], fv[1], fv[2] });
    auto* psMesh = polyscope::registerSurfaceMesh(name, positions, faces);
    psMesh->addVertexScalarQuantity("mean curvature", meanCurv);
    psMesh->addVertexScalarQuantity("gaussian curvature", gaussCurv);
}

void addNoise(HalfEdgeMesh& mesh, float strength) {
    std::mt19937 rng(42);
    std::uniform_real_distribution<float> dist(-strength, strength);
    for (auto& v : mesh.vertices) {
        v.x += dist(rng);
        v.y += dist(rng);
        v.z += dist(rng);
    }
}

void visualizeSmoothing(const std::string& filename) {

    // shared faces array — all meshes have same topology
    std::vector<std::array<int, 3>> faces;

    // ── Original ──
    HalfEdgeMesh original;
    if (!original.loadOBJ(filename)) return;
    original.buildHalfEdges();
    for (auto& fv : original.faceVertices)
        faces.push_back({ fv[0], fv[1], fv[2] });

    std::vector<std::array<float, 3>> originalPositions;
    for (auto& v : original.vertices)
        originalPositions.push_back({ v.x, v.y, v.z });
    polyscope::registerSurfaceMesh("original", originalPositions, faces);

    // ── Noisy ──
    HalfEdgeMesh noisy;
    if (!noisy.loadOBJ(filename)) return;
    noisy.buildHalfEdges();
    addNoise(noisy, 0.05f);

    std::vector<std::array<float, 3>> noisyPositions;
    for (auto& v : noisy.vertices)
        noisyPositions.push_back({ v.x, v.y, v.z });
    polyscope::registerSurfaceMesh("noisy", noisyPositions, faces);

    // ── Laplacian smoothed ──
    HalfEdgeMesh smoothed;
    if (!smoothed.loadOBJ(filename)) return;
    smoothed.buildHalfEdges();
    addNoise(smoothed, 0.05f);
    smoothed.smoothLaplacian(50, 0.5);

    std::vector<std::array<float, 3>> smoothedPositions;
    for (auto& v : smoothed.vertices)
        smoothedPositions.push_back({ v.x, v.y, v.z });
    polyscope::registerSurfaceMesh("laplacian 20 iterations", smoothedPositions, faces);

    // ── Taubin smoothed ──
    HalfEdgeMesh taubin;
    if (!taubin.loadOBJ(filename)) return;
    taubin.buildHalfEdges();
    addNoise(taubin, 0.05f);
    taubin.smoothTaubin(50, 0.5, -0.53);

    std::vector<std::array<float, 3>> taubinPositions;
    for (auto& v : taubin.vertices)
        taubinPositions.push_back({ v.x, v.y, v.z });
    polyscope::registerSurfaceMesh("taubin 20 iterations", taubinPositions, faces);
}

int main() {
    polyscope::init();
    visualizeSmoothing("sphere_ico.obj");
    polyscope::show();
    return 0;
}