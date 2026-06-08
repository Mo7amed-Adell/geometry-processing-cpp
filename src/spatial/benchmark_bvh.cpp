#include "BVH.h"
#include "../HalfEdgeMesh.h"
#include <iostream>
#include <iomanip>
#include <random>
#include <chrono>
#include <limits>

using Clock = std::chrono::high_resolution_clock;

static double ms(std::chrono::nanoseconds ns)
{
    return ns.count() / 1e6;
}

// ── Random points inside the mesh bounding box ──────────────────
static std::vector<Eigen::Vector3d> randomPointsInBox(
    const Eigen::Vector3d& boxMin,
    const Eigen::Vector3d& boxMax,
    int n,
    unsigned seed = 42)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dx(boxMin.x(), boxMax.x());
    std::uniform_real_distribution<double> dy(boxMin.y(), boxMax.y());
    std::uniform_real_distribution<double> dz(boxMin.z(), boxMax.z());

    std::vector<Eigen::Vector3d> pts(n);
    for (auto& p : pts)
        p = Eigen::Vector3d(dx(rng), dy(rng), dz(rng));
    return pts;
}

// ── Brute-force closest point (reference) ───────────────────────
static ClosestPointResult bruteForceClosest(
    const Eigen::Vector3d& query,
    const std::vector<std::array<int, 3>>& tris,
    const std::vector<Eigen::Vector3d>& verts)
{
    ClosestPointResult best;
    best.distance = std::numeric_limits<double>::infinity();
    best.closestTriangle = -1;
    best.point = Eigen::Vector3d::Zero();

    for (int i = 0; i < (int)tris.size(); i++) {
        const Eigen::Vector3d& A = verts[tris[i][0]];
        const Eigen::Vector3d& B = verts[tris[i][1]];
        const Eigen::Vector3d& C = verts[tris[i][2]];

        // reuse the same closest-point-on-triangle logic
        // inline minimal version here
        auto closestOnSegment = [](const Eigen::Vector3d& Q,
            const Eigen::Vector3d& X,
            const Eigen::Vector3d& Y) {
                Eigen::Vector3d XY = Y - X;
                double t = XY.dot(Q - X) / XY.squaredNorm();
                t = std::max(0.0, std::min(1.0, t));
                return X + t * XY;
            };

        Eigen::Vector3d AB = B - A, AC = C - A;
        Eigen::Vector3d N = AB.cross(AC);
        double nLen2 = N.squaredNorm();

        Eigen::Vector3d p;
        if (nLen2 < 1e-12) {
            Eigen::Vector3d p1 = closestOnSegment(query, A, B);
            Eigen::Vector3d p2 = closestOnSegment(query, B, C);
            Eigen::Vector3d p3 = closestOnSegment(query, C, A);
            double d1 = (query - p1).squaredNorm();
            double d2 = (query - p2).squaredNorm();
            double d3 = (query - p3).squaredNorm();
            if (d1 < d2 && d1 < d3) p = p1;
            else if (d2 < d3)        p = p2;
            else                     p = p3;
        }
        else {
            Eigen::Vector3d n = N.normalized();
            double dist = (query - A).dot(n);
            Eigen::Vector3d proj = query - dist * n;

            Eigen::Vector3d v0 = B - A, v1 = C - A, v2 = proj - A;
            double d00 = v0.dot(v0), d01 = v0.dot(v1), d11 = v1.dot(v1);
            double d20 = v2.dot(v0), d21 = v2.dot(v1);
            double denom = d00 * d11 - d01 * d01;
            double u = (d11 * d20 - d01 * d21) / denom;
            double v = (d00 * d21 - d01 * d20) / denom;

            if (u >= 0.0 && v >= 0.0 && (u + v) <= 1.0) {
                p = proj;
            }
            else {
                Eigen::Vector3d Pab = closestOnSegment(query, A, B);
                Eigen::Vector3d Pbc = closestOnSegment(query, B, C);
                Eigen::Vector3d Pca = closestOnSegment(query, C, A);
                double dab = (query - Pab).squaredNorm();
                double dbc = (query - Pbc).squaredNorm();
                double dca = (query - Pca).squaredNorm();
                if (dab < dbc && dab < dca) p = Pab;
                else if (dbc < dca)          p = Pbc;
                else                         p = Pca;
            }
        }

        double d = (query - p).squaredNorm();
        if (d < best.distance) {
            best.distance = d;
            best.closestTriangle = i;
            best.point = p;
        }
    }
    return best;
}

int main(int argc, char** argv)
{
    // ── Load mesh ────────────────────────────────────────────────
    std::string meshPath = (argc > 1) ? argv[1] : "bunny.obj";

    HalfEdgeMesh mesh;
    if (!mesh.loadOBJ(meshPath)) {
        std::cerr << "Could not load mesh: " << meshPath << "\n";
        return 1;
    }
    mesh.buildHalfEdges();
    mesh.printStats();

    // convert vertices to Eigen for brute force
    std::vector<Eigen::Vector3d> verts;
    verts.reserve(mesh.vertices.size());
    for (const auto& v : mesh.vertices)
        verts.push_back(Eigen::Vector3d(v.x, v.y, v.z));

    // ── Build BVH ────────────────────────────────────────────────
    BVH bvh;
    auto t0 = Clock::now();
    bvh.build(mesh.faceVertices, mesh.vertices);
    auto t1 = Clock::now();
    std::cout << "\nBVH build time: " << std::fixed << std::setprecision(2)
        << ms(t1 - t0) << " ms\n\n";

    // ── Compute mesh bounding box for query generation ───────────
    Eigen::Vector3d boxMin(1e9, 1e9, 1e9);
    Eigen::Vector3d boxMax(-1e9, -1e9, -1e9);
    for (const auto& v : verts) {
        boxMin = boxMin.cwiseMin(v);
        boxMax = boxMax.cwiseMax(v);
    }
    // expand box slightly so queries fall outside mesh surface too
    Eigen::Vector3d expand = (boxMax - boxMin) * 0.2;
    boxMin -= expand;
    boxMax += expand;

    // ── Correctness check ────────────────────────────────────────
    std::cout << "── Correctness check (100 queries) ──\n";
    auto checkQueries = randomPointsInBox(boxMin, boxMax, 100, 99);
    int failures = 0;
    for (const auto& q : checkQueries) {
        auto bvhResult = bvh.closestPoint(q);
        auto bruteResult = bruteForceClosest(q, mesh.faceVertices, verts);
        double delta = std::abs(bvhResult.distance - bruteResult.distance);
        if (delta > 1e-6) failures++;
    }
    if (failures == 0)
        std::cout << "  [OK] All 100 queries match brute force\n\n";
    else
        std::cout << "  [FAIL] " << failures << "/100 mismatches\n\n";

    // ── Benchmark ────────────────────────────────────────────────
    std::cout << "── Benchmark: closest point, 500 queries ──\n";
    std::cout << std::left
        << std::setw(20) << "Method"
        << std::setw(16) << "Time (ms)"
        << std::setw(10) << "Speedup"
        << "\n";
    std::cout << std::string(46, '-') << "\n";

    auto queries = randomPointsInBox(boxMin, boxMax, 500, 1234);

    // BVH
    auto t2 = Clock::now();
    for (const auto& q : queries)
        bvh.closestPoint(q);
    auto t3 = Clock::now();
    double bvhMs = ms(t3 - t2);

    // Brute force
    auto t4 = Clock::now();
    for (const auto& q : queries)
        bruteForceClosest(q, mesh.faceVertices, verts);
    auto t5 = Clock::now();
    double bruteMs = ms(t5 - t4);

    std::cout << std::left
        << std::setw(20) << "BVH"
        << std::setw(16) << std::fixed << std::setprecision(2) << bvhMs
        << "\n";
    std::cout << std::left
        << std::setw(20) << "Brute force"
        << std::setw(16) << bruteMs
        << std::setw(10) << (bruteMs / bvhMs) << "x"
        << "\n";

    std::cout << "\nDone.\n";
    return 0;
    system("pause");
}