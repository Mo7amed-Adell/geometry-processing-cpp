#include "KDTree.h"
#include <iostream>
#include <iomanip>
#include <random>
#include <chrono>
#include <cmath>

using Clock = std::chrono::high_resolution_clock;

static double ms(std::chrono::nanoseconds ns)
{
    return ns.count() / 1e6;
}

// ── Generate n random 3D points in [-1,1]³ ──────────────────────
static std::vector<Eigen::Vector3d> randomPoints(int n, unsigned seed = 42)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);

    std::vector<Eigen::Vector3d> pts(n);
    for (auto& p : pts)
        p = Eigen::Vector3d(dist(rng), dist(rng), dist(rng));
    return pts;
}

// ── Brute-force kNN ─────────────────────────────────────────────
static std::vector<KDResult> bruteKNN(
    const std::vector<Eigen::Vector3d>& pts,
    const Eigen::Vector3d& query,
    int k)
{
    std::vector<KDResult> all;
    all.reserve(pts.size());
    for (int i = 0; i < (int)pts.size(); i++) {
        KDResult r;
        r.pointIndex = i;
        r.distance = (query - pts[i]).squaredNorm();
        all.push_back(r);
    }
    std::sort(all.begin(), all.end());
    if ((int)all.size() > k) all.resize(k);
    return all;
}

// ── Brute-force radius search ────────────────────────────────────
static std::vector<KDResult> bruteRadius(
    const std::vector<Eigen::Vector3d>& pts,
    const Eigen::Vector3d& query,
    double radius)
{
    double r2 = radius * radius;
    std::vector<KDResult> results;
    for (int i = 0; i < (int)pts.size(); i++) {
        double d2 = (query - pts[i]).squaredNorm();
        if (d2 <= r2) {
            KDResult r;
            r.pointIndex = i;
            r.distance = d2;
            results.push_back(r);
        }
    }
    std::sort(results.begin(), results.end());
    return results;
}

// ── Correctness check ────────────────────────────────────────────
static void verifyKNN(
    const std::vector<Eigen::Vector3d>& pts,
    const KDTree& tree,
    int numQueries,
    int k,
    unsigned seed = 99)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);

    int failures = 0;
    for (int q = 0; q < numQueries; q++) {
        Eigen::Vector3d query(dist(rng), dist(rng), dist(rng));

        auto kdResult = tree.KNN(query, k);
        auto bruteResult = bruteKNN(pts, query, k);

        if (kdResult.size() != bruteResult.size()) { failures++; continue; }
        for (int i = 0; i < (int)kdResult.size(); i++) {
            if (std::abs(kdResult[i].distance - bruteResult[i].distance) > 1e-10) {
                failures++; break;
            }
        }
    }

    if (failures == 0)
        std::cout << "  [OK] kNN (k=" << k << ") — all " << numQueries << " queries match brute force\n";
    else
        std::cout << "  [FAIL] kNN (k=" << k << ") — " << failures << "/" << numQueries << " mismatches\n";
}

static void verifyRadius(
    const std::vector<Eigen::Vector3d>& pts,
    const KDTree& tree,
    int numQueries,
    double radius,
    unsigned seed = 77)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);

    int failures = 0;
    for (int q = 0; q < numQueries; q++) {
        Eigen::Vector3d query(dist(rng), dist(rng), dist(rng));

        auto kdResult = tree.RadiusSearch(query, radius);
        auto bruteResult = bruteRadius(pts, query, radius);

        if (kdResult.size() != bruteResult.size()) { failures++; continue; }
        for (int i = 0; i < (int)kdResult.size(); i++) {
            if (std::abs(kdResult[i].distance - bruteResult[i].distance) > 1e-10) {
                failures++; break;
            }
        }
    }

    if (failures == 0)
        std::cout << "  [OK] Radius (r=" << radius << ") — all " << numQueries << " queries match brute force\n";
    else
        std::cout << "  [FAIL] Radius (r=" << radius << ") — " << failures << "/" << numQueries << " mismatches\n";
}

// ── Benchmark one size ───────────────────────────────────────────
struct BenchResult {
    int    n;
    double buildMs;
    double kdMs;
    double bruteMs;
};

static BenchResult benchmark(int n, int numQueries = 500, int k = 10)
{
    auto pts = randomPoints(n);

    KDTree tree;
    auto t0 = Clock::now();
    tree.buildTree(pts);
    auto t1 = Clock::now();

    auto queries = randomPoints(numQueries, 1234);

    auto t2 = Clock::now();
    for (const auto& q : queries)
        tree.KNN(q, k);
    auto t3 = Clock::now();

    auto t4 = Clock::now();
    for (const auto& q : queries)
        bruteKNN(pts, q, k);
    auto t5 = Clock::now();

    return { n, ms(t1 - t0), ms(t3 - t2), ms(t5 - t4) };
}

// ── Main ─────────────────────────────────────────────────────────
int main()
{
    std::cout << "══════════════════════════════════════════════\n";
    std::cout << "  KD-Tree Benchmark — Week 3\n";
    std::cout << "══════════════════════════════════════════════\n\n";

    // correctness
    std::cout << "── Correctness (n=50,000) ──\n";
    auto pts = randomPoints(50'000);
    KDTree tree;
    tree.buildTree(pts);
    verifyKNN(pts, tree, 200, 1, 55);
    verifyKNN(pts, tree, 200, 10, 99);
    verifyRadius(pts, tree, 200, 0.1, 77);
    verifyRadius(pts, tree, 200, 0.3, 88);
    std::cout << "\n";

    // benchmark
    std::cout << "── Benchmark: kNN (k=10), 500 queries ──\n";
    std::cout << std::left
        << std::setw(12) << "Points"
        << std::setw(14) << "Build (ms)"
        << std::setw(16) << "KD (ms)"
        << std::setw(16) << "Brute (ms)"
        << std::setw(10) << "Speedup"
        << "\n";
    std::cout << std::string(68, '-') << "\n";

    for (int n : { 10'000, 100'000, 1'000'000 }) {
        auto r = benchmark(n);
        double speedup = r.bruteMs / r.kdMs;
        std::cout << std::left
            << std::setw(12) << r.n
            << std::setw(14) << std::fixed << std::setprecision(2) << r.buildMs
            << std::setw(16) << r.kdMs
            << std::setw(16) << r.bruteMs
            << std::setw(10) << speedup << "x"
            << "\n";
    }

    std::cout << "\nDone.\n";
    return 0;
}