#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

#include "geoindex/kdtree.hpp"

using namespace geoindex;
using Clock = std::chrono::steady_clock;

static double ms_since(Clock::time_point t0) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
}

int main() {
    const std::size_t n = 200000;
    const std::size_t nq = 2000;
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-10000.0, 10000.0);
    std::vector<Point2> pts(n), queries(nq);
    for (auto& p : pts) p = {dist(gen), dist(gen)};
    for (auto& q : queries) q = {dist(gen), dist(gen)};

    auto t0 = Clock::now();
    KdTree tree(pts);
    const double build_ms = ms_since(t0);

    // Accumulate results so the compiler cannot drop the loops.
    std::size_t sink = 0;

    t0 = Clock::now();
    for (const auto& q : queries) sink += tree.nearest(q);
    const double kd_ms = ms_since(t0);

    t0 = Clock::now();
    for (const auto& q : queries) {
        std::size_t best = 0;
        double best_d2 = dist2(pts[0], q);
        for (std::size_t i = 1; i < pts.size(); ++i) {
            const double d2 = dist2(pts[i], q);
            if (d2 < best_d2) {
                best_d2 = d2;
                best = i;
            }
        }
        sink += best;
    }
    const double brute_ms = ms_since(t0);

    std::printf("points=%zu queries=%zu\n", n, nq);
    std::printf("kd-tree build:        %9.2f ms\n", build_ms);
    std::printf("kd-tree nearest x%zu: %9.2f ms (%.2f us/query)\n", nq, kd_ms, kd_ms * 1000.0 / nq);
    std::printf("brute force x%zu:     %9.2f ms (%.2f us/query)\n", nq, brute_ms, brute_ms * 1000.0 / nq);
    std::printf("speedup: %.1fx (checksum %zu)\n", brute_ms / kd_ms, sink);
    return 0;
}
