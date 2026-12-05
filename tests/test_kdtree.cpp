#include <algorithm>
#include <random>
#include <vector>

#include "geoindex/kdtree.hpp"
#include "minitest.hpp"

using namespace geoindex;

namespace {

std::vector<Point2> random_points(std::size_t n, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> dist(-1000.0, 1000.0);
    std::vector<Point2> pts(n);
    for (auto& p : pts) p = {dist(gen), dist(gen)};
    return pts;
}

std::vector<std::size_t> brute_sorted_by_distance(const std::vector<Point2>& pts, const Point2& q) {
    std::vector<std::size_t> order(pts.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return dist2(pts[a], q) < dist2(pts[b], q);
    });
    return order;
}

}  // namespace

TEST(kdtree_empty_tree) {
    KdTree tree({});
    CHECK(tree.size() == 0);
    CHECK(tree.nearest({0, 0}) == kNpos);
    CHECK(tree.k_nearest({0, 0}, 3).empty());
    CHECK(tree.within_radius({0, 0}, 10.0).empty());
}

TEST(kdtree_single_point) {
    KdTree tree({{1.0, 2.0}});
    CHECK(tree.nearest({100, 100}) == 0);
    CHECK(tree.k_nearest({0, 0}, 5).size() == 1);
}

TEST(kdtree_nearest_matches_brute_force) {
    const auto pts = random_points(2000, 1);
    const auto queries = random_points(300, 2);
    KdTree tree(pts);
    for (const auto& q : queries) {
        const std::size_t got = tree.nearest(q);
        const std::size_t want = brute_sorted_by_distance(pts, q)[0];
        CHECK(got != kNpos);
        CHECK_NEAR(dist2(pts[got], q), dist2(pts[want], q), 0.0);
    }
}

TEST(kdtree_k_nearest_matches_brute_force) {
    const auto pts = random_points(1500, 3);
    const auto queries = random_points(100, 4);
    KdTree tree(pts);
    for (const auto& q : queries) {
        const auto got = tree.k_nearest(q, 7);
        const auto want = brute_sorted_by_distance(pts, q);
        CHECK(got.size() == 7);
        for (std::size_t i = 0; i < got.size() && i < 7; ++i) {
            CHECK_NEAR(dist2(pts[got[i]], q), dist2(pts[want[i]], q), 0.0);
        }
    }
}

TEST(kdtree_k_larger_than_size_returns_all_sorted) {
    const auto pts = random_points(10, 5);
    KdTree tree(pts);
    const auto got = tree.k_nearest({0, 0}, 50);
    CHECK(got.size() == 10);
    for (std::size_t i = 1; i < got.size(); ++i) {
        CHECK(dist2(pts[got[i - 1]], {0, 0}) <= dist2(pts[got[i]], {0, 0}));
    }
    CHECK(tree.k_nearest({0, 0}, 0).empty());
}

TEST(kdtree_radius_matches_brute_force) {
    const auto pts = random_points(2000, 6);
    const auto queries = random_points(100, 7);
    KdTree tree(pts);
    for (const auto& q : queries) {
        std::vector<std::size_t> want;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            if (dist2(pts[i], q) <= 150.0 * 150.0) want.push_back(i);
        }
        CHECK(tree.within_radius(q, 150.0) == want);
    }
    CHECK(tree.within_radius({0, 0}, -1.0).empty());
}

TEST(kdtree_handles_duplicate_points) {
    std::vector<Point2> pts(50, Point2{5.0, 5.0});
    pts.push_back({100.0, 100.0});
    KdTree tree(pts);
    CHECK(tree.within_radius({5.0, 5.0}, 0.0).size() == 50);
    CHECK_NEAR(dist2(pts[tree.nearest({6, 6})], {6, 6}), 2.0, 0.0);
}
