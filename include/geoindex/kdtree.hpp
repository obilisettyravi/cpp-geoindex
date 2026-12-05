#pragma once

#include <algorithm>
#include <cstddef>
#include <queue>
#include <utility>
#include <vector>

namespace geoindex {

struct Point2 {
    double x;
    double y;
};

constexpr std::size_t kNpos = static_cast<std::size_t>(-1);

inline double dist2(const Point2& a, const Point2& b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    return dx * dx + dy * dy;
}

// Static, balanced 2-D k-d tree. The tree is implicit: the node of the index
// range [lo, hi) is its median element, so no per-node allocation is needed.
// Queries return indices into the vector passed to the constructor.
// Distances are Euclidean; project geodetic points to a local plane first
// (see geodetic_to_enu) rather than indexing raw latitude/longitude.
class KdTree {
public:
    explicit KdTree(std::vector<Point2> points) : pts_(std::move(points)), idx_(pts_.size()) {
        for (std::size_t i = 0; i < idx_.size(); ++i) idx_[i] = i;
        build(0, idx_.size(), 0);
    }

    std::size_t size() const { return pts_.size(); }

    // Index of the closest point, or kNpos if the tree is empty.
    std::size_t nearest(const Point2& q) const {
        std::size_t best = kNpos;
        double best_d2 = 0.0;
        search_nearest(0, idx_.size(), 0, q, best, best_d2);
        return best;
    }

    // Up to k closest points, ordered by increasing distance.
    std::vector<std::size_t> k_nearest(const Point2& q, std::size_t k) const {
        std::vector<std::size_t> out;
        if (k == 0) return out;
        Heap heap;
        search_k(0, idx_.size(), 0, q, k, heap);
        out.resize(heap.size());
        for (std::size_t i = out.size(); i-- > 0;) {
            out[i] = heap.top().second;
            heap.pop();
        }
        return out;
    }

    // All points with distance <= radius, ordered by index.
    std::vector<std::size_t> within_radius(const Point2& q, double radius) const {
        std::vector<std::size_t> out;
        if (radius >= 0.0) search_radius(0, idx_.size(), 0, q, radius * radius, out);
        std::sort(out.begin(), out.end());
        return out;
    }

private:
    using Heap = std::priority_queue<std::pair<double, std::size_t>>;

    static double coord(const Point2& p, int axis) { return axis == 0 ? p.x : p.y; }

    void build(std::size_t lo, std::size_t hi, int depth) {
        if (hi - lo <= 1) return;
        const std::size_t mid = lo + (hi - lo) / 2;
        const int axis = depth & 1;
        std::nth_element(idx_.begin() + lo, idx_.begin() + mid, idx_.begin() + hi,
                         [&](std::size_t a, std::size_t b) {
                             return coord(pts_[a], axis) < coord(pts_[b], axis);
                         });
        build(lo, mid, depth + 1);
        build(mid + 1, hi, depth + 1);
    }

    void search_nearest(std::size_t lo, std::size_t hi, int depth, const Point2& q,
                        std::size_t& best, double& best_d2) const {
        if (lo >= hi) return;
        const std::size_t mid = lo + (hi - lo) / 2;
        const Point2& p = pts_[idx_[mid]];
        const double d2 = dist2(p, q);
        if (best == kNpos || d2 < best_d2) {
            best = idx_[mid];
            best_d2 = d2;
        }
        const int axis = depth & 1;
        const double diff = coord(q, axis) - coord(p, axis);
        const bool left_first = diff < 0.0;
        if (left_first) search_nearest(lo, mid, depth + 1, q, best, best_d2);
        else search_nearest(mid + 1, hi, depth + 1, q, best, best_d2);
        if (diff * diff < best_d2) {
            if (left_first) search_nearest(mid + 1, hi, depth + 1, q, best, best_d2);
            else search_nearest(lo, mid, depth + 1, q, best, best_d2);
        }
    }

    void search_k(std::size_t lo, std::size_t hi, int depth, const Point2& q, std::size_t k,
                  Heap& heap) const {
        if (lo >= hi) return;
        const std::size_t mid = lo + (hi - lo) / 2;
        const Point2& p = pts_[idx_[mid]];
        const double d2 = dist2(p, q);
        if (heap.size() < k) {
            heap.emplace(d2, idx_[mid]);
        } else if (d2 < heap.top().first) {
            heap.pop();
            heap.emplace(d2, idx_[mid]);
        }
        const int axis = depth & 1;
        const double diff = coord(q, axis) - coord(p, axis);
        const bool left_first = diff < 0.0;
        if (left_first) search_k(lo, mid, depth + 1, q, k, heap);
        else search_k(mid + 1, hi, depth + 1, q, k, heap);
        if (heap.size() < k || diff * diff < heap.top().first) {
            if (left_first) search_k(mid + 1, hi, depth + 1, q, k, heap);
            else search_k(lo, mid, depth + 1, q, k, heap);
        }
    }

    void search_radius(std::size_t lo, std::size_t hi, int depth, const Point2& q, double r2,
                       std::vector<std::size_t>& out) const {
        if (lo >= hi) return;
        const std::size_t mid = lo + (hi - lo) / 2;
        const Point2& p = pts_[idx_[mid]];
        if (dist2(p, q) <= r2) out.push_back(idx_[mid]);
        const int axis = depth & 1;
        const double diff = coord(q, axis) - coord(p, axis);
        if (diff <= 0.0 || diff * diff <= r2) search_radius(lo, mid, depth + 1, q, r2, out);
        if (diff >= 0.0 || diff * diff <= r2) search_radius(mid + 1, hi, depth + 1, q, r2, out);
    }

    std::vector<Point2> pts_;
    std::vector<std::size_t> idx_;
};

}  // namespace geoindex
