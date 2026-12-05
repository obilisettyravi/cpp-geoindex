# cpp-geoindex

Header-only C++14 library for geospatial work: WGS84 coordinate conversions and a k-d tree for fast spatial queries. No dependencies.

## Features

- **Geodesy** (`geoindex/geodesy.hpp`): haversine distance, geodetic to ECEF and back, and geodetic/ECEF to local East-North-Up (ENU).
- **k-d tree** (`geoindex/kdtree.hpp`): static, balanced 2-D tree with `nearest`, `k_nearest` and `within_radius` queries.

```cpp
#include "geoindex/geodesy.hpp"
#include "geoindex/kdtree.hpp"
using namespace geoindex;

const Geodetic origin{48.1371, 11.5754, 520.0};
std::vector<Point2> pts;
for (const Geodetic& g : landmarks) {
    const Vec3 enu = geodetic_to_enu(g, origin);   // metres, local tangent plane
    pts.push_back({enu.x, enu.y});
}
KdTree tree(pts);
std::size_t i = tree.nearest({0.0, 0.0});          // index into `pts`
```

## Build and test

```
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

Options: `-DGEOINDEX_SANITIZE=ON` (ASan and UBSan on GCC/Clang), `-DGEOINDEX_BUILD_BENCH=OFF`, `-DGEOINDEX_BUILD_TESTS=OFF`. CI runs GCC and Clang, with and without sanitizers. Tests use a small built-in harness (`tests/minitest.hpp`), so there is nothing to download.

## Design decisions

- **Implicit k-d tree.** The node of an index range is its median, found with `std::nth_element`. This gives O(n) memory with no per-node allocation, O(n log n) average build time, and a balanced tree, at the cost of being static (no insert or delete).
- **Queries return indices**, not copies, so callers can attach their own payload to each point.
- **Euclidean metric only.** Latitude/longitude is not Euclidean, so project to ENU first rather than indexing raw degrees.
- **Fixed-point ECEF to geodetic** with a z-based altitude formula near the poles, instead of a closed-form solution, for simplicity.

## Benchmark

200,000 uniform random points, 2,000 nearest-neighbor queries, one run, GCC 5.1.0 `-O2` on a Windows dev machine. Run `bench_kdtree` on your own hardware for comparable numbers.

| Operation | Time |
| :--- | :--- |
| k-d tree build | 42 ms |
| k-d tree nearest | 0.50 us/query |
| Brute-force nearest | 180 us/query |

Uniform random data is the favorable case. Clustered data and higher dimensions reduce the speedup.

## Limitations

- 2-D only; static after construction.
- `haversine_m` assumes a sphere; error versus the ellipsoid can reach about 0.5%.
- No antimeridian or pole handling in the tree; use a local projection for the region of interest.
- Not thread-safe for concurrent construction. Concurrent const queries on a built tree are safe.
- Verified with GCC 5.1 only so far; the CI matrix covers newer GCC and Clang.
