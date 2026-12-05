#pragma once

#include <cmath>

namespace geoindex {

constexpr double kPi = 3.14159265358979323846;
constexpr double kWgs84A = 6378137.0;                  // semi-major axis [m]
constexpr double kWgs84F = 1.0 / 298.257223563;        // flattening
constexpr double kWgs84E2 = kWgs84F * (2.0 - kWgs84F); // first eccentricity squared
constexpr double kMeanEarthRadius = 6371008.8;         // IUGG mean radius [m]

inline double deg2rad(double deg) { return deg * kPi / 180.0; }
inline double rad2deg(double rad) { return rad * 180.0 / kPi; }

struct Geodetic {
    double lat_deg;
    double lon_deg;
    double alt_m;
};

struct Vec3 {
    double x;
    double y;
    double z;
};

// Great-circle distance on a sphere; error vs. the ellipsoid is up to ~0.5%.
inline double haversine_m(const Geodetic& a, const Geodetic& b) {
    const double lat1 = deg2rad(a.lat_deg);
    const double lat2 = deg2rad(b.lat_deg);
    const double dlat = lat2 - lat1;
    const double dlon = deg2rad(b.lon_deg - a.lon_deg);
    const double s_lat = std::sin(dlat / 2.0);
    const double s_lon = std::sin(dlon / 2.0);
    const double h = s_lat * s_lat + std::cos(lat1) * std::cos(lat2) * s_lon * s_lon;
    return 2.0 * kMeanEarthRadius * std::asin(std::sqrt(std::fmin(1.0, h)));
}

inline Vec3 geodetic_to_ecef(const Geodetic& g) {
    const double lat = deg2rad(g.lat_deg);
    const double lon = deg2rad(g.lon_deg);
    const double s = std::sin(lat);
    const double n = kWgs84A / std::sqrt(1.0 - kWgs84E2 * s * s);
    return {(n + g.alt_m) * std::cos(lat) * std::cos(lon),
            (n + g.alt_m) * std::cos(lat) * std::sin(lon),
            (n * (1.0 - kWgs84E2) + g.alt_m) * s};
}

// Fixed-point iteration; converges to sub-millimetre accuracy in a few steps.
inline Geodetic ecef_to_geodetic(const Vec3& p) {
    const double lon = std::atan2(p.y, p.x);
    const double rho = std::hypot(p.x, p.y);
    double lat = std::atan2(p.z, rho * (1.0 - kWgs84E2));
    double alt = 0.0;
    for (int i = 0; i < 10; ++i) {
        const double s = std::sin(lat);
        const double n = kWgs84A / std::sqrt(1.0 - kWgs84E2 * s * s);
        // Near the poles cos(lat) -> 0, so use the z-based altitude formula instead.
        alt = (std::fabs(lat) < deg2rad(80.0)) ? rho / std::cos(lat) - n
                                               : p.z / s - n * (1.0 - kWgs84E2);
        lat = std::atan2(p.z, rho * (1.0 - kWgs84E2 * n / (n + alt)));
    }
    return {rad2deg(lat), rad2deg(lon), alt};
}

// Local East-North-Up coordinates of `ecef` relative to the tangent plane at `ref`.
inline Vec3 ecef_to_enu(const Vec3& ecef, const Geodetic& ref) {
    const Vec3 r = geodetic_to_ecef(ref);
    const double dx = ecef.x - r.x;
    const double dy = ecef.y - r.y;
    const double dz = ecef.z - r.z;
    const double lat = deg2rad(ref.lat_deg);
    const double lon = deg2rad(ref.lon_deg);
    const double sl = std::sin(lat), cl = std::cos(lat);
    const double so = std::sin(lon), co = std::cos(lon);
    return {-so * dx + co * dy,
            -sl * co * dx - sl * so * dy + cl * dz,
            cl * co * dx + cl * so * dy + sl * dz};
}

inline Vec3 geodetic_to_enu(const Geodetic& g, const Geodetic& ref) {
    return ecef_to_enu(geodetic_to_ecef(g), ref);
}

}  // namespace geoindex
