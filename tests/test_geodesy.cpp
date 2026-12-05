#include "geoindex/geodesy.hpp"
#include "minitest.hpp"

using namespace geoindex;

TEST(haversine_one_degree_of_latitude) {
    const double expected = kMeanEarthRadius * kPi / 180.0;  // ~111.195 km
    CHECK_NEAR(haversine_m({0, 0, 0}, {1, 0, 0}), expected, 1e-6);
}

TEST(haversine_is_symmetric_and_zero_for_same_point) {
    const Geodetic a{51.5074, -0.1278, 0};
    const Geodetic b{48.8566, 2.3522, 0};
    CHECK_NEAR(haversine_m(a, b), haversine_m(b, a), 1e-9);
    CHECK_NEAR(haversine_m(a, a), 0.0, 1e-9);
    // London-Paris is roughly 343 km.
    CHECK_NEAR(haversine_m(a, b), 343500.0, 2000.0);
}

TEST(haversine_antipodal_points_stay_finite) {
    CHECK_NEAR(haversine_m({0, 0, 0}, {0, 180, 0}), kPi * kMeanEarthRadius, 1e-3);
}

TEST(ecef_known_points) {
    const double b = kWgs84A * (1.0 - kWgs84F);
    const Vec3 e0 = geodetic_to_ecef({0, 0, 0});
    CHECK_NEAR(e0.x, kWgs84A, 1e-6);
    CHECK_NEAR(e0.y, 0.0, 1e-6);
    CHECK_NEAR(e0.z, 0.0, 1e-6);
    const Vec3 e90 = geodetic_to_ecef({0, 90, 0});
    CHECK_NEAR(e90.x, 0.0, 1e-6);
    CHECK_NEAR(e90.y, kWgs84A, 1e-6);
    const Vec3 pole = geodetic_to_ecef({90, 0, 0});
    CHECK_NEAR(pole.z, b, 1e-6);
}

TEST(ecef_roundtrip) {
    const Geodetic samples[] = {{0, 0, 0},       {45, 10, 100},  {-33.9, 151.2, 20},
                                {89.9, 30, 500}, {-89.9, -120, 0}, {12.5, 179.9, 8000}};
    for (const auto& g : samples) {
        const Geodetic r = ecef_to_geodetic(geodetic_to_ecef(g));
        CHECK_NEAR(r.lat_deg, g.lat_deg, 1e-9);
        CHECK_NEAR(r.lon_deg, g.lon_deg, 1e-9);
        CHECK_NEAR(r.alt_m, g.alt_m, 1e-4);
    }
}

TEST(enu_directions) {
    const Geodetic ref{45.0, 10.0, 0.0};
    const Vec3 up = geodetic_to_enu({45.0, 10.0, 100.0}, ref);
    CHECK_NEAR(up.x, 0.0, 1e-6);
    CHECK_NEAR(up.y, 0.0, 1e-6);
    CHECK_NEAR(up.z, 100.0, 1e-6);

    const Vec3 north = geodetic_to_enu({45.001, 10.0, 0.0}, ref);
    CHECK_NEAR(north.x, 0.0, 1e-4);
    CHECK(north.y > 110.0 && north.y < 112.0);

    const Vec3 east = geodetic_to_enu({45.0, 10.001, 0.0}, ref);
    CHECK(east.x > 77.0 && east.x < 80.0);  // ~111.3 m * cos(45 deg)
    CHECK_NEAR(east.y, 0.0, 0.01);
}
