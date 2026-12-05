#pragma once

// Minimal header-only test harness so the project builds with no dependencies.
#include <cmath>
#include <cstdio>
#include <vector>

namespace minitest {

struct Case {
    const char* name;
    void (*fn)();
};

inline std::vector<Case>& registry() {
    static std::vector<Case> r;
    return r;
}

inline int& failures() {
    static int f = 0;
    return f;
}

struct Registrar {
    Registrar(const char* name, void (*fn)()) { registry().push_back(Case{name, fn}); }
};

}  // namespace minitest

#define TEST(name)                                                  \
    static void name();                                             \
    static minitest::Registrar registrar_##name(#name, &name);      \
    static void name()

#define CHECK(cond)                                                              \
    do {                                                                         \
        if (!(cond)) {                                                           \
            std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);        \
            ++minitest::failures();                                              \
        }                                                                        \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                           \
    do {                                                                                \
        const double a_ = (a), b_ = (b);                                                \
        if (!(std::fabs(a_ - b_) <= (tol))) {                                           \
            std::printf("  FAIL %s:%d: %s = %.12g, expected %.12g (tol %g)\n", __FILE__, \
                        __LINE__, #a, a_, b_, static_cast<double>(tol));                \
            ++minitest::failures();                                                     \
        }                                                                               \
    } while (0)
