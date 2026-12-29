// Unit tests for src/flrw.cpp, no DuckDB needed:
//   g++ -std=c++11 -Isrc/include test/cpp/test_flrw.cpp src/flrw.cpp -o /tmp/test_flrw && /tmp/test_flrw
#include "flrw.hpp"

#include <cmath>
#include <cstdio>
#include <initializer_list>

using namespace astro_flrw;

static int checks = 0, failures = 0;

static void Close(const char *name, double got, double want, double rel) {
    checks++;
    if (!(std::fabs(got - want) <= rel * std::fabs(want) + 1e-12)) {
        failures++;
        std::printf("FAIL %s: got %.15g, want %.15g\n", name, got, want);
    }
}

static void True(const char *name, bool ok) {
    checks++;
    if (!ok) {
        failures++;
        std::printf("FAIL %s\n", name);
    }
}

int main() {
    const Cosmology flat {70, 0.3, 0.0, 0};
    Close("D_C(1)", ComovingDistance(1, flat), 3303.8, 1e-3);
    Close("D_L(1)", LuminosityDistance(1, flat), 6607.7, 1e-3);
    Close("D_A(1)", AngularDiameterDistance(1, flat), 1651.9, 1e-3);
    // Einstein-de Sitter has a closed form: D_C = 2 D_H (1 - 1/sqrt(1+z)).
    const Cosmology eds {70, 1.0, 0.0, 0};
    for (double z : {0.01, 1.0, 3.0, 20.0, 1100.0}) {
        Close("EdS", ComovingDistance(z, eds), 2 * 299792.458 / 70 * (1 - 1 / std::sqrt(1 + z)), 1e-9);
    }
    Close("flat between", AngularDiameterDistanceBetween(0.5, 2, flat),
          (ComovingDistance(2, flat) - ComovingDistance(0.5, flat)) / 3, 1e-8);
    Close("flat sum rule", DistanceSumRule(0.5, 2, flat),
          (TransverseDistance(2, flat) - TransverseDistance(0.5, flat)) * 70 / 299792.458, 1e-9);
    for (double ok : {-1e-6, -1e-9, 1e-9, 1e-6}) {
        const Cosmology near {70, 0.3, ok, 0};
        Close("continuity", TransverseDistance(2, near), TransverseDistance(2, flat), 1e-5);
    }
    for (double ok : {-0.3, -0.05, 0.05, 0.3}) {
        const Cosmology c {70, 0.3, ok, 8e-5};
        const double d_h = 299792.458 / c.h0;
        const double d_l = TransverseDistance(0.5, c) / d_h, d_s = TransverseDistance(2, c) / d_h;
        const double d_ls = d_s * std::sqrt(1 + ok * d_l * d_l) - d_l * std::sqrt(1 + ok * d_s * d_s);
        Close("sum rule", DistanceSumRule(0.5, 2, c), d_ls, 1e-8);
        Close("between", AngularDiameterDistanceBetween(0.5, 2, c), d_h * d_ls / 3, 1e-8);
        Close("curvature", CurvatureFromDistances(d_l, d_s, d_ls), ok, 1e-8);
        Close("duality", LuminosityDistance(2, c), 9 * AngularDiameterDistance(2, c), 1e-12);
        Close("from zero", AngularDiameterDistanceBetween(0, 2, c), AngularDiameterDistance(2, c), 1e-12);
    }
    Close("flat curvature", CurvatureFromDistances(0.4, 1.0, 0.6), 0, 1e-12);
    double previous = -1;
    bool monotone = true;
    for (int i = 0; i <= 500; i++) {
        const double d = ComovingDistance(i * 0.02, flat);
        monotone = monotone && d > previous;
        previous = d;
    }
    True("monotone", monotone);
    True("z < 0", std::isnan(ComovingDistance(-0.1, flat)));
    True("h0 <= 0", std::isnan(ComovingDistance(1, Cosmology {0, 0.3, 0, 0})));
    True("omega_m < 0", std::isnan(ComovingDistance(1, Cosmology {70, -0.1, 0, 0})));
    True("source <= lens", std::isnan(TimeDelayDistance(1, 1, flat)));
    True("not finite", std::isnan(ComovingDistance(INFINITY, flat)));
    // Omega_L = 2, Omega_m = 0.3, Omega_k = -1.3: E^2 turns negative between z = 0 and 5.
    True("E^2 <= 0", std::isnan(ComovingDistance(5, Cosmology {70, 0.05, -2.05, 0})));
    True("bad distances", std::isnan(CurvatureFromDistances(0, 1, 1)));

    std::printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
