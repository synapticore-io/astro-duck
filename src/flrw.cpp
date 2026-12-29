#include "flrw.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace astro_flrw {
namespace {

constexpr double C_KM_S = 299792.458;
constexpr double NEARLY_FLAT = 1e-8;
constexpr double REL_TOL = 1e-10;
constexpr int MAX_DEPTH = 30;

const double INVALID = std::numeric_limits<double>::quiet_NaN();

double OmegaLambda(const Cosmology &c) {
    return 1.0 - c.omega_m - c.omega_k - c.omega_r;
}

// E(z)^2 written in x = 1 + z.
double E2(double x, const Cosmology &c) {
    return ((c.omega_r * x + c.omega_m) * x + c.omega_k) * x * x + OmegaLambda(c);
}

// Valid parameters and E^2 > 0 everywhere on [0, z].
bool Valid(double z, const Cosmology &c) {
    if (!std::isfinite(z) || !std::isfinite(c.h0) || !std::isfinite(c.omega_m) || !std::isfinite(c.omega_k) ||
        !std::isfinite(c.omega_r) || z < 0 || c.h0 <= 0 || c.omega_m < 0 || c.omega_r < 0) {
        return false;
    }
    const double x_max = 1.0 + z;
    if (!(E2(1.0, c) > 0) || !(E2(x_max, c) > 0)) {
        return false;
    }
    // Interior extrema: d(E^2)/dx = x * (4 Or x^2 + 3 Om x + 2 Ok) = 0. There is at most one root with x > 0.
    double root = 0;
    if (c.omega_r > 0) {
        const double disc = 9 * c.omega_m * c.omega_m - 32 * c.omega_r * c.omega_k;
        if (disc >= 0) {
            root = (-3 * c.omega_m + std::sqrt(disc)) / (8 * c.omega_r);
        }
    } else if (c.omega_m > 0) {
        root = -2 * c.omega_k / (3 * c.omega_m);
    }
    return !(root > 1.0 && root < x_max) || E2(root, c) > 0;
}

// Gauss-Kronrod G7K15 on [a, b] for 1/E.
void Kronrod(double a, double b, const Cosmology &c, double &kronrod, double &gauss) {
    static const double nodes[8] = {0.991455371120812639, 0.949107912342758525, 0.864864423359769073,
                                    0.741531185599394440, 0.586087235467691130, 0.405845151377397167,
                                    0.207784955007898468, 0.0};
    static const double wk[8] = {0.022935322010529225, 0.063092092629978553, 0.104790010322250184,
                                 0.140653259715525919, 0.169004726639267903, 0.190350578064785410,
                                 0.204432940075298892, 0.209482141084727828};
    static const double wg[4] = {0.129484966168869693, 0.279705391489276668, 0.381830050505118945,
                                 0.417959183673469388};
    const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
    const double f_mid = 1.0 / std::sqrt(E2(1.0 + mid, c));
    kronrod = wk[7] * f_mid;
    gauss = wg[3] * f_mid;
    for (int i = 0; i < 7; i++) {
        const double pair = 1.0 / std::sqrt(E2(1.0 + mid - half * nodes[i], c)) +
                            1.0 / std::sqrt(E2(1.0 + mid + half * nodes[i], c));
        kronrod += wk[i] * pair;
        if (i % 2 == 1) {
            gauss += wg[i / 2] * pair;
        }
    }
    kronrod *= half;
    gauss *= half;
}

double Integrate(double a, double b, const Cosmology &c, int depth) {
    double kronrod, gauss;
    Kronrod(a, b, c, kronrod, gauss);
    if (depth >= MAX_DEPTH || std::fabs(kronrod - gauss) <= REL_TOL * std::fabs(kronrod)) {
        return kronrod;
    }
    const double mid = 0.5 * (a + b);
    return Integrate(a, mid, c, depth + 1) + Integrate(mid, b, c, depth + 1);
}

// chi(z) = D_C / D_H. Integrates in u = ln(1+z), which keeps large redshifts cheap.
double Chi(double z1, double z2, const Cosmology &c) {
    if (z2 <= z1) {
        return 0.0;
    }
    // Split at z = 1, 3, 7, ... so one rule never spans a large dynamic range.
    double sum = 0.0, a = z1;
    while (a < z2) {
        const double b = std::min(z2, 2 * a + 1);
        sum += Integrate(a, b, c, 0);
        a = b;
    }
    return sum;
}

// Curved sine: sinh for open, identity for flat, sin for closed geometry.
double CurvedSine(double chi, double omega_k) {
    if (std::fabs(omega_k) < NEARLY_FLAT) {
        return chi * (1.0 + omega_k * chi * chi / 6.0);
    }
    const double k = std::sqrt(std::fabs(omega_k));
    return (omega_k > 0 ? std::sinh(k * chi) : std::sin(k * chi)) / k;
}

// d = D_M / D_H. Past the antipode of a closed universe the distance has no meaning.
double Dimensionless(double chi, double omega_k) {
    const double d = CurvedSine(chi, omega_k);
    return chi > 0 && !(d > 0) ? INVALID : d;
}

double HubbleDistance(const Cosmology &c) {
    return C_KM_S / c.h0;
}

} // namespace

double HubbleParameter(double z, const Cosmology &c) {
    return Valid(z, c) ? c.h0 * std::sqrt(E2(1.0 + z, c)) : INVALID;
}

double ComovingDistance(double z, const Cosmology &c) {
    return Valid(z, c) ? HubbleDistance(c) * Chi(0, z, c) : INVALID;
}

double TransverseDistance(double z, const Cosmology &c) {
    return Valid(z, c) ? HubbleDistance(c) * Dimensionless(Chi(0, z, c), c.omega_k) : INVALID;
}

double LuminosityDistance(double z, const Cosmology &c) {
    return (1.0 + z) * TransverseDistance(z, c);
}

double AngularDiameterDistance(double z, const Cosmology &c) {
    return TransverseDistance(z, c) / (1.0 + z);
}

double DistanceSumRule(double z_lens, double z_source, const Cosmology &c) {
    if (!Valid(z_lens, c) || !Valid(z_source, c) || !(z_source > z_lens)) {
        return INVALID;
    }
    // Difference of the radial coordinates. Unlike sqrt(1 + Ok d^2) it keeps the sign in a closed universe.
    return Dimensionless(Chi(z_lens, z_source, c), c.omega_k);
}

double AngularDiameterDistanceBetween(double z1, double z2, const Cosmology &c) {
    return HubbleDistance(c) * DistanceSumRule(z1, z2, c) / (1.0 + z2);
}

double TimeDelayDistance(double z_lens, double z_source, const Cosmology &c) {
    const double d_ls = AngularDiameterDistanceBetween(z_lens, z_source, c);
    if (!(d_ls > 0)) {
        return INVALID;
    }
    return (1.0 + z_lens) * AngularDiameterDistance(z_lens, c) * AngularDiameterDistance(z_source, c) / d_ls;
}

double CurvatureFromDistances(double d_l, double d_s, double d_ls) {
    if (!std::isfinite(d_l) || !std::isfinite(d_s) || !std::isfinite(d_ls) || !(d_l > 0) || !(d_s > 0) ||
        !(d_ls > 0)) {
        return INVALID;
    }
    // Factorised (Heron) form: it does not cancel near the flat case d_s = d_l + d_ls.
    const double product = (d_l + d_s + d_ls) * (d_s + d_ls - d_l) * (d_l + d_ls - d_s) * (d_l + d_s - d_ls);
    return -product / (4 * d_l * d_l * d_s * d_s * d_ls * d_ls);
}

} // namespace astro_flrw
