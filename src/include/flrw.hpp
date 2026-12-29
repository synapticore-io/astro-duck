#pragma once

// FLRW cosmology without any DuckDB dependency. C++11.
// Distances in Mpc, H0 in km/s/Mpc. Invalid input returns NaN.

namespace astro_flrw {

struct Cosmology {
    double h0;
    double omega_m;
    double omega_k;
    double omega_r;
};

double HubbleParameter(double z, const Cosmology &c);
double ComovingDistance(double z, const Cosmology &c);
double TransverseDistance(double z, const Cosmology &c);
double LuminosityDistance(double z, const Cosmology &c);
double AngularDiameterDistance(double z, const Cosmology &c);
// Requires z2 > z1.
double AngularDiameterDistanceBetween(double z1, double z2, const Cosmology &c);
// Dimensionless comoving lens-source distance d_ls (in units of c/H0). Requires z_source > z_lens.
double DistanceSumRule(double z_lens, double z_source, const Cosmology &c);
double TimeDelayDistance(double z_lens, double z_source, const Cosmology &c);
// Omega_k from three measured dimensionless comoving distances (d = D_M * H0 / c). Model independent.
double CurvatureFromDistances(double d_l, double d_s, double d_ls);

} // namespace astro_flrw
