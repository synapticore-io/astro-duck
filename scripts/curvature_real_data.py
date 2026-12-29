#!/usr/bin/env python3
"""Distance sum rule test on real data: Pantheon+SH0ES supernovae and H0LiCOW time-delay lenses.

The supernovae give D_M(z) through a smooth fit without a cosmological model. Each lens gives
D_dt. The sum rule links both to Omega_k.

Data (not part of this repository):
  git clone https://github.com/PantheonPlusSH0ES/DataRelease
  git clone https://github.com/shsuyu/H0LiCOW-public
Usage:
  python scripts/curvature_real_data.py DataRelease H0LiCOW-public
"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

C = 299792.458
# name, z_lens, z_source (H0LiCOW)
LENSES = [("B1608+656", 0.6304, 1.394), ("RXJ1131-1231", 0.295, 0.654), ("HE0435-1223", 0.4546, 1.693),
          ("SDSS1206+4332", 0.745, 1.789), ("WFI2033-4723", 0.6575, 1.662), ("PG1115+080", 0.311, 1.722)]


def load_supernovae(root):
    base = root / "Pantheon+_Data" / "4_DISTANCES_AND_COVAR"
    table = np.genfromtxt(base / "Pantheon+SH0ES.dat", names=True, dtype=None, encoding="utf-8")
    cov = np.loadtxt(base / "Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(len(table), len(table))
    keep = (table["zHD"] > 0.01) | (table["IS_CALIBRATOR"] == 1)
    return table[keep], cov[np.ix_(keep, keep)]


def distance(z, params):
    """Transverse comoving distance in Mpc: polynomial in x = ln(1+z)."""
    h0, higher = params[0], params[2:]  # params[1] is the magnitude zero point
    x = np.log1p(z)
    return C / h0 * (x + sum(a * x ** (i + 2) for i, a in enumerate(higher)))


def fit_supernovae(table, cov, order):
    lower = cholesky(cov, lower=True)
    calibrator = table["IS_CALIBRATOR"] == 1
    z = table["zHD"]

    def residual(params):
        model = 5 * np.log10((1 + z) * distance(z, params)) + 25
        model = np.where(calibrator, table["CEPH_DIST"], model)
        # MU_SH0ES uses the best-fit absolute magnitude. Its uncertainty enters as a free zero point.
        return solve_triangular(lower, table["MU_SH0ES"] - params[1] - model, lower=True)

    fit = least_squares(residual, [70.0, 0.0] + [0.0] * (order - 1))
    return fit.x, np.linalg.inv(fit.jac.T @ fit.jac), 2 * fit.cost, len(z) - order - 1


def lens_posteriors(root, rng):
    """Samples and weights of D_dt in Mpc for each lens, in the order of LENSES."""
    chains = root / "h0licow_distance_chains"
    like = root / "MontePython_cosmo_sampling" / "data" / "timedelay_6lenses"
    b = np.loadtxt(like / "B1608_Dd_Ddt_params.dat", skiprows=9)
    lam, mu, sigma = b[2], b[3], b[4]  # columns 2-4 describe D_dt, 5-7 the lens distance
    wfi = np.loadtxt(chains / "wfi2033_dt_bic.dat", skiprows=1, delimiter=",")
    samples = {
        "B1608+656": (lam + np.exp(mu + sigma * rng.standard_normal(200000)), None),
        "RXJ1131-1231": (np.loadtxt(chains / "RXJ1131_AO+HST_Dd_Ddt.dat", skiprows=1, usecols=1), None),
        "HE0435-1223": (np.loadtxt(chains / "HE0435_Ddt_AO+HST.dat"), None),
        "SDSS1206+4332": (np.loadtxt(chains / "J1206_final.csv", skiprows=1, delimiter=",", usecols=0), None),
        "WFI2033-4723": (wfi[:, 0], wfi[:, 1]),
        "PG1115+080": (np.loadtxt(chains / "PG1115_AO+HST_Dd_Ddt.dat", skiprows=1, usecols=1), None),
    }
    return [samples[name] for name, _, _ in LENSES]


def density(samples, weights):
    """Smoothed histogram of D_dt, evaluated by interpolation."""
    edges = np.linspace(0, 20000, 4001)
    hist = np.histogram(samples, edges, weights=weights, density=True)[0]
    mean = np.average(samples, weights=weights)
    std = np.sqrt(np.average((samples - mean) ** 2, weights=weights))
    width = max(0.1 * std / 5.0, 1.0)  # bins of 5 Mpc
    grid = np.arange(-4 * int(width), 4 * int(width) + 1)
    kernel = np.exp(-0.5 * (grid / width) ** 2)
    hist = np.convolve(hist, kernel / kernel.sum(), mode="same")
    centres = 0.5 * (edges[1:] + edges[:-1])
    return lambda x: np.interp(x, centres, hist, left=0, right=0)


def weighted_quantiles(values, weights, q):
    values = np.ones(1) * values
    order = np.argsort(values)
    w = np.ones(len(values)) if weights is None else weights[order]
    cdf = np.cumsum(w) - 0.5 * w
    return np.interp(q, cdf / w.sum(), values[order])


def constrain(params, cov, densities, use, rng, draws=4000):
    """Posterior of Omega_k (flat prior) marginalised over the supernova fit."""
    theta = rng.multivariate_normal(params, cov, draws)
    grid = np.linspace(-1.5, 2.0, 701)
    like = np.ones((len(grid), draws))
    zl = np.array([l[1] for l in LENSES])
    zs = np.array([l[2] for l in LENSES])
    for i in use:
        h0 = theta[:, 0]
        ml = np.array([distance(zl[i], t) for t in theta])
        ms = np.array([distance(zs[i], t) for t in theta])
        dl, ds = ml * h0 / C, ms * h0 / C
        for k, ok in enumerate(grid):
            a, b = 1 + ok * dl ** 2, 1 + ok * ds ** 2
            dls = ds * np.sqrt(np.clip(a, 0, None)) - dl * np.sqrt(np.clip(b, 0, None))
            valid = (a > 0) & (b > 0) & (dls > 0)
            ddt = np.where(valid, C / h0 * dl * ds / np.where(valid, dls, 1), -1)
            like[k] *= densities[i](ddt)
    posterior = like.mean(axis=1)
    posterior /= posterior.sum()
    cdf = np.cumsum(posterior)
    lo, med, hi = np.interp([0.16, 0.5, 0.84], cdf, grid)
    edge = max(posterior[0], posterior[-1]) / posterior.max()
    return med, lo - med, hi - med, grid[posterior.argmax()], edge


def main():
    sn_root, lens_root = Path(sys.argv[1]), Path(sys.argv[2])
    rng = np.random.default_rng(1)
    table, cov = load_supernovae(sn_root)
    posts = lens_posteriors(lens_root, rng)
    densities = [density(*p) for p in posts]
    fits = {order: fit_supernovae(table, cov, order) for order in (3, 4)}
    for order, (p, c, chi2, dof) in fits.items():
        print(f"SN fit order {order}: H0={p[0]:.2f}+-{np.sqrt(c[0,0]):.2f} chi2/dof={chi2:.0f}/{dof}")
    p, c, _, _ = fits[3]
    print("\nlens            z_l    z_s   D_dt  -     +     d_l    d_s    d_ls(data)  d_ls(flat)")
    for (name, zl, zs), post in zip(LENSES, posts):
        lo, med, hi = weighted_quantiles(post[0], post[1], [0.16, 0.5, 0.84])
        dl, ds = distance(zl, p) * p[0] / C, distance(zs, p) * p[0] / C
        print(f"{name:14s} {zl:.4f} {zs:.3f} {med:6.0f} {lo-med:5.0f} {hi-med:+5.0f}  "
              f"{dl:.4f} {ds:.4f}  {C/p[0]*dl*ds/med:.4f}      {ds-dl:.4f}")
    print("\nOmega_k (median, -, +), mode, posterior at grid edge relative to peak")
    for order, (p, c, _, _) in fits.items():
        r = constrain(p, c, densities, range(6), rng)
        print(f"order {order}, all 6 lenses: {r[0]:+.2f} {r[1]:+.2f} {r[2]:+.2f}  mode {r[3]:+.2f}  edge {r[4]:.3f}")
    p, c, _, _ = fits[3]
    for skip, (name, _, _) in enumerate(LENSES):
        r = constrain(p, c, densities, [i for i in range(6) if i != skip], rng)
        print(f"without {name:14s}: {r[0]:+.2f} {r[1]:+.2f} {r[2]:+.2f}")


if __name__ == "__main__":
    main()
