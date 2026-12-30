#!/usr/bin/env python3
"""Spatial curvature from six time-delay lenses and Pantheon+SH0ES supernovae.

Two analyses, reported separately:
  * model free: distance sum rule, supernova distances from a polynomial in ln(1+z)
  * LambdaCDM: joint fit of Omega_k, Omega_m and H0 (FLRW distances from the astro extension)

Distance convention: d = H0 D_M / c is the dimensionless transverse comoving distance.
Supernova luminosity distance D_L = (1 + zHEL) D_M(zHD), as in the Pantheon+ likelihood.
D_dt = (c / H0) d_l d_s / d_ls.

Usage: python curvature.py DATA_DIR EXTENSION OUTPUT_DIR
"""
import sys
from pathlib import Path

import duckdb
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular

C = 299792.458
H_REF = 70.0
# name, z_lens, z_source: MontePython_cosmo_sampling/likelihoods/timedelay_6lenses (H0LiCOW-public)
LENSES = [("B1608+656", 0.6304, 1.394), ("RXJ1131-1231", 0.295, 0.654), ("HE0435-1223", 0.4546, 1.693),
          ("SDSS1206+4332", 0.745, 1.789), ("WFI2033-4723", 0.6575, 1.662), ("PG1115+080", 0.311, 1.722)]
Z_LENS = np.array([lens[1] for lens in LENSES])
Z_SOURCE = np.array([lens[2] for lens in LENSES])
OK_PRIOR, OM_PRIOR, H0_PRIOR = (-0.6, 0.6), (0.05, 0.6), (50.0, 90.0)
H0_PLANCK = (67.4, 0.5)  # Planck 2018, arXiv:1807.06209
DDT_STEP = 5.0
DDT_GRID = np.arange(0.0, 30000.0, DDT_STEP)


# ---------------------------------------------------------------- data

class Supernovae:
    def __init__(self, data_dir):
        base = data_dir / "DataRelease" / "Pantheon+_Data" / "4_DISTANCES_AND_COVAR"
        table = np.genfromtxt(base / "Pantheon+SH0ES.dat", names=True, dtype=None, encoding="utf-8")
        cov = np.loadtxt(base / "Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(len(table), len(table))
        keep = (table["zHD"] > 0.01) | (table["IS_CALIBRATOR"] == 1)
        self.table, self.cov = table[keep], cov[np.ix_(keep, keep)]

    def sample(self, calibrated, convention="zHEL"):
        """Arrays of one supernova sample. Without calibrators the data fix only the shape of D(z)."""
        keep = np.ones(len(self.table), bool) if calibrated else self.table["IS_CALIBRATOR"] == 0
        t = self.table[keep]
        return {"z": t["zHD"], "zl": t[convention], "mu": t["MU_SH0ES"].copy(), "cal": t["IS_CALIBRATOR"] == 1,
                  "ceph": t["CEPH_DIST"], "lower": cholesky(self.cov[np.ix_(keep, keep)], lower=True),
                  "calibrated": calibrated}


def lens_samples(data_dir, rng):
    """Published D_dt posterior of each lens as (samples in Mpc, weights or None)."""
    root = data_dir / "H0LiCOW-public"
    chains = root / "h0licow_distance_chains"
    b = np.loadtxt(root / "MontePython_cosmo_sampling/data/timedelay_6lenses/B1608_Dd_Ddt_params.dat", skiprows=9)
    wfi = np.loadtxt(chains / "wfi2033_dt_bic.dat", skiprows=1, delimiter=",")
    found = {
        # B1608 has no samples, only the published shifted lognormal (Suyu et al. 2010).
        "B1608+656": (b[2] + np.exp(b[3] + b[4] * rng.standard_normal(1000000)), None),
        "RXJ1131-1231": (np.loadtxt(chains / "RXJ1131_AO+HST_Dd_Ddt.dat", skiprows=1, usecols=1), None),
        "HE0435-1223": (np.loadtxt(chains / "HE0435_Ddt_AO+HST.dat"), None),
        "SDSS1206+4332": (np.loadtxt(chains / "J1206_final.csv", skiprows=1, delimiter=",", usecols=0), None),
        "WFI2033-4723": (wfi[:, 0], wfi[:, 1]),
        "PG1115+080": (np.loadtxt(chains / "PG1115_AO+HST_Dd_Ddt.dat", skiprows=1, usecols=1), None),
    }
    return [found[name] for name, _, _ in LENSES]


def quantiles(samples, weights, q=(0.16, 0.5, 0.84)):
    order = np.argsort(samples)
    w = np.ones(len(samples)) if weights is None else weights[order]
    cdf = np.cumsum(w) - 0.5 * w
    return np.interp(q, cdf / w.sum(), samples[order])


# ---------------------------------------------------------------- lens likelihood

def density(samples, weights):
    """Gaussian kernel density of D_dt on DDT_GRID, Silverman bandwidth."""
    lo, med, hi = quantiles(samples, weights)
    n_eff = len(samples) if weights is None else weights.sum() ** 2 / (weights ** 2).sum()
    width = max(0.9 * 0.5 * (hi - lo) * n_eff ** -0.2, DDT_STEP) / DDT_STEP
    edges = np.append(DDT_GRID, DDT_GRID[-1] + DDT_STEP) - 0.5 * DDT_STEP
    hist = np.histogram(samples, edges, weights=weights, density=True)[0]
    nodes = np.arange(-int(4 * width) - 1, int(4 * width) + 2)
    kernel = np.exp(-0.5 * (nodes / width) ** 2)
    return np.convolve(hist, kernel / kernel.sum(), mode="same")


def lens_densities(posts, kind="samples", extra=0.0, rng=None):
    """Likelihood tables L(D_dt). kind: samples, split (split normal) or gauss (symmetric)."""
    tables = []
    for samples, weights in posts:
        if extra:
            samples = samples * (1 + extra * rng.standard_normal(len(samples)))
        if kind == "samples":
            tables.append(density(samples, weights))
            continue
        lo, med, hi = quantiles(samples, weights)
        if kind == "split":
            sigma = np.where(DDT_GRID < med, med - lo, hi - med)
        else:
            sigma = 0.5 * (hi - lo)
        table = np.exp(-0.5 * ((DDT_GRID - med) / sigma) ** 2)
        tables.append(table / (table.sum() * DDT_STEP))
    return tables


def lookup(table, ddt):
    return np.where(np.isfinite(ddt), np.interp(np.nan_to_num(ddt), DDT_GRID, table, left=0, right=0), 0.0)


# ---------------------------------------------------------------- model free supernova fit

def poly_distance(z, coeffs):
    """d(z) = x + a2 x^2 + a3 x^3 ..., x = ln(1+z). coeffs has shape (..., order-1)."""
    x = np.log1p(z)
    powers = np.stack([x ** (i + 2) for i in range(coeffs.shape[-1])], axis=-1)
    return x + coeffs @ powers.T


class PolyFit:
    """Gaussian posterior of (H0, offset, a2..) or, without calibrators, (offset, a2..)."""

    def __init__(self, sample, order):
        self.s, self.order = sample, order
        lower = sample["lower"]
        theta = np.zeros(order + (1 if sample["calibrated"] else 0))
        if sample["calibrated"]:
            theta[0] = H_REF
        for _ in range(8):  # Gauss-Newton
            jac = solve_triangular(lower, self.jacobian(theta), lower=True)
            res = solve_triangular(lower, sample["mu"] - self.model(theta), lower=True)
            theta = theta + np.linalg.lstsq(jac, res, rcond=None)[0]
        self.theta = theta
        self.cov = np.linalg.inv(jac.T @ jac)
        res = solve_triangular(lower, sample["mu"] - self.model(theta), lower=True)
        self.chi2, self.dof = res @ res, len(res) - len(theta)

    def split(self, theta):
        if self.s["calibrated"]:
            return theta[..., 0], theta[..., 1], theta[..., 2:]
        return np.full(theta.shape[:-1], H_REF), theta[..., 0], theta[..., 1:]

    def model(self, theta):
        h0, offset, coeffs = self.split(theta)
        d = poly_distance(self.s["z"], coeffs)
        mu = 5 * np.log10((1 + self.s["zl"]) * C / h0 * d) + 25
        return offset + np.where(self.s["cal"], self.s["ceph"], mu)

    def jacobian(self, theta):
        h0, _, coeffs = self.split(theta)
        x = np.log1p(self.s["z"])
        d = poly_distance(self.s["z"], coeffs)
        free = ~self.s["cal"]
        k = 5 / np.log(10)
        columns = [np.ones(len(x))] + [free * k * x ** (i + 2) / d for i in range(len(coeffs))]
        if self.s["calibrated"]:
            columns = [free * (-k / h0)] + columns
        return np.column_stack(columns)

    def draws(self, n, rng, h0_prior=None, exact=False):
        """Samples of (H0, coeffs) and their weights."""
        theta = rng.multivariate_normal(self.theta, self.cov, n)
        weight = np.ones(n)
        if exact:  # importance weights: exact chi2 against the Gaussian approximation
            diff = theta - self.theta
            gauss = np.einsum("ij,jk,ik->i", diff, np.linalg.inv(self.cov), diff)
            chi2 = np.concatenate([
                (solve_triangular(self.s["lower"], (self.s["mu"] - self.model_many(part)).T, lower=True) ** 2).sum(0)
                for part in np.array_split(theta, 20)])
            weight = np.exp(-0.5 * (chi2 - self.chi2 - gauss))
        h0, _, coeffs = self.split(theta)
        if not self.s["calibrated"]:
            if h0_prior is None:
                h0 = rng.uniform(*H0_PRIOR, n)
            else:
                h0 = rng.normal(*h0_prior, n)
        weight = weight * ((h0 >= H0_PRIOR[0]) & (h0 <= H0_PRIOR[1]))
        return h0, coeffs, weight

    def model_many(self, theta):
        h0, offset, coeffs = self.split(theta)
        x = np.log1p(self.s["z"])
        d = x + coeffs @ np.stack([x ** (i + 2) for i in range(coeffs.shape[1])])
        mu = 5 * np.log10((1 + self.s["zl"]) * C / h0[:, None] * np.abs(d)) + 25
        return offset[:, None] + np.where(self.s["cal"], self.s["ceph"], mu)


# ---------------------------------------------------------------- posteriors

def summarise(grid, posterior):
    """Median, lower error, upper error, mode and relative density at the prior edge."""
    posterior = posterior / posterior.sum()
    step = grid[1] - grid[0]
    cdf = np.append(0.0, np.cumsum(posterior))
    edges = np.append(grid - 0.5 * step, grid[-1] + 0.5 * step)
    lo, med, hi = np.interp([0.16, 0.5, 0.84], cdf, edges)
    return {"median": med, "lo": lo - med, "hi": hi - med, "mode": grid[posterior.argmax()],
            "edge": max(posterior[0], posterior[-1]) / posterior.max(), "cdf_at": lambda v: np.interp(v, edges, cdf)}


def sum_rule_posterior(h0, coeffs, weight, tables, use=range(6), common=0.0, grid=None):
    """Posterior of Omega_k (flat prior) marginalised over the supernova draws."""
    grid = np.linspace(*OK_PRIOR, 241) if grid is None else grid
    dl = poly_distance(Z_LENS, coeffs)
    ds = poly_distance(Z_SOURCE, coeffs)
    nodes, node_weights = np.polynomial.hermite_e.hermegauss(15) if common else (np.zeros(1), np.ones(1))
    posterior = np.zeros(len(grid))
    moment = np.zeros(len(grid))
    for k, ok in enumerate(grid):
        a, b = 1 + ok * dl ** 2, 1 + ok * ds ** 2
        dls = ds * np.sqrt(np.clip(a, 0, None)) - dl * np.sqrt(np.clip(b, 0, None))
        valid = (a > 0) & (b > 0) & (dls > 0) & (dl > 0)
        ddt = np.where(valid, C / h0[:, None] * dl * ds / np.where(valid, dls, 1), np.nan)
        total = np.zeros(len(h0))
        for node, node_weight in zip(nodes, node_weights):
            like = np.ones(len(h0))
            for i in use:
                like *= lookup(tables[i], ddt[:, i] * (1 + common * node))
            total += node_weight * like
        posterior[k] = (weight * total).sum()
        moment[k] = (weight * total * h0).sum()
    result = summarise(grid, posterior)
    result["h0"] = moment.sum() / posterior.sum()
    result["omega_m"] = None
    return result


# ---------------------------------------------------------------- LambdaCDM

class Flrw:
    """FLRW distances from the astro DuckDB extension on a (Omega_m, Omega_k) grid at H0 = 70."""

    def __init__(self, extension):
        self.con = duckdb.connect(config={"allow_unsigned_extensions": "true"})
        self.con.execute(f"LOAD '{Path(extension).resolve()}'")

    def transverse(self, z, om, ok):
        """D_M in Mpc, shape (len(om), len(z)). om and ok are paired arrays."""
        query = """SELECT coalesce(astro_flrw_transverse_distance(z.z, 70.0, c.om, c.ok), 'nan'::DOUBLE) AS d
                   FROM (SELECT unnest(?) AS om, unnest(?) AS ok, generate_subscripts(?, 1) AS i) c,
                        (SELECT unnest(?) AS z, generate_subscripts(?, 1) AS j) z
                   ORDER BY c.i, z.j"""
        om, ok, z = np.atleast_1d(om).tolist(), np.atleast_1d(ok).tolist(), np.atleast_1d(z).tolist()
        d = self.con.execute(query, [om, ok, om, z, z]).fetchnumpy()["d"]
        return np.asarray(d, float).reshape(len(om), len(z))


class Lcdm:
    """Grid posterior of (Omega_m, Omega_k, H0). The supernova offset is marginalised analytically."""

    def __init__(self, flrw, sample, om_step=0.005, ok_step=0.01):
        self.s = sample
        self.om = np.linspace(*OM_PRIOR, int(round(np.diff(OM_PRIOR)[0] / om_step)) + 1)
        self.ok = np.linspace(*OK_PRIOR, int(round(np.diff(OK_PRIOR)[0] / ok_step)) + 1)
        om, ok = (g.ravel() for g in np.meshgrid(self.om, self.ok, indexing="ij"))
        nodes = np.expm1(np.linspace(0, np.log1p(2.4), 241))
        dm = flrw.transverse(nodes[1:], om, ok)
        dm = np.column_stack([np.zeros(len(om)), dm])
        # Some cosmologies of the grid have no distance up to z = 2.4 (E^2 < 0). They get zero likelihood.
        self.valid = np.isfinite(dm).all(1)
        dm[~self.valid] = nodes + 1.0
        x = np.log1p(sample["z"])
        lower = sample["lower"]
        one = solve_triangular(lower, np.ones(len(x)), lower=True)
        self.one = one / np.linalg.norm(one)
        free = solve_triangular(lower, (~sample["cal"]).astype(float), lower=True)
        self.free = free - self.one * (self.one @ free)
        base = np.empty((len(x), len(om)))
        for start in range(0, len(om), 1000):
            part = slice(start, start + 1000)
            spline = CubicSpline(np.log1p(nodes), dm[part], axis=1)
            d = spline(x)
            mu = 5 * np.log10((1 + sample["zl"]) * d) + 25
            base[:, part] = np.where(sample["cal"], sample["ceph"], mu).T
        base = solve_triangular(lower, base, lower=True, overwrite_b=True)
        self.base = base - np.outer(self.one, self.one @ base)
        self.ddt = np.array([C / H_REF * self._ddt_unit(flrw, om, ok, i) for i in range(6)]).T

    def _ddt_unit(self, flrw, om, ok, i):
        d = flrw.transverse([Z_LENS[i], Z_SOURCE[i]], om, ok) * H_REF / C
        dl, ds = d[:, 0], d[:, 1]
        dls = ds * np.sqrt(1 + ok * dl ** 2) - dl * np.sqrt(1 + ok * ds ** 2)
        return np.where(dls > 0, dl * ds / np.where(dls > 0, dls, 1), np.nan)

    def posterior(self, mu, tables, h0_prior=None, use=range(6)):
        a = solve_triangular(self.s["lower"], mu, lower=True)
        a = a - self.one * (self.one @ a)
        aa = a @ a - 2 * (self.base.T @ a) + (self.base ** 2).sum(0)
        ab = a @ self.free - self.base.T @ self.free
        bb = self.free @ self.free
        h0 = np.linspace(*H0_PRIOR, 801)
        if h0_prior is not None:
            h0 = np.linspace(h0_prior[0] - 5 * h0_prior[1], h0_prior[0] + 5 * h0_prior[1], 161)
        s = -5 * np.log10(h0 / H_REF)
        prior = np.zeros(len(h0)) if h0_prior is None else -0.5 * ((h0 - h0_prior[0]) / h0_prior[1]) ** 2
        chi2_min = np.nanmin((aa - (ab ** 2 / bb if bb > 1e-12 else 0))[self.valid])
        post = np.zeros((len(aa), len(h0)))
        for start in range(0, len(aa), 500):
            part = slice(start, start + 500)
            chi2 = aa[part, None] - 2 * np.outer(ab[part], s) + bb * s ** 2
            like = np.exp(-0.5 * (np.nan_to_num(chi2, nan=np.inf) - chi2_min) + prior)
            for i in use:
                like *= lookup(tables[i], self.ddt[part, i, None] * H_REF / h0)
            post[part] = like * self.valid[part, None]
        cube = post.reshape(len(self.om), len(self.ok), len(h0))
        result = summarise(self.ok, cube.sum((0, 2)))
        om = summarise(self.om, cube.sum((1, 2)))
        marginal = cube.sum((0, 1))
        result["omega_m"] = om["median"]
        result["h0"] = (marginal * h0).sum() / marginal.sum()
        return result
