#!/usr/bin/env python3
"""All runs, mock validation and forecast. Writes DuckDB and Parquet tables.

Usage: python run.py DATA_DIR EXTENSION OUTPUT_DIR
"""
import sys
import time
from pathlib import Path

import duckdb
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import curvature as cv  # noqa: E402

N_DRAWS = 20000
TRUTHS = [-0.3, 0.0, 0.15, 0.3]
N_MOCKS = 400
ORDER = 5  # order 3 is biased for Omega_k = -0.3, see the validation
H0_TRUE, OM_TRUE = 73.0, 0.3
runs, details = [], []


def record(run_id, text, r, model):
    runs.append((run_id, text, float(r["median"]), float(r["lo"]), float(r["hi"]), float(r["mode"])))
    om = None if r["omega_m"] is None else float(r["omega_m"])
    details.append((run_id, model, float(r["h0"]), om, float(r["edge"])))
    print(f"{run_id:22s} Ok={r['median']:+.3f} {r['lo']:+.3f} {r['hi']:+.3f} mode {r['mode']:+.3f} "
          f"H0={r['h0']:.2f} edge={r['edge']:.3f}", flush=True)


def real_runs(sn, flrw, posts):
    rng = np.random.default_rng(1)
    tables = cv.lens_densities(posts)
    cal, uncal = sn.sample(True), sn.sample(False)
    fit = cv.PolyFit(cal, ORDER)
    shape = cv.PolyFit(uncal, ORDER)
    sn_h0 = (float(fit.theta[0]), float(np.sqrt(fit.cov[0, 0])))

    h0, c, w = fit.draws(N_DRAWS, rng, exact=True)
    main_result = cv.sum_rule_posterior(h0, c, w, tables)
    record("main", "Summenregel, H0 aus Cepheiden-Kalibratoren, Priorbereich 50-90, "
           f"Posterior-Samples, Ordnung {ORDER}",
           main_result, "modellfrei")

    for run_id, prior, text in [
        ("h0_prior_sn", sn_h0, f"ohne Kalibratoren, H0-Prior {sn_h0[0]:.2f} +- {sn_h0[1]:.2f} aus SN-Fit"),
        ("h0_prior_planck", cv.H0_PLANCK, "ohne Kalibratoren, H0-Prior 67.4 +- 0.5"),
        ("h0_flat_lenses", None, "ohne Kalibratoren, H0 flach 50-90: nur die Linsen bestimmen H0")]:
        a = shape.draws(N_DRAWS, rng, h0_prior=prior, exact=True)
        record(run_id, text, cv.sum_rule_posterior(*a, tables), "modellfrei")

    for kind, text in [("split", "Split-Normal-Likelihood"), ("gauss", "symmetrische Gauss-Likelihood")]:
        record(f"like_{kind}", text, cv.sum_rule_posterior(h0, c, w, cv.lens_densities(posts, kind)), "modellfrei")

    zhd = cv.PolyFit(sn.sample(True, convention="zHD"), ORDER).draws(N_DRAWS, np.random.default_rng(1))
    record("convention_zhd", "D_L = (1+zHD) D_M statt (1+zHEL) D_M", cv.sum_rule_posterior(*zhd, tables), "modellfrei")

    for order in (3, 4):
        a = cv.PolyFit(cal, order).draws(N_DRAWS, rng, exact=True)
        record(f"order{order}", f"SN-Fit Ordnung {order}", cv.sum_rule_posterior(*a, tables), "modellfrei")
    for i, (name, _, _) in enumerate(cv.LENSES):
        r = cv.sum_rule_posterior(h0, c, w, tables, use=[j for j in range(6) if j != i])
        record(f"loo_{name}", f"ohne {name}", r, "modellfrei")
    for f in (0.05, 0.10):
        t = cv.lens_densities(posts, extra=f, rng=np.random.default_rng(2))
        record(f"sys_{int(100 * f)}pct", f"je Linse {int(100 * f)} % Zusatzunsicherheit auf D_dt, unabhaengig",
               cv.sum_rule_posterior(h0, c, w, t), "modellfrei")
    record("sys_common_5pct", "5 % gemeinsame Skalenunsicherheit auf alle D_dt",
           cv.sum_rule_posterior(h0, c, w, tables, common=0.05), "modellfrei")

    lcdm_cal = cv.Lcdm(flrw, cal)
    record("lcdm_main", "LambdaCDM, Omega_m flach 0.05-0.6, H0 flach 50-90, mit Kalibratoren",
           lcdm_cal.posterior(cal["mu"], tables), "LambdaCDM")
    lcdm_shape = cv.Lcdm(flrw, uncal)
    for run_id, prior, text in [("lcdm_h0_prior_sn", sn_h0, "LambdaCDM, ohne Kalibratoren, H0-Prior aus SN-Fit"),
                                ("lcdm_h0_prior_planck", cv.H0_PLANCK, "LambdaCDM, ohne Kalibratoren, H0 67.4 +- 0.5"),
                                ("lcdm_h0_flat_lenses", None, "LambdaCDM, ohne Kalibratoren, H0 flach 50-90")]:
        record(run_id, text, lcdm_shape.posterior(uncal["mu"], tables, h0_prior=prior), "LambdaCDM")
    return fit, tables


def mock_lenses(posts, tables, truth_ddt, rng):
    """Observed D_dt with the error shape of the real lens, scaled to the true value."""
    out = []
    for (samples, weights), table, d_true in zip(posts, tables, truth_ddt):
        med = cv.quantiles(samples, weights)[1]
        p = None if weights is None else weights / weights.sum()
        draw = rng.choice(samples, p=p) if p is not None else samples[rng.integers(len(samples))]
        scale = d_true / med
        observed = d_true + scale * (med - draw)
        out.append(np.interp(med + (cv.DDT_GRID - observed) / scale, cv.DDT_GRID, table, left=0, right=0) / scale)
    return out


def validate(sn, flrw, posts, tables, orders, n_mocks):
    """Coverage and bias of the model free and the LambdaCDM pipeline on the same mocks."""
    rng = np.random.default_rng(3)
    cal = sn.sample(True)
    lcdm = cv.Lcdm(flrw, cal, om_step=0.01)
    rows = []
    for truth in TRUTHS:
        dm = flrw.transverse(cal["z"], [OM_TRUE], [truth])[0] * cv.H_REF / H0_TRUE
        mean = np.where(cal["cal"], cal["ceph"], 5 * np.log10((1 + cal["zl"]) * dm) + 25)
        ddt = [flrw.con.execute("SELECT astro_time_delay_distance(?, ?, ?, ?, ?)",
                                [zl, zs, H0_TRUE, OM_TRUE, truth]).fetchone()[0] for _, zl, zs in cv.LENSES]
        results = {(model, order): [] for model in ("modellfrei", "modellfrei_asimov") for order in orders}
        results["LambdaCDM", 0] = []
        results["modellfrei_prior_1.2", orders[-1]] = []
        for i in range(n_mocks):
            sample = dict(cal, mu=mean + cal["lower"] @ rng.standard_normal(len(mean)))
            mocks = mock_lenses(posts, tables, ddt, rng)
            for order in orders:
                a = cv.PolyFit(sample, order).draws(4000, rng)
                results["modellfrei", order].append(
                    cv.sum_rule_posterior(*a, mocks, grid=np.linspace(*cv.OK_PRIOR, 121)))
            # same draws, wider prior on Omega_k: isolates the effect of the prior boundary
            results["modellfrei_prior_1.2", orders[-1]].append(
                cv.sum_rule_posterior(*a, mocks, grid=np.linspace(-1.2, 1.2, 241)))
            results["LambdaCDM", 0].append(lcdm.posterior(sample["mu"], mocks))
        # noise free supernovae, best fit only and very precise lenses: the bias of the polynomial alone
        sharp = []
        for (samples, weights), d_true in zip(posts, ddt):
            lo, med, hi = cv.quantiles(samples, weights)
            sharp.append(np.exp(-0.5 * ((cv.DDT_GRID - d_true) / (0.05 * 0.5 * (hi - lo) * d_true / med)) ** 2))
        for order in orders:
            fit = cv.PolyFit(dict(cal, mu=mean), order)
            results["modellfrei_asimov", order].append(cv.sum_rule_posterior(
                fit.theta[:1], fit.theta[None, 2:], np.ones(1), sharp, grid=np.linspace(*cv.OK_PRIOR, 961)))
        for (model, order), found in results.items():
            medians = np.array([r["median"] for r in found])
            u = np.array([r["cdf_at"](truth) for r in found])
            row = (model, order, truth, len(found), float(medians.mean() - truth), float(medians.std()),
                   float(np.median(medians) - truth),
                   float(np.mean((u > 0.16) & (u < 0.84))), float(np.mean((u > 0.025) & (u < 0.975))))
            rows.append(row)
            print(f"{model:18s} order {order} truth {truth:+.2f} n={row[3]} bias {row[4]:+.3f} "
                  f"(median {row[6]:+.3f}) sd {row[5]:.3f} cov68 {row[7]:.2f} cov95 {row[8]:.2f}", flush=True)
    return rows


def forecast_models(sn, flrw):
    """For each model: true parameters (Omega_k = 0.1 last), supernova Fisher matrix and ln D_dt of the six pairs."""
    truth_ok = 0.1
    cal = sn.sample(True)
    z = np.r_[cv.Z_LENS, cv.Z_SOURCE]

    def ln_ddt(h0, dl, ds, ok):
        dls = ds * np.sqrt(1 + ok * dl ** 2) - dl * np.sqrt(1 + ok * ds ** 2)
        return np.log(cv.C / h0 * dl * ds / dls)

    models = {}
    for order in (5, 3):
        fit = cv.PolyFit(cal, order)
        fisher = np.zeros((len(fit.theta) + 1,) * 2)
        fisher[:-1, :-1] = np.linalg.inv(fit.cov)

        def poly(theta):
            d = cv.poly_distance(z, theta[2:-1])
            return ln_ddt(theta[0], d[:6], d[6:], theta[-1])

        models[f"modellfrei_ordnung{order}"] = (np.r_[fit.theta, truth_ok], fisher, poly)

    theta0 = np.array([OM_TRUE, H0_TRUE, 0.0, truth_ok])  # Omega_m, H0, offset, Omega_k

    def distances(theta, redshifts):
        return flrw.transverse(redshifts, [theta[0]], [theta[-1]])[0] * cv.H_REF / cv.C

    def supernovae(theta):
        d = distances(theta, cal["z"])
        mu = 5 * np.log10((1 + cal["zl"]) * cv.C / theta[1] * d) + 25
        return theta[2] + np.where(cal["cal"], cal["ceph"], mu)

    def lcdm(theta):
        d = distances(theta, z)
        return ln_ddt(theta[1], d[:6], d[6:], theta[-1])

    steps = np.diag([1e-4, 1e-2, 1e-4, 1e-4])
    jac = np.column_stack([(supernovae(theta0 + h) - supernovae(theta0 - h)) / (2 * h.max()) for h in steps])
    white = solve_triangular(cal["lower"], jac, lower=True)
    models["LambdaCDM"] = (theta0, white.T @ white, lcdm)
    return models


def forecast(sn, flrw):
    """Fisher forecast for a true Omega_k = 0.1, with check mocks. Lens redshifts repeat the six real ones."""
    rows, required = [], []
    models = forecast_models(sn, flrw)
    for model, (theta0, fisher, ln_ddt) in models.items():
        h = 1e-4
        jac = np.column_stack([(ln_ddt(theta0 + e) - ln_ddt(theta0 - e)) / (2 * h) for e in np.eye(len(theta0)) * h])

        def sigma(n, p, common, sn_factor):
            count = np.array([(n + 5 - i) // 6 for i in range(6)], float)
            total = count @ jac
            lenses = (jac.T * count) @ jac - common ** 2 / (p ** 2 + n * common ** 2) * np.outer(total, total)
            return float(np.sqrt(np.linalg.inv(sn_factor * fisher + lenses / p ** 2)[-1, -1]))

        for sn_factor in (1, 10):  # 10: hypothetical sample with a ten times smaller covariance
            for common in (0.0, 0.02, 0.05):
                for p in (0.10, 0.07, 0.05, 0.03, 0.02, 0.01):
                    for n in (6, 12, 24, 48, 100, 200, 400, 800):
                        s = sigma(n, p, common, sn_factor)
                        rows.append((model, sn_factor, n, p, common, s, 0.1 / s, None))
                    low, high = 1, 100000
                    if sigma(high, p, common, sn_factor) > 0.1 / 3:
                        required.append((model, sn_factor, p, common, None))
                        continue
                    while low < high:
                        mid = (low + high) // 2
                        low, high = (low, mid) if sigma(mid, p, common, sn_factor) <= 0.1 / 3 else (mid + 1, high)
                    required.append((model, sn_factor, p, common, low))
        if not model.startswith("modellfrei"):
            continue
        rng = np.random.default_rng(4)
        cov = np.linalg.inv(fisher[:-1, :-1])
        root = cholesky(fisher[:-1, :-1], lower=False)
        for n, p in [(24, 0.05), (100, 0.03), (400, 0.03)]:
            pair = np.arange(n) % 6
            found = []
            for _ in range(300):
                sn_obs = rng.multivariate_normal(theta0[:-1], cov)
                obs = ln_ddt(theta0)[pair] + p * rng.standard_normal(n)
                res = lambda t: np.r_[root @ (t[:-1] - sn_obs), (ln_ddt(t)[pair] - obs) / p]
                found.append(least_squares(res, theta0).x[-1])
            sd = float(np.std(found))
            rows.append((model, 1, n, p, 0.0, sd, 0.1 / sd, 300))
            print(f"forecast mock {model} n={n} p={p}: sd {sd:.3f}, Fisher {sigma(n, p, 0.0, 1):.3f}", flush=True)
    return rows, required


def write(out, name, columns, rows, con):
    con.execute(f"CREATE OR REPLACE TABLE {name} ({columns})")
    con.executemany(f"INSERT INTO {name} VALUES ({', '.join('?' * len(rows[0]))})", rows)
    con.execute(f"COPY {name} TO '{out / (name + '.parquet')}' (FORMAT parquet)")


def main():
    data, extension, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    out.mkdir(parents=True, exist_ok=True)
    start = time.time()
    sn = cv.Supernovae(data)
    flrw = cv.Flrw(extension)
    posts = cv.lens_samples(data, np.random.default_rng(1))
    _, tables = real_runs(sn, flrw, posts)
    print(f"real data done after {time.time() - start:.0f} s", flush=True)
    validation = validate(sn, flrw, posts, tables, (3, ORDER), N_MOCKS)
    print(f"validation done after {time.time() - start:.0f} s", flush=True)
    predicted, required = forecast(sn, flrw)

    inputs = []
    for (name, zl, zs), (samples, weights) in zip(cv.LENSES, posts):
        lo, med, hi = cv.quantiles(samples, weights)
        inputs.append((name, zl, zs, float(med), float(lo - med), float(hi - med)))

    (out / "results.duckdb").unlink(missing_ok=True)
    con = duckdb.connect(str(out / "results.duckdb"))
    write(out, "runs", "run_id VARCHAR, beschreibung VARCHAR, omega_k_median DOUBLE, err_lo DOUBLE, "
                       "err_hi DOUBLE, mode DOUBLE", runs, con)
    write(out, "run_details", "run_id VARCHAR, modell VARCHAR, h0_mean DOUBLE, omega_m_median DOUBLE, "
                              "density_at_prior_edge DOUBLE", details, con)
    write(out, "validation", "modell VARCHAR, ordnung INTEGER, omega_k_true DOUBLE, n INTEGER, bias DOUBLE, "
                             "sd DOUBLE, bias_of_median DOUBLE, coverage68 DOUBLE, coverage95 DOUBLE", validation, con)
    write(out, "forecast", "modell VARCHAR, sn_information_factor INTEGER, n_lenses INTEGER, ddt_precision DOUBLE, "
                           "common_error DOUBLE, sigma_omega_k DOUBLE, significance_of_0_1 DOUBLE, "
                           "mock_realisations INTEGER", predicted, con)
    write(out, "forecast_required", "modell VARCHAR, sn_information_factor INTEGER, ddt_precision DOUBLE, "
                                    "common_error DOUBLE, n_lenses_for_3_sigma INTEGER", required, con)
    write(out, "lens_inputs", "lens VARCHAR, z_lens DOUBLE, z_source DOUBLE, ddt_median_mpc DOUBLE, "
                              "err_lo DOUBLE, err_hi DOUBLE", inputs, con)
    con.close()
    print(f"total {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
