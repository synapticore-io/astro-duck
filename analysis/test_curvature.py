#!/usr/bin/env python3
"""Checks with known answers. Usage: python test_curvature.py DATA_DIR EXTENSION"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import curvature as cv  # noqa: E402


def main():
    data, extension = Path(sys.argv[1]), sys.argv[2]
    rng = np.random.default_rng(0)
    flrw = cv.Flrw(extension)

    # FLRW from the extension reproduces the reference value and the sum rule.
    assert abs(flrw.transverse([1.0], [0.3], [0.0])[0, 0] - 3303.83) < 0.01
    om, ok = 0.3, 0.2
    d = flrw.transverse([0.5, 1.5], [om], [ok])[0] * cv.H_REF / cv.C
    dls = d[1] * np.sqrt(1 + ok * d[0] ** 2) - d[0] * np.sqrt(1 + ok * d[1] ** 2)
    direct = flrw.con.execute("SELECT astro_distance_sum_rule(0.5, 1.5, 70.0, ?, ?)", [om, ok]).fetchone()[0]
    assert abs(dls - direct) < 1e-10

    # Kernel density: normalised, median preserved, split normal has the given quantiles.
    samples = 5000 * np.exp(0.05 * rng.standard_normal(200000))
    for kind in ("samples", "split", "gauss"):
        table = cv.lens_densities([(samples, None)], kind)[0]
        cdf = np.cumsum(table) * cv.DDT_STEP
        assert abs(cdf[-1] - 1) < 1e-3, (kind, cdf[-1])
        assert abs(np.interp(0.5, cdf, cv.DDT_GRID) / 5000 - 1) < 0.01, kind

    # Polynomial distance and its vectorised form agree.
    coeffs = np.array([[-0.1, 0.02], [0.3, -0.05]])
    z = np.array([0.1, 1.0])
    for row, both in zip(coeffs, cv.poly_distance(z, coeffs)):
        assert np.allclose(cv.poly_distance(z, row), both)

    # Supernova fit recovers noise-free data.
    sn = cv.Supernovae(data)
    sample = sn.sample(calibrated=True)
    truth = np.array([72.0, 0.0, -0.15, 0.01])
    helper = cv.PolyFit(sample, 3)
    sample = dict(sample, mu=helper.model(truth))
    assert np.allclose(cv.PolyFit(sample, 3).theta, truth, atol=1e-6)

    # Summary statistics of a Gaussian.
    grid = np.linspace(-1, 1, 2001)
    s = cv.summarise(grid, np.exp(-0.5 * ((grid - 0.1) / 0.2) ** 2))
    assert abs(s["median"] - 0.1) < 1e-3 and abs(s["hi"] - 0.2) < 3e-3 and abs(s["mode"] - 0.1) < 1e-3
    print("all checks passed")


if __name__ == "__main__":
    main()
