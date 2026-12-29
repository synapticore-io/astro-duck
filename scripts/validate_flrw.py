#!/usr/bin/env python3
"""Compare the astro_flrw_* SQL functions with scipy quadrature and, if installed, astropy.

Usage: python scripts/validate_flrw.py path/to/astro.duckdb_extension
Exit code 1 if any relative difference exceeds 1e-8.
"""
import itertools
import math
import sys
from pathlib import Path

import duckdb

try:
    from scipy.integrate import quad
except ImportError:
    sys.exit("SKIP: scipy is not installed")
try:  # optional reference, the script runs without it
    from astropy.cosmology import LambdaCDM
except ImportError:
    LambdaCDM = None

C = 299792.458
TOLERANCE = 1e-8


def reference(z, h0, om, ok):
    """Transverse comoving distance in Mpc from scipy."""
    def inv_e(x):
        return 1.0 / (om * (1 + x) ** 3 + ok * (1 + x) ** 2 + (1 - om - ok)) ** 0.5

    chi = quad(inv_e, 0, z, epsrel=1e-12, epsabs=0, limit=200)[0]
    if abs(ok) < 1e-12:
        return C / h0 * chi
    k = abs(ok) ** 0.5
    return C / h0 * (math.sinh(k * chi) if ok > 0 else math.sin(k * chi)) / k


def main():
    extension = str(Path(sys.argv[1]).resolve())
    con = duckdb.connect(config={"allow_unsigned_extensions": "true"})
    con.execute(f"LOAD '{extension}'")
    grid = itertools.product([0.001, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0], [67.4, 73.0], [0.2, 0.3, 1.0], [-0.3, 0.0, 0.3])
    worst = {"scipy": 0.0, "astropy": 0.0}
    cases = 0
    inconsistent = 0
    for z, h0, om, ok in grid:
        value = con.execute("SELECT astro_flrw_transverse_distance(?, ?, ?, ?)", [z, h0, om, ok]).fetchone()[0]
        if value is None:
            continue  # no solution for this cosmology, for example past the antipode
        cases += 1
        worst["scipy"] = max(worst["scipy"], abs(value / reference(z, h0, om, ok) - 1))
        if LambdaCDM is not None:
            model = LambdaCDM(H0=h0, Om0=om, Ode0=1 - om - ok, Tcmb0=0)
            # astropy 8.0.3 uses an analytic elliptic formula for some cosmologies. For Om0=1, Ode0=-0.3
            # it disagrees with the integral of astropy's own inv_efunc. Those cases are counted, not compared.
            chi = quad(model.inv_efunc, 0, z, epsrel=1e-12, epsabs=0)[0]
            if abs(model.comoving_distance(z).value / (C / h0 * chi) - 1) > TOLERANCE:
                inconsistent += 1
                continue
            ref = model.comoving_transverse_distance(z).value
            worst["astropy"] = max(worst["astropy"], abs(value / ref - 1))
    print(f"{cases} cases")
    print(f"max relative difference to scipy:   {worst['scipy']:.1e}")
    print(f"max relative difference to astropy: {worst['astropy']:.1e}" if LambdaCDM else "astropy: SKIP (not installed)")
    if inconsistent:
        print(f"astropy not compared in {inconsistent} cases: its distance differs from its own integrand")
    sys.exit(0 if max(worst.values()) < TOLERANCE else 1)


if __name__ == "__main__":
    main()
