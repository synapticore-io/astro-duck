#!/usr/bin/env bash
# Raw data -> checks -> tables -> report.
# Usage: analysis/make_results.sh            (from the repository root)
# Variables: PYTHON, DATA_DIR, ASTRO_EXTENSION (needs the FLRW functions, astro >= 2.1.0)
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(dirname "$here")"
python="${PYTHON:-python3}"
data="${DATA_DIR:-$repo/build/analysis-data}"
extension="${ASTRO_EXTENSION:-$repo/build/release/extension/astro/astro.duckdb_extension}"
[ -f "$extension" ] || { echo "astro extension not found: $extension (run 'make release')" >&2; exit 1; }

fetch() { # name url commit paths...
    local dir="$data/$1" url="$2" commit="$3"; shift 3
    if [ ! -d "$dir/.git" ]; then
        git clone --quiet --filter=blob:none --no-checkout "$url" "$dir"
        git -C "$dir" sparse-checkout set --no-cone "$@"
        git -C "$dir" checkout --quiet "$commit"
    fi
    [ "$(git -C "$dir" rev-parse HEAD)" = "$commit" ] || { echo "$dir is not at $commit" >&2; exit 1; }
}
mkdir -p "$data"
fetch DataRelease https://github.com/PantheonPlusSH0ES/DataRelease 82af1443540fa9e046c317545c9b93cbbad573f8 \
    '/Pantheon+_Data/4_DISTANCES_AND_COVAR/'
fetch H0LiCOW-public https://github.com/shsuyu/H0LiCOW-public 57cf97357e16a94ba0065472bd4185cfbc604aa3 \
    '/h0licow_distance_chains/' '/MontePython_cosmo_sampling/' '/README.md'

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
"$python" -I "$here/test_curvature.py" "$data" "$extension"
"$python" -I -u "$here/run.py" "$data" "$extension" "$here/results"
"$python" -I "$here/report.py" "$here/results" "$here/docs"
echo "results: $here/results"
