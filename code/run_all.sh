#!/usr/bin/env bash
# Reproduce every number and figure. Run from anywhere; about 45 min on 4 cores.
# results/prespec.json is NOT regenerated (it is the time-stamped pre-specification; see log.md for its sha256).
set -euo pipefail
W="$(cd "$(dirname "$0")/.." && pwd)"
cd "$W"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
if [ ! -x .venv/bin/python ]; then uv venv .venv --python 3.12 && uv pip install --python .venv/bin/python -r code/requirements.txt; fi
PY=".venv/bin/python -I"
$PY code/download_data.py            # fetch inputs, check sha256 against data/*/SOURCE.txt
mkdir -p work results/figures
$PY code/tests_unit.py               # unit tests of the paleomagnetic functions
$PY code/validate.py > work/validate.log   # reproduce D19 and Lhuillier et al. published numbers
rm -f work/siteboot_primary.npz      # force recomputation of the site-level bootstrap
$PY code/analysis.py main            # primary fits, bootstrap CIs, permutation tests (Holm)
$PY code/analysis.py controls sens explore
$PY code/analysis.py power           # slowest stage
$PY code/sens_boot.py
$PY code/figures.py
$PY code/collect_results.py          # results/results.json
