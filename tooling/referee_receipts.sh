#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
source /home/majorplayer/Projects/owf-curve-setup/env.sh 2>/dev/null || true
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1
PY=/home/majorplayer/Projects/owf-curve-setup/.venv/bin/python
SEED="${REFEREE_SEED:-20261218}"
TMP="${REFEREE_TMP:-/tmp/sable-proof-swarm8}"
mkdir -p "$TMP"
echo "commit=$(git rev-parse HEAD)"
echo "seed=$SEED"
echo "python=$($PY --version 2>&1)"
echo "flint=$($PY -c 'import flint;print(flint.__version__)')"
echo "sympy=$($PY -c 'import sympy;print(sympy.__version__)')"
echo "numpy=$($PY -c 'import numpy;print(numpy.__version__)')"
echo "z3=$($PY -c 'import z3;print(z3.get_version_string())')"
echo "lean=$($HOME/.elan/bin/lean --version 2>/dev/null || echo MISSING)"
echo "sage=$(sage --version 2>/dev/null | head -1 || echo MISSING)"
echo "baseline_cmd=OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 $PY artifacts/prime-field-formal-source/check_formal.py"
"$PY" tooling/run_with_metrics.py "$TMP/baseline.metrics.json" -- env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 LEAN_NUM_THREADS=1 "$PY" artifacts/prime-field-formal-source/check_formal.py > "$TMP/baseline.out"
cat "$TMP/baseline.metrics.json"; echo
sha256sum "$TMP/baseline.out" artifacts/prime-field-formal-source/formal-results.txt
cmp -s "$TMP/baseline.out" artifacts/prime-field-formal-source/formal-results.txt && echo "baseline_lines=PASS" || { echo "baseline_lines=FAIL"; exit 1; }
"$PY" tooling/run_with_metrics.py "$TMP/probe.metrics.json" -- env REFEREE_SEED="$SEED" "$PY" tooling/referee_audit_probe.py > "$TMP/probe.json"
cat "$TMP/probe.metrics.json"; echo
cat "$TMP/probe.json"
echo "probe_sha256=$(sha256sum "$TMP/probe.json" | awk '{print $1}')"
