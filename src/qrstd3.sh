#!/bin/sh
# From the project root: sh src/qrstd3.sh verify
# The full rebuild uses the original versioned QRNAS and CCTBX environments.
set -eu
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 LC_ALL=C
PYTHON="${QRSTD_PYTHON:-.venv/bin/python}"
CCTBX="${QRSTD_CCTBX:-tools/validation/venv/bin/python}"
export QRSTD_STEPS="${QRSTD_STEPS:-50}"
case "${1:-verify}" in
verify)
    "$PYTHON" -B src/qrstd3_verify.py
    ;;
rescore)
    "$PYTHON" -B src/qrstd3_score.py
    "$PYTHON" -B src/qrstd3_rounding.py
    "$PYTHON" -B src/qrstd3_verify.py
    ;;
rebuild)
    "$PYTHON" -B src/qrstd3_run.py "$QRSTD_STEPS" --workers 2
    "$CCTBX" -B src/qrstd3_validate.py
    "$PYTHON" -B src/qrstd3_score.py
    "$PYTHON" -B src/qrstd3_rounding.py
    if [ "$QRSTD_STEPS" = 50 ]; then "$PYTHON" -B src/qrstd3_search.py; fi
    "$PYTHON" -B src/qrstd3_verify.py --pack-logs --save-audit
    "$PYTHON" -B src/qrstd3_verify.py
    ;;
*) echo "Usage: sh src/qrstd3.sh [verify|rescore|rebuild]" >&2; exit 2 ;;
esac
