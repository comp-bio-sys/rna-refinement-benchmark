#!/usr/bin/env bash
# Run offline in an extracted working copy with the scientific environment.
set -euo pipefail
cd "$(dirname "$0")/.."
py=.venv/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$PWD/work/mpl"
unset RNA_STUDY_SEED QRSTD_STEPS STUDY5_BRANCH
mkdir -p work/mpl
case "$1" in
verify|audit)
  if [[ "$1" == verify ]]; then
    "$py" src/verify5.py --sums
    bash src/reproduce_v4.sh verify
  fi
  "$py" src/lock5.py
  "$py" src/select5_verify.py --outcomes
  "$py" src/chai5_verify.py
  for b in precision s1 s2; do STUDY5_BRANCH="$b" "$py" src/rn5_verify.py; done
  "$py" src/replay5.py verify
  "$py" src/replay5_long.py verify
  "$py" src/policy5.py --verify
  "$py" src/localclash5.py verify
  "$py" src/stereocheck5.py verify
  "$py" src/verify5.py
  "$py" src/check_results.py
  ;;
tables|extension)
  if [[ "$1" == tables ]]; then bash src/reproduce_v4.sh tables; fi
  for b in precision s1 s2; do STUDY5_BRANCH="$b" "$py" src/score5.py --tables; done
  "$py" src/select5_rescore.py
  "$py" src/replay5.py tables
  "$py" src/replay5_long.py tables
  "$py" src/policy5.py --with-extension
  "$py" src/exposure5.py
  "$py" src/stereocheck5.py tables
  "$py" src/review5_analysis.py
  "$py" src/profile5.py
  "$py" src/transitions5.py
  "$py" src/masks5.py
  "$py" src/figures5.py
  bash src/reproduce_v5.sh audit
  ;;
*) echo 'Choose verify, audit, tables or extension.' >&2;exit 2;;
esac
