#!/usr/bin/env bash
# Run from a clean working copy with the documented scientific Python environment.
set -euo pipefail
cd "$(dirname "$0")/.."
py=.venv/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$PWD/work/mpl"
unset RNA_STUDY_SEED QRSTD_STEPS
case "$1" in
verify|audit)
    if [[ "$1" == verify ]];then bash src/reproduce_v3.sh verify;fi
    "$py" src/refs4.py verify
    "$py" src/review4_members.py
    "$py" src/exposure4_analysis.py --verify
    "$py" src/rsim4_public.py
    "$py" src/rnaqua4_verify.py
    "$py" src/review4_verify.py
    ;;
tables|review)
    mkdir -p work/mpl
    if [[ "$1" == tables ]];then bash src/reproduce_v3.sh tables;fi
    "$py" src/review4.py
    "$py" src/exposure4_analysis.py
    "$py" src/review4_conformers.py
    "$py" src/rnaqua4_analyze.py
    "$py" src/localclash4_analysis.py
    bash src/reproduce_v4.sh audit
    ;;
*) echo 'Choose verify, tables, audit or review.' >&2;exit 2;;
esac
