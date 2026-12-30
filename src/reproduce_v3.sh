#!/usr/bin/env bash
# Execute from a copy of the archived study. No downloads or machine-learning inference.
set -euo pipefail
cd "$(dirname "$0")/.."
py=.venv/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$PWD/work/mpl"
unset RNA_STUDY_SEED QRSTD_STEPS
case "$1" in
verify)
    "$py" src/verify_revision.py
    "$py" src/rnmore_verify.py
    "$py" src/rnfresh_verify.py
    "$py" src/archivevac_verify.py
    "$py" src/rnaqua3.py verify
    "$py" src/casp3_provenance.py verify
    "$py" src/expansion_history_audit.py
    for seed in 1 2; do RNA_STUDY_SEED="$seed" "$py" src/rnexpand_verify.py; done
    for steps in 50 500; do QRSTD_STEPS="$steps" sh src/qrstd3.sh verify; done
    "$py" src/verify_expansion.py
    "$py" src/verify_preparation.py --bootstrap
    "$py" src/expansion_thread_probe.py --verify
    ;;
tables|extension)
    mkdir -p work/expand work/mpl
    if [[ "$1" == tables ]];then bash src/reproduce.sh tables;fi
    "$py" src/expansion_select.py
    "$py" src/expand_chai_verify.py --require-all --paired-inputs
    "$py" src/seed2_chai_verify.py --require-all --paired-inputs
    "$py" src/archivevac_score.py
    "$py" src/archivevac_verify.py
    "$py" src/rnaqua3.py verify
    "$py" src/casp3_provenance.py verify
    "$py" src/expansion_history_audit.py
    for steps in 50 500;do QRSTD_STEPS="$steps" sh src/qrstd3.sh rescore;done
    "$py" src/expansion_four.py
    "$py" src/expansion_duration.py
    for seed in 1 2; do
        export RNA_STUDY_SEED="$seed"
        "$py" src/expansion_score.py --tables --complete --controls
        "$py" src/expansion_exact.py
        "$py" src/expansion_rounding.py
        "$py" src/rnexpand_verify.py
    done
    unset RNA_STUDY_SEED
    "$py" src/expansion_analysis.py
    "$py" src/seed2_analysis.py
    "$py" src/expansion_attrition.py
    "$py" src/expansion_joint.py
    "$py" src/expansion_conventions.py
    "$py" src/expansion_prep_score.py
    "$py" src/expansion_prep_robustness.py
    "$py" src/expansion_factorial_score.py
    "$py" src/expansion_replay_score.py
    "$py" src/expansion_thread_score.py
    "$py" src/expansion_transfer_score.py
    "$py" src/expansion_thread_probe.py --verify
    "$py" src/verify_preparation.py --bootstrap
    "$py" src/expansion_figures.py
    "$py" src/verify_revision.py --tables-only
    "$py" src/verify_expansion.py
    ;;
*) echo 'Choose verify, tables or extension.' >&2;exit 2;;
esac
