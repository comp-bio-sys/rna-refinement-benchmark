#!/bin/sh
# Run after src/cohort.py and src/cohort.py --modern from the project directory.
# To generate the archived predictor inputs first, run src/modern_fetch.py,
# src/modern_select.py and src/modern_blocks.py after preparing public manifests.
set -eu
cd "$(dirname "$0")/.."
py="${PYTHON:-.venv/bin/python}"
workers="${WORKERS:-4}"
if [ ! -x tools/qrnas/QRNA-native ]; then sh src/qrnas_build.sh; fi
for group in smoke pilot panel audit; do
    "$py" src/qrnas_batch.py --panel "data/${group}.txt" --workers "$workers"
    cp results/qrnas_runs.csv "work/qrnas/${group}_runs.csv"
done
"$py" src/qrnas_batch.py --steps 100 --panel data/sensitivity.txt --workers "$workers"
"$py" src/qrnas_batch.py --name qrnas_modern --panel data/modern.txt --workers "$workers"
"$py" src/qrnas_verify.py
"$py" src/qrnas_input_qc.py
