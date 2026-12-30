#!/usr/bin/env bash
# Run after the prediction registry and both refinement arms have been created.
set -euo pipefail
cd "$(dirname "$0")/.."
V=tools/validation/venv/bin/python
mkdir -p work/validation results/validation
"$V" src/validation_controls.py
"$V" - <<'PY'
from pathlib import Path
import csv
rows=[]
for file in ('cohort.csv','modern_cohort.csv'):
    with open('data/'+file) as f: rows.extend(csv.DictReader(f))
refs=sorted(set(r['target'] for r in rows))
Path('work/validation/reference_ids.txt').write_text('\n'.join(refs)+'\n')
PY
"$V" src/validation.py smoke --inputs data/models --ids data/smoke.txt --verify
"$V" src/validation.py references --inputs data/references --ids work/validation/reference_ids.txt
"$V" src/validation.py before --ids data/audit.txt
"$V" src/validation.py qrnas --inputs results/qrnas --ids data/audit.txt
"$V" src/validation.py qrnas100 --inputs results/qrnas100 --ids data/sensitivity.txt
"$V" src/validation.py modern_before --inputs data/models --ids data/modern.txt
"$V" src/validation.py modern_qrnas --inputs results/qrnas_modern --ids data/modern.txt
"$V" src/validation.py openmm --inputs results/openmm --ids data/panel.txt
"$V" src/validation.py openmm_seed --inputs results/openmm_seed --ids data/sensitivity.txt
"$V" src/validation_pairs.py qrnas qrnas100 openmm openmm_seed modern_qrnas
"$V" src/validation_check.py
"$V" src/validation_local_geometry.py
