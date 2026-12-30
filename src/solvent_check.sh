#!/usr/bin/env bash
# Post hoc solvent sensitivity. Same hydrogens, restraint strength, stopping rule and seed.
set -euo pipefail
cd "$(dirname "$0")/.."
py=.venv/bin/python
"$py" src/solvent_minimize.py openmm_obc_check obc_check 2 || test -f results/openmm_obc_check_runs.csv
"$py" - <<'PY'
import pandas as pd
from pathlib import Path
df=pd.read_csv("results/openmm_obc_check_runs.csv")
assert set(df.id)==set(Path("data/obc_check.txt").read_text().split())
Path("data/openmm_obc_check_success.txt").write_text("".join(m+"\n" for m in df.query('status=="ok"').id))
PY
"$py" src/measure.py openmm_obc_check openmm_obc_check_success 1
tools/validation/venv/bin/python src/validation.py openmm_obc_check --inputs results/openmm_obc_check --ids data/openmm_obc_check_success.txt --workers 1
"$py" src/validation_pairs.py openmm_obc_check
