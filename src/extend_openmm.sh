#!/bin/bash
# Keep the initial 30 attempts distinct from all retries.
set -euo pipefail
cd "$(dirname "$0")/.."
py=.venv/bin/python
if [[ ! -e results/openmm_extension_runs.csv || ! -d work/openmm_extension ]]; then
 "$py" src/amber_minimize.py openmm_extension extension 2 || test -e results/openmm_extension_runs.csv
fi
"$py" src/extension_recovery.py
for key in openmm_extension openmm_retry openmm_repeat; do
 list="$key"_success
 if [[ $key == openmm_extension ]]; then list=extension_success; fi
 if [[ ! -s data/$list.txt ]]; then continue; fi
 "$py" src/measure.py "$key" "$list" 2
 tools/validation/venv/bin/python src/validation.py "$key" --inputs "results/$key" --ids "data/$list.txt" --workers 2
 "$py" src/validation_pairs.py "$key"
done
