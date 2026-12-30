#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
py=.venv/bin/python
for mode in qrnas_std500 qrnas_standard_off; do
 if [[ "$mode" == qrnas_std500 ]]; then steps=500; e=1; else steps=50; e=0; fi
 "$py" src/qrnas_batch.py --name "$mode" --workers 3 --panel data/sensitivity.txt --electr $e --maxstep 0.0001 --minstep 1e-8 --steps $steps --timeout 1000
 "$py" src/measure.py "$mode" sensitivity 2
 tools/validation/venv/bin/python src/validation.py "$mode" --inputs "results/$mode" --ids data/sensitivity.txt --workers 2
 "$py" src/validation_pairs.py "$mode"
done
