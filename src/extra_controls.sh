#!/bin/bash
# Follow-up mechanism checks. These are exploratory, after main effects were seen.
set -eu
py=.venv/bin/python
for mode in qrnas_default qrnas_elec; do
  if [ "$mode" = qrnas_default ]; then
    flags=(--electr 1 --maxstep 0.0001 --minstep 1e-8)
  else
    flags=(--electr 1 --maxstep 0.02 --minstep 1e-5)
  fi
  "$py" src/qrnas_batch.py --workers 3 --name "$mode" --steps 50 --panel data/sensitivity.txt "${flags[@]}"
  "$py" src/measure.py "$mode" sensitivity 2
  tools/validation/venv/bin/python src/validation.py "$mode" --inputs "results/$mode" --ids data/sensitivity.txt --workers 2
  "$py" src/validation_pairs.py "$mode"
done
