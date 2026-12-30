#!/bin/bash
# Exploratory replication of the example configuration on the six shortest sensitivity inputs.
set -eu
py=.venv/bin/python
"$py" - <<'PY'
import pandas as pd
p=pd.read_csv('data/cohort.csv').query('sensitivity').sort_values(['length','id']).head(6)
open('data/long.txt','w').write(''.join(i+'\n' for i in p.id))
PY
"$py" src/qrnas_batch.py --name qrnas_long --workers 3 --panel data/long.txt --electr 1 --maxstep 0.0001 --minstep 1e-8 --steps 5000 --timeout 1200
"$py" src/measure.py qrnas_long long 2
tools/validation/venv/bin/python src/validation.py qrnas_long --inputs results/qrnas_long --ids data/long.txt --workers 2
"$py" src/validation_pairs.py qrnas_long
