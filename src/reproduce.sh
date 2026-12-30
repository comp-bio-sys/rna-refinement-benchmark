#!/usr/bin/env bash
# Run in a working copy. Original release files are overwritten when regenerating outputs.
set -euo pipefail
cd "$(dirname "$0")/.."
export XDG_CACHE_HOME="$PWD/work/xdg" OPENMM_CPU_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$PWD/work/mpl"
py=.venv/bin/python
mkdir -p work/xdg work/mpl results/tables figures article
mode="$1"
if [[ "$mode" == sources ]]; then
  "$py" src/casp_download.py
  "$py" src/casp_prepare.py
  "$py" src/puzzles_fetch.py
  "$py" src/puzzles_manifest.py
  "$py" src/cohort.py
  "$py" src/modern_fetch.py
  "$py" src/modern_select.py
  "$py" src/modern_blocks.py
  "$py" src/cohort.py --modern
  exit
elif [[ "$mode" == full ]]; then
  # This is intended for a fresh working copy without an existing work/validation cache.
  if [[ -d work/validation/before ]]; then
    echo 'Found a validation cache. Use a fresh copy or move work/validation to a backup name to force full rescoring.' >&2
    exit 2
  fi
  if [[ ! -x tools/validation/venv/bin/python ]]; then bash src/validation_setup.sh; fi
  if [[ ! -d tools/rnadvisor/rnadvisor ]]; then bash src/setup_helpers.sh; fi
  bash src/qrnas_reproduce.sh
  mkdir -p results/pilot
  cp work/qrnas/smoke_runs.csv results/pilot/pilot3.csv
  cp work/qrnas/pilot_runs.csv results/pilot/pilot50.csv
  cp work/qrnas/panel_runs.csv results/pilot/primary150.csv
  "$py" src/amber_minimize.py openmm panel 3
  "$py" src/amber_minimize.py openmm_seed sensitivity 3
  bash src/validation_run.sh
  "$py" src/measure.py before smoke 2
  "$py" src/measure.py before audit 3
  "$py" src/measure.py qrnas audit 3
  "$py" src/measure.py openmm panel 3
  "$py" src/measure.py openmm_seed sensitivity 3
  "$py" src/measure.py qrnas100 sensitivity 3
  "$py" src/measure.py before modern 3
  "$py" src/measure.py qrnas_modern modern 3
  bash src/extra_controls.sh
  bash src/long_control.sh
  "$py" src/check_scores.py
  "$py" src/ensemble.py
  "$py" src/local_boltz_score.py
  "$py" src/local_boltz_audit.py
  bash src/revision_controls.sh
  bash src/extend_openmm.sh
  bash src/solvent_test.sh
  bash src/solvent_check.sh
  "$py" src/fresh_study.py
elif [[ "$mode" != tables ]]; then
  echo 'Choose tables, sources or full. See README.md first.' >&2
  exit 2
fi
"$py" src/validation_local_geometry.py --extra
"$py" src/analyze.py
"$py" src/diagnostics.py
"$py" src/supplement.py
if [[ "$mode" == full ]]; then "$py" src/rnadvisor_checks.py; fi
"$py" src/figures.py


# Reconstruct the revision from existing scores and the normalized inputs.
# A table rebuild also recomputes local accuracy against every conformer.
if [[ "$mode" == tables ]]; then "$py" src/fresh_study.py --tables; fi
"$py" src/curation_screen.py
"$py" src/curation_references.py
"$py" src/curation_methods.py
"$py" src/coordinate_sensitivity.py
"$py" src/within_target.py
"$py" src/validation_local_geometry.py --revision
"$py" src/revision_analysis.py
"$py" src/prediction_analysis.py
"$py" src/coordinate_replication.py
"$py" src/revision_figures.py
if [[ "$mode" == tables ]]; then
  "$py" src/rnmore_verify.py
  "$py" src/rnfresh_verify.py
fi
