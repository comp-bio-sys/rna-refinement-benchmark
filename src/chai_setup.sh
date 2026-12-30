#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p tools/chai data/local_chai
if [ ! -x tools/chai/venv/bin/python ]; then
    if [ -n "${PYTHON:-}" ]; then
        interpreter="$PYTHON"
    elif [ -x .venv/bin/python ]; then
        interpreter=.venv/bin/python
    else
        interpreter=python3.12
    fi
    "$interpreter" -c 'import sys; assert (3, 11) <= sys.version_info[:2] <= (3, 12), "Use PYTHON to select Python 3.11 or 3.12"'
    "$interpreter" -m venv tools/chai/venv
fi
tools/chai/venv/bin/python -m pip install --no-cache-dir --disable-pip-version-check \
  'chai_lab==0.6.1' 'torch==2.6.0' 'numpy==1.26.4' 'pandas==2.3.3' 'pandera==0.23.1' 'setuptools<81'
tools/chai/venv/bin/python -m pip check
tools/chai/venv/bin/python -m pip download --only-binary=:all: --no-deps --disable-pip-version-check --no-cache-dir -d tools/chai 'chai_lab==0.6.1'
tools/chai/venv/bin/python -B src/chai_provenance.py
tools/chai/venv/bin/python -B src/chai_fetch.py
if [ -f data/local_chai/inputs.json ]; then
    tools/chai/venv/bin/python -B src/chai_inputs.py --check-frozen
else
    tools/chai/venv/bin/python -B src/chai_inputs.py
fi
