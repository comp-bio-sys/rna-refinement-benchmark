#!/bin/sh
# Use a dedicated interpreter outside the shared analysis environment.
set -eu
cd "$(dirname "$0")/.."
mkdir -p work/local_boltz tools/local_boltz
if [ ! -x tools/local_boltz/venv/bin/python ]; then
    "${PYTHON:-python3.12}" -m venv tools/local_boltz/venv
fi
tools/local_boltz/venv/bin/python -m pip install --no-cache-dir --disable-pip-version-check \
    'boltz==2.2.1' 'torch==2.7.1' 'pandas<3' 'setuptools<81'
tools/local_boltz/venv/bin/python -m pip check
tools/local_boltz/venv/bin/python -B src/local_boltz_download.py
