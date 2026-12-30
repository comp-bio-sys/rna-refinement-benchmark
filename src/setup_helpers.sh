#!/usr/bin/env bash
# Install the RNAdvisor eRMSD helper and its separate Barnaba fork only.
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=C
mkdir -p work tools/rnahelpers/lib/barnaba
.venv/bin/python -m pip install --no-deps --target tools/rnadvisor rnadvisor==2.1.8
p=work/barnaba-fork.tar.gz
if [[ ! -s "$p" ]]; then
 curl -fsSL --retry 2 -o "$p" https://codeload.github.com/clementbernardd/barnaba/tar.gz/refs/heads/scoring-version
fi
printf '81e9e85c0d837b52ddf43ae5a688b5d177e6f4daa7fbb85e862ef723125e1d0c  %s\n' "$p" | shasum -a 256 -c -
tar -xzf "$p" --strip-components=1 -C tools/rnahelpers/lib/barnaba barnaba-scoring-version/barnaba barnaba-scoring-version/LICENSE

