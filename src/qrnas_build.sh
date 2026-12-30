#!/bin/sh
# Build the original single-threaded QRNAS v0.3.2 release locally, without modifying its source.
set -eu
export LC_ALL=C
cd "$(dirname "$0")/.."
mkdir -p tools/qrnas work/qrnas
archive=tools/qrnas-0.3.2.tar.gz
if [ ! -f "$archive" ]; then
    curl -fLSs --retry 2 -o "$archive" https://codeload.github.com/sunandanmukherjee/QRNAS/tar.gz/refs/tags/v0.3.2
fi
printf 'b6b76d00d7f95eecbcebced482ae9d7e03ec8732a5b0152bb9e999038bfa08fd  %s\n' "$archive" | shasum -a 256 -c -
tar -xzf "$archive" -C tools/qrnas --strip-components=1
make -C tools/qrnas CXX="${CXX:-clang++}" TARGET=QRNA-native sequential >work/qrnas/build.log 2>&1 || { cat work/qrnas/build.log >&2; exit 1; }
file tools/qrnas/QRNA-native
