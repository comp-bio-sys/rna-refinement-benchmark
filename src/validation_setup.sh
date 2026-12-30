#!/usr/bin/env bash
# Tested on Darwin arm64, Apple clang, CPython 3.11. Does not install globally.
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")/.."
dest="$PWD/tools/validation"
mkdir -p "$dest/bin" work/validation results/validation
"${PYTHON311:-python3.11}" -m venv "$dest/venv"
"$dest/venv/bin/python" -m pip install -r src/validation_requirements.txt
checkout() {
    local module="$1" rev="$2"
    if [[ ! -d "$dest/$module/.git" ]]; then
        git init -q "$dest/$module"
        git -C "$dest/$module" remote add origin "https://github.com/rlabduke/$module.git"
        git -C "$dest/$module" fetch --quiet --depth=1 origin "$rev"
        git -C "$dest/$module" checkout --quiet --detach FETCH_HEAD
    fi
    [[ "$(git -C "$dest/$module" rev-parse HEAD)" == "$rev" ]] || {
        printf 'Unexpected %s revision in %s\n' "$module" "$dest/$module" >&2
        exit 1
    }
}
checkout reduce 6749e64de95fd37bc552014c03a0ababba8a8ef3
checkout probe f3e0fadd3986d228f3b37c17f4ec20a7391daf37
make -j3 -C "$dest/reduce" CXXDEBUGFLAGS="-O3 -std=c++14"
make -j3 -C "$dest/probe" CFLAGS="-O3 -std=gnu99"
ln -sf ../probe/probe "$dest/bin/probe"
ln -sf ../reduce/reduce_src/reduce "$dest/bin/molprobity.reduce"
get_files() {
    local repo="$1" rev="$2" subdir="$3" f
    shift 3
    for f in "$@"; do
        mkdir -p "$dest/$subdir/$(dirname "$f")"
        curl -fsSL --retry 3 "https://raw.githubusercontent.com/$repo/$rev/$f" -o "$dest/$subdir/$f"
    done
    printf '%s\n' "$rev" > "$dest/$subdir/commit"
}
get_files MonomerLibrary/monomers 0af022bf6f7c401d59c7bf106e6709fc5f57c3d4 monomers \
    list/mon_lib_list.cif ener_lib.cif a/A.cif u/U.cif c/C.cif g/G.cif
get_files phenix-project/geostd 216cf35564b17b0aec90988acd4d7e7999c1e7a6 geostd \
    rna_dna/{chain_link_rna2p,chain_link_rna3p,mod_rna2p,mod_rna3p,mod_rna2p_pur,mod_rna3p_pur,mod_rna2p_pyr,mod_rna3p_pyr}.cif \
    list/geostd_list.cif a/data_A.cif c/data_C.cif g/data_G.cif u/data_U.cif
ln -sf ../../geostd/list/geostd_list.cif "$dest/monomers/list/geostd_list.cif"
(cd "$dest" && shasum -a 256 -c ../../src/validation_dictionaries.sha256)
