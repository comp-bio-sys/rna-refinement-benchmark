#!/bin/bash
# Optional clean build for macOS/Clang, triggered only by explicit invocation.
# No uploads, source modifications or system installation.
set -eu
cd "$(dirname "$0")/.."
base=tools/rnaqua4
mkdir -p "$base" tools/rnmore/lib
source_tree() {
    dest=$1
    repo=$2
    commit=$3
    shift 3
    if [ -e "$dest" ]; then
        printf '%s\n' "Refusing to overwrite an existing source tree at $dest. Build in a clean copy." >&2
        exit 1
    fi
    git clone --quiet --filter=blob:none --no-checkout "https://github.com/$repo.git" "$dest"
    git -C "$dest" checkout "$commit" -- "$@"
    git -C "$dest" diff --cached --quiet "$commit" -- "$@"
}
for era in 2012 2017; do
    if [ "$era" = 2012 ]; then
        d=2012
        red=f32c0d0c4906bf9ea8f87df08ee5cb075d8d03db
        prb=59953e2f12c097fb915580dbc6ba65b884480559
    else
        d=
        red=f629a11caf717fc1e2791932d4d3be48efb8608a
        prb=4762a6efe13bf57de46250aa20afb07e17afc7e9
    fi
    redpath="$base/reduce$d"
    probepath="$base/probe$d"
    source_tree "$redpath" rlabduke/reduce "$red" Makefile libpdb reduce_src toolclasses
    source_tree "$probepath" rlabduke/probe "$prb" .
    make -C "$redpath/reduce_src" hybrid_36_c.o
    make -C "$redpath" CXXDEBUGFLAGS='-std=gnu++98 -Wno-deprecated-declarations -Wno-register'
    make -C "$probepath" MACHINEFLAGS='-O2 -std=gnu89 -Wno-implicit-function-declaration -Wno-deprecated-non-prototype'
    test -x "$redpath/reduce_src/reduce"
    test -x "$probepath/probe"
done
source_tree "$base/mp2012" rlabduke/MolProbity b7ae6926d0759f1566d873092dd0c4e5f84691ad molprobity3/bin/clashlist molprobity3/lib/model.php molprobity3/lib/analyze.php molprobity3/cmdline/reduce-build molprobity3/cmdline/oneline-analysis
fixture=tools/rnmore/lib/rnaqua
rev=e75051d9751bd0977d4ca385efb443487e6c0094
if [ ! -e "$fixture" ]; then
    source_tree "$fixture" mantczak/rnaqua "$rev" src/test
else
    git -C "$fixture" diff --exit-code "$rev" -- src/test
fi
printf '%s\n' 'Ready for offline scoring.'
