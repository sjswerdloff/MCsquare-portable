#!/bin/bash
# build_diag.sh SOURCE_TREE: builds, in ./engine_plain and ./engine_diag, the engine of SOURCE_TREE (a checkout of this branch,
# with src/ and Makefile) as it is, and the same with the tally of let_gap_diag.h patched in (diag.patch). Run in the study folder.
set -euo pipefail
src=$1; here=$(cd "$(dirname "$0")" && pwd)
for b in plain diag; do
  [ ! -e "$here/engine_$b" ] || { echo "refusing: engine_$b exists" >&2; exit 3; }
  mkdir "$here/engine_$b"
  cp -R "$src/src" "$src/Makefile" "$here/engine_$b/"
done
cp "$here/let_gap_diag.h" "$here/engine_diag/src/include/"
( cd "$here/engine_diag" && patch -p0 < "$here/diag.patch" )
for b in plain diag; do
  ( cd "$here/engine_$b" && make MCsquare_arm64 EXTRA_CFLAGS=-mcpu=native > build.log 2>&1 )
done
echo BUILT
