#!/bin/bash
# build_engines.sh TREE: builds the two engines of the study in this folder from TREE (a copy of main with src/,
# Makefile and validation/copper_elastic/hold_150MeV_value.patch):
#   engine_line/  main as it is: copper's elastic cross section on the straight line to zero at 209.5 MeV
#   engine_hold/  the same with the 150 MeV value held (the patch). A what-if copy; nothing in the repository changes.
set -euo pipefail
tree=$1; here=$(cd "$(dirname "$0")" && pwd)
for arm in line hold; do
  [ ! -e "$here/engine_$arm" ] || { echo "refusing: engine_$arm exists" >&2; exit 3; }
  mkdir "$here/engine_$arm"
  cp -R "$tree/src" "$tree/Makefile" "$here/engine_$arm/"
done
( cd "$here/engine_hold" && patch -p1 < "$tree/validation/copper_elastic/hold_150MeV_value.patch" )
for arm in line hold; do
  ( cd "$here/engine_$arm" && nice -n 19 make MCsquare_arm64 EXTRA_CFLAGS=-mcpu=native > build.log 2>&1 )
done
echo BUILT
