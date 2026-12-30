#!/bin/bash
# build_whatif.sh: ./engine_whatif_area = the diagnostic build (engine_diag, made by build_diag.sh) with whatif_area.patch:
# the secondary proton's energy drawn by the area under the listed spectrum. A measurement of what that rule is worth
# to the LET, not a change to the engine.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
[ ! -e "$here/engine_whatif_area" ] || { echo "refusing: engine_whatif_area exists" >&2; exit 3; }
mkdir "$here/engine_whatif_area"
cp -R "$here/engine_diag/src" "$here/engine_diag/Makefile" "$here/engine_whatif_area/"
( cd "$here/engine_whatif_area" && patch -p0 < "$here/whatif_area.patch" && make MCsquare_arm64 EXTRA_CFLAGS=-mcpu=native > build.log 2>&1 )
echo BUILT
