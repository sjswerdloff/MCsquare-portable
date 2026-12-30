#!/bin/bash
# probe.sh SRC_DIR OUT_BINARY [flags] : build probe.c against a source tree (ordinary -O3 build unless flags say otherwise)
set -euo pipefail
S=$(cd "$(dirname "$0")" && pwd); src=$1 out=$2; shift 2
srcs=()
for f in "$src"/*.c; do [ "$(basename "$f")" = main.c ] || srcs+=("$f"); done
clang -I"$src" "$S/probe.c" "${srcs[@]}" -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp -lpthread -lm -O3 -DVERSION='"probe"' "$@" -o "$out" 2>/dev/null
