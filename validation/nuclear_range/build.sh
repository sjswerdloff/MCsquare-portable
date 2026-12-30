#!/bin/bash
# build.sh SRC_DIR OUTPUT_BINARY [extra flags]: Makefile's MCsquare_arm64 flags plus -mcpu=native (as the census did).
set -euo pipefail
src=$1 out=$2; shift 2
clang "$src"/*.c -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp -lpthread -lm \
  -O3 -mcpu=native -DVERSION="\"$(basename "$out")\"" "$@" -o "$out"
