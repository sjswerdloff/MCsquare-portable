#!/bin/bash
# build.sh SRC_DIR OUTPUT_BINARY [extra compiler flags]: builds MCsquare for Apple Silicon with clang and libomp,
# the flags of the Makefile's MCsquare_arm64 target plus -mcpu=native. The census is built by adding -DNUCLEAR_CENSUS.
set -euo pipefail
src=$1 out=$2; shift 2
clang "$src"/*.c -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp -lpthread -lm \
  -O3 -mcpu=native -DVERSION="\"$(basename "$out")\"" "$@" -o "$out"
