#!/bin/bash
# Build geant4_stopping.cc and write the tables: total.csv, and restricted_<keV>.csv for each cut given.
# Usage: build_and_run.sh <Geant4 install folder> <Geant4 data folder> <new output folder> [cut in keV ...]
set -euo pipefail

if [ $# -lt 3 ]; then
  sed -n '2,3p' "$0" >&2
  exit 2
fi
g4="$1"; data="$2"; out="$3"; shift 3
source_file="$(cd "$(dirname "$0")" && pwd)/geant4_stopping.cc"

export GEANT4_DATA_DIR="$data"
mkdir "$out"   # must be new: nothing is overwritten
cd "$out"
# shellcheck disable=SC2046  # geant4-config prints separate words
c++ -O2 $("$g4/bin/geant4-config" --cflags) -o geant4_stopping "$source_file" \
  $("$g4/bin/geant4-config" --libs) -Wl,-rpath,"$g4/lib"

nice -n 19 ./geant4_stopping > total.log
mv stopping.csv total.csv
for cut in "$@"; do
  nice -n 19 ./geant4_stopping "$cut" > "restricted_$cut.log"
  mv stopping.csv "restricted_$cut.csv"
done
"$g4/bin/geant4-config" --version > geant4_version.txt
