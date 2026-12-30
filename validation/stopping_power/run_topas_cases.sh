#!/bin/bash
# Run every case that "range_check.py topas OUT N" wrote, one after another, at the lowest priority.
# Usage: run_topas_cases.sh <OUT/topas> <folder holding opentopas-4.3.0, geant4-11.3.2 and geant4-data-11.3.2>
set -euo pipefail

if [ $# -ne 2 ]; then
  sed -n '2,3p' "$0" >&2
  exit 2
fi
export TOPAS_G4_DATA_DIR="$2/geant4-data-11.3.2"
export DYLD_LIBRARY_PATH="$2/opentopas-4.3.0/lib:$2/geant4-11.3.2/lib:$2/gdcm-2.6.8/lib"
renice 19 $$ > /dev/null   # not nice(1): macOS strips DYLD_LIBRARY_PATH through it

for run in "$1"/*/run.txt; do
  case_folder="$(dirname "$run")"
  if [ -e "$case_folder/topas.log" ]; then
    echo "refusing: $case_folder has already been run" >&2
    exit 3
  fi
  ( cd "$case_folder" && "$2/opentopas-4.3.0/bin/topas" run.txt > topas.log 2>&1 )
  echo "$(basename "$case_folder") done"
done
