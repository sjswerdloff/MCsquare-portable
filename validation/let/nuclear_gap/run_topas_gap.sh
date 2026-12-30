#!/bin/bash
# run_topas_gap.sh RUN_DIR: runs one directory made by mk_topas_gap.py at lowest priority (copy of ../topas/run_topas.sh).
set -euo pipefail
MC=/Users/stuartswerdloff/MonteCarlo
export TOPAS_G4_DATA_DIR=$MC/geant4-data-11.3.2
export DYLD_LIBRARY_PATH=$MC/opentopas-4.3.0/lib:$MC/geant4-11.3.2/lib:$MC/gdcm-2.6.8/lib
cd "$1"
[ ! -e topas.log ] || { echo "refusing: $1 has already been run" >&2; exit 3; }
s=$(date +%s); rc=0
renice 19 $$ > /dev/null   # not nice(1): macOS strips DYLD_LIBRARY_PATH through it
"$MC/opentopas-4.3.0/bin/topas" run.txt > topas.log 2>&1 || rc=$?
echo "topas exit $rc, $(( $(date +%s) - s )) s" | tee status.txt
exit "$rc"
