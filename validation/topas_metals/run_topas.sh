#!/bin/bash
# run_topas.sh RUN_DIR: runs one folder made by mk_topas_slab.py at lowest priority and reduces it to RUN_DIR.npz
# (as ../let/nuclear_gap/run_topas_gap.sh). Stops first if a campaign process is found.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
MC=/Users/stuartswerdloff/MonteCarlo
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
export TOPAS_G4_DATA_DIR=$MC/geant4-data-11.3.2
export DYLD_LIBRARY_PATH=$MC/opentopas-4.3.0/lib:$MC/geant4-11.3.2/lib:$MC/gdcm-2.6.8/lib
"$here/no_campaign.sh"
cd "$here/$1"
[ ! -e topas.log ] || { echo "refusing: $1 has already been run" >&2; exit 3; }
s=$(date +%s); rc=0
renice 19 $$ > /dev/null   # not nice(1): macOS strips DYLD_LIBRARY_PATH through it
"$MC/opentopas-4.3.0/bin/topas" run.txt > topas.log 2>&1 || rc=$?
echo "topas exit $rc, $(( $(date +%s) - s )) s" | tee status.txt
[ "$rc" -eq 0 ] || exit "$rc"
cd "$here"
"$PY" reduce.py topas "$1" "$1.npz"
