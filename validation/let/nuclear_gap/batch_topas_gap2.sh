#!/bin/bash
# batch_topas_gap2.sh: run after batch_topas_gap.sh has finished; 6 threads.
#   noel 0.1 mm   4 x 125000   the frozen list without hadron elastic scattering: how much of the secondary protons' energy
#                              is elastic recoil (the engine cannot switch it off)
#   bic  0.01 mm  5 x 100000   seeds 5 to 9: the main TOPAS arm. The first batch showed that the tally reads track ends
#                              1 to 4% high at 0.1 mm (a last step cut in two by a scoring boundary) and not at 0.01 mm.
set -euo pipefail
cd "$(dirname "$0")"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
grep -q "TOPAS GAP DONE" batch_topas_gap.log || { echo "refusing: the first batch has not finished" >&2; exit 3; }
run() {  # LIST STEP HISTORIES SEEDS...
  local list=$1 step=$2 n=$3 d; shift 3
  for s in "$@"; do
    d=$("$PY" mk_topas_gap.py "$s" "$n" 6 "$list" "$step")
    ./run_topas_gap.sh "$d"
    nice -n 19 "$PY" reduce_topas_gap.py "$d" "$n" "$d.npz"
  done
}
run noel 0.1 125000 1 2 3 4
run bic 0.01 100000 5 6 7 8 9
echo TOPAS GAP 2 DONE
