#!/bin/bash
# batch_topas_gap.sh: the TOPAS arms of the nuclear-gap study, 6 threads (the C arms use the 7th), one after another.
#   bic  0.1 mm   4 x 250000   the frozen list, the main arm
#   off  0.1 mm   2 x 100000   nuclear off: checks the tally against "own: true" of ../REPORT.md
#   bic  0.01 mm  4 x  40000   the tally must not depend on the step limit; the lookup scorer does
#   off  0.01 mm  2 x  20000
#   bert 0.1 mm   4 x 250000   Bertini in place of Binary cascade: how much two nuclear models differ
set -euo pipefail
cd "$(dirname "$0")"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
run() {  # LIST STEP HISTORIES SEEDS...
  local list=$1 step=$2 n=$3 d; shift 3
  for s in "$@"; do
    d=$("$PY" mk_topas_gap.py "$s" "$n" 6 "$list" "$step")
    ./run_topas_gap.sh "$d"
    nice -n 19 "$PY" reduce_topas_gap.py "$d" "$n" "$d.npz"
  done
}
run bic 0.1 250000 1 2 3 4
run off 0.1 100000 1 2
run bic 0.01 40000 1 2 3 4
run off 0.01 20000 1 2
run bert 0.1 250000 1 2 3 4
echo TOPAS GAP DONE
