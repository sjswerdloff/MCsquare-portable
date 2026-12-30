#!/bin/bash
# batch_topas.sh: the TOPAS runs of the study (PLAN.md, A1), one after another, 16 threads, 500000 histories each.
#   bic  slab   seeds 1-8   the main arm
#   bert slab   seeds 1-8   the other nuclear model
#   bic  water  seeds 1-4   the control without brass
#   noel slab   seeds 1-4   no nuclear elastic scattering
#   opt4 slab   seeds 1-4   the other electromagnetic option
# run_topas.sh checks for a campaign process before each run and reduces each run to topas/ARM_CASE_sSEED.npz.
# A run whose folder exists is skipped, so the batch can be started again after a stop.
set -euo pipefail
cd "$(dirname "$0")"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
run() {  # ARM CASE SEEDS...
  local arm=$1 c=$2 d; shift 2
  for s in "$@"; do
    [ ! -e "topas/${arm}_${c}_s$s" ] || continue
    d=$("$PY" mk_topas_slab.py "$arm" "$c" "$s" 500000 16)
    ./run_topas.sh "$d"
  done
}
run bic slab 1 2 3 4 5 6 7 8
run bert slab 1 2 3 4 5 6 7 8
run bic water 1 2 3 4
run noel slab 1 2 3 4
run opt4 slab 1 2 3 4
echo TOPAS BATCH DONE
