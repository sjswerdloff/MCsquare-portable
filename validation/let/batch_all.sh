#!/bin/bash
# batch_all.sh: every run of the comparison, one after another, 12 threads, lowest priority. Stops at the first failure.
# C: 1e7 primaries a seed. TOPAS: 1e6 histories a seed. Seeds 1 to 4 in every arm.
set -euo pipefail
cd "$(dirname "$0")"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
for arm in "water 0 StopPow" "water 0 DepositedEnergy" "water 1 StopPow" "water 1 DepositedEnergy" "water p StopPow" "layered 0 StopPow" "layered 0 DepositedEnergy"; do
  for s in 1 2 3 4; do
    # shellcheck disable=SC2086
    ./run_c_let.sh $arm "$s" 10000000 12
  done
done
for arm in "water 0" "water 1" "layered 0"; do
  set -- $arm
  for s in 1 2 3 4; do
    d=$("$PY" mk_topas_let.py "$1" "$s" 1000000 12 "$2")
    ./run_topas_let.sh "$d"
    nice -n 19 "$PY" reduce_topas.py "$d" 1000000 "$d.npz"
  done
done
echo ALL DONE
