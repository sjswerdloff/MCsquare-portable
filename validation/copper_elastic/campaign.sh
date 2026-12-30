#!/bin/bash
# campaign.sh FIRST_SEED LAST_SEED: every run of the report for those seeds (the report used 201 to 210), one at a
# time, 4 threads, nice 19 (in run.sh). Each run writes into runs/cur (overwritten by the next); its reduced dose is
# kept in results/. Skips a run whose result exists. Stops at the first failure.
set -euo pipefail
S=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$S/results"
for seed in $(seq "$1" "$2"); do
  for c in slab edge; do
    for arm in main fix hold; do
      tag="${arm}_${c}_s$seed"
      [ -f "$S/results/$tag.npz" ] && continue
      "$S/run.sh" "$S/bin/$arm" "$c" 1000000 "$seed" 4 cur
      nice -n 19 "$S/venv/bin/python" "$S/reduce.py" "$S/runs/cur" "$S/results/$tag.npz"
    done
  done
  echo "seed $seed done $(date +%T)"
done
echo CAMPAIGN_COMPLETE
