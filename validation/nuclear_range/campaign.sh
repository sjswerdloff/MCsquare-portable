#!/bin/bash
# campaign.sh FIRST_SEED LAST_SEED: every run of the report for those seeds (the report used 101 to 130), one at a
# time, 4 threads, nice 19 (in run.sh). Seeds outermost, so a stopped campaign leaves whole seeds. Each run writes into runs/cur (overwritten by the next), and its reduced dose and its
# counters are copied to results/. Skips a run whose results exist. Stops at the first failure.
set -euo pipefail
S=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$S/results"
for seed in $(seq "$1" "$2"); do
  for arm in "base 150" "f2 150" "f3 150" "all 150" "base 250" "f1 250" "f2 250" "f3 250" "all 250"; do
    set -- $arm
    tag="$1_$2_s$seed"
    [ -f "$S/results/$tag.npz" ] && [ -f "$S/results/$tag.json" ] && continue
    "$S/run.sh" "$S/bin/$1" "$2" 1000000 "$seed" 4 True cur
    nice -n 19 "$S/venv/bin/python" "$S/reduce.py" "$S/runs/cur" "$S/results/$tag.npz"
    cp "$S/runs/cur/census.json" "$S/results/$tag.json"
  done
  echo "seed $seed done $(date +%T)"
done
echo CAMPAIGN_COMPLETE
