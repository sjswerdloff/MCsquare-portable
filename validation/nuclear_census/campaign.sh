#!/bin/bash
# campaign.sh: every census run of the report, one at a time, 8 threads, nice 19 (set in run.sh).
# 4 cases x 10 seeds x nuclear on and off, 1e6 primaries each, no dose grid written; then one run per case that
# also writes the engine's Energy and Dose grids, for the check of the census's scored energy against the engine's.
# Stops at the first run that fails.
set -euo pipefail
cd "$(dirname "$0")"
for ce in "water 100" "water 150" "water 200" "layered 150"; do
  set -- $ce
  for s in 101 102 103 104 105 106 107 108 109 110; do
    ./run.sh ./MCsquare_on "$1" "$2" 1000000 "$s" 8 True  "$1_$2_on_s$s"  "Dose_MHD_Output False"
    ./run.sh ./MCsquare_on "$1" "$2" 1000000 "$s" 8 False "$1_$2_off_s$s" "Dose_MHD_Output False"
    echo "done $1 $2 seed $s $(date +%T)"
  done
  ./run.sh ./MCsquare_on "$1" "$2" 1000000 201 8 True "grid_$1_$2" "Energy_MHD_Output True"
  echo "done grid $1 $2 $(date +%T)"
done
echo CAMPAIGN_COMPLETE
