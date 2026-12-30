#!/bin/bash
# batch_c_gap.sh: the C arms of the nuclear-gap study with the diagnostic build, 1 thread (TOPAS has the other 6).
set -euo pipefail
cd "$(dirname "$0")"
for s in 1 2; do ./run_c_gap.sh off "$s" 2000000 1; done
for s in 1 2 3 4; do
  ./run_c_gap.sh all "$s" 5000000 1
  ./run_c_gap.sh prim "$s" 5000000 1
done
echo C GAP DONE
