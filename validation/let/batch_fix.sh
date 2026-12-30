#!/bin/bash
# batch_fix.sh: the C arms again with the fixed engine (fix/MCsquare_arm64), 1e7 primaries a seed, 4 seeds, 12 threads.
# fix_no4 is the fixed engine without the scoring of steps that end in a nuclear interaction, to measure that part alone.
set -euo pipefail
cd "$(dirname "$0")"
for s in 1 2 3 4; do
  ./run_c_let.sh water 0 StopPow "$s" 10000000 12 let/fix/MCsquare_arm64 _fix
  ./run_c_let.sh water 1 StopPow "$s" 10000000 12 let/fix/MCsquare_arm64 _fix
  ./run_c_let.sh water 1 StopPow "$s" 10000000 12 let/fix/MCsquare_arm64 _fix_ponly "LET_Protons_Only True"
  ./run_c_let.sh water 1 StopPow "$s" 10000000 12 let/fix_no4/MCsquare_arm64 _fixno4
  ./run_c_let.sh layered 0 StopPow "$s" 10000000 12 let/fix/MCsquare_arm64 _fix
  ./run_c_let.sh layered 0 StopPow "$s" 10000000 12 let/fix/MCsquare_arm64 _fix_inwater "LET_In_Water True"
done
echo FIX DONE
