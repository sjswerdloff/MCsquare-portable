#!/bin/bash
# batch_slow_ions.sh: the runs of REPORT.md section 8, 4 seeds an arm. About an hour at 7 threads.
set -euo pipefail
cd "$(dirname "$0")"
for s in 1 2 3 4; do for v in A B C D; do ./run_slow_ions.sh $v water 1 $s; done; done
for s in 1 2 3 4; do for v in A D; do
  ./run_slow_ions.sh $v water 1 $s _ponly "LET_Protons_Only True"
  ./run_slow_ions.sh $v water 0 $s
done; done
for s in 1 2 3 4; do for v in A D; do
  ./run_slow_ions.sh $v layered 1 $s
  ./run_slow_ions.sh $v layered 1 $s _inwater "LET_In_Water True"
done; done
echo SLOW IONS DONE
