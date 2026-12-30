#!/bin/bash
# diag_identity.sh: shows that the diagnostic build changes nothing the engine writes. 1 thread, 2e5 primaries, nuclear on:
# plain build and diagnostic build at seed 7 must give byte-identical Dose.raw and LET.raw; the plain build at seed 8 is the
# control that must differ. Uses seeds no other script uses; prints sha256 and a verdict; exit 1 if either expectation fails.
set -euo pipefail
cd "$(dirname "$0")"
./run_c_gap.sh all 7 200000 1 engine_plain > /dev/null
./run_c_gap.sh all 7 200000 1 engine_diag > /dev/null
./run_c_gap.sh all 8 200000 1 engine_plain > /dev/null
ok=0
for f in Dose.raw LET.raw; do
  a=$(shasum -a 256 < "c/work_all_s7_engine_plain/$f"); b=$(shasum -a 256 < "c/work_all_s7_engine_diag/$f"); c=$(shasum -a 256 < "c/work_all_s8_engine_plain/$f")
  echo "$f plain seed 7: sha256 $a"; echo "$f diag  seed 7: sha256 $b"; echo "$f plain seed 8: sha256 $c"
  [ "$a" = "$b" ] && echo "$f: diagnostic build identical to plain build" || { echo "$f: DIFFERENT"; ok=1; }
  [ "$a" != "$c" ] && echo "$f: control (another seed) differs, as it must" || { echo "$f: CONTROL DID NOT DIFFER"; ok=1; }
done
exit "$ok"
