#!/bin/bash
# run_xs.sh OUT_NAME ARGS...: runs ./xs ARGS at nice 19 with Geant4's data sets, keeps the lines that start with
# "print" or "count" in xsout/OUT_NAME.txt and the whole log in xsout/OUT_NAME.log. Refuses to overwrite.
set -euo pipefail
cd "$(dirname "$0")"
out=$1; shift
mkdir -p xsout
[ ! -e "xsout/$out.log" ] || { echo "refusing: xsout/$out.log exists" >&2; exit 3; }
# geant4.sh reads unset variables.
set +u
# shellcheck disable=SC1091
source /Users/stuartswerdloff/MonteCarlo/geant4-11.3.2/bin/geant4.sh
set -u
rc=0
nice -n 19 ./xs "$@" > "xsout/$out.log" 2>&1 || rc=$?
[ "$rc" -eq 0 ] || { echo "xs exit $rc: $out" >&2; exit "$rc"; }
grep -E '^(print|count) ' "xsout/$out.log" > "xsout/$out.txt"
