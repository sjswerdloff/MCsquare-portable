#!/bin/bash
# batch_c_whatif.sh: the "all" arm again with the what-if build, same seeds and primaries as batch_c_gap.sh, 1 thread.
set -euo pipefail
cd "$(dirname "$0")"
for s in 1 2 3 4; do ./run_c_gap.sh all "$s" 5000000 1 engine_whatif_area; done
echo C WHATIF DONE
